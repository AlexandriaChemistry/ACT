/*
 * This source file is part of the Alexandria Chemistry Toolkit.
 *
 * Copyright (C) 2021-2026
 *
 * this program is free software; you can redistribute it and/or
 * modify it under the terms of the GNU General Public License
 * as published by the Free Software Foundation; either version 2
 * of the License, or (at your option) any later version.
 *
 * This program is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with this program; if not, write to the Free Software
 * Foundation, Inc., 51 Franklin Street, Fifth Floor, 
 * Boston, MA  02110-1301, USA.
 */
#include <algorithm>
#include <cstdlib>
#include <random>
#include <string>
#include <utility>
#include <vector>

#include "act/alexandria/acminitializer.h"
#include "act/alexandria/confighandler.h"
#include "act/alexandria/mcmcmutator.h"
#include "act/alexandria/percentmutator.h"
#include "act/alexandria/queuebalance.h"
#include "act/alexandria/sensitivity.h"
#include "act/alexandria/staticindividualinfo.h"
#include "act/basics/chargemodel.h"
#include "act/basics/dataset.h"
#include "act/basics/msg_handler.h"
#include "act/forces/forcecomputerstatistics.h"
#include "act/ga/genome.h"
#include "act/gpu/gpu.h"
#include "act/qgen/qgen_resp.h"
#include "act/utility/communicationrecord.h"
#include "act/utility/portable_random.h"
#include "act/utility/timings.h"
#include "actmiddleman.h" 
#include "gromacs/utility/gmxassert.h"

namespace alexandria
{

ACTMiddleMan::~ACTMiddleMan()
{
    delete mutator_;
    for (auto m : lockstepMutators_)
    {
        delete m;
    }
}

void sendPoints(const CommunicationRecord                    *cr,
                int                                           dest,
                const std::vector<std::pair<size_t, double>> &points)
{
    std::vector<double> index, value;
    for (const auto &point : points)
    {
        index.push_back(static_cast<double>(point.first));
        value.push_back(point.second);
    }
    cr->send(dest, index);
    cr->send(dest, value);
}

/*! \brief Compute the points that the master sends after the task, see sendPoints, and send their chi-squared back
 * \param[in] msghandler The message and status handler
 * \param[in] cr         The communication record
 * \param[in] fitComp    Computes the chi-squared
 * \param[in] params     The parameters of the points
 */
static void computePoints(MsgHandler                *msghandler,
                          const CommunicationRecord *cr,
                          ACMFitnessComputer        *fitComp,
                          std::vector<double>       *params)
{
    int                 master = cr->superior();
    std::vector<double> index, value;
    cr->recv(master, &index);
    cr->recv(master, &value);
    GMX_RELEASE_ASSERT(index.size() == value.size(), "A value for each parameter of the points");
    std::vector<std::pair<size_t, double>> points;
    for (size_t k = 0; k < index.size(); k++)
    {
        points.emplace_back(static_cast<size_t>(index[k]), value[k]);
    }
    const auto chi2 = fitComp->calcPointDeviations(msghandler, params, points, iMolSelect::Train);
    cr->send(master, chi2);
}

void sendQueueWork(const CommunicationRecord             *cr,
                   int                                    dest,
                   const std::vector<const ga::Genome *> &genomes,
                   TrainFFMiddlemanMode                   mode,
                   const std::vector<int>                &seeds,
                   int                                    generation)
{
    GMX_RELEASE_ASSERT(genomes.size() == seeds.size(), "A seed for each genome");
    // II. Signify the middleman to continue, as in the loop of ACTMiddleMan::run
    cr->send_data(dest);
    cr->send(dest, static_cast<int>(genomes.size()));
    for (size_t i = 0; i < genomes.size(); i++)
    {
        genomes[i]->Send(cr, dest);
        // III. What to do, with the random numbers
        cr->send(dest, mode);
        cr->send(dest, seeds[i]);
    }
    cr->send(dest, generation);
}

ACTMiddleMan::ACTMiddleMan(MsgHandler                *msghandler,
                           MolGen                    *mg,
                           StaticIndividualInfo      *sii,
                           GAConfigHandler           *gach,
                           BayesConfigHandler        *bch,
                           gmx_output_env_t          *oenv,
                           ChargeGenerationAlgorithm  algorithm,
                           bool                       openConvFiles)
: gach_(gach), id_(sii->commRec()->middleManOrdinal())
{
    // This ica
    int seed;
    sii->commRec()->recv(sii->commRec()->superior(), &seed);
    // Standard mersenne_twister_engine seeded with what we received
    std::mt19937 gen(seed);
    
    ACMInitializer initializer(sii, gach->randomInit(), portableSeed(&gen));
    
    // Create and initialize the individual
    ind_.reset(std::move(initializer.initialize()));

    // Create force computer
    double epsilonr;
    epsilonr = sii->forcefield()->epsilonr();
    forceComp_.init(bch->shellToler(), bch->shellMaxIter(), epsilonr);
    forceComp_.setKeepShells(bch->shellKeep());
    // Not for targets that the processor computes better, see ACMFitnessComputer::gpuWanted
    const bool gpuResident = bch->gpuResident() && ACMFitnessComputer::gpuWanted(sii->forcefield(), sii);
    forceComp_.setGpuResident(gpuResident);
    forceComp_.setGpuForces(gpuResident);

    //! \todo Fitness computer. What about those false flags?
    fitComp_.init(msghandler, sii, mg, false, &forceComp_, algorithm, gach->lossFunction());
    
    if (gach->optimizer() == OptimizerAlg::GA)
    {
        mutator_ = new alexandria::PercentMutator(sii, portableSeed(&gen), algorithm, gach->percent());
    }
    else
    {
        //! \todo we need to make some logfiles for the middlemen, because they apparently cannot write to the global logfile
        auto mut = new alexandria::MCMCMutator(portableSeed(&gen),
                                               bch, &fitComp_, sii,
                                               bch->evaluateTestset(),
                                               algorithm, 
                                               gach->maxGenerations());
        mut->setNstFitness(gach->nstFitness());
        // The same limit as the master, counted from the start of this process
        mut->setTimeLimit(gach->timeLimit());
        if (openConvFiles)
        {
            mut->openParamConvFiles(oenv);
            mut->openChi2ConvFile(oenv);
        }
        mutator_ = std::move(mut);
        // The other individuals that are computed at once, which get their
        // seeds with their work, without convergence files. MCMCMutator::mutateLockstep
        // does not evaluate the test set.
        if (sii->commRec()->queue() && !bch->evaluateTestset())
        {
            for (int i = 1; i < gach->lockstep(); i++)
            {
                auto other = new alexandria::MCMCMutator(portableSeed(&gen), bch, &fitComp_, sii,
                                                         bch->evaluateTestset(), algorithm,
                                                         gach->maxGenerations());
                other->setNstFitness(gach->nstFitness());
                other->setTimeLimit(gach->timeLimit());
                lockstepMutators_.push_back(other);
            }
        }
    }
    // A copy of the molecules on the GPU for each individual computed at
    // once, see ACMFitnessComputer::calcDeviations. Helpers would compute
    // their molecules one individual at a time.
    if (sii->commRec()->queue() && gach->lockstep() > 1 && !sii->commRec()->isParallelCalc())
    {
        forceComp_.setGpuReplicas(gach->lockstep());
        // As many replicas as fit into the share of this process of the GPU
        // memory: a GPU is shared by the processes that work on it, each
        // with a context of about 350 MB, and 10% is kept free, as
        // -lockstep 0 counts when it plans the middlemen, see middlemenOnGpu. The
        // idle processes, see CommunicationRecord::init, use no GPU. Only
        // the middlemen get here, so nothing is communicated.
        const double memory = gpu::deviceMemory();
        if (memory > 0)
        {
            // The working processes on the GPU of this one, as train_ff
            // counted them, or else all, see CommunicationRecord::gpuSharing
            const auto   cr      = sii->commRec();
            const int    sharing = cr->gpuSharing() > 0 ? cr->gpuSharing() : cr->size();
            double       budget  = std::max(0.0, gpuMemoryFraction*memory/sharing - gpuContextBytes);
            // For developers and tests, the budget in MB
            if (const char *mb = std::getenv("ACT_GPU_MEMORY_BUDGET"))
            {
                budget = std::atof(mb)*1e6;
            }
            forceComp_.setGpuMemoryBudget(budget);
        }
    }
}

void ACTMiddleMan::computeQueueWork(MsgHandler *msghandler)
{
    auto cr     = ind_->sii()->commRec();
    int  master = cr->superior();
    // As sendQueueWork sends it. The individuals may be any, their random
    // numbers and the generation come with them, such that the results do
    // not depend on which middleman computes them.
    int n;
    cr->recv(master, &n);
    std::vector<ga::Genome> genomes(n);
    std::vector<int>        seeds(n);
    TrainFFMiddlemanMode    mode = TrainFFMiddlemanMode::FITNESS;
    for (int i = 0; i < n; i++)
    {
        genomes[i].Receive(cr, master);
        TrainFFMiddlemanMode m;
        cr->recv(master, &m);
        GMX_RELEASE_ASSERT(i == 0 || m == mode, "All individuals sent at once have the same task");
        mode = m;
        cr->recv(master, &seeds[i]);
    }
    int generation;
    cr->recv(master, &generation);
    std::vector<const std::vector<double> *> params;
    for (auto &g : genomes)
    {
        params.push_back(g.basesPtr());
    }
    auto train = iMolSelect::Train;
    auto test  = iMolSelect::Test;
    // The individuals may be others than the ones computed before, so with
    // -shell_keep the relaxation of each starts from the shells on their
    // parents, and keeps the shells only between the steps of its own chain.
    // Then its chi2 does not depend on which individuals the middleman
    // computed before.
    switch (mode)
    {
    case TrainFFMiddlemanMode::STATISTICS:
        {
            alexandria::ForceComputerStatistics fcStats;
            (void) fcStats.statistics(cr, fitComp_.forceComputer(), 0, false);
        }
        break;
    case TrainFFMiddlemanMode::POINTS:
        GMX_RELEASE_ASSERT(n == 1, "The points of one set of parameters");
        computePoints(msghandler, cr, &fitComp_, genomes[0].basesPtr());
        break;
    case TrainFFMiddlemanMode::FITNESS:
        {
            // With the components of the training function, which the
            // master writes to the log file, see HybridGAMC::runQueue
            std::vector<std::string> components;
            auto chi2 = fitComp_.calcDeviations(msghandler, params, train, true, &components);
            for (int i = 0; i < n; i++)
            {
                cr->send(master, chi2[i]);
                cr->send(master, components[i]);
            }
        }
        break;
    case TrainFFMiddlemanMode::INITIAL:
        {
            auto chi2 = fitComp_.calcDeviations(msghandler, params, train, true);
            for (int i = 0; i < n; i++)
            {
                genomes[i].setFitness(train, chi2[i]);
                if (gach_->evaluateTestset())
                {
                    fitComp_.compute(msghandler, &genomes[i], test);
                }
                genomes[i].Send(cr, master);
            }
        }
        break;
    case TrainFFMiddlemanMode::MUTATION:
        {
            // Each starts a new round of mutations from its genome
            std::vector<ga::Genome> best = genomes;
            std::vector<bool>       minimum(n, false);
            auto mcmc = dynamic_cast<MCMCMutator *>(mutator_);
            // In lockstep only if the GPU computes the individuals together.
            // Otherwise ACMFitnessComputer::calcDeviations computes them one
            // after another, each time with all parameters changed, such that
            // all molecules are computed again rather than those that the
            // changed parameter affects. One after another then gives the same
            // results, much faster.
            // Sets of one, if no more fit into the GPU memory, are computed
            // one after another as well, which can use the chain on the GPU.
            if (mcmc && n > 1 && lockstepMutators_.size() + 1 >= static_cast<size_t>(n) &&
                forceComp_.gpuCharges(ind_->sii()->forcefield()) && forceComp_.gpuReplicas() > 1)
            {
                std::vector<MCMCMutator *> mutators;
                std::vector<ga::Genome *>  gptr, bptr;
                for (int i = 0; i < n; i++)
                {
                    auto m = i == 0 ? mcmc : lockstepMutators_[i-1];
                    m->reseed(seeds[i]);
                    m->setGeneration(generation);
                    mutators.push_back(m);
                    gptr.push_back(&genomes[i]);
                    bptr.push_back(&best[i]);
                }
                // In parts of as many as fit on the GPU, see
                // ForceComputer::setGpuMemoryBudget, each in lockstep
                const size_t part = std::max<size_t>(1, forceComp_.gpuReplicas());
                for (size_t start = 0; start < mutators.size(); start += part)
                {
                    const size_t end = std::min(mutators.size(), start + part);
                    const std::vector<MCMCMutator *> m(mutators.begin() + start, mutators.begin() + end);
                    const std::vector<ga::Genome *> g(gptr.begin() + start, gptr.begin() + end);
                    const std::vector<ga::Genome *> b(bptr.begin() + start, bptr.begin() + end);
                    fitComp_.forgetKeptShells();
                    MCMCMutator::mutateLockstep(msghandler, m, g, b);
                }
                for (int i = 0; i < n; i++)
                {
                    minimum[i] = mutators[i]->foundMinimum();
                }
            }
            else
            {
                for (int i = 0; i < n; i++)
                {
                    fitComp_.forgetKeptShells();
                    mutator_->reseed(seeds[i]);
                    mutator_->setGeneration(generation);
                    mutator_->mutate(msghandler, &genomes[i], &best[i], gach_->prMut());
                    if (mcmc)
                    {
                        minimum[i] = mcmc->foundMinimum();
                    }
                    else
                    {
                        fitComp_.compute(msghandler, &genomes[i], train);
                    }
                }
            }
            for (int i = 0; i < n; i++)
            {
                // IV. Send the mutated genome, or with Hybrid the best one
                // found if it is better
                auto *result = minimum[i] ? &best[i] : &genomes[i];
                if (gach_->evaluateTestset())
                {
                    fitComp_.compute(msghandler, result, test);
                }
                result->Send(cr, master);
            }
        }
        break;
    }
}
    
void ACTMiddleMan::run(MsgHandler *msghandler)
{
    static const size_t timer = Timings::instance().index("Middleman loop");
    const ScopedTimer   scoped(timer);
    auto cr = ind_->sii()->commRec();
    GMX_RELEASE_ASSERT(cr->isMiddleMan(), "I thought I was the middle man...");
    // Check whether we need to accept a genome from the master
    int read;
    int master = cr->superior();
    cr->recv(master, &read);
    if (read == 1)
    {
        cr->recv(master, ind_->genomePtr()->basesPtr());
    }
    // ForceComputer Statistics
    alexandria::ForceComputerStatistics fcStats;
    
    // Start by computing my own fitness
    fitComp_.compute(msghandler, ind_->genomePtr(), iMolSelect::Train);
    if (gach_->evaluateTestset())
    {
        fitComp_.compute(msghandler, ind_->genomePtr(), iMolSelect::Test);
    }
    // Copy initial genome to bestgenome
    ind_->setBestGenome(ind_->genome());
    // I.
    // Send my initial genome and fitness to the master
    ind_->genome().Send(cr, master);
    if (msghandler->debug())
    {
        msghandler->writeDebug(ind_->bestGenomePtr()->print("Initial genome"));
    }
    auto cont = CommunicationStatus::OK;

    // II. Do we need to continue?
    cont = cr->recv_data(master);
    // Two iterations in this loop corresponds to one in the master.
    while (CommunicationStatus::RECV_DATA == cont)
    {
        if (cr->queue())
        {
            computeQueueWork(msghandler);
            cont = cr->recv_data(master);
            continue;
        }
        // Now get the new genome
        ind_->genomePtr()->Receive(cr, master);
        // Copy current genome to bestgenome for new round of mutations
        ind_->setBestGenome(ind_->genome());
        // III. Receive assignment from master.  
        TrainFFMiddlemanMode mode;
        cr->recv(master, &mode);
        switch (mode)
        {
        case TrainFFMiddlemanMode::FITNESS:
            fitComp_.compute(msghandler, ind_->genomePtr(), iMolSelect::Train);
            cr->send(master, ind_->genome().fitness(iMolSelect::Train));
            break;
        case TrainFFMiddlemanMode::INITIAL:
            // As for my own first individual above
            fitComp_.compute(msghandler, ind_->genomePtr(), iMolSelect::Train);
            if (gach_->evaluateTestset())
            {
                fitComp_.compute(msghandler, ind_->genomePtr(), iMolSelect::Test);
            }
            ind_->genome().Send(cr, master);
            break;
        case TrainFFMiddlemanMode::STATISTICS:
            (void) fcStats.statistics(cr, fitComp_.forceComputer(), 0, false);
            break;
        case TrainFFMiddlemanMode::POINTS:
            computePoints(msghandler, cr, &fitComp_, ind_->genomePtr()->basesPtr());
            break;
        case TrainFFMiddlemanMode::MUTATION:
            mutator_->mutate(msghandler, ind_->genomePtr(), ind_->bestGenomePtr(), 
                             gach_->prMut());

            if (gach_->optimizer() == OptimizerAlg::GA)
            {
                fitComp_.compute(msghandler, ind_->genomePtr(), iMolSelect::Train);
                if (gach_->evaluateTestset())
                {
                    fitComp_.compute(msghandler, ind_->genomePtr(), iMolSelect::Test);
                }
                // IV. Send the mutated genome
                ind_->genomePtr()->Send(cr, master);
            }
            else
            {
                // IV. If we are working with Hybrid or MCMC, send 
                // the best genome found to the MASTER.
                if (mutator_->foundMinimum())
                {
                    if (gach_->evaluateTestset())
                    {
                        fitComp_.compute(msghandler, ind_->bestGenomePtr(), iMolSelect::Test);
                    }
                    ind_->bestGenomePtr()->Send(cr, master);
                }
                else
                {
                    if (gach_->evaluateTestset())
                    {
                        fitComp_.compute(msghandler, ind_->genomePtr(), iMolSelect::Test);
                    }
                    ind_->genomePtr()->Send(cr, master);
                }
            }
            // With a queue, the master asks for the statistics of all
            // individuals at once, see TrainFFMiddlemanMode::STATISTICS
            if (msghandler->info() && !cr->queue())
            {
                (void) fcStats.statistics(cr, fitComp_.forceComputer(), 0, false);
            }
            break;
        }
        // II.
        // Do we need to continue?
        cont = cr->recv_data(master);
    }
    // Stop my helpers too.
    stopHelpers();
}

void ACTMiddleMan::stopHelpers()
{
    (void) fitComp_.distributeTasks(CalcDev::Stop);
}

} // namespace alexandria
