/*
 * This source file is part of the Alexandria Chemistry Toolkit.
 *
 * Copyright (C) 2021-2026
 *
 * Developers:
 *             Mohammad Mehdi Ghahremanpour, 
 *             Julian Marrades,
 *             Marie-Madeleine Walz,
 *             Paul J. van Maaren, 
 *             David van der Spoel (Project leader)
 *
 * This program is free software; you can redistribute it and/or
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
#include <chrono>
#include <cstdio>
#include <ctime>
#include <map>
#include <random>
#include <string>
#include <vector>

#include "act/alexandria/confighandler.h"
#include "act/alexandria/sensitivity.h"
#include "act/basics/dataset.h"
#include "gromacs/utility/exceptions.h"
#include "gromacs/utility/stringutil.h"
#include "hybrid.h"
#pragma GCC diagnostic ignored "-Wpragmas"
#pragma GCC diagnostic ignored "-Wunknown-warning-option"
#pragma GCC diagnostic ignored "-Wmaybe-uninitialized"
#include <regex>
#pragma GCC diagnostic pop

#include "act/alexandria/acminitializer.h"
#include "act/alexandria/actmiddleman.h"
#include "act/alexandria/sensitivity_analysis.h"
#include "act/alexandria/train_progress.h"
#include "act/basics/msg_handler.h"
#include "act/forces/forcecomputerstatistics.h"
#include "act/ga/gene_pool.h"
#include "act/utility/communicationrecord.h"
#include "act/utility/portable_random.h"
#include "act/utility/stringutil.h"
#include "act/utility/timings.h"

namespace ga
{

void HybridGAMC::doCrossOver(alexandria::MsgHandler                 *msghandler,
                             const GenePool                         *pold,
                             GenePool                               *pnew,
                             std::uniform_real_distribution<double> &dis,
                             std::mt19937                           &gen)
{
    // Generate new population after the elitism
    msghandler->msg(alexandria::ACTStatus::Debug,
                    "Generating the rest of the new population...\n");
    for (size_t i = gach_->nElites(); i < pold->popSize(); i += 2)
    {
        // Select parents
        auto parent1 = selector()->select(&(pold->genePool()));
        // We do not want the same two parents for a child.
        // https://github.com/dspoel/ACT/issues/549
        auto parent2 = parent1;
        int  mytry   = 0;
        int  maxtry  = 5000;
        while (parent1 == parent2 && mytry < maxtry)
        {
            parent2 = selector()->select(&(pold->genePool()));
            mytry++;
        }
        if (mytry == maxtry)
        {
            parent2 = (parent1 + 1) % pold->popSize();
        }
        auto child1  = i;
        auto child2  = i+1;
        if (msghandler->debug())
        {
            msghandler->writeDebug(gmx::formatString("parent1: %d parent2: %d child1: %zu child2: %zu\n", parent1, parent2, child1, child2));
        }

        // If crossover is to be performed
        if (dis(gen) <= gach_->prCross())  
        {
            // Do crossover
            if (msghandler->debug())
            {
                msghandler->write("Before crossover\n");
                msghandler->write(pold->genome(parent1).print("Parent 1:"));
                msghandler->write(pold->genome(parent2).print("Parent 2:"));
                msghandler->write("Doing crossover...\n");
            }
            crossover()->offspring(&(pold->genome(parent1)),
                                   &(pold->genome(parent2)),
                                   pnew->genomePtr(child1),
                                   pnew->genomePtr(child2));
        }
        else
        {
            if (msghandler->debug())
            {
                msghandler->write("Omitting crossover...\n");
            }
            pnew->replaceGenome(child1, pold->genome(parent1));
            pnew->replaceGenome(child2, pold->genome(parent2));
        }
        pnew->genomePtr(child1)->unsetFitness(iMolSelect::Train);
        pnew->genomePtr(child2)->unsetFitness(iMolSelect::Train);
        if (gach_->evaluateTestset())
        {
            pnew->genomePtr(child1)->unsetFitness(iMolSelect::Test);
            pnew->genomePtr(child2)->unsetFitness(iMolSelect::Test);
        }
        if (msghandler->debug())
        {
            msghandler->write(pnew->genome(child1).print("Child 1:"));
            msghandler->write(pnew->genome(child2).print("Child 2:"));
        }
    }
}

void HybridGAMC::runQueue(GenePool                     *pool,
                          const std::vector<QueueTask> &tasks,
                          int                           generation,
                          std::mt19937                 &gen,
                          std::vector<std::string>     *components)
{
    auto cr = sii_->commRec();
    // A seed for each individual, also those without a task, such that the
    // random numbers do not depend on the number of tasks
    std::vector<int> seeds;
    for (size_t i = 0; i < pool->popSize(); i++)
    {
        seeds.push_back(alexandria::portableSeed(&gen));
    }
    // The tasks of each middleman that has some, it gets as many as it
    // computes at once, see -lockstep
    std::map<int, std::vector<size_t>> busy;
    size_t                             next = 0;
    const size_t                       nAtOnce = std::max(1, gach_->lockstep());
    const auto give = [&](int dest)
    {
        std::vector<const ga::Genome *> genomes;
        std::vector<int>                taskSeeds;
        auto                           &mine = busy[dest];
        while (next < tasks.size() && mine.size() < nAtOnce &&
               (mine.empty() || tasks[next].mode == tasks[mine[0]].mode))
        {
            genomes.push_back(pool->genomePtr(tasks[next].individual));
            taskSeeds.push_back(seeds[tasks[next].individual]);
            mine.push_back(next++);
        }
        alexandria::sendQueueWork(cr, dest, genomes, tasks[mine[0]].mode, taskSeeds, generation);
    };
    for (auto dest : cr->middlemen())
    {
        if (next < tasks.size())
        {
            give(dest);
        }
    }
    while (!busy.empty())
    {
        // IV. The first middleman that is done gets the next task
        int  src = cr->probeAny();
        const auto bt  = busy.find(src);
        if (bt == busy.end())
        {
            GMX_THROW(gmx::InternalError(gmx::formatString("Message from %d, which has no task", src).c_str()));
        }
        // The results in the order of the tasks
        for (auto t : bt->second)
        {
            const auto &task   = tasks[t];
            auto        genome = pool->genomePtr(task.individual);
            if (task.mode == alexandria::TrainFFMiddlemanMode::FITNESS)
            {
                double fitness;
                cr->recv(src, &fitness);
                genome->setFitness(iMolSelect::Train, fitness);
                std::string text;
                cr->recv(src, &text);
                if (components)
                {
                    components->resize(pool->popSize());
                    (*components)[task.individual] = text;
                }
            }
            else
            {
                genome->Receive(cr, src);
            }
        }
        busy.erase(bt);
        if (next < tasks.size())
        {
            give(src);
        }
    }
}

bool HybridGAMC::evolve(alexandria::MsgHandler       *msghandler,
                        std::map<iMolSelect, Genome> *bestGenome)
{
    static const size_t timer = alexandria::Timings::instance().index("Genetic algorithm");
    const alexandria::ScopedTimer scoped(timer);
    auto cr = sii_->commRec();
    // OptACM::optionsFinished checks this already
    if (cr->nmiddlemen() < 2)
    {
        GMX_THROW(gmx::InvalidInputError("The genetic algorithm needs at least two processes"));
    }
    msghandler->write("\nStarting GA/HYBRID evolution\n");
    // Random number generation
    std::random_device rd;  // Will be used to obtain a seed for the random number engine
    std::mt19937 gen(rd()); // Standard mersenne_twister_engine seeded with rd()
    std::uniform_real_distribution<double> dis(0.0, 1.0);
    gen.seed(seed_);
    
    // Generations
    int generation = 0;
    // Initialize the population and compute fitness
    msghandler->write("Initializing individuals and computing initial fitness...");

    // Create the gene pools
    GenePool *pool[2];
    int       pold = 0;
#define pnew (1-pold)
    pool[pold] = new GenePool(sii_->nParam());
    pool[pnew] = new GenePool(sii_->nParam());

    // ForceComputer Statistics
    alexandria::ForceComputerStatistics fcStats;
    
    // Create and add our own individual (Will be the first one in the pool)
    auto individual = static_cast<alexandria::ACMIndividual *>(initializer()->initialize());
    // Check whether we need to read a gene pool
    int read = 0;
    if (gpin_)
    {
        pool[pold]->read(gpin_);
        if (pool[pold]->popSize() - gach_->popSize() != 0)
        {
            GMX_THROW(gmx::InvalidInputError(gmx::formatString("Read a gene pool with %zu individuals but that does not match the population size of %d", pool[pold]->popSize(), gach_->popSize()).c_str()));
        }
        for(int ii = 0; ii < gach_->popSize(); ++ii)
        {
            if (pool[pold]->genome(ii).nBase() != sii_->nParam())
            {
                GMX_THROW(gmx::InvalidInputError(gmx::formatString("Genome %d in genepool read from '%s' has %zu elements, but I expected %zu", ii, gpin_, pool[pold]->genome(ii).nBase(), sii_->nParam()).c_str()));
            }
        }
        *pool[pnew] = *pool[pold];
        msghandler->write(gmx::formatString("\nRead gene pool with %zu individuals and %zu bases from file %s\n\n", 
                                            pool[pold]->popSize(), pool[pold]->genome(0).nBase(), gpin_));

        individual->copyGenome(pool[pold]->genome(0));
        read = 1;
        msghandler->msg(alexandria::ACTStatus::Debug,
                        gmx::formatString("Will send genomes to %zu middlemen\n", cr->middlemen().size()));
    }
    if (cr->queue())
    {
        // All individuals start from the master, with seeds in the order of
        // the individuals, such that they do not depend on the number of
        // middlemen. The middlemen start with the first ones.
        if (read == 0)
        {
            pool[pold]->addGenome(individual->genome());
            for (int k = 1; k < gach_->popSize(); k++)
            {
                int seed = std::max(1, alexandria::portableSeed(&gen));
                alexandria::ACMInitializer init(sii_, gach_->randomInit(), seed);
                auto *ind = init.initialize();
                pool[pold]->addGenome(ind->genome());
                delete ind;
            }
        }
        for (size_t m = 0; m < cr->middlemen().size(); m++)
        {
            int one = 1;
            cr->send(cr->middlemen()[m], one);
            cr->send(cr->middlemen()[m], pool[pold]->genomePtr(m+1)->bases());
        }
    }
    else
    {
        for(auto &ii : cr->middlemen())
        {
            cr->send(ii, read);
            if (read == 1)
            {
                // Genome index is not the same thing as middleman index...
                // https://github.com/dspoel/ACT/issues/560
                int genome_index = ii/(1+cr->nhelper_per_middleman());
                cr->send(ii, pool[pold]->genomePtr(genome_index)->bases());
                msghandler->msg(alexandria::ACTStatus::Debug,
                                gmx::formatString("Sent genome to middleman %d\n", ii));
            }
        }
    }

    // Compute its fitness
    msghandler->write("MASTER's initial parameter vector chi2 components:");

    fitnessComputer()->compute(msghandler, individual->genomePtr(), iMolSelect::Train);
    // Maybe not really needed but just to print the components
    fitnessComputer()->compute(msghandler, individual->genomePtr(), iMolSelect::Test);
    // Copy current genome to bestgenome
    individual->setBestGenome(individual->genome());

    if (cr->queue())
    {
        // The first individuals from the middlemen, the others from the queue
        pool[pold]->replaceGenome(0, individual->genome());
        for (size_t m = 0; m < cr->middlemen().size(); m++)
        {
            ga::Genome genome;
            genome.Receive(cr, cr->middlemen()[m]);
            pool[pold]->replaceGenome(m+1, genome);
        }
        std::vector<QueueTask> tasks;
        for (size_t k = cr->middlemen().size()+1; k < pool[pold]->popSize(); k++)
        {
            tasks.push_back({ k, alexandria::TrainFFMiddlemanMode::INITIAL });
        }
        runQueue(pool[pold], tasks, 0, gen);
        *pool[pnew] = *pool[pold];
    }
    else if (read == 0)
    {
        pool[pold]->addGenome(individual->genome());
        pool[pnew]->addGenome(individual->genome());
    
        // I. Match numbers to corresponding ones in actmiddleman.cpp
        // Load the initial genomes from the middlemen. 
        // This is needed since they have read their own parameters
        // from the ForceField structures and generated their own
        // starting values.
        for(auto &src : cr->middlemen())
        {
            ga::Genome genome;
            genome.Receive(cr, src);
            pool[pold]->addGenome(genome);
            pool[pnew]->addGenome(genome);
        }
    }
    else
    {
        // The genomes read have their fitness computed now, by the
        // same processor that they were sent to
        pool[pold]->replaceGenome(0, individual->genome());
        pool[pnew]->replaceGenome(0, individual->genome());
        for(auto &src : cr->middlemen())
        {
            ga::Genome genome;
            genome.Receive(cr, src);
            int genome_index = src/(1+cr->nhelper_per_middleman());
            pool[pold]->replaceGenome(genome_index, genome);
            pool[pnew]->replaceGenome(genome_index, genome);
        }
    }
    // Now we have filled the gene pool and initial fitness values
    if (msghandler->verbose())
    {
        pool[pold]->dump(msghandler->tw(), "Initial genome.");
    }
    // Initialize bestGenome, used for output, as well
    (*bestGenome)[iMolSelect::Train] = pool[pold]->getBest(iMolSelect::Train);
    alexandria::checkInitialChi2(msghandler, (*bestGenome)[iMolSelect::Train].fitness(iMolSelect::Train),
                                 read == 0 && gach_->randomInit());
    if (gach_->evaluateTestset())
    {
        // All genomes have the fitness of the test set as well
        (*bestGenome)[iMolSelect::Test] = pool[pold]->getBest(iMolSelect::Test);
    }
    if (progress_)
    {
        progress_->start(alexandria::TrainProgress::chi2((*bestGenome)[iMolSelect::Train]));
    }
    // The pool with the best genome so far, also if no better one is found
    if (gpout_)
    {
        pool[pold]->write(gpout_);
    }
    // Open surveillance files for fitness, after initialization of bestGenome
    for(const auto &bg : *bestGenome)
    {
        openFitnessFiles(fitnessFile_, bg.first);
    }
    // Print original fitness to surveillance files, and after that each
    // time the individuals have done nstfitness fitness evaluations
    fprintFitness(*(pool[pold]));
    size_t evaluationsSinceWrite = 0;
    // The population of the last generation with a better individual for
    // train, written every gpoutInterval generations and at the end
    ga::GenePool bestPool;
    bool         bestPoolWritten = true;

    // When random initialization, assume a better minimum has been found no matter what
    bool bMinimum = gach_->randomInit();
    msghandler->write(gmx::formatString("Starting %d generations of force field training.\n",
                                        gach_->maxGenerations()));

    // Store starting time
    time_t start_time   = std::time(nullptr);
    // The start of the current generation, for the time it takes
    auto   generationStart = std::chrono::steady_clock::now();
    bool   stopTraining = false;
    // Iterate and create new generation
    // Two iterations in the middlemen loops corresponds to one in the master.
    do
    {
        bool haveToSendGenomes = false;
        // Sort individuals in increasing order of fitness
        if (gach_->sort())
        {
            pool[pold]->sort(iMolSelect::Train);
            if (msghandler->verbose())
            {
                pool[pold]->dump(msghandler->tw(), "After sorting old population...");
            }
            haveToSendGenomes = true;
        }

        // Penalize
        bool penalized = false;
        if (penalize(msghandler->tw(), pool[pold], generation))
        {
            haveToSendGenomes = true;
            penalized = true;
        }
        if (haveToSendGenomes && cr->queue())
        {
            // All individuals from the queue, the master hands them out
            std::vector<QueueTask> tasks;
            for (size_t i = 0; i < pool[pold]->popSize(); i++)
            {
                tasks.push_back({ i, alexandria::TrainFFMiddlemanMode::FITNESS });
            }
            std::vector<std::string> components;
            runQueue(pool[pold], tasks, generation, gen, &components);
            // The components of the training function of the first
            // individual after sorting, which the master writes when it
            // computes that one itself, see below
            size_t first = 0;
            if (gach_->sort())
            {
                for (size_t i = 1; i < pool[pold]->popSize(); i++)
                {
                    if (pool[pold]->genome(i).fitness(iMolSelect::Train) <
                        pool[pold]->genome(first).fitness(iMolSelect::Train))
                    {
                        first = i;
                    }
                }
                pool[pold]->sort(iMolSelect::Train);
            }
            if (msghandler->tw() && first < components.size())
            {
                msghandler->tw()->writeString(components[first]);
            }
        }
        else if (haveToSendGenomes)
        {
            // Send to middlemen for fitness recomputation
            for (size_t i = 1; i < pool[pold]->popSize(); i++)
            {
                int dest = cr->middlemen()[i-1];
                // II. Signify the middlemen to continue
                cr->send_data(dest);
                // Now send the new bases
                pool[pold]->genomePtr(i)->Send(cr, dest);
                // III. Tell the middleman to perform a FITNESS calculation
                cr->send(dest, alexandria::TrainFFMiddlemanMode::FITNESS);
            }
            // Recompute my own (Master) fitness
            double oldfitness = pool[pold]->genomePtr(0)->fitness(iMolSelect::Train);
            fitnessComputer()->compute(msghandler, pool[pold]->genomePtr(0), iMolSelect::Train);
            if (msghandler->verbose())
            {
                // Double check
                msghandler->write(gmx::formatString("Middleman 0 computed %g, master %g",
                                                    oldfitness, pool[pold]->genomePtr(0)->fitness(iMolSelect::Train)));
            }
            // Receive fitness from middlemen
            for (size_t i = 1; i < pool[pold]->popSize(); i++)
            {
                int    src = cr->middlemen()[i-1];
                double fitness;
                cr->recv(src, &fitness);  // Receiving the new training fitness
                pool[pold]->genomePtr(i)->setFitness(iMolSelect::Train, fitness);
                if (msghandler->debug())
                {
                    // Double check
                    fitnessComputer()->compute(msghandler, pool[pold]->genomePtr(i), iMolSelect::Train);
                    msghandler->write(gmx::formatString("Middleman %zu computed %g, master %g", i,
                                                        fitness, pool[pold]->genomePtr(i)->fitness(iMolSelect::Train)));
                }
            }
            // Sort again if needed
            if (gach_->sort())
            {
                pool[pold]->sort(iMolSelect::Train);
            }
            // Print population to debug if we have penalized the population
            if (msghandler->verbose())
            {
                pool[pold]->dump(msghandler->tw(),
                                 gmx::formatString("Population has %sbeen penalized. It has been re-evaluated and sorted!\n", penalized ? "" : "not "));
            }
        }
        // Increase generation counter
        generation++;
        if (progress_)
        {
            // For the steps of the chain of the master
            progress_->setGeneration(generation);
        }
        // Normalize the fitness into a probability
        if (msghandler->debug())
        {
            msghandler->writeDebug(gmx::formatString("Computing probabilities...\n"));
        }
        probabilityComputer()->compute(pool[pold]->genePoolPtr(), generation);

        if (msghandler->verbose())
        {
            pool[pold]->dump(msghandler->tw(), "Old population after probability calculation.");
        }
        if (gach_->nElites() > 0)
        {
            // Move the "nElites" best individuals (unchanged) into the new population 
            // (assuming population is sorted)
            if (msghandler->debug())
            {
                msghandler->msg(alexandria::ACTStatus::Debug,
                                gmx::formatString("Moving the %i best individual(s) into the new population...\n", gach_->nElites()));
            }
            for (int i = 0; i < gach_->nElites(); i++)
            {
                pool[pnew]->replaceGenome(i, pool[pold]->genome(i));
            }
        }
        // Cross-over between individuals, except for the elites.
        doCrossOver(msghandler, pool[pold], pool[pnew], dis, gen);
        if (pool[pold]->popSize() != pool[pnew]->popSize())
        {
            msghandler->msg(alexandria::ACTStatus::Fatal, "Population size mismatch");
        }
        if (msghandler->debug())
        {
            msghandler->msg(alexandria::ACTStatus::Debug, "Sending for mutation...");
        }

        if (cr->queue())
        {
            // All but the elites, which keep their fitness, from the queue.
            // The generation counts from zero, as MCMCMutator counts it.
            std::vector<QueueTask> tasks;
            for (size_t i = std::max(0, gach_->nElites()); i < pool[pnew]->popSize(); i++)
            {
                tasks.push_back({ i, alexandria::TrainFFMiddlemanMode::MUTATION });
            }
            runQueue(pool[pnew], tasks, generation - 1, gen);
        }
        for (size_t i = 1; !cr->queue() && i < pool[pnew]->popSize(); i++)
        {
            int dest = cr->middlemen()[i-1];
            // II. Signify the middlemen to continue
            cr->send_data(dest);
            // Now send the new genome
            pool[pnew]->genomePtr(i)->Send(cr, dest);
            // III. Tell the middleman to carry the MUTATION mode, except for elitists
            if (static_cast<int>(i) < gach_->nElites())
            {
                cr->send(dest, alexandria::TrainFFMiddlemanMode::FITNESS);
            }
            else
            {
                cr->send(dest, alexandria::TrainFFMiddlemanMode::MUTATION);
            }
        }
        // Mutate the MASTER's genome if no elitism
        if (gach_->nElites() == 0 && !cr->queue())
        {
            auto g0ptr = pool[pnew]->genomePtr(0);
            individual->setBestGenome(*g0ptr);
            mutator()->mutate(msghandler, g0ptr, individual->bestGenomePtr(), gach_->prMut());
            if (gach_->optimizer() == alexandria::OptimizerAlg::GA)
            {
                // For HYBRID the fitness is already computed by the mutator
                fitnessComputer()->compute(msghandler, g0ptr, iMolSelect::Train);
                if (gach_->evaluateTestset())
                {
                    fitnessComputer()->compute(msghandler, g0ptr, iMolSelect::Test);
                }
            }
            else
            {
                if (gach_->evaluateTestset())
                {
                    fitnessComputer()->compute(msghandler, individual->bestGenomePtr(), iMolSelect::Test);
                }
                if (mutator()->foundMinimum())
                {
                    // Store master's best genome in the pool at position 0
                    pool[pnew]->replaceGenome(0, individual->bestGenome());
                }
            }
        }
        if (msghandler->debug())
        {
            msghandler->write("Fetching mutated children and fitness from new generation...\n");
        }
        // Receive fitness from elite middlemen
        for (int i = 1; !cr->queue() && i < gach_->nElites(); i++)
        {
            int src      = cr->middlemen()[i-1];
            // IV. Receive the new training fitness
            double fitness;
            cr->recv(src, &fitness);
            pool[pnew]->genomePtr(i)->setFitness(iMolSelect::Train, fitness);
        }
        // Receive the new children (parameters + fitness) from the middlemen for the
        // non elitist.
        for (size_t i = std::max(1, gach_->nElites()); !cr->queue() && i < pool[pnew]->popSize(); i++)
        {
            int src      = cr->middlemen()[i-1];
            // IV. Receive the mutated genome
            pool[pnew]->genomePtr(i)->Receive(cr, src);
        }
        // Now we have received the complete new genepool.
        
        // Swap oldPop and newPop
        if (msghandler->debug())
        {
            msghandler->write("Swapping oldPop and newPop...\n");
        }
        pold = pnew;

        // Print population again!
        if (msghandler->verbose())
        {
            pool[pold]->dump(msghandler->tw(), "Population after mutating.");
        }

        // Print fitness to surveillance files
        evaluationsSinceWrite += mutator()->numberOfSteps();
        if (evaluationsSinceWrite >= static_cast<size_t>(gach_->nstFitness()))
        {
            fprintFitness(*(pool[pold]));
            evaluationsSinceWrite = 0;
        }

        std::string msg_start;
        {
            time_t my_time     = std::time(nullptr);
            time_t diff_time   = my_time - start_time;
            time_t finish_time = my_time + ((diff_time / generation) *
                                            (gach_->maxGenerations() - generation));
            const std::string t_now(std::ctime(&my_time));
            const std::string t_finish(std::ctime(&finish_time));
            // regex code from https://www.systutorials.com/how-to-remove-newline-characters-from-a-string-in-c/
            const std::regex newlines_re("\n+");
            const auto   now     = std::chrono::steady_clock::now();
            const double seconds = std::chrono::duration<double>(now - generationStart).count();
            generationStart      = now;
            msg_start = gmx::formatString("Generation %d/%d took %s. Time: %s, expect to finish at %s",
                                          generation, gach_->maxGenerations(),
                                          durationString(seconds).c_str(),
                                          std::regex_replace(t_now, newlines_re, "").c_str(),
                                          std::regex_replace(t_finish, newlines_re, "").c_str());
        }
        // Check if a better genome (for train) was found, and update if so
        const auto tmpGenome   = pool[pold]->getBest(iMolSelect::Train);
        const auto oldBest     = (*bestGenome)[iMolSelect::Train];
        const bool improved    = tmpGenome.fitness(iMolSelect::Train) < oldBest.fitness(iMolSelect::Train);
        if (improved)
        {
            const auto mess = gmx::formatString("\n%s. New best individual for train", msg_start.c_str());
            msghandler->write(tmpGenome.print(mess.c_str()));
            (*bestGenome)[iMolSelect::Train] = tmpGenome;
            bMinimum = true;

            if (gpout_)
            {
                bestPool        = *pool[pold];
                bestPoolWritten = false;
            }
        }
        else
        {
            msghandler->write(gmx::formatString("\n%s. Previous best: %g, current best %g",
                                                msg_start.c_str(), oldBest.fitness(iMolSelect::Train),
                                                tmpGenome.fitness(iMolSelect::Train)));
        }
        if (progress_)
        {
            progress_->generation(generation,
                                  alexandria::TrainProgress::chi2((*bestGenome)[iMolSelect::Train]),
                                  improved);
        }
        if (gach_->evaluateTestset())
        {
            const auto oldBestTest = (*bestGenome)[iMolSelect::Test];
            if (tmpGenome.fitness(iMolSelect::Test) < oldBestTest.fitness(iMolSelect::Test))
            {
                const auto mess = gmx::formatString("%s. New best individual for test", msg_start.c_str());
                (*bestGenome)[iMolSelect::Test] = tmpGenome;
                msghandler->write(tmpGenome.print(mess.c_str()));
            }
        }
        // The middlemen send their statistics after mutating. They have to be
        // received before the middlemen get more work in the sensitivity
        // analysis below.
        if (msghandler->info())
        {
            int nElites = gach_->nElites();
            if (cr->queue())
            {
                // The middlemen send them when asked, as they compute several individuals
                for (auto dest : cr->middlemen())
                {
                    alexandria::sendQueueWork(cr, dest, { pool[pold]->genomePtr(0) },
                                              alexandria::TrainFFMiddlemanMode::STATISTICS, { 0 }, 0);
                }
                nElites = 0;
            }
            fcStats.collect(cr,
                            static_cast<const alexandria::ACMFitnessComputer *>(fitnessComputer())->forceComputer(),
                            nElites);
        }
        bool minimum = false;
        // We only do the sensitivity analysis if needed, and not when the
        // time is up, see -maxh: the training ends after this generation.
        // Adaptive step sizes are not implemented, see updateStepSize,
        // therefore they are no reason for an analysis.
        if (gach_->maxLocalMinimumGenerations() > 0 &&
            !gach_->timeLimit().expired())
        {
            alexandria::SensitivityAnalysis sens;
            sens.setMiddlemanShare(static_cast<size_t>(std::max(1, gach_->lockstep())));
            // The local minimum test is two-dimensional if the analysis
            // after training is, and one-dimensional otherwise, also
            // without an analysis after training.
            auto mode = alexandria::SensitivityMode::OneD;
            if (gach_->sensitivity() == alexandria::SensitivityMode::TwoD)
            {
                mode = alexandria::SensitivityMode::TwoD;
            }
            // Temporarily update the output level...
            auto level = msghandler->printLevel();
            msghandler->setPrintLevel(alexandria::ACTStatus::Warning);
            minimum = sens.run(msghandler, sii_,
                               static_cast<alexandria::ACMFitnessComputer *>(fitnessComputer()),
                               &((*bestGenome)[iMolSelect::Train]),
                               iMolSelect::Train, mode, true, true);
            // ...and put it back.
            msghandler->setPrintLevel(level);
            // Do we need to updata step sizes as well?
            if (adaptiveSteps_)
            {
                auto &fcs =  sens.forceConstants();
                for (size_t ff = 0; ff < fcs.size(); ff++)
                {
                    // Only update if the force constant is positive.
                    if (fcs[ff] > 0)
                    {
                        sii_->updateStepSize(ff, fcs[ff]);
                    }
                }
            }
            if (msghandler->info())
            {
                const auto &res = sens.result();
                std::string pairs;
                if (mode == alexandria::SensitivityMode::TwoD)
                {
                    pairs = gmx::formatString(" and %zu/%zu pairs", res.nPairsConverged, res.nPairs);
                }
                const auto msg = gmx::formatString("Generation %d/%d. Curvature analysis (%s): %zu/%zu parameters%s converged, %sin a local minimum",
                                                   generation, gach_->maxGenerations(),
                                                   alexandria::sensitivityModeToString(mode).c_str(),
                                                   res.nParametersConverged, res.nParameters,
                                                   pairs.c_str(), minimum ? "" : "not ");
                msghandler->write(msg);
            }
        }
        // Depending on whether or not the user has selected the curvature terminator, the value
        // of minimum will matter or not.
        stopTraining = terminate(msghandler->tw(), pool[pold],
                                 generation, minimum);
        if (gpout_ && !bestPoolWritten && (stopTraining || generation % gach_->gpoutInterval() == 0))
        {
            bestPool.write(gpout_);
            bestPoolWritten = true;
        }
        if (msghandler->info())
        {
            msghandler->msg(alexandria::ACTStatus::Info, fcStats.report(stopTraining));
        }
        msghandler->flush();
    }
    while (!stopTraining);
    // No more need for the individual
    delete individual;

    // Print the last population, if not done yet, and close surveillance files for fitness
    if (evaluationsSinceWrite > 0)
    {
        fprintFitness(*(pool[pold]));
    }
    closeFitnessFiles();

    msghandler->write("GA/HYBRID Evolution is done!");

    msghandler->write((*bestGenome)[iMolSelect::Train].print("Best (Train): "));
    if (gach_->evaluateTestset())
    {
        msghandler->write((*bestGenome)[iMolSelect::Test].print("Best (Test): "));
    }

    // Save last population
    lastPop_ = *(pool[pold]);
    // Clean
    for (int i = 0; i < 2; i++)
    {
        delete pool[i];
    }
    return bMinimum;
}

} // namespace ga
