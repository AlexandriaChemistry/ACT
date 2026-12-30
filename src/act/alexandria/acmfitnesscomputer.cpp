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
/*! \internal \brief
 * Implements part of the alexandria program.
 * \author Mohammad Mehdi Ghahremanpour <mohammad.ghahremanpour@icm.uu.se>
 * \author David van der Spoel <david.vanderspoel@icm.uu.se>
 * \author Julian Ramon Marrades Furquet <julian@marrad.es>
 * \author Oskar Tegby <oskar.tegby@it.uu.se>
 */

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <limits>
#include <map>
#include <numeric>
#include <set>
#include <string>
#include <utility>
#include <vector>

#include "acmfitnesscomputer.h"
#include "act/alexandria/devcomputer.h"
#include "act/alexandria/molgen.h"
#include "act/alexandria/sensitivity.h"
#include "act/basics/coordinate.h"
#include "act/basics/dataset.h"
#include "act/basics/interactiontype.h"
#include "act/basics/msg_handler.h"
#include "act/basics/mutability.h"
#include "act/forces/gpusystem.h"
#include "act/ga/genome.h"
#include "act/gpu/gpu.h"
#include "act/molprop/molpropobservable.h"
#include "act/topology/actmol.h"
#include "act/topology/actmol_low.h"
#include "act/utility/communicationrecord.h"
#include "act/utility/timings.h"
#include "gromacs/math/vectypes.h"
#include "gromacs/utility/exceptions.h"
#include "gromacs/utility/gmxassert.h"
#include "gromacs/utility/stringutil.h"

namespace alexandria
{

/* * * * * * * * * * * * * * * * * * * *
* BEGIN: ACMFitnessComputer            *
* * * * * * * * * * * * * * * * * * * */
bool ACMFitnessComputer::compactCheck()
{
    static const bool check = std::getenv("ACT_GPU_DEVIATION_CHECK") != nullptr;
    return check;
}

ACMFitnessComputer::~ACMFitnessComputer()
{
    if (compactChecks_ > 0 || gpuChecks_ > 0)
    {
        fprintf(stderr, "GPU deviation check: %d evaluations compared, %d differ\n",
                compactChecks_, compactDiffer_);
        fprintf(stderr, "GPU deviation check on the GPU: %d evaluations compared, %d differ\n",
                gpuChecks_, gpuDiffer_);
    }
    if (multipoleChecks_ > 0)
    {
        fprintf(stderr, "GPU multipole check: %d compared, %d differ by more than 1e-3\n",
                multipoleChecks_, multipoleDiffer_);
    }
    if (std::getenv("ACT_GPU_CHAIN_CHECK"))
    {
        fprintf(stderr, "GPU chain check: %d evaluations compared, %d differ\n",
                chainChecks_, chainDiffer_);
    }
    // For developers, how many molecules were computed and skipped, see prepareDeviation
    if (std::getenv("ACT_GPU_SKIP_STATS") && nComputedMol_ + nSkippedMol_ > 0)
    {
        fprintf(stderr, "GPU skip statistics: %zu molecules computed, %zu skipped\n",
                nComputedMol_, nSkippedMol_);
    }
    // For developers, how many molecules the processor computed and skipped
    if ((std::getenv("ACT_HOST_SKIP_STATS") || hostChecks_ > 0) && nHostComputed_ + nHostSkipped_ > 0)
    {
        fprintf(stderr, "Host skip statistics: %zu molecules computed, %zu skipped\n",
                nHostComputed_, nHostSkipped_);
    }
    if (hostChecks_ > 0)
    {
        fprintf(stderr, "Host skip check: %zu molecules compared with the deviations kept, %zu differ\n",
                hostChecks_, hostDiffer_);
    }
    for(auto &d : devComputers_)
    {
        delete d;
    }
}

void ACMFitnessComputer::compute(MsgHandler                *msghandler,
                                 ga::Genome                *genome,
                                 iMolSelect                 trgtFit)
{
    if (nullptr == genome)
    {
        GMX_THROW(gmx::InternalError("Empty genome"));
    }
    // First send around parameters. This code is run on master only.
    distributeTasks(CalcDev::Parameters);
    const std::set<int> changed;
    distributeParameters(msghandler, genome->basesPtr(), changed);
    // Then do the computation
    auto cd = distributeTasks(CalcDev::Compute);
    double fitness = calcDeviation(msghandler, cd, trgtFit);
    genome->setFitness(trgtFit, fitness);
    if (msghandler->tw())
    {
        msghandler->tw()->writeString(components(trgtFit));
    }
}

std::string ACMFitnessComputer::components(iMolSelect ims) const
{
    const auto &targets = sii_->targets();
    if (targets.empty())
    {
        GMX_THROW(gmx::InternalError("No targets whatsoever!"));
    }
    std::string out;
    const auto  ttt = targets.find(ims);
    if (targets.end() != ttt && !ttt->second.empty())
    {
        out = gmx::formatString("Components of training function for %s set\n\n", iMolSelectName(ims).c_str());
        for (const auto &ft : ttt->second)
        {
            const auto p = ft.second.info();
            if (!p.empty())
            {
                out += p + "\n";
            }
        }
    }
    return out;
}

CalcDev ACMFitnessComputer::distributeTasks(CalcDev task)
{
    auto cr = sii_->commRec();
    // Send / receive parameters
    if (cr->isHelper())
    {
        // Now who is my middleman?
        int cd;
        cr->recv(cr->superior(), &cd);
        return static_cast<CalcDev>(cd);
    }
    else 
    {
        // Send only to my helpers
        for (auto &dest : cr->helpers())
        {
            cr->send(dest, static_cast<int>(task));
        }
        return task;
    }
}

void ACMFitnessComputer::distributeParameters(MsgHandler                *msghandler,
                                              const std::vector<double> *params,
                                              const std::set<int>       &changed)
{
    static const size_t timer = Timings::instance().index("Parameter distribution");
    const ScopedTimer   scoped(timer);
    if (msghandler && msghandler->debug())
    {
        msghandler->writeDebug("Starting to distribute parameters\n");
    }
    auto cr = sii_->commRec();
    // Send / receive parameters
    if (cr->isHelper())
    {
        //! \todo Implement broadcast
        // Find out who to talk to
        int src = cr->superior();
        std::vector<double> myparams;
        cr->recv(src, &myparams);
        std::set<int>       mychanged;
        int nchanged;
        cr->recv(src, &nchanged);
        for(int i = 0; i < nchanged; i++)
        {
            int mc;
            cr->recv(src, &mc);
            mychanged.insert(mc);
        }
        sii_->updateForceField(msghandler, mychanged, myparams);
    }
    else 
    {
        // Send only to my helpers
        for (auto &dest : cr->helpers())
        {
            cr->send(dest, *params);
            cr->send(dest, static_cast<int>(changed.size()));
            for(int iset : changed)
            {
                cr->send(dest, iset);
            }
        }
        sii_->updateForceField(msghandler, changed, *params);
    }
    if (msghandler && msghandler->debug())
    {
        msghandler->writeDebug("Finished distributing parameters\n");
    }
}

double ACMFitnessComputer::calcDeviation(MsgHandler   *msghandler,
                                         CalcDev       task,
                                         iMolSelect    ims)
{
    DeviationTask dt;
    try
    {
        if (!prepareDeviation(msghandler, task, ims, &dt))
        {
            return 0;
        }
        armFailure(dt.task == CalcDev::Compute);
        computeEnergies(msghandler, &dt);
    }
    catch (const NonFiniteError &ex)
    {
        // Nothing of the evaluation is used, see finishDeviation, which
        // all processes still do together. The shells are only kept after a
        // relaxation that finished, see ForceComputer::setKeepShells.
        dt.failed  = true;
        dt.failure = ex.what();
    }
    armFailure(false);
    return finishDeviation(msghandler, &dt);
}

void ACMFitnessComputer::armFailure(bool arm)
{
    if (!arm)
    {
        forceComp_->failNextRelaxation(false);
        return;
    }
    if (const char *which = std::getenv("ACT_FAIL_RELAXATION"))
    {
        // n, or n:rank for the process of that rank only
        char      *end  = nullptr;
        const long n    = std::strtol(which, &end, 10);
        const bool here = (*end != ':' || std::strtol(end + 1, nullptr, 10) == sii_->commRec()->rank());
        nEvaluationsArmed_ += 1;
        if (n > 0 && here && nEvaluationsArmed_ == static_cast<size_t>(n))
        {
            forceComp_->failNextRelaxation();
        }
    }
}

void ACMFitnessComputer::evaluationDone(MsgHandler *msghandler, bool failed, const std::string &why)
{
    if (!failed)
    {
        nFailedInRow_ = 0;
        return;
    }
    nFailed_      += 1;
    nFailedInRow_ += 1;
    if (sii_->commRec()->isHelper())
    {
        // Its superior reports it, but only this process knows the molecule
        if (!why.empty() && nFailed_ <= maxFailureWarnings_)
        {
            msghandler->msg(ACTStatus::Warning, gmx::formatString("Evaluation failed in this process: %s", why.c_str()));
        }
        return;
    }
    if (nFailed_ <= maxFailureWarnings_)
    {
        std::string msg = "An evaluation of the parameters failed, its chi squared is infinite, such that the step is rejected: ";
        msg += why.empty() ? "the chi squared was not a number, or a displacement of a shell was not in a helper process" : why;
        if (nFailed_ == maxFailureWarnings_)
        {
            msg += ". Further failures are only counted.";
        }
        msghandler->msg(ACTStatus::Warning, msg);
    }
    if (nFailedInRow_ >= maxFailedInRow_)
    {
        msghandler->fatal(gmx::formatString("The last %zu evaluations of the parameters failed, see the warnings before. Check the parameters and their bounds.",
                                            nFailedInRow_));
    }
}

void ACMFitnessComputer::reportFailures(MsgHandler *msghandler) const
{
    if (nFailed_ > 0)
    {
        msghandler->msg(ACTStatus::Warning,
                        gmx::formatString("%zu evaluations of the parameters failed and were rejected, since a displacement of a shell or the chi squared was not a number.",
                                          nFailed_));
    }
}

void ACMFitnessComputer::forgetKeptShells()
{
    if (!molgen_ || !forceComp_->keepShells())
    {
        return;
    }
    // The helpers, which keep the shells of their part of the molecules
    if (!sii_->commRec()->isHelper())
    {
        (void) distributeTasks(CalcDev::ForgetShells);
    }
    forgetLocalKeptShells();
}

void ACMFitnessComputer::forgetLocalKeptShells()
{
    if (!molgen_ || !forceComp_->keepShells())
    {
        return;
    }
    std::vector<ACTMol *> allmols;
    for (auto &mol : *molgen_->actmolsPtr())
    {
        allmols.push_back(&mol);
    }
    forceComp_->forgetKeptShells(allmols);
}

std::vector<double> ACMFitnessComputer::calcDeviations(MsgHandler                                     *msghandler,
                                                       const std::vector<const std::vector<double> *> &params,
                                                       iMolSelect                                      ims,
                                                       bool                                            newSets,
                                                       std::vector<std::string>                       *components)
{
    std::vector<double> chi2;
    chainsOk_   = false;
    chainsSets_ = 0;
    if (params.empty())
    {
        return chi2;
    }
    const std::set<int> all;
    auto useParameters = [this, msghandler, &all](const std::vector<double> *p)
    {
        sii_->updateForceField(msghandler, all, *p);
    };
    // All sets at once needs a replica for each on the GPU, and no helpers,
    // which would compute their molecules one set at a time
    const bool parallel = sii_->commRec()->isParallelCalc();
    // More sets than replicas are computed in parts of as many as there
    // are replicas, for instance if fewer fit into the GPU memory than
    // the individuals of a group, see ForceComputer::setGpuMemoryBudget
    const auto inParts = [this, msghandler, &params, ims, newSets, components](size_t part)
    {
        std::vector<double> all;
        for (size_t start = 0; start < params.size(); start += part)
        {
            const std::vector<const std::vector<double> *> some(params.begin() + start,
                                                                params.begin() + std::min(params.size(), start + part));
            const auto chi2 = calcDeviations(msghandler, some, ims, newSets, components);
            all.insert(all.end(), chi2.begin(), chi2.end());
        }
        return all;
    };
    const size_t asked = forceComp_->gpuReplicas();
    if (!parallel && asked > 1 && params.size() > asked)
    {
        return inParts(asked);
    }
    DeviationTask first;
    bool batch = (params.size() > 1 && params.size() <= asked && !parallel);
    if (newSets)
    {
        forgetKeptShells();
    }
    // If the evaluation of the sets at once fails, which set failed is not
    // known, then each is computed alone below, see calcDeviation
    const size_t ncomponents = components ? components->size() : 0;
    try
    {
        if (batch)
        {
            useParameters(params[0]);
            batch = (prepareDeviation(msghandler, CalcDev::Compute, ims, &first) &&
                     first.gpuCharges && !first.selected.empty());
        }
        // The first evaluation on the GPU puts as many replicas there as fit,
        // see ForceComputer::fitGpuReplicas
        const size_t nrep = forceComp_->gpuReplicas();
        if (batch && params.size() > nrep)
        {
            return inParts(nrep);
        }
        if (batch)
        {
            // Each replica its own set. The force field has the first set
            // already. Before the Monte Carlo steps of new sets, the replicas
            // without a set compute the last set again, such that the chains
            // can run with fewer sets than replicas, see runChains: a group of
            // individuals that is not full, as the last of a generation,
            // would otherwise take its steps one evaluation at a time, while
            // the other processes wait for it.
            const bool padSets = newSets && params.size() < nrep;
            std::vector<DeviationTask> dts(nrep);
            dts[0] = first;
            std::function<void(size_t)> stage = [&](size_t r)
            {
                if (r >= params.size() && !padSets)
                {
                    // A replica without a set of parameters computes nothing
                    forceComp_->setGpuActiveMolecules(r, std::vector<char>(first.selected.size(), 0));
                }
                else if (r > 0)
                {
                    useParameters(params[std::min(r, params.size() - 1)]);
                    dts[r].replica = r;
                    (void) prepareDeviation(msghandler, CalcDev::Compute, ims, &dts[r]);
                    if (dts[r].skipping)
                    {
                        forceComp_->setGpuActiveMolecules(r, dts[r].active);
                    }
                }
            };
            const auto et = energyTask(first);
            setupGpuDeviations(first);
            // Only the deviations if the GPU can compute them
            bool onlyDeviations = useGpuDeviations(first);
            if (first.skipping)
            {
                forceComp_->setGpuActiveMolecules(0, first.active);
            }
            // The forces of the replicas have no place in the molecules,
            // so without their deviations on the GPU each set is computed
            // alone below
            bool computed = false;
            if (onlyDeviations || !et.forces)
            {
                armFailure(true);
                computed = forceComp_->computeRelaxedEnergiesReplicas(msghandler, sii_->forcefield(), first.selected,
                                                                      stage, et.separateInductionCorrection, onlyDeviations);
                armFailure(false);
            }
            if (computed)
            {
                for (auto &dt : dts)
                {
                    dt.gpuDeviations = onlyDeviations;
                    if (dt.skipping && !onlyDeviations)
                    {
                        msghandler->fatal("Molecules were skipped, but the GPU could not compute the deviations of the others");
                    }
                }
                for (size_t r = 0; r < params.size(); r++)
                {
                    // The deviations from the energies and charges of each set,
                    // and the parameters of each, for instance for the bounds
                    useParameters(params[r]);
                    forceComp_->selectGpuReplica(r);
                    sii_->resetChiSquared(ims);
                    chi2.push_back(finishDeviation(msghandler, &dts[r]));
                    if (components)
                    {
                        components->push_back(this->components(ims));
                    }
                }
                // The chains of the replicas need a set for each, or the
                // last set again for those without
                bool ok = params.size() == nrep || padSets;
                for (size_t r = 0; r < params.size() && ok; r++)
                {
                    ok = chainAllowed(dts[r], nrep);
                }
                chainsOk_   = ok;
                chainsSets_ = ok ? params.size() : 0;
                if (ok)
                {
                    chainMols_ = first.selected;
                }
                return chi2;
            }
        }
    }
    catch (const NonFiniteError &)
    {
        armFailure(false);
        chi2.clear();
        if (components)
        {
            components->resize(ncomponents);
        }
        chainsOk_   = false;
        chainsSets_ = 0;
    }
    // One set at a time
    for (auto p : params)
    {
        if (newSets)
        {
            forgetKeptShells();
        }
        distributeTasks(CalcDev::Parameters);
        distributeParameters(msghandler, p, all);
        auto cd = distributeTasks(CalcDev::Compute);
        chi2.push_back(calcDeviation(msghandler, cd, ims));
        if (components)
        {
            components->push_back(this->components(ims));
        }
    }
    return chi2;
}

/*! \brief Whether the processor needs the parameters of an interaction type in the topology
 * When the GPU makes the rows of its parameter tables, the moving shells,
 * the virtual sites and the structures of the charge generation from the
 * force field, see ForceComputer::gpuRecipeRows, the processor only needs
 * the polarization and the virtual sites if it generates the charges of the
 * molecule, which relaxes the shells.
 * \param[in] itype       The interaction type
 * \param[in] hostCharges Whether the processor generates the charges
 */
static bool hostNeedsParameters(InteractionType itype, bool hostCharges)
{
    return hostCharges && (InteractionType::POLARIZATION == itype || isVsite(itype));
}

bool ACMFitnessComputer::updateMolecule(MsgHandler                      *msghandler,
                                        ACTMol                          *actmol,
                                        size_t                           imol,
                                        const std::set<InteractionType> &itUpdate,
                                        bool                             gpuCharges,
                                        bool                             needQProps,
                                        bool                             allTypes)
{
    // Whether the processor generates the charges, to be safe also when the
    // charge properties are computed
    bool gpuSqe      = gpuCharges && actmol->fragmentHandler()->sqeOnGpu(sii_->forcefield());
    bool hostCharges = needQProps || !gpuSqe;
    bool changed     = false;
    // Without anything to fill, see hostNeedsParameters
    if (allTypes || hostCharges)
    {
        // Now update the topology, only the interaction types of
        // which parameters changed since the last time.
        static const size_t timer = Timings::instance().index("Topology parameter update");
        const ScopedTimer   scoped(timer);
        auto                &filled = filledVersion_[imol];
        std::set<InteractionType> itFill;
        for(auto itype : itUpdate)
        {
            if (!allTypes && !hostNeedsParameters(itype, hostCharges))
            {
                continue;
            }
            const auto fv = filled.find(itype);
            if (filled.end() == fv || fv->second != sii_->parameterVersion(itype))
            {
                if (filled.end() != fv && !parametersChanged(actmol, imol, itype, fv->second))
                {
                    // None of the parameters of this molecule changed
                    fv->second = sii_->parameterVersion(itype);
                    continue;
                }
                itFill.insert(itype);
            }
        }
        if (!itFill.empty())
        {
            changed = true;
            actmol->topologyPtr()->fillParameters(msghandler, sii_->forcefield(),
                                                  missingParameters::Error, &itFill);
            // Fill the fragments too if there are any
            for(auto &ft : actmol->fragmentHandler()->topologiesPtr())
            {
                ft.fillParameters(msghandler, sii_->forcefield(), missingParameters::Error, &itFill);
            }
            for(auto itype : itFill)
            {
                filled[itype] = sii_->parameterVersion(itype);
            }
        }
    }
    // The GPU generates the charges and makes the fixed ones, see
    // ForceComputer::gpuChargeRecipes. The charges of the processor stay
    // outdated, the next evaluation on the processor makes them.
    if (gpuSqe && !allTypes && forceComp_->gpuChargeRecipes())
    {
        return changed;
    }
    if (chargeVersion_[imol] != sii_->chargeParameterVersion())
    {
        // Run charge generation including shell minimization,
        // only if parameters changed that the charges depend on.
        static const size_t timer = Timings::instance().index("Charge generation");
        const ScopedTimer   scoped(timer);
        if (gpuSqe)
        {
            // The charges of the processor stay outdated, the next
            // evaluation on the processor generates them
            if (fixedChargeVersion_[imol] != sii_->chargeParameterVersion())
            {
                actmol->updateFixedCharges(sii_->forcefield(), algorithm_);
                fixedChargeVersion_[imol] = sii_->chargeParameterVersion();
            }
        }
        else
        {
            makeHostCharges(msghandler, actmol, imol, needQProps);
        }
        changed = true;
    }
    return changed;
}

bool ACMFitnessComputer::parametersChanged(const ACTMol    *actmol,
                                           size_t           imol,
                                           InteractionType  itype,
                                           size_t           since)
{
    if (!StaticIndividualInfo::identifiedParameters(itype) ||
        sii_->allParameterVersion() > since)
    {
        return true;
    }
    if (molIdentifiers_.size() <= imol)
    {
        molIdentifiers_.resize(imol + 1);
    }
    auto &known = molIdentifiers_[imol];
    auto  ids   = known.find(itype);
    if (known.end() == ids)
    {
        // The trained identifiers of the interactions of the molecule and its fragments
        std::set<int> indices;
        const auto add = [this, itype, &indices](const Topology &top)
        {
            if (top.hasEntry(itype))
            {
                for (const auto &entry : top.entry(itype))
                {
                    int index = sii_->identifierIndex(itype, entry->id());
                    if (index >= 0)
                    {
                        indices.insert(index);
                    }
                }
            }
        };
        add(*actmol->topology());
        for (const auto &ft : actmol->fragmentHandler()->topologies())
        {
            add(ft);
        }
        ids = known.insert({ itype, std::vector<int>(indices.begin(), indices.end()) }).first;
    }
    return std::any_of(ids->second.begin(), ids->second.end(),
                       [this, since](int index) { return sii_->identifierVersion(index) > since; });
}

void ACMFitnessComputer::makeHostCharges(MsgHandler *msghandler,
                                         ACTMol     *actmol,
                                         size_t      imol,
                                         bool        needQProps)
{
    if (actmol->fragmentHandler()->sharedCharges())
    {
        // The charges of the compounds, generated once for all
        // molecules, see MolGen::compoundChargeMap
        const auto &qmap = molgen_->compoundChargeMap(msghandler, sii_->forcefield(), forceComp_,
                                                      sii_, sii_->chargeParameterVersion());
        actmol->setCharges(msghandler, qmap, true);
        // The widths of the charge distributions
        actmol->updateFixedCharges(sii_->forcefield(), algorithm_);
        if (needQProps)
        {
            std::vector<gmx::RVec> forces(actmol->atomsConst().size(), { 0, 0, 0 });
            actmol->updateQprops(sii_->forcefield(), forceComp_, &forces);
        }
    }
    else
    {
        // The coordinates and forces are not used here, and the
        // charge properties only for the ESP and multipoles
        std::vector<gmx::RVec> forces(actmol->atomsConst().size(), { 0, 0, 0 });
        std::vector<gmx::RVec> coords = actmol->xOriginal();
        actmol->generateCharges(msghandler, sii_->forcefield(), forceComp_,
                                algorithm_, &coords, &forces, needQProps, false);
    }
    chargeVersion_[imol] = sii_->chargeParameterVersion();
}

bool ACMFitnessComputer::needChargeProperties(MsgHandler                          *msghandler,
                                              const std::map<eRMS, FittingTarget> &targets,
                                              iMolSelect                           ims)
{
    static const std::map<eRMS, MolPropObservable> multipoles = {
        { eRMS::MU, MolPropObservable::DIPOLE }, { eRMS::QUAD, MolPropObservable::QUADRUPOLE },
        { eRMS::OCT, MolPropObservable::OCTUPOLE }, { eRMS::HEXADEC, MolPropObservable::HEXADECAPOLE }
    };
    auto &data = qPropsData_[ims];
    bool  need = false;
    for (auto erms : { eRMS::ESP, eRMS::MU, eRMS::QUAD, eRMS::OCT, eRMS::HEXADEC })
    {
        const auto t = targets.find(erms);
        if (t == targets.end() || t->second.weight() <= 0)
        {
            continue;
        }
        auto d = data.find(erms);
        if (d == data.end())
        {
            // As EspDevComputer and MultiPoleDevComputer find the data
            bool found = false;
            for (auto &mol : *molgen_->actmolsPtr())
            {
                if (mol.datasetType() != ims)
                {
                    continue;
                }
                for (auto &qp : *mol.qProps())
                {
                    if (eRMS::ESP == erms)
                    {
                        found = found || qp.qgenResp()->nEsp() > 0;
                    }
                    else
                    {
                        found = found || qp.qPqmConst().hasMultipole(multipoles.at(erms));
                    }
                }
                if (found)
                {
                    break;
                }
            }
            d = data.insert({ erms, found }).first;
            if (!found && msghandler)
            {
                msghandler->msg(ACTStatus::Warning,
                                gmx::formatString("The fitting target %s of the %s set has a weight, but none of its molecules has data for it. It does not change the objective function.",
                                                  rmsName(erms), iMolSelectName(ims).c_str()));
            }
        }
        // The GPU computes the dipoles and quadrupoles itself, see
        // ForceComputer::setGpuMultipoles, unless the processor generates
        // the charges after all
        bool onGpu = ((erms == eRMS::MU || erms == eRMS::QUAD) && forceComp_->gpuMultipoles());
        need = need || (d->second && !onGpu);
    }
    return need;
}

std::vector<double> ACMFitnessComputer::parameterValues()
{
    std::vector<double> values;
    for (auto &oi : *sii_->optIndexPtr())
    {
        auto p = oi.forceFieldParameter();
        if (!p)
        {
            oi.findForceFieldParameter(sii_->forcefield());
            p = oi.forceFieldParameter();
        }
        values.push_back(p ? p->value() : 0.0);
    }
    return values;
}

void ACMFitnessComputer::buildDependencies(MsgHandler                      *msghandler,
                                           const std::vector<ACTMol *>     &selected,
                                           const std::set<InteractionType> &itUpdate,
                                           bool                             needQProps)
{
    static const size_t timer = Timings::instance().index("Parameter dependencies");
    const ScopedTimer   scoped(timer);
    auto pd      = sii_->forcefield();
    auto mymols  = molgen_->actmolsPtr();
    // All parameters must be in the force field for updateForceField
    std::vector<double> values = parameterValues();
    const std::pair<std::vector<const ACTMol *>, size_t> key = {
        std::vector<const ACTMol *>(selected.begin(), selected.end()), values.size()
    };
    // Those found before for these molecules: the molecules on the GPU are
    // made again each time another dataset is computed
    const auto kept = depsKept_.find(key);
    if (depsKept_.end() != kept)
    {
        molDeps_     = kept->second;
        depsMols_    = key.first;
        depsVersion_ = forceComp_->gpuVersion();
        molCache_.clear();
        return;
    }
    // Which molecules were filled or got other charges, only those can
    // have another signature
    std::vector<char> changed(selected.size(), 0);
    const auto refresh = [&]()
    {
        for (size_t m = 0; m < selected.size(); m++)
        {
            auto molptr = selected[m];
            changed[m]  = updateMolecule(msghandler, molptr, molptr - &(*mymols->begin()), itUpdate, true, needQProps) ? 1 : 0;
        }
    };
    {
        const std::set<int> all;
        sii_->updateForceField(msghandler, all, values);
        refresh();
    }
    const auto base = forceComp_->gpuMoleculeSignatures(pd);
    molDeps_.assign(selected.size(), {});
    if (base.size() != selected.size())
    {
        return;
    }
    auto   current  = base;
    size_t ndep     = 0;
    auto  &optIndex = *sii_->optIndexPtr();
    for (size_t k = 0; k < values.size(); k++)
    {
        // A small change within the bounds of the parameter
        auto   p  = optIndex[k].forceFieldParameter();
        double v  = values[k];
        double d  = 1e-3*(std::abs(v) + 1e-3);
        double nv = v + d;
        if (p && nv > p->maximum())
        {
            nv = v - d;
        }
        if (p && nv < p->minimum())
        {
            nv = 0.5*(p->minimum() + p->maximum());
        }
        if (!p || nv == v)
        {
            // It cannot be changed here, to be safe all molecules depend on it
            for (auto &deps : molDeps_)
            {
                deps.push_back(k);
            }
            ndep += selected.size();
            continue;
        }
        auto other = values;
        other[k]   = nv;
        sii_->updateForceField(msghandler, { static_cast<int>(k) }, other);
        refresh();
        // The molecules that the parameter before changed are made again too
        current = forceComp_->gpuMoleculeSignatures(pd, &changed, &current);
        for (size_t m = 0; m < selected.size(); m++)
        {
            if (current[m] != base[m])
            {
                molDeps_[m].push_back(k);
                ndep += 1;
            }
        }
        sii_->updateForceField(msghandler, { static_cast<int>(k) }, values);
    }
    refresh();
    current = forceComp_->gpuMoleculeSignatures(pd, &changed, &current);
    depsMols_    = key.first;
    depsVersion_ = forceComp_->gpuVersion();
    molCache_.clear();
    if (current != base)
    {
        // The molecules are not the same as before: all are computed in each evaluation
        msghandler->msg(ACTStatus::Warning, "The molecules changed while the dependencies on the parameters were found, all are computed in each evaluation");
        std::vector<int> allParameters(values.size());
        std::iota(allParameters.begin(), allParameters.end(), 0);
        molDeps_.assign(selected.size(), allParameters);
        return;
    }
    depsKept_[key] = molDeps_;
    if (msghandler->info() && !values.empty())
    {
        msghandler->write(gmx::formatString("A change of one parameter changes %.1f of the %zu molecules on average, only those are computed again",
                                            static_cast<double>(ndep)/values.size(), selected.size()));
    }
}

bool ACMFitnessComputer::hostSkipCandidate(CalcDev task, bool gpuCharges) const
{
    // For developers, ACT_NO_HOST_SKIP turns this off, read each time such
    // that a test can compare with and without
    if (task != CalcDev::Compute || gpuCharges || compactCheck() || devComputers_.empty() ||
        std::getenv("ACT_NO_HOST_SKIP") != nullptr || sii_->forcefield()->polarizable())
    {
        return false;
    }
    return std::all_of(devComputers_.begin(), devComputers_.end(),
                       [](DevComputer *d)
                       {
                           return (dynamic_cast<ForceEnergyDevComputer *>(d) != nullptr ||
                                   dynamic_cast<MultiPoleDevComputer *>(d) != nullptr ||
                                   dynamic_cast<EspDevComputer *>(d) != nullptr ||
                                   dynamic_cast<BoundsDevComputer *>(d) != nullptr);
                       });
}

uint64_t ACMFitnessComputer::hostSignature(const ACTMol *actmol)
{
    // FNV-1a of the bits of the values
    uint64_t   hash = 14695981039346656037ULL;
    const auto add  = [&hash](double value)
    {
        uint64_t bits = 0;
        std::memcpy(&bits, &value, sizeof(bits));
        for (size_t i = 0; i < sizeof(bits); i++)
        {
            hash ^= (bits >> (8*i)) & 0xffU;
            hash *= 1099511628211ULL;
        }
    };
    const auto addTopology = [&add](const Topology &top)
    {
        for (const auto &atom : top.atoms())
        {
            add(atom.charge());
            add(atom.zeta());
            add(atom.chargeVS());
            add(atom.zetaVS());
        }
        for (const auto &entries : top.entries())
        {
            add(static_cast<double>(entries.second.size()));
            for (const auto &entry : entries.second)
            {
                for (auto p : entry->params())
                {
                    add(p);
                }
            }
        }
        const auto &pairs = top.nonBondedPairs();
        for (auto itype : pairs.types())
        {
            add(static_cast<double>(pairs.range(itype).size()));
            const auto *types = pairs.pairTypes(itype);
            if (types)
            {
                for (const auto &params : types->params)
                {
                    for (auto p : params)
                    {
                        add(p);
                    }
                }
            }
        }
    };
    addTopology(*actmol->topology());
    for (const auto &ft : actmol->fragmentHandler()->topologies())
    {
        addTopology(ft);
    }
    return hash;
}

void ACMFitnessComputer::buildHostDependencies(MsgHandler                      *msghandler,
                                               iMolSelect                       ims,
                                               const std::vector<ACTMol *>     &selected,
                                               const std::set<InteractionType> &itUpdate,
                                               bool                             needQProps)
{
    static const size_t timer = Timings::instance().index("Parameter dependencies");
    const ScopedTimer   scoped(timer);
    auto mymols  = molgen_->actmolsPtr();
    // The signatures of the molecules, of those whose topologies or charges
    // did not change those before
    std::vector<uint64_t> current(selected.size(), 0);
    const auto refresh = [&](bool all)
    {
        for (size_t m = 0; m < selected.size(); m++)
        {
            auto molptr = selected[m];
            if (updateMolecule(msghandler, molptr, molptr - &(*mymols->begin()), itUpdate, false, needQProps) || all)
            {
                current[m] = hostSignature(molptr);
            }
        }
        return current;
    };
    // All parameters must be in the force field for updateForceField
    std::vector<double> values = parameterValues();
    {
        const std::set<int> all;
        sii_->updateForceField(msghandler, all, values);
    }
    const auto base = refresh(true);
    auto      &hd   = hostDeps_[ims];
    hd.mols.assign(selected.begin(), selected.end());
    hd.deps.assign(selected.size(), {});
    hd.molecules.assign(values.size(), {});
    hd.lastValues.clear();
    hostCache_[ims].assign(selected.size(), {});
    size_t ndep     = 0;
    auto  &optIndex = *sii_->optIndexPtr();
    for (size_t k = 0; k < values.size(); k++)
    {
        // A small change within the bounds of the parameter, as in buildDependencies
        auto   p  = optIndex[k].forceFieldParameter();
        double v  = values[k];
        double d  = 1e-3*(std::abs(v) + 1e-3);
        double nv = v + d;
        if (p && nv > p->maximum())
        {
            nv = v - d;
        }
        if (p && nv < p->minimum())
        {
            nv = 0.5*(p->minimum() + p->maximum());
        }
        if (!p || nv == v)
        {
            // It cannot be changed here, to be safe all molecules depend on it
            for (auto &deps : hd.deps)
            {
                deps.push_back(k);
            }
            hd.molecules[k].resize(selected.size());
            std::iota(hd.molecules[k].begin(), hd.molecules[k].end(), 0);
            ndep += selected.size();
            continue;
        }
        auto changed = values;
        changed[k]   = nv;
        sii_->updateForceField(msghandler, { static_cast<int>(k) }, changed);
        const auto sig = refresh(false);
        for (size_t m = 0; m < selected.size(); m++)
        {
            if (sig[m] != base[m])
            {
                hd.deps[m].push_back(k);
                hd.molecules[k].push_back(m);
                ndep += 1;
            }
        }
        sii_->updateForceField(msghandler, { static_cast<int>(k) }, values);
    }
    if (refresh(false) != base)
    {
        // The molecules are not the same as before, nothing is skipped
        hostDeps_.erase(ims);
        hostCache_.erase(ims);
        msghandler->msg(ACTStatus::Warning, "The molecules changed while the dependencies on the parameters were found, all are computed in each evaluation");
        return;
    }
    if (msghandler->info() && !values.empty())
    {
        msghandler->write(gmx::formatString("A change of one parameter changes %.1f of the %zu molecules on average, only those are computed again",
                                            static_cast<double>(ndep)/values.size(), selected.size()));
    }
}

void ACMFitnessComputer::finishHostDeviation(MsgHandler *msghandler, DeviationTask *dt)
{
    static const bool check   = std::getenv("ACT_HOST_SKIP_CHECK") != nullptr;
    auto             &cache   = hostCache_[dt->ims];
    auto             *targets = dt->targets;
    const auto       &selected = dt->selected;
    const size_t      nmol    = selected.size();
    const size_t      ndev    = devComputers_.size();
    // For each molecule computed the increases of each DevComputer, the sum
    // for each target of a DevComputer: the molecules skipped then add little
    std::vector<std::vector<std::vector<TargetIncrease>>> fresh(nmol);
    for (size_t m = 0; m < nmol; m++)
    {
        if (dt->active[m])
        {
            fresh[m].resize(ndev);
        }
    }
    std::vector<double> bounds(nmol, 0.0);
    const auto cached = [&](size_t m) -> const HostCacheEntry &
    {
        return cache[m][dt->hit[m]];
    };
    // Compare with the increases kept for the same parameters
    const auto compare = [&](size_t m, size_t d)
    {
        if (!check || dt->hit[m] < 0)
        {
            return;
        }
        const auto &kept = cached(m).increases;
        const auto &now  = fresh[m][d];
        bool        same = d < kept.size() && kept[d].size() == now.size();
        for (size_t i = 0; same && i < now.size(); i++)
        {
            same = (kept[d][i].rms == now[i].rms && kept[d][i].weight == now[i].weight &&
                    kept[d][i].loss == now[i].loss);
        }
        hostChecks_ += 1;
        if (!same)
        {
            hostDiffer_ += 1;
            fprintf(stderr, "Host skip check: %s differs from the deviations kept for the same parameters\n",
                    selected[m]->getMolname().c_str());
        }
    };
    // The moments of the molecules computed are those of their charges, see computeMultipoles
    const bool momentsComputed = !dt->gpuCharges;
    // For the DevComputers with one increase per molecule
    const auto perMolecule = [&](size_t d, const auto &increase)
    {
        for (size_t m = 0; m < nmol; m++)
        {
            if (!dt->active[m])
            {
                ForceEnergyDevComputer::addIncreases(cached(m).increases[d], selected[m]->weight(), targets);
                continue;
            }
            fresh[m][d].push_back(increase(selected[m]));
            ForceEnergyDevComputer::addIncreases(fresh[m][d], selected[m]->weight(), targets);
            compare(m, d);
        }
    };
    for (size_t d = 0; d < ndev; d++)
    {
        const ScopedTimer timer(devTimers_[d]);
        auto *mydev = devComputers_[d];
        if (auto fe = dynamic_cast<ForceEnergyDevComputer *>(mydev))
        {
            for (size_t m = 0; m < nmol; m++)
            {
                if (!dt->active[m])
                {
                    ForceEnergyDevComputer::addIncreases(cached(m).increases[d], selected[m]->weight(), targets);
                    continue;
                }
                fe->moleculeIncreases(msghandler, selected[m], *targets, lossFunction_, &fresh[m][d]);
                ForceEnergyDevComputer::sumIncreases(&fresh[m][d]);
                ForceEnergyDevComputer::addIncreases(fresh[m][d], selected[m]->weight(), targets);
                compare(m, d);
            }
        }
        else if (auto mdc = dynamic_cast<MultiPoleDevComputer *>(mydev))
        {
            mdc->setMomentsComputed(momentsComputed);
            perMolecule(d, [&](ACTMol *mol)
                        {
                            return mdc->moleculeIncrease(msghandler, forceComp_, mol,
                                                         sii_->forcefield(), lossFunction_);
                        });
            mdc->setMomentsComputed(false);
        }
        else if (auto edc = dynamic_cast<EspDevComputer *>(mydev))
        {
            perMolecule(d, [&](ACTMol *mol)
                        {
                            return edc->moleculeIncrease(msghandler, forceComp_, mol, sii_->forcefield());
                        });
        }
        else if (auto bdc = dynamic_cast<BoundsDevComputer *>(mydev))
        {
            const auto target = targets->find(eRMS::BOUNDS);
            if (targets->end() == target)
            {
                continue;
            }
            for (size_t m = 0; m < nmol; m++)
            {
                if (dt->active[m])
                {
                    bounds[m] = (BoundsDevComputer::moleculeBound(selected[m], bdc->cachedBounds(selected[m], sii_->forcefield()), lossFunction_) +
                                 BoundsDevComputer::shellFailurePenalty*selected[m]->shellFailures());
                }
                else
                {
                    bounds[m] = cached(m).bound;
                }
                addMoleculeIncrease(&target->second, selected[m]->weight(), 1, bounds[m]);
            }
        }
    }
    for (size_t m = 0; m < nmol; m++)
    {
        if (dt->active[m])
        {
            nHostComputed_ += 1;
        }
        else
        {
            nHostSkipped_ += 1;
        }
    }
    // Keep the new ones, and the last other one of each molecule
    for (size_t m = 0; m < nmol && m < cache.size(); m++)
    {
        auto &entries = cache[m];
        if (!dt->active[m])
        {
            if (dt->hit[m] == 1)
            {
                std::swap(entries[0], entries[1]);
            }
        }
        else if (dt->hit[m] != 0)
        {
            entries[1] = std::move(entries[0]);
            entries[0] = { true, dt->keys[m], std::move(fresh[m]), bounds[m] };
        }
    }
    // Each molecule now has the deviations for these parameters first
    const auto hd = hostDeps_.find(dt->ims);
    if (hostDeps_.end() != hd && nmol == cache.size() && nmol == hd->second.mols.size())
    {
        hd->second.lastValues = std::move(dt->hostValues);
    }
}

bool ACMFitnessComputer::prepareDeviation(MsgHandler    *msghandler,
                                          CalcDev        task,
                                          iMolSelect     ims,
                                          DeviationTask *dt)
{
    static const size_t timer = Timings::instance().index("Fitness computation overhead");
    const ScopedTimer   scoped(timer);
    msghandler->writeDebug("CalcDev starting");
    if (dt->replica == 0)
    {
        depsFound_ = false;
    }

    auto cr = sii_->commRec();
    // Send / receive molselect group.ks
    if (cr->isHelper())
    {
        // Now who is my middleman?
        cr->recv(cr->superior(), &ims);
    }
    else if (CalcDev::ComputeAll != task)
    {
        // Send ims to my helpers
        for (auto &dest : cr->helpers())
        {
            cr->send(dest, ims);
        }
    }
    msghandler->writeDebug(gmx::formatString("CalcDev Going to compute dataset %s\n",
                                             iMolSelectName(ims).c_str()));

    // Gather fitting targets
    std::map<eRMS, FittingTarget> *targets = sii_->fittingTargets(ims);
    if (nullptr == targets)
    {
        msghandler->writeDebug(gmx::formatString("Cannot find targets for %s\n", iMolSelectName(ims).c_str()));
        return false;
    }
    // Reset the chi2 in FittingTargets for the given dataset in ims
    sii_->resetChiSquared(ims);
    // Known from here, also if the evaluation fails, see calcDeviation
    dt->task    = task;
    dt->ims     = ims;
    dt->targets = targets;


    // Only the parameters that are optimized change, therefore only the
    // topology entries of their interaction types have to be updated.
    // All entries were filled when the topologies were made.
    std::set<InteractionType> itUpdate;
    for(const auto &oi : sii_->optIndex())
    {
        itUpdate.insert(oi.iType());
    }

    // The charge properties are only used for the ESP and the multipoles
    bool needQProps = needChargeProperties(msghandler, *targets, ims);
    // With SQE on the GPU, the processor only sets the fixed charges, as
    // long as the energies are computed there and nothing else needs them
    bool gpuCharges = false;
    {
        DeviationTask tmp;
        tmp.targets = targets;
        const auto et     = energyTask(tmp);
        // The final evaluation of all molecules, see OptACM::runMaster,
        // is followed by the output, which the processor computes from the
        // charges and parameters of the molecules, so it makes them itself
        // With forces as a target only if the GPU computes those too
        gpuCharges  = (task != CalcDev::ComputeAll &&
                       !needQProps && et.compute && (!et.forces || forceComp_->gpuForces()) &&
                       forceComp_->gpuChargesOnly(sii_->forcefield()));
    }
    dt->gpuCharges = gpuCharges;
    // Loop over molecules
    int ntrain = 0;
    int nlocal = 0;
    auto mymols = molgen_->actmolsPtr();
    // Nothing has been filled or generated for new molecules
    const size_t never = std::numeric_limits<size_t>::max();
    filledVersion_.resize(mymols->size());
    chargeVersion_.resize(mymols->size(), never);
    fixedChargeVersion_.resize(mymols->size(), never);
    // Molecules whose parameters did not change can be skipped, if the GPU
    // computes only the deviations, see useGpuDeviations, and the
    // dependencies of the molecules on the parameters are known. For
    // developers, ACT_NO_GPU_SKIP turns this off, read each time such that
    // a test can compare with and without, see TrainFFMpiTest.
    const bool        noSkip = std::getenv("ACT_NO_GPU_SKIP") != nullptr;
    static const bool noDev  = std::getenv("ACT_NO_GPU_DEVIATIONS") != nullptr;
    bool skipCandidate = (!noSkip && !noDev && !compactCheck() && task == CalcDev::Compute && gpuCharges);
    bool haveDeps      = (skipCandidate && depsVersion_ != 0 && depsVersion_ == forceComp_->gpuVersion());
    bool canSkip       = haveDeps && forceComp_->gpuDeviationsReady();
    if (haveDeps && cacheVersion_ != forceComp_->gpuDeviationsVersion())
    {
        // The deviations of the molecules are those of other targets
        molCache_.clear();
        cacheVersion_ = forceComp_->gpuDeviationsVersion();
    }
    if (haveDeps && molCache_.size() <= dt->replica)
    {
        molCache_.resize(dt->replica + 1, std::vector<std::array<MolCacheEntry, 2>>(molDeps_.size()));
    }
    // The same on the processor, see hostSkipCandidate. For developers,
    // ACT_HOST_SKIP_CHECK computes all molecules and compares those that
    // would have been skipped with the cache, see finishHostDeviation.
    // Only for the training set: the others are evaluated now and then,
    // after many parameters changed.
    static const bool hostCheck     = std::getenv("ACT_HOST_SKIP_CHECK") != nullptr;
    const bool        hostCandidate = hostSkipCandidate(task, gpuCharges) && iMolSelect::Train == ims;
    const auto        hostDeps      = hostCandidate ? hostDeps_.find(ims) : hostDeps_.end();
    const bool        haveHostDeps  = hostDeps_.end() != hostDeps;
    if (haveHostDeps && hostCache_[ims].size() != hostDeps->second.mols.size())
    {
        hostCache_[ims].assign(hostDeps->second.mols.size(), {});
        hostDeps->second.lastValues.clear();
    }
    std::vector<double>   values = (haveDeps || haveHostDeps) ? parameterValues() : std::vector<double>();
    // The molecules whose parameters are those of the evaluation before,
    // which has their deviations first in the cache, see finishHostDeviation:
    // all but those that depend on a parameter that changed. Then the cost of
    // an evaluation does not grow with the number of molecules times the
    // number of parameters each depends on.
    std::vector<char>     hostSame;
    if (haveHostDeps)
    {
        auto &hd = hostDeps->second;
        if (!hostCheck && !values.empty() && hd.lastValues.size() == values.size() &&
            hd.molecules.size() == values.size())
        {
            hostSame.assign(hd.mols.size(), 1);
            for (size_t k = 0; k < values.size(); k++)
            {
                if (values[k] != hd.lastValues[k])
                {
                    for (auto m : hd.molecules[k])
                    {
                        hostSame[m] = 0;
                    }
                }
            }
        }
        // Until this evaluation finished
        hd.lastValues.clear();
    }
    std::vector<ACTMol *> skipped;
    // When the GPU makes the rows of its parameter tables from the force
    // field, the topologies only need the parameters that the processor uses,
    // see updateMolecule. If the GPU does not after all, for instance since
    // its molecules are made again, the others are filled below.
    const bool allTypes = !(gpuCharges && forceComp_->gpuRecipeRows());
    dt->active.clear();
    dt->keys.clear();
    dt->hit.clear();
    // The molecules in this dataset that this node computes
    std::vector<ACTMol *> selected;
    for (auto actmol = mymols->begin(); actmol < mymols->end(); ++actmol)
    {
        if (msghandler->debug())
        {
            msghandler->writeDebug(gmx::formatString("CalcDev: mol %s dataset %s\n",
                                                     actmol->getMolname().c_str(),
                                                     iMolSelectName(actmol->datasetType()).c_str()));
        }
        if (ims != actmol->datasetType())
        {
            continue;
        }
        ntrain++;
        if ((actmol->support() == eSupport::Local) ||
            (task == CalcDev::ComputeAll && actmol->support() == eSupport::Remote))
        {
            size_t imol = actmol - mymols->begin();
            // Molecules whose parameters did not change since they were
            // computed are not computed again, see buildDependencies
            size_t m      = selected.size();
            bool   active = true;
            int    hit    = -1;
            std::vector<double> key;
            if (haveDeps && m < molDeps_.size())
            {
                for (auto k : molDeps_[m])
                {
                    key.push_back(values[k]);
                }
                for (int e = 0; e < 2; e++)
                {
                    const auto &entry = molCache_[dt->replica][m][e];
                    if (entry.valid && entry.key == key)
                    {
                        hit = e;
                    }
                }
                active = !(canSkip && hit >= 0 &&
                           actmol->fragmentHandler()->sqeOnGpu(sii_->forcefield()));
            }
            if (haveHostDeps && m < hostSame.size() && hostSame[m] && hostDeps->second.mols[m] == &(*actmol))
            {
                // Its key is that of the first set kept
                hit    = 0;
                active = false;
            }
            else if (haveHostDeps && m < hostDeps->second.mols.size() && hostDeps->second.mols[m] == &(*actmol))
            {
                for (auto k : hostDeps->second.deps[m])
                {
                    key.push_back(values[k]);
                }
                const auto &entries = hostCache_[ims][m];
                for (int e = 0; e < 2; e++)
                {
                    if (entries[e].valid && entries[e].key == key)
                    {
                        hit = e;
                    }
                }
                active = hostCheck || hit < 0;
            }
            if (active)
            {
                updateMolecule(msghandler, &(*actmol), imol, itUpdate, gpuCharges, needQProps, allTypes);
            }
            else
            {
                skipped.push_back(&(*actmol));
            }
            // Check whether we have to disable this compound
            if (!msghandler->ok() && removeMol_)
            {
                actmol->setSupport(eSupport::No);
                msghandler->resetStatus();
                continue;
            }

            // Those of the molecules skipped are kept, see finishHostDeviation
            if (active)
            {
                computeMultipoles(targets, &(*actmol));
            }

            if (devComputers_.empty())
            {
                msghandler->msg(ACTStatus::Warning,
                                "No devComputers: no deviation from reference values will be computed.");
            }
            if (msghandler->debug())
            {
                msghandler->writeDebug(gmx::formatString("CalcDev: rank %d mol %s #energies %zu tw %g\n",
                                                         cr->rank(), actmol->getMolname().c_str(), actmol->experimentConst().size(),
                                                         targets->find(eRMS::EPOT)->second.totalWeight()));
            }
            dt->active.push_back(active ? 1 : 0);
            dt->keys.push_back(std::move(key));
            dt->hit.push_back(hit);
            selected.push_back(&(*actmol));
            nlocal++;
        }
    }
    // The molecules can only be skipped if they are those of the
    // dependencies, otherwise they are updated after all
    bool consistent = (haveDeps && selected.size() == depsMols_.size() &&
                       std::equal(selected.begin(), selected.end(), depsMols_.begin()));
    const auto updateSkipped = [&]()
    {
        for (auto molptr : skipped)
        {
            updateMolecule(msghandler, molptr, molptr - &(*mymols->begin()), itUpdate, gpuCharges, needQProps, allTypes);
            computeMultipoles(targets, molptr);
        }
        skipped.clear();
        std::fill(dt->active.begin(), dt->active.end(), 1);
    };
    // The same for the processor
    bool hostConsistent = (haveHostDeps && selected.size() == hostDeps->second.mols.size() &&
                           std::equal(selected.begin(), selected.end(), hostDeps->second.mols.begin()));
    if (!consistent && !hostConsistent)
    {
        updateSkipped();
    }
    // If the GPU cannot compute these molecules after all, the processor
    // generates the charges that were left to it, and computes everything
    // from now on, see ForceComputer::prepareGpuResident
    bool gpuOk = true;
    if (gpuCharges && !selected.empty() &&
        !forceComp_->prepareGpuResident(sii_->forcefield(), selected))
    {
        gpuOk = false;
        updateSkipped();
        static const size_t timer = Timings::instance().index("Charge generation");
        const ScopedTimer   scoped(timer);
        std::vector<ACTMol *> kept;
        for (auto molptr : selected)
        {
            size_t imol = molptr - &(*mymols->begin());
            if (chargeVersion_[imol] != sii_->chargeParameterVersion())
            {
                makeHostCharges(msghandler, molptr, imol, needQProps);
                if (!msghandler->ok() && removeMol_)
                {
                    molptr->setSupport(eSupport::No);
                    msghandler->resetStatus();
                    nlocal--;
                    continue;
                }
            }
            kept.push_back(molptr);
        }
        selected = std::move(kept);
    }
    // The structures and references of the multipoles on the GPU, once
    if (gpuCharges && gpuOk && !selected.empty() && forceComp_->gpuMultipoles())
    {
        auto gs = forceComp_->gpuTrainingSystem();
        if (gs && !gs->multipolesReady())
        {
            (void) gs->setMultipoles(static_cast<int>(lossFunction_));
        }
    }
    if (!allTypes && !(gpuOk && forceComp_->gpuRecipeRows()))
    {
        for (auto molptr : selected)
        {
            updateMolecule(msghandler, molptr, molptr - &(*mymols->begin()), itUpdate, gpuCharges, needQProps);
        }
    }
    dt->skipping     = canSkip && consistent && gpuOk;
    dt->hostSkipping = hostConsistent;
    if (hostConsistent)
    {
        dt->hostValues = std::move(values);
    }
    if (!dt->skipping && !dt->hostSkipping)
    {
        std::fill(dt->active.begin(), dt->active.end(), 1);
    }
    if (!(haveDeps && consistent && gpuOk) && !dt->hostSkipping)
    {
        // Without keys nothing is kept, see finishDeviation
        for (auto &key : dt->keys)
        {
            key.clear();
        }
        std::fill(dt->hit.begin(), dt->hit.end(), -1);
    }
    dt->haveKeys = (haveDeps && consistent && gpuOk) || dt->hostSkipping;
    // Which molecules depend on which parameters, once for the molecules on
    // the GPU, but not while the parameters of the replicas are staged, see calcDeviations
    if (skipCandidate && gpuOk && dt->replica == 0 && !selected.empty() &&
        depsVersion_ != forceComp_->gpuVersion())
    {
        depsFound_ = true;
        buildDependencies(msghandler, selected, itUpdate, needQProps);
    }
    // Which molecules depend on which parameters on the processor, once for
    // each dataset, or again if its molecules changed
    if (hostCandidate && !hostConsistent && !selected.empty())
    {
        buildHostDependencies(msghandler, ims, selected, itUpdate, needQProps);
    }
    dt->task     = task;
    dt->ims      = ims;
    dt->targets  = targets;
    dt->selected = std::move(selected);
    dt->ntrain   = ntrain;
    dt->nlocal   = nlocal;
    checkChain(msghandler, dt, -1);
    return true;
}

bool ACMFitnessComputer::setupChain(const DeviationTask &dt)
{
    auto gs = forceComp_->gpuTrainingSystem();
    if (!gs || !forceComp_->gpuDeviationsReady() || !dt.targets ||
        molDeps_.size() != dt.selected.size())
    {
        return false;
    }
    auto pd = sii_->forcefield();
    GpuChainSetup setup;
    setup.deps   = molDeps_;
    setup.nparam = sii_->optIndex().size();
    for (auto &oi : *sii_->optIndexPtr())
    {
        setup.params.push_back(oi.forceFieldParameter());
    }
    setup.lossFunction = static_cast<int>(lossFunction_);
    setup.shellFailurePenalty = BoundsDevComputer::shellFailurePenalty;
    for (auto molptr : dt.selected)
    {
        std::vector<GpuChainBound> bounds;
        for (const auto &cb : BoundsDevComputer::chargeBounds(molptr, pd))
        {
            bounds.push_back({ cb.atom, cb.minimum, cb.maximum, cb.extra });
        }
        setup.bounds.push_back(std::move(bounds));
        setup.skippable.push_back(molptr->fragmentHandler()->sqeOnGpu(pd) ? 1 : 0);
    }
    // The terms of the total in the order of sumChiSquared
    std::vector<eRMS> rms;
    bool              epot = false;
    ForceEnergyDevComputer::gpuTargets(*dt.targets, &rms, &epot);
    bool haveBounds = false;
    for (auto *mydev : devComputers_)
    {
        haveBounds = haveBounds || dynamic_cast<BoundsDevComputer *>(mydev) != nullptr;
    }
    for (const auto &ft : *dt.targets)
    {
        gpu::ChainTerm term;
        term.weight = ft.second.weight();
        const auto j      = std::find(rms.begin(), rms.end(), ft.first);
        if (j != rms.end())
        {
            term.kind  = gpu::chainTermDimer;
            term.index = j - rms.begin();
        }
        else if (ft.first == eRMS::EPOT && epot)
        {
            term.kind = gpu::chainTermEpot;
        }
        else if (ft.first == eRMS::BOUNDS && haveBounds)
        {
            term.kind = gpu::chainTermBounds;
        }
        else if ((ft.first == eRMS::MU || ft.first == eRMS::QUAD) && gs->multipolesReady())
        {
            term.kind  = gpu::chainTermMultipole;
            term.index = ft.first == eRMS::MU ? 0 : 1;
        }
        else if (ft.first == eRMS::Force2 && gs->deviationForces())
        {
            term.kind = gpu::chainTermForce;
        }
        else
        {
            continue;
        }
        setup.terms.push_back(term);
    }
    if (!gs->setChain(setup))
    {
        return false;
    }
    chainCacheSet();
    return true;
}

void ACMFitnessComputer::chainCacheSet()
{
    auto                gs = forceComp_->gpuTrainingSystem();
    std::vector<double> values;
    std::vector<char>   valid;
    for (size_t r = 0; r < std::max<size_t>(forceComp_->gpuReplicas(), 1); r++)
    {
        std::vector<double> v;
        std::vector<char>   ok;
        chainCacheOf(r, &v, &ok);
        values.insert(values.end(), v.begin(), v.end());
        valid.insert(valid.end(), ok.begin(), ok.end());
    }
    gs->chainCache(&values, &valid, true);
}

void ACMFitnessComputer::chainCacheGet()
{
    auto                gs = forceComp_->gpuTrainingSystem();
    std::vector<double> values;
    std::vector<char>   valid;
    gs->chainCache(&values, &valid, false);
    // Each replica its part, see GpuTrainingSystem::chainCache
    size_t nmol = molDeps_.size();
    size_t off  = 0;
    for (size_t r = 0; r < std::max<size_t>(forceComp_->gpuReplicas(), 1); r++)
    {
        size_t n = 0;
        for (size_t m = 0; m < nmol; m++)
        {
            n += 2*gs->chainEntrySize(r*nmol + m);
        }
        chainCacheTo(r, std::vector<double>(values.begin() + off, values.begin() + off + n),
                     std::vector<char>(valid.begin() + 2*r*nmol, valid.begin() + 2*(r + 1)*nmol));
        off += n;
    }
}

bool ACMFitnessComputer::chainRetry() const
{
    return (depsFound_ && std::getenv("ACT_NO_GPU_CHAIN") == nullptr &&
            std::getenv("ACT_GPU_CHAIN_CHECK") == nullptr);
}

bool ACMFitnessComputer::chainAllowed(const DeviationTask &dt, size_t nreplica)
{
    // ACT_NO_GPU_CHAIN is read each time, such that a test can compare
    // training with and without the chain
    static const bool check = std::getenv("ACT_GPU_CHAIN_CHECK") != nullptr;
    const bool        off   = check || std::getenv("ACT_NO_GPU_CHAIN") != nullptr;
    // For developers, why the chain does not run, once for each reason
    static const bool          why = std::getenv("ACT_GPU_CHAIN_WHY") != nullptr;
    static std::set<std::string> told;
    const auto no = [](const std::string &reason)
    {
        if (why && told.insert(reason).second)
        {
            fprintf(stderr, "GPU chain not used: %s\n", reason.c_str());
        }
        return false;
    };
    auto gs = forceComp_->gpuTrainingSystem();
    if (off || !gs)
    {
        return no(off ? "switched off" : "no GPU system");
    }
    if (dt.task != CalcDev::Compute || dt.ims != iMolSelect::Train || (nreplica == 1 && dt.replica != 0) ||
        dt.replica >= nreplica)
    {
        return no("not a calculation of the training set of replica 0");
    }
    if (!dt.gpuDeviations || !dt.haveKeys || !dt.skipping)
    {
        return no(gmx::formatString("GPU deviations %d, keys %d, skipping %d",
                                    dt.gpuDeviations, dt.haveKeys, dt.skipping));
    }
    if (compactCheck() || sii_->commRec()->isParallelCalc() || dt.selected.empty())
    {
        return no("deviation check, helpers or no molecules");
    }
    // Only the deviations of the energies and the bounds are on the GPU,
    // the other targets must have nothing, as in this evaluation, for
    // instance those of the multipoles if no molecule has them
    std::vector<eRMS> rms;
    bool              epot       = false;
    bool              haveBounds = false;
    ForceEnergyDevComputer::gpuTargets(*dt.targets, &rms, &epot);
    for (auto *mydev : devComputers_)
    {
        haveBounds = haveBounds || dynamic_cast<BoundsDevComputer *>(mydev) != nullptr;
    }
    for (const auto &ft : *dt.targets)
    {
        bool onGpu = (std::find(rms.begin(), rms.end(), ft.first) != rms.end() ||
                      (ft.first == eRMS::EPOT && epot) || (ft.first == eRMS::BOUNDS && haveBounds) ||
                      ((ft.first == eRMS::MU || ft.first == eRMS::QUAD) && gs->multipolesReady()) ||
                      (ft.first == eRMS::Force2 && gs->deviationForces()) ||
                      ft.first == eRMS::TOT);
        if (!onGpu && (ft.second.totalWeight() != 0 || ft.second.chiSquared() != 0))
        {
            return no(gmx::formatString("the target %s is not on the GPU", rmsName(ft.first)));
        }
    }
    if (!gs->haveChain() && !setupChain(dt))
    {
        return no("the chain could not be made");
    }
    if (!gs->chainCapable(nreplica))
    {
        return no(gmx::formatString("the GPU system cannot run the chain of %zu replicas alone", nreplica));
    }
    return true;
}

std::vector<double> ACMFitnessComputer::calcPointDeviations(MsgHandler                                   *msghandler,
                                                            std::vector<double>                          *params,
                                                            const std::vector<std::pair<size_t, double>> &points,
                                                            iMolSelect                                    ims)
{
    std::vector<double> chi2(points.size(), 0.0);
    std::vector<char>   done(points.size(), 0);
    if (points.empty())
    {
        return chi2;
    }
    const std::set<int> all;
    if (ims == iMolSelect::Train && forceComp_->gpuTrainingSystem() != nullptr &&
        std::getenv("ACT_NO_GPU_CHAIN") == nullptr && std::getenv("ACT_GPU_CHAIN_CHECK") == nullptr)
    {
        // The chains need an evaluation of the parameters first, as
        // MCMCMutator::mutate and mutateLockstep, of each replica
        const size_t nrep = std::max<size_t>(1, forceComp_->gpuReplicas());
        const std::vector<const std::vector<double> *> sets(nrep, params);
        std::vector<double> base;
        bool                ok = false;
        if (nrep > 1)
        {
            base = calcDeviations(msghandler, sets, ims, true);
            if (!chainsReady(nrep) && chainRetry())
            {
                base = calcDeviations(msghandler, sets, ims, true);
            }
            ok = chainsReady(nrep) && base.size() == nrep;
        }
        else
        {
            distributeTasks(CalcDev::Parameters);
            distributeParameters(msghandler, params, all);
            distributeTasks(CalcDev::Compute);
            base.assign(1, calcDeviation(msghandler, CalcDev::Compute, ims));
            if (!chainReady() && chainRetry())
            {
                distributeTasks(CalcDev::Compute);
                base[0] = calcDeviation(msghandler, CalcDev::Compute, ims);
            }
            ok = chainReady();
        }
        if (ok)
        {
            // The points in turn over the replicas, all with as many steps:
            // the last point once more for those that have none left
            const size_t nstep = (points.size() + nrep - 1)/nrep;
            std::vector<std::vector<gpu::ChainStep>> steps(nrep, std::vector<gpu::ChainStep>(nstep));
            for (size_t r = 0; r < nrep; r++)
            {
                for (size_t s = 0; s < nstep; s++)
                {
                    const auto     &point = points[std::min(s*nrep + r, points.size() - 1)];
                    gpu::ChainStep &st    = steps[r][s];
                    st.param  = static_cast<uint32_t>(point.first);
                    st.change = point.second;
                    st.accept = 0;
                    st.beta   = -1;
                }
            }
            std::vector<gpu::ChainResults> results;
            runChains(msghandler, sets, steps, base, std::vector<char>(nrep, 0), std::vector<double>(nrep, 0.0), &results);
            for (size_t r = 0; r < nrep && r < results.size(); r++)
            {
                for (size_t s = 0; s < nstep && s < results[r].chi2.size(); s++)
                {
                    // A step whose evaluation failed is infinite for all
                    // replicas, see runChains: its points are computed below
                    const size_t k = s*nrep + r;
                    if (k < points.size() && std::isfinite(results[r].chi2[s]))
                    {
                        chi2[k] = results[r].chi2[s];
                        done[k] = 1;
                    }
                }
            }
        }
    }
    if (std::find(done.begin(), done.end(), 0) == done.end())
    {
        return chi2;
    }
    // One point at a time, with the helpers, which only update the
    // parameter that changed
    distributeTasks(CalcDev::Parameters);
    distributeParameters(msghandler, params, all);
    for (size_t k = 0; k < points.size(); k++)
    {
        if (done[k])
        {
            continue;
        }
        const size_t        index = points[k].first;
        const std::set<int> changed = { static_cast<int>(index) };
        const double        store   = (*params)[index];
        (*params)[index] = points[k].second;
        distributeTasks(CalcDev::Parameters);
        distributeParameters(msghandler, params, changed);
        distributeTasks(CalcDev::Compute);
        chi2[k] = calcDeviation(msghandler, CalcDev::Compute, ims);
        (*params)[index] = store;
        distributeTasks(CalcDev::Parameters);
        distributeParameters(msghandler, params, changed);
    }
    return chi2;
}

void ACMFitnessComputer::runChain(MsgHandler                         *msghandler,
                                  const std::vector<double>          &params,
                                  const std::vector<gpu::ChainStep>  &steps,
                                  double                              chi2,
                                  bool                                haveBest,
                                  double                              bestChi2,
                                  gpu::ChainResults                  *results)
{
    GMX_RELEASE_ASSERT(chainOk_, "The chain cannot run on the GPU");
    std::vector<gpu::ChainResults> all;
    runChains(msghandler, { &params }, { steps }, { chi2 }, { haveBest ? char(1) : char(0) }, { bestChi2 }, &all);
    *results = std::move(all[0]);
}

void ACMFitnessComputer::runChains(MsgHandler                                    *msghandler,
                                   const std::vector<const std::vector<double> *> &params,
                                   const std::vector<std::vector<gpu::ChainStep>> &steps,
                                   const std::vector<double>                      &chi2,
                                   const std::vector<char>                        &haveBest,
                                   const std::vector<double>                      &bestChi2,
                                   std::vector<gpu::ChainResults>                 *results)
{
    static const size_t timer = Timings::instance().index("GPU chain");
    const ScopedTimer   scoped(timer);
    auto   gs   = forceComp_->gpuTrainingSystem();
    size_t nset = params.size();
    GMX_RELEASE_ASSERT(gs && nset > 0 && steps.size() == nset && chi2.size() == nset &&
                       haveBest.size() == nset && bestChi2.size() == nset &&
                       (chainOk_ || chainsReady(nset)), "The chains cannot run on the GPU");
    auto   pd    = sii_->forcefield();
    size_t nstep = steps[0].size();
    // The replicas without a set run the chain of the last set once more,
    // their results are not used, see calcDeviations
    const size_t nrep = std::max(nset, forceComp_->gpuReplicas());
    // Of each replica its set
    std::vector<size_t> setOf(nrep);
    for (size_t r = 0; r < nrep; r++)
    {
        setOf[r] = std::min(r, nset - 1);
    }
    // The parameters and the steps of the replicas one after the other, and
    // the sets kept, as the processor has them
    std::vector<double>         allParams;
    std::vector<gpu::ChainStep> allSteps;
    std::vector<double>         allChi2, allBestChi2;
    std::vector<char>           allHaveBest;
    for (auto s : setOf)
    {
        GMX_RELEASE_ASSERT(steps[s].size() == nstep, "As many steps for each replica");
        allParams.insert(allParams.end(), params[s]->begin(), params[s]->end());
        allSteps.insert(allSteps.end(), steps[s].begin(), steps[s].end());
        allChi2.push_back(chi2[s]);
        allHaveBest.push_back(haveBest[s]);
        allBestChi2.push_back(bestChi2[s]);
    }
    gs->chainParameters(allParams);
    chainCacheSet();
    std::vector<char> bounded;
    for (auto m : sii_->mutability())
    {
        bounded.push_back(m == Mutability::Bounded ? 1 : 0);
    }
    gs->chainBegin(allSteps, sii_->stepSize(), sii_->lowerBound(), sii_->upperBound(), bounded,
                   sii_->weightedTemperature(), allChi2, allHaveBest, allBestChi2);
    if (gs->chainNarrow())
    {
        // Without moving shells the steps compute the molecules that depend
        // on their parameter only: first those that have no deviations
        // kept of the parameters at the start, mostly none
        gs->chainPrimeBegin(pd);
        forceComp_->chainEvaluateGpu(pd, chainMols_);
        gs->chainPrimeEnd();
    }
    std::vector<int> changed(nrep);
    for (size_t s = 0; s < nstep; s++)
    {
        for (size_t r = 0; r < nrep; r++)
        {
            changed[r] = steps[setOf[r]][s].param;
        }
        gs->chainPropose(s, changed, pd);
        // A step whose evaluation fails is rejected for all replicas, since
        // the GPU does not tell which one failed, see calcDeviation
        bool        failed = false;
        std::string why;
        try
        {
            armFailure(true);
            forceComp_->chainEvaluateGpu(pd, chainMols_);
        }
        catch (const NonFiniteError &ex)
        {
            failed = true;
            why    = gmx::formatString("%s, in step %zu of the chain on the GPU", ex.what(), s);
        }
        armFailure(false);
        gs->chainFinish(s, changed, failed);
        evaluationDone(msghandler, failed, why);
    }
    gs->chainEnd(results);
    // Only those of the sets
    results->resize(nset);
    forceComp_->chainStatisticsGpu();
    chainCacheGet();
    numberCalcDevCalled_ += nset*nstep;
    // The force field has the parameters of the last set at the end
    sii_->updateForceField(msghandler, std::set<int>(), results->back().params);
}

void ACMFitnessComputer::checkMultipoles(MsgHandler *msghandler, const DeviationTask *dt)
{
    static const bool check = std::getenv("ACT_GPU_MULTIPOLE_CHECK") != nullptr;
    auto gs = forceComp_->gpuTrainingSystem();
    if (!check || !gs || !dt->gpuCharges || dt->replica != 0 || !dt->targets)
    {
        return;
    }
    std::vector<double> sums;
    if (!gs->multipoleSums(&sums))
    {
        return;
    }
    // The same as the processor for each molecule computed, see MultiPoleDevComputer
    for (size_t m = 0; m < dt->selected.size() && 4*m + 3 < sums.size(); m++)
    {
        if (dt->skipping && !dt->active[m])
        {
            continue;
        }
        // All parameters of the topology, the processor does not have those
        // that only the GPU needs, such as those of the virtual sites
        {
            std::set<InteractionType> itUpdate;
            for (const auto &oi : sii_->optIndex())
            {
                itUpdate.insert(oi.iType());
            }
            auto mymols = molgen_->actmolsPtr();
            updateMolecule(msghandler, dt->selected[m], dt->selected[m] - &(*mymols->begin()), itUpdate,
                           true, false, true);
        }
        std::map<eRMS, FittingTarget> mine;
        for (auto erms : { eRMS::MU, eRMS::QUAD })
        {
            mine.insert({ erms, FittingTarget(erms, iMolSelect::Train) });
        }
        int t = 0;
        for (auto mpo : { MolPropObservable::DIPOLE, MolPropObservable::QUADRUPOLE })
        {
            const MultiPoleDevComputer mdc(mpo);
            // Without the weight of the molecule, as the sums of the GPU
            const auto inc = mdc.moleculeIncrease(msghandler, forceComp_, dt->selected[m], sii_->forcefield(), lossFunction_);
            auto      &ft  = mine.find(t == 0 ? eRMS::MU : eRMS::QUAD)->second;
            ft.increase(inc.weight, inc.loss);
            double n = sums[4*m + 2*t], l = sums[4*m + 2*t + 1];
            multipoleChecks_ += 1;
            double tol = 1e-3*std::max(1.0, std::abs(ft.chiSquared()));
            if (n != ft.totalWeight() || std::abs(l - ft.chiSquared()) > tol)
            {
                multipoleDiffer_ += 1;
                if (multipoleDiffer_ <= 2)
                {
                    // As MultiPoleDevComputer, on a copy of the structure
                    std::vector<gmx::RVec> hx;
                    for (auto &qp : *dt->selected[m]->qProps())
                    {
                        if (qp.qPqmConst().hasMultipole(MolPropObservable::DIPOLE))
                        {
                            const auto &qact = qp.qPactConst();
                            hx        = qact.x();
                            std::vector<gmx::RVec>            forces(hx.size());
                            std::map<InteractionType, double> energies;
                            forceComp_->compute(msghandler, sii_->forcefield(), dt->selected[m]->topology(),
                                                &hx, &forces, &energies);
                            break;
                        }
                    }
                    gs->multipoleDebug(m, hx);
                }
                if (multipoleDiffer_ <= 10)
                {
                    fprintf(stderr, "GPU multipole check: %s %s count %g/%g loss %g on the GPU %g\n",
                            dt->selected[m]->getMolname().c_str(), t == 0 ? "dipole" : "quadrupole",
                            ft.totalWeight(), n, ft.chiSquared(), l);
                }
            }
            t++;
        }
    }
}

void ACMFitnessComputer::chainCacheTo(size_t replica, const std::vector<double> &values, const std::vector<char> &valid)
{
    auto   gs   = forceComp_->gpuTrainingSystem();
    size_t nmol = molDeps_.size();
    if (molCache_.size() <= replica)
    {
        molCache_.resize(replica + 1);
    }
    molCache_[replica].resize(nmol);
    size_t off = 0;
    for (size_t m = 0; m < nmol; m++)
    {
        size_t size  = gs->chainEntrySize(m);
        size_t ndimer = 0, nepot = 0, nmultipole = 0, nforce = 0;
        const auto have  = gs->chainLayout(m, &ndimer, &nepot, &nmultipole, &nforce);
        size_t ndep  = molDeps_[m].size();
        for (int e = 0; e < 2; e++, off += size)
        {
            auto &entry = molCache_[replica][m][e];
            entry       = MolCacheEntry();
            if (!valid[2*m + e])
            {
                continue;
            }
            const double *v = values.data() + off;
            entry.valid         = true;
            entry.key.assign(v, v + ndep);
            entry.dev.dimer     = have.first;
            entry.dev.epot      = have.second;
            entry.dev.targets.assign(v + ndep, v + ndep + ndimer);
            entry.dev.epotTerms.assign(v + ndep + ndimer, v + ndep + ndimer + nepot);
            entry.dev.multipole = nmultipole > 0;
            entry.dev.multipoles.assign(v + ndep + ndimer + nepot, v + ndep + ndimer + nepot + nmultipole);
            // The sums of the forces follow those of the multipoles
            entry.dev.force     = nforce > 0;
            if (nforce > 0)
            {
                const double *f = v + ndep + ndimer + nepot + nmultipole;
                entry.dev.forceWeight = f[0];
                entry.dev.forceLoss   = f[1];
            }
            entry.bound         = v[size - 1];
        }
    }
}

void ACMFitnessComputer::chainCacheOf(size_t replica, std::vector<double> *values, std::vector<char> *valid) const
{
    auto gs = forceComp_->gpuTrainingSystem();
    values->clear();
    valid->clear();
    size_t nmol = molDeps_.size();
    for (size_t m = 0; m < nmol; m++)
    {
        size_t size = gs->chainEntrySize(m);
        for (int e = 0; e < 2; e++)
        {
            const MolCacheEntry *entry = (replica < molCache_.size() && m < molCache_[replica].size())
                ? &molCache_[replica][m][e] : nullptr;
            std::vector<double> v;
            if (entry && entry->valid)
            {
                v = entry->key;
                if (entry->dev.dimer)
                {
                    v.insert(v.end(), entry->dev.targets.begin(), entry->dev.targets.end());
                }
                if (entry->dev.epot)
                {
                    v.insert(v.end(), entry->dev.epotTerms.begin(), entry->dev.epotTerms.end());
                }
                size_t nd = 0, ne = 0, nmp = 0, nfo = 0;
                (void) gs->chainLayout(m, &nd, &ne, &nmp, &nfo);
                if (nmp > 0)
                {
                    auto mp = entry->dev.multipoles;
                    mp.resize(nmp, 0.0);
                    v.insert(v.end(), mp.begin(), mp.end());
                }
                if (nfo > 0)
                {
                    v.push_back(entry->dev.force ? entry->dev.forceWeight : 0.0);
                    v.push_back(entry->dev.force ? entry->dev.forceLoss : 0.0);
                }
                v.push_back(entry->bound);
            }
            v.resize(size, 0.0);
            values->insert(values->end(), v.begin(), v.end());
            valid->push_back(entry && entry->valid ? 1 : 0);
        }
    }
}

void ACMFitnessComputer::checkChain(MsgHandler *msghandler, DeviationTask *dt, double chi2)
{
    static const bool check = std::getenv("ACT_GPU_CHAIN_CHECK") != nullptr;
    auto gs = forceComp_->gpuTrainingSystem();
    if (!check || !gs || dt->replica != 0 || sii_->commRec()->isParallelCalc())
    {
        return;
    }
    if (chi2 < 0)
    {
        dt->chainCheck = false;
        if (!dt->haveKeys || dt->task != CalcDev::Compute)
        {
            return;
        }
        if (!gs->haveChain() && !setupChain(*dt))
        {
            return;
        }
        gs->chainParameters(parameterValues());
        int ndiff = gs->chainCheckValues();
        if (ndiff > 0)
        {
            msghandler->fatal(gmx::formatString("GPU chain check: %d values of the force field on the GPU differ from those of the processor", ndiff));
        }
        gs->chainSkip(dt->skipping);
        std::vector<char> active;
        std::vector<int>  hit;
        gs->chainActive(&active, &hit);
        if (active != dt->active || hit != dt->hit)
        {
            msghandler->fatal("GPU chain check: the molecules skipped differ from those of the processor");
        }
        dt->chainCheck = true;
        return;
    }
    if (!dt->chainCheck || !dt->gpuDeviations)
    {
        return;
    }
    double gpuChi2 = gs->chainChi2(dt->haveKeys);
    std::vector<double> values, hostValues;
    std::vector<char>   valid, hostValid;
    gs->chainCache(&values, &valid, false);
    chainCacheOf(dt->replica, &hostValues, &hostValid);
    // Only the values of the valid sets
    for (size_t m = 0, off = 0; m < molDeps_.size(); m++)
    {
        size_t size = gs->chainEntrySize(m);
        for (int e = 0; e < 2; e++, off += size)
        {
            if (!valid[2*m + e])
            {
                std::fill(values.begin() + off, values.begin() + off + size, 0.0);
            }
        }
    }
    chainChecks_ += 1;
    if (gpuChi2 != chi2 || values != hostValues || valid != hostValid)
    {
        chainDiffer_ += 1;
        if (chainDiffer_ <= 10)
        {
            size_t nv = 0;
            for (size_t i = 0; i < values.size() && i < hostValues.size(); i++)
            {
                nv += values[i] != hostValues[i] ? 1 : 0;
            }
            fprintf(stderr, "GPU chain check %d: chi2 %.17g on the GPU %.17g, %zu of %zu kept values differ, valid %s\n",
                    chainChecks_, chi2, gpuChi2, nv, values.size(), valid == hostValid ? "same" : "differ");
            // Where they differ: molecule, set and position in the set
            int shown = 0;
            for (size_t m = 0, off = 0; m < molDeps_.size() && shown < 6; m++)
            {
                size_t size = gs->chainEntrySize(m);
                size_t nd = 0, ne = 0, nmp = 0;
                (void) gs->chainLayout(m, &nd, &ne, &nmp);
                for (int e = 0; e < 2; e++, off += size)
                {
                    for (size_t i = 0; i < size && shown < 6; i++)
                    {
                        if (values[off + i] != hostValues[off + i])
                        {
                            size_t ndep = molDeps_[m].size();
                            const char *part = i < ndep ? "key" : i < ndep + nd ? "dimer" : i < ndep + nd + ne ? "epot" :
                                               i < ndep + nd + ne + nmp ? "multipole" : i + 1 < size ? "force" : "bound";
                            fprintf(stderr, "    mol %zu %s set %d %s %zu: GPU %.17g processor %.17g\n", m,
                                    dt->selected[m]->getMolname().c_str(), e, part, i, values[off + i], hostValues[off + i]);
                            shown++;
                        }
                    }
                }
            }
        }
    }
}

ForceEnergyDevComputer::EnergyTask ACMFitnessComputer::energyTask(const DeviationTask &dt) const
{
    for (const auto *mydev : devComputers_)
    {
        auto fe = dynamic_cast<const ForceEnergyDevComputer *>(mydev);
        if (fe && dt.targets)
        {
            return fe->energyTask(*dt.targets);
        }
    }
    return ForceEnergyDevComputer::EnergyTask();
}

void ACMFitnessComputer::setupGpuDeviations(const DeviationTask &dt)
{
    if (!compactCheck() || !dt.targets)
    {
        return;
    }
    for (auto *mydev : devComputers_)
    {
        auto fe = dynamic_cast<ForceEnergyDevComputer *>(mydev);
        if (fe)
        {
            (void) fe->setupGpuDeviations(forceComp_, dt.selected, *dt.targets, lossFunction_);
        }
    }
}

bool ACMFitnessComputer::useGpuDeviations(const DeviationTask &dt)
{
    // For developers, to compare with computing the energies of the molecules
    static const bool off = std::getenv("ACT_NO_GPU_DEVIATIONS") != nullptr;
    if (off || compactCheck() || dt.task != CalcDev::Compute || !dt.gpuCharges || !dt.targets ||
        dt.selected.empty())
    {
        return false;
    }
    for (auto *mydev : devComputers_)
    {
        auto fe = dynamic_cast<ForceEnergyDevComputer *>(mydev);
        if (fe)
        {
            return fe->setupGpuDeviations(forceComp_, dt.selected, *dt.targets, lossFunction_);
        }
    }
    return false;
}

void ACMFitnessComputer::computeEnergies(MsgHandler *msghandler, DeviationTask *dt)
{
    const auto et = energyTask(*dt);
    setupGpuDeviations(*dt);
    dt->gpuDeviations = false;
    if (et.compute)
    {
        // Only the deviations if the GPU can compute them, of the molecules
        // whose parameters changed, see prepareDeviation
        if (dt->skipping)
        {
            forceComp_->setGpuActiveMolecules(-1, dt->active);
        }
        if (useGpuDeviations(*dt) &&
            forceComp_->computeGpuDeviations(msghandler, sii_->forcefield(), dt->selected))
        {
            dt->gpuDeviations = true;
            return;
        }
        if (dt->skipping)
        {
            msghandler->fatal("Molecules were skipped, but the GPU could not compute the deviations of the others");
        }
        if (dt->hostSkipping)
        {
            // Only the molecules whose parameters changed, see finishHostDeviation
            std::vector<ACTMol *> active;
            for (size_t m = 0; m < dt->selected.size(); m++)
            {
                if (dt->active[m])
                {
                    active.push_back(dt->selected[m]);
                }
            }
            if (!active.empty())
            {
                forceComp_->computeRelaxedEnergies(msghandler, sii_->forcefield(), active, true,
                                                   et.separateInductionCorrection, et.forces);
            }
            return;
        }
        forceComp_->computeRelaxedEnergies(msghandler, sii_->forcefield(), dt->selected, true,
                                           et.separateInductionCorrection, et.forces);
    }
}

double ACMFitnessComputer::finishDeviation(MsgHandler *msghandler, DeviationTask *dt)
{
    static const size_t timer = Timings::instance().index("Fitness computation overhead");
    const ScopedTimer   scoped(timer);
    if (!gpuWhyNotReported_ && !forceComp_->gpuResidentWhyNot().empty())
    {
        // Once, such that it is clear why the processor computes everything
        msghandler->msg(ACTStatus::Warning,
                        gmx::formatString("The GPU does not compute the molecules of the training, since %s. The processor computes them.",
                                          forceComp_->gpuResidentWhyNot().c_str()));
        gpuWhyNotReported_ = true;
    }
    auto  task     = dt->task;
    auto  ims      = dt->ims;
    auto *targets  = dt->targets;
    auto &selected = dt->selected;
    int   ntrain   = dt->ntrain;
    int   nlocal   = dt->nlocal;
    // The timer of each DevComputer
    if (devTimers_.size() != devComputers_.size())
    {
        devTimers_.clear();
        for (DevComputer *mydev : devComputers_)
        {
            devTimers_.push_back(Timings::instance().index("Deviation " + mydev->name()));
        }
    }
    // The charges of the molecules that were skipped are not those of
    // these parameters, but those of the replica staged last or of the
    // other set kept, therefore their bounds are those kept with their
    // deviations, see MolCacheEntry.
    std::vector<double> molBound;
    if (!dt->failed && dt->gpuDeviations && targets->find(eRMS::BOUNDS) != targets->end())
    {
        molBound.resize(selected.size(), 0);
        BoundsDevComputer *bdc = nullptr;
        for (auto *mydev : devComputers_)
        {
            if (auto b = dynamic_cast<BoundsDevComputer *>(mydev))
            {
                bdc = b;
            }
        }
        for (size_t m = 0; m < selected.size(); m++)
        {
            if (dt->skipping && !dt->active[m])
            {
                molBound[m] = molCache_[dt->replica][m][dt->hit[m]].bound;
            }
            else
            {
                molBound[m] = bdc ? BoundsDevComputer::moleculeBound(selected[m], bdc->cachedBounds(selected[m], sii_->forcefield()), lossFunction_)
                                  : BoundsDevComputer::moleculeBound(selected[m], sii_->forcefield(), lossFunction_);
                // The conformations of this replica whose shells did not converge
                auto gs = forceComp_->gpuTrainingSystem();
                if (gs)
                {
                    molBound[m] += BoundsDevComputer::shellFailurePenalty*gs->shellFailures(m, dt->replica);
                }
            }
        }
    }
    // Nothing of a failed evaluation is used, nor kept, see calcDeviation
    if (!dt->failed && dt->hostSkipping)
    {
        finishHostDeviation(msghandler, dt);
    }
    for (size_t d = 0; d < devComputers_.size() && !dt->failed && !dt->hostSkipping; d++)
    {
        DevComputer *mydev = devComputers_[d];
        const ScopedTimer timer(devTimers_[d]);
        if (!molBound.empty() && dynamic_cast<BoundsDevComputer *>(mydev))
        {
            const auto bounds = targets->find(eRMS::BOUNDS);
            for (size_t m = 0; m < molBound.size(); m++)
            {
                addMoleculeIncrease(&bounds->second, selected[m]->weight(), 1, molBound[m]);
            }
            continue;
        }
        // The dipoles and quadrupoles of the GPU, those of the molecules
        // skipped as kept, see ForceComputer::setGpuMultipoles
        auto mdc = dynamic_cast<MultiPoleDevComputer *>(mydev);
        auto gs  = forceComp_->gpuTrainingSystem();
        if (mdc && dt->gpuDeviations && gs && gs->multipolesReady() &&
            (mdc->observable() == MolPropObservable::DIPOLE || mdc->observable() == MolPropObservable::QUADRUPOLE))
        {
            int  t    = mdc->observable() == MolPropObservable::DIPOLE ? 0 : 1;
            auto erms = t == 0 ? eRMS::MU : eRMS::QUAD;
            auto &cache = molCache_.size() > dt->replica ? molCache_[dt->replica] : molCache_.emplace_back();
            for (size_t m = 0; m < selected.size(); m++)
            {
                GpuMoleculeDeviations        fresh;
                const GpuMoleculeDeviations *dev = nullptr;
                if (dt->skipping && !dt->active[m])
                {
                    dev = &cache[m][dt->hit[m]].dev;
                }
                else if (forceComp_->gpuMoleculeDeviations(m, &fresh))
                {
                    dev = &fresh;
                }
                if (dev && dev->multipole && dev->multipoles.size() == 4)
                {
                    addMoleculeIncrease(&targets->find(erms)->second, selected[m]->weight(),
                                        dev->multipoles[2*t], dev->multipoles[2*t + 1]);
                }
            }
            continue;
        }
        // The energies were computed, see computeEnergies
        auto fe = dynamic_cast<ForceEnergyDevComputer *>(mydev);
        if (fe && dt->gpuDeviations)
        {
            // Only the deviations, the energies of the molecules were not
            // computed. Those of the molecules that were skipped are those
            // kept for the same parameters, see prepareDeviation.
            size_t nmol = selected.size();
            std::vector<GpuMoleculeDeviations>         fresh(nmol);
            std::vector<const GpuMoleculeDeviations *> devs(nmol, nullptr);
            auto  &cache = molCache_.size() > dt->replica ? molCache_[dt->replica] : molCache_.emplace_back();
            for (size_t m = 0; m < nmol; m++)
            {
                if (dt->skipping && !dt->active[m])
                {
                    devs[m] = &cache[m][dt->hit[m]].dev;
                    nSkippedMol_ += 1;
                }
                else if (forceComp_->gpuMoleculeDeviations(m, &fresh[m]))
                {
                    devs[m] = &fresh[m];
                    nComputedMol_ += 1;
                }
                else
                {
                    msghandler->fatal("The GPU did not compute the deviations of the energies");
                }
            }
            std::vector<double> molWeights(nmol, 1.0);
            for (size_t m = 0; m < nmol; m++)
            {
                molWeights[m] = selected[m]->weight();
            }
            fe->addGpuDeviations(devs, molWeights, targets);
            // Keep the new ones, and the last other one of each molecule
            for (size_t m = 0; m < nmol && dt->haveKeys && m < cache.size(); m++)
            {
                auto &entries = cache[m];
                if (dt->skipping && !dt->active[m])
                {
                    if (dt->hit[m] == 1)
                    {
                        std::swap(entries[0], entries[1]);
                    }
                }
                else
                {
                    entries[1] = std::move(entries[0]);
                    entries[0] = { true, dt->keys[m], std::move(fresh[m]), m < molBound.size() ? molBound[m] : 0.0 };
                }
            }
            continue;
        }
        if (fe)
        {
            fe->setComputeEnergies(false);
        }
        // For developers, the same from the energies as the GPU gave them,
        // computed on the processor and on the GPU
        std::map<eRMS, FittingTarget> compact, onGpu;
        bool                          haveCompact = false, haveGpu = false;
        if (fe && compactCheck())
        {
            compact = *targets;
            for (auto &t : compact)
            {
                t.second.reset();
            }
            onGpu       = compact;
            haveCompact = fe->calcDeviationCompact(forceComp_, selected, &compact, lossFunction_);
            haveGpu     = fe->calcDeviationGpu(forceComp_, &onGpu);
        }
        // On the processor the moments are those of the charges of the
        // molecules, see computeMultipoles
        if (mdc)
        {
            mdc->setMomentsComputed(!dt->gpuCharges);
        }
        mydev->calcDeviation(msghandler, forceComp_, selected, targets,
                             sii_->forcefield(), lossFunction_);
        if (mdc)
        {
            mdc->setMomentsComputed(false);
        }
        // Whether the energy targets are the same as those of calcDeviation
        const auto compare = [targets](const std::map<eRMS, FittingTarget> &other, const char *what, int *differ)
        {
            bool same = true;
            for (const auto &t : other)
            {
                if (t.first == eRMS::BOUNDS || t.first == eRMS::TOT)
                {
                    continue;
                }
                const auto &r = targets->find(t.first)->second;
                if (r.chiSquared() != t.second.chiSquared() || r.totalWeight() != t.second.totalWeight())
                {
                    same = false;
                    if (*differ < 10)
                    {
                        fprintf(stderr, "GPU deviation check: %s chi2 %.17g weight %.17g, %s %.17g %.17g\n",
                                rmsName(t.first), r.chiSquared(), r.totalWeight(), what,
                                t.second.chiSquared(), t.second.totalWeight());
                    }
                }
            }
            *differ += same ? 0 : 1;
        };
        if (haveCompact)
        {
            compactChecks_ += 1;
            compare(compact, "compact", &compactDiffer_);
        }
        if (haveGpu)
        {
            gpuChecks_ += 1;
            compare(onGpu, "on the GPU", &gpuDiffer_);
        }
        if (fe)
        {
            fe->setComputeEnergies(true);
        }
    }
    if (!dt->failed)
    {
        checkMultipoles(msghandler, dt);
    }
    // Sum the terms of the chi-squared once we have done calculations
    // for all the molecules, the total is infinite if any process failed
    const bool failed = sii_->sumChiSquared(msghandler, task == CalcDev::Compute, ims, dt->failed);
    evaluationDone(msghandler, failed, dt->failure);
    auto erms = eRMS::TOT;
    const auto etot = targets->find(erms);
    if (targets->end() == etot)
    {
        msghandler->msg(ACTStatus::Error, 
                        gmx::formatString("Cannot find %s in targets.",
                                          rmsName(erms)));
    }
    numberCalcDevCalled_ += 1;
    if (!failed)
    {
        checkChain(msghandler, dt, etot->second.chiSquared());
    }
    chainsOk_ = false;
    // The chain on the GPU starts from an evaluation that did not fail
    chainOk_  = !failed && chainAllowed(*dt);
    if (chainOk_)
    {
        chainMols_ = dt->selected;
    }
    if (etot->second.chiSquared() == 0 && ntrain > 0)
    {
        std::string msg = gmx::formatString("Zero %s chi squared for %s - this cannot be correct.\n", 
                                            iMolSelectName(ims).c_str(), rmsName(erms));
        msg += gmx::formatString("There are %d compounds. Task = %s. Nlocal = %d, ntrain = %d.\n",
                                 ntrain, calcDevName(task), nlocal, ntrain);
        msg += "devComputers: ";
        for(auto &d : devComputers_)
        {
            msg += ' ' + d->name();
        }
        msg += "\n";
        for(const auto &ttt: *targets)
        {
            if (ttt.second.weight() > 0 || ttt.second.totalWeight() > 0 )
            {
                msg += gmx::formatString("Weight for %s %g, totalWeight %g chiSquared %g\n", rmsName(ttt.second.erms()),
                                         ttt.second.weight(), ttt.second.totalWeight(),
                                         ttt.second.chiSquared());
            }
        }
        msghandler->msg(ACTStatus::Fatal, msg);
    }
    
    return etot->second.chiSquared();
}

void ACMFitnessComputer::computeMultipoles(std::map<eRMS, FittingTarget> *targets,
                                           ACTMol                        *actmol)
{
    if (targets->find(eRMS::MU)->second.weight() > 0   ||
        targets->find(eRMS::QUAD)->second.weight() > 0 ||
        targets->find(eRMS::OCT)->second.weight() > 0  ||
        targets->find(eRMS::HEXADEC)->second.weight() > 0)
    {
        auto qProps = actmol->qProps();
        for(auto qp = qProps->begin(); qp < qProps->end(); ++qp)
        {
            auto qcalc = qp->qPact();
            qcalc->setQ(actmol->atomsConst());
            qcalc->calcMoments();
        }
    }
}

bool ACMFitnessComputer::gpuWanted(const ForceField *pd, StaticIndividualInfo *sii)
{
    if (pd->polarizable())
    {
        return true;
    }
    for (auto erms : { eRMS::EPOT, eRMS::Interaction, eRMS::Electrostatics, eRMS::Exchange,
                       eRMS::Dispersion, eRMS::Induction, eRMS::DeltaHF, eRMS::AllElec,
                       eRMS::ExchInd, eRMS::Vdw, eRMS::Force2 })
    {
        if (sii->target(iMolSelect::Train, erms)->weight() > 0)
        {
            return true;
        }
    }
    return false;
}

bool ACMFitnessComputer::gpuMultipolesWanted(StaticIndividualInfo *sii)
{
    // The dipoles and quadrupoles on the GPU, if there is no ESP, which
    // needs the charges on the processor anyway. ACT_NO_GPU_MULTIPOLES
    // turns it off.
    const bool multipoles = (sii->target(iMolSelect::Train, eRMS::MU)->weight() > 0 ||
                             sii->target(iMolSelect::Train, eRMS::QUAD)->weight() > 0);
    const bool esp        = sii->target(iMolSelect::Train, eRMS::ESP)->weight() > 0;
    return multipoles && !esp && std::getenv("ACT_NO_GPU_MULTIPOLES") == nullptr;
}

void ACMFitnessComputer::fillDevComputers(MsgHandler *msghandler,
                                          bool        haveInductionCorrectionData)
{
    if (sii_->target(iMolSelect::Train, eRMS::BOUNDS)->weight() > 0)
    {
        devComputers_.push_back(new BoundsDevComputer(sii_->optIndexPtr()));
    }
    if (sii_->target(iMolSelect::Train, eRMS::ESP)->weight() > 0)
    {
        devComputers_.push_back(new EspDevComputer());
    }
    if (sii_->target(iMolSelect::Train, eRMS::Polar)->weight() > 0)
    {
        if (sii_->forcefield()->polarizable())
        {
            devComputers_.push_back(new PolarDevComputer());
        }
        else
        {
            sii_->target(iMolSelect::Train, eRMS::Polar)->setWeight(0);
        }
    }
    if (sii_->target(iMolSelect::Train, eRMS::MU)->weight() > 0)
    {
        devComputers_.push_back(new MultiPoleDevComputer(MolPropObservable::DIPOLE));
    }
    forceComp_->setGpuMultipoles(gpuMultipolesWanted(sii_));
    if (sii_->target(iMolSelect::Train, eRMS::QUAD)->weight() > 0)
    {
        devComputers_.push_back(new MultiPoleDevComputer(MolPropObservable::QUADRUPOLE));
    }
    if (sii_->target(iMolSelect::Train, eRMS::OCT)->weight() > 0)
    {
        devComputers_.push_back(new MultiPoleDevComputer(MolPropObservable::OCTUPOLE));
    }
    if (sii_->target(iMolSelect::Train, eRMS::HEXADEC)->weight() > 0)
    {
        devComputers_.push_back(new MultiPoleDevComputer(MolPropObservable::HEXADECAPOLE));
    }
    if (sii_->target(iMolSelect::Train, eRMS::EPOT)->weight() > 0 ||
        sii_->target(iMolSelect::Train, eRMS::Interaction)->weight() > 0 ||
        sii_->target(iMolSelect::Train, eRMS::Electrostatics)->weight() > 0 ||
        sii_->target(iMolSelect::Train, eRMS::Exchange)->weight() > 0 ||
        sii_->target(iMolSelect::Train, eRMS::Dispersion)->weight() > 0 ||
        sii_->target(iMolSelect::Train, eRMS::Induction)->weight() > 0 ||
        sii_->target(iMolSelect::Train, eRMS::DeltaHF)->weight() > 0 ||
        sii_->target(iMolSelect::Train, eRMS::AllElec)->weight() > 0 ||
        sii_->target(iMolSelect::Train, eRMS::ExchInd)->weight() > 0 ||
        sii_->target(iMolSelect::Train, eRMS::Vdw)->weight() > 0 ||
        sii_->target(iMolSelect::Train, eRMS::Force2)->weight() > 0)
    {
        auto T = molgen_->enerBoltzTemp();
        std::map<eRMS, double> boltzmann = {
            { eRMS::EPOT, T },
            { eRMS::Interaction, T }
        };
        // Not a nice place to check stuff and throw but we have to pass the information
        // needed to the devComputer.
        double dhfWeight   = sii_->target(iMolSelect::Train, eRMS::DeltaHF)->weight();
        if (dhfWeight > 0 && !haveInductionCorrectionData)
        {
            const std::string msg = gmx::formatString("Inconstent input. No induction correction energies present but -fc_deltaHF is %g",
                                                      dhfWeight);
            msghandler->msg(ACTStatus::Error, msg);
        }
        auto devcomp     = new ForceEnergyDevComputer(boltzmann);
        if (msghandler->info())
        {
            for(const auto &b : boltzmann)
            {
                msghandler->write(gmx::formatString("Component %s Boltzmann temperature %g",
                                                    rmsName(b.first), b.second));
            }
        }
        const bool sepIndCorr = sii_->separateInductionCorrection(haveInductionCorrectionData);
        devcomp->setSeparateInductionCorrection(sepIndCorr);
        // For the GPU memory that the molecules take, see ForceComputer::measureGpuMemory
        forceComp_->setGpuInductionCorrection(sepIndCorr);
        devComputers_.push_back(std::move(devcomp));
    }
    if (sii_->target(iMolSelect::Train, eRMS::FREQUENCY)->weight() > 0)
    {
        devComputers_.push_back(new HarmonicsDevComputer(MolPropObservable::FREQUENCY));
    }
    if (sii_->target(iMolSelect::Train, eRMS::INTENSITY)->weight() > 0)
    {
        devComputers_.push_back(new HarmonicsDevComputer(MolPropObservable::INTENSITY));
    }
}

/* * * * * * * * * * * * * * * * * * * *
* END: ACMFitnessComputer              *
* * * * * * * * * * * * * * * * * * * */

} // namespace alexandria
