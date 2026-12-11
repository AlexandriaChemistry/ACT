/*
 * This source file is part of the Alexandria Chemistry Toolkit.
 *
 * Copyright (C) 2014-2026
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
 */


#include <algorithm>
#include <cmath>
#include <cstddef>
#include <filesystem>
#include <limits>
#include <map>
#include <set>
#include <string>
#include <utility>
#include <vector>

#include "act/alexandria/molgen.h"
#include "act/basics/dataset.h"
#include "act/basics/interactiontype.h"
#include "act/basics/msg_handler.h"
#include "act/basics/mutability.h"
#include "act/forcefield/forcefield_parameter.h"
#include "act/forcefield/forcefield_xml.h"
#include "act/forcefield/generate_dependent.h"
#include "act/utility/memory_check.h"
#include "act/utility/timings.h"
#include "gromacs/utility/exceptions.h"
#include "gromacs/utility/gmxassert.h"
#include "gromacs/utility/stringutil.h"
#include "gromacs/utility/textwriter.h"
#include "staticindividualinfo.h"

namespace alexandria
{

StaticIndividualInfo::StaticIndividualInfo(CommunicationRecord *cr) : cr_(cr)
{
    fillFittingTargets(iMolSelect::Train);
}

void StaticIndividualInfo::fillIdAndPrefix()
{
    id_ = cr_->middleManOrdinal();
    if (id_ >= 0)
    {
        prefix_ = "inds/";
    }
}

void StaticIndividualInfo::setOutputFile(const std::string &outputFile)
{
    if (cr_->isMasterOrMiddleMan())
    {   
        // The files of each individual are in its directory
        const auto fileName = std::filesystem::path(outputFile).filename().string();
        outputFile_   = prefix_ + "ind" + std::to_string(id_) + "-" + fileName;
    }
}

/* * * * * * * * * * * * * * * * * * * * * *
* BEGIN: ForceField stuff                     *
* * * * * * * * * * * * * * * * * * * * * */

void StaticIndividualInfo::fillForceField(MsgHandler     *msghandler,
                                          const char      *pd_fn)
{
    int root = 0;
    if (!cr_->isHelper())
    {
        GMX_RELEASE_ASSERT(nullptr != pd_fn, "Give me a forcefield file name");
        if (msghandler && msghandler->debug())
        {
            msghandler->writeDebug(gmx::formatString("On node %d, will try to read %s\n", cr_->rank(), pd_fn));
        }
        try
        {
            alexandria::readForceField(pd_fn, &pd_);
        }
        GMX_CATCH_ALL_AND_EXIT_WITH_FATAL_ERROR;
        if (msghandler)
        {
            msghandler->writeDebug(memory_usage());
        }
        root = cr_->rank();
    }
    else
    {
        root = cr_->superior();
    }
    /* Broadcasting Force Field Data from Middlemen to Helper nodes */
    if (cr_->isParallelCalc())
    {
        pd_.sendToHelpers(cr_, root);
    }
    if (msghandler)
    {
        msghandler->write(gmx::formatString("There are %d atom types in the input file %s.\n\n",
                                            static_cast<int>(pd_.getNatypes()), pd_fn));
    }
}

void StaticIndividualInfo::updateForceField(MsgHandler                *msghandler,
                                            const std::set<int>       &changed,
                                            const std::vector<double> &bases)
{
    static const size_t timer = Timings::instance().index("Force field update");
    const ScopedTimer   scoped(timer);
    if (bases.empty())
    {
        return;
    }
    if (bases.size() != optIndex().size())
    {
        msghandler->msg(ACTStatus::Error,
                        gmx::formatString("Number of parameters to update in forcefield (%zu) does not match the known number of parameters (%zu)",
                                          bases.size(),
                                          optIndex().size()));
    }
    std::set<int> mychanged = changed;
    if (mychanged.empty())
    {
        for(size_t i = 0; i < optIndex().size(); i++)
        {
            mychanged.insert(i);
        }
    }
    for(int n : mychanged)
    {
        auto p = optIndex_[n].forceFieldParameter();
        if (!p)
        {
            optIndex_[n].findForceFieldParameter(&pd_);
        }
        p = optIndex_[n].forceFieldParameter();
        if (p)
        {
            auto iType = optIndex_[n].iType();
            if (msghandler->debug())
            {
                msghandler->writeDebug(gmx::formatString("Updating %s parameter %d %s %s (set size %lu) to %g, was %g\n",
                                                         interactionTypeToString(iType).c_str(), n,
                                                         optIndex_[n].parameterType().c_str(),
                                                         optIndex_[n].parameterName().c_str(),
                                                         mychanged.size(), bases[n],
                                                         p->value()));
            }
            p->setValue(bases[n]);
            p->setUpdated(true);
            //! \todo fix the uncertainty
            // p->setUncertainty(psigma_[n]);
        }
    }
    // The polarizabilities or shell charges that follow from a fixed
    // force constant of the shells, see generateShellParameters
    const auto shells = generateShellParameters(&pd_);
    // Keep track of what may have changed, such that only what depends on
    // it has to be computed again. Particle type parameters may be used
    // anywhere, like the charge of a shell.
    nUpdate_ += 1;
    std::set<InteractionType> types;
    bool                      all = shells.charge;
    if (shells.alpha)
    {
        types.insert(InteractionType::POLARIZATION);
    }
    makeIdentifierIndex();
    for(int n : mychanged)
    {
        if (!optIndex_[n].particleType().empty())
        {
            all = true;
        }
        types.insert(optIndex_[n].iType());
        if (optIdentifier_[n] >= 0)
        {
            identifierUpdate_[optIdentifier_[n]] = nUpdate_;
        }
    }
    // Interaction types that the charges do not depend on, unless shells
    // are relaxed in the field of all interactions.
    static const std::set<InteractionType> noCharge = {
        InteractionType::BONDS, InteractionType::ANGLES, InteractionType::LINEAR_ANGLES,
        InteractionType::PROPER_DIHEDRALS, InteractionType::IMPROPER_DIHEDRALS,
        InteractionType::VDW, InteractionType::VDWCORRECTION, InteractionType::INDUCTIONCORRECTION
    };
    bool charges = all || pd_.polarizable();
    for(auto itype : types)
    {
        typeUpdate_[itype] = nUpdate_;
        charges            = charges || noCharge.count(itype) == 0;
    }
    if (all)
    {
        allUpdate_ = nUpdate_;
    }
    if (charges)
    {
        chargeUpdate_ = nUpdate_;
    }
    // Only the pair parameters of the particle types of which parameters
    // were updated are generated again.
    generateDependentParameter(msghandler, &pd_, false, all ? nullptr : &types);
    for(int n : mychanged)
    {
        optIndex_[n].forceFieldParameter()->setUpdated(false);
    }
}

bool StaticIndividualInfo::identifiedParameters(InteractionType itype)
{
    // Not the non-bonded types and the polarization, of which parameters
    // are generated, nor the virtual sites, of which the positions change
    static const std::set<InteractionType> identified = {
        InteractionType::BONDS, InteractionType::ANGLES, InteractionType::LINEAR_ANGLES,
        InteractionType::PROPER_DIHEDRALS, InteractionType::IMPROPER_DIHEDRALS
    };
    return identified.count(itype) > 0;
}

void StaticIndividualInfo::makeIdentifierIndex()
{
    if (optIdentifier_.size() == optIndex_.size())
    {
        return;
    }
    identifierIndex_.clear();
    optIdentifier_.assign(optIndex_.size(), -1);
    for(size_t n = 0; n < optIndex_.size(); n++)
    {
        const auto &oi = optIndex_[n];
        if (oi.particleType().empty() && identifiedParameters(oi.iType()))
        {
            const auto key   = std::make_pair(oi.iType(), oi.id());
            const int  index = static_cast<int>(identifierIndex_.size());
            optIdentifier_[n] = identifierIndex_.insert({ key, index }).first->second;
        }
    }
    identifierUpdate_.assign(identifierIndex_.size(), 0);
}

int StaticIndividualInfo::identifierIndex(InteractionType itype, const Identifier &id)
{
    makeIdentifierIndex();
    const auto ii = identifierIndex_.find(std::make_pair(itype, id));
    return identifierIndex_.end() == ii ? -1 : ii->second;
}

void StaticIndividualInfo::saveState(bool updateCheckSum)
{
    saveState(updateCheckSum, outputFile_);
}

void StaticIndividualInfo::saveState(bool updateCheckSum, const std::string &fname)
{
    pd_.updateTimeStamp();
    if (updateCheckSum)
    {
        pd_.updateCheckSum();
    }
    if (!fname.empty())
    {
        writeForceField(fname, &pd_, false);
    }
}

/* * * * * * * * * * * * * * * * * * * * * *
* END: ForceField stuff                       *
* * * * * * * * * * * * * * * * * * * * * */

/* * * * * * * * * * * * * * * * * * * * * *
* BEGIN: FittingTarget stuff               *
* * * * * * * * * * * * * * * * * * * * * */

bool StaticIndividualInfo::sumChiSquared(MsgHandler       *msghandler,
                                         bool             parallel,
                                         iMolSelect       ims,
                                         bool             failed)
{
    // Now sum over processors, except the master/middleman!
    if (cr_->isParallelCalc() && parallel)
    {
        // Each process takes part, also the ones that failed
        double nfailed = failed ? 1 : 0;
        cr_->sumd_helpers(1, &nfailed);
        failed = nfailed > 0;
        for (auto &ft : targets_[ims])
        {
            double chi2 = ft.second.chiSquared();
            double tw   = ft.second.totalWeight();
            if (tw > 0 && msghandler->debug())
            {
                msghandler->writeDebug(gmx::formatString("node %d %s before sum chi2 %g tw %g weighted %g\n",
                                                         cr_->rank(), rmsName(ft.first), chi2, tw, ft.second.chiSquaredWeighted()));
            }
            cr_->sumd_helpers(1, &chi2);
            ft.second.setChiSquared(chi2);
            cr_->sumd_helpers(1, &tw);
            ft.second.setTotalWeight(tw);
            if (tw > 0 && msghandler->debug())
            {
                msghandler->writeDebug(gmx::formatString("node %d %s after sum chi2 %g tw %g weighted %g\n",
                                                         cr_->rank(), rmsName(ft.first), chi2, tw, ft.second.chiSquaredWeighted()));
            }
        }
    }
    const auto myft = targets_.find(ims);
    if (myft != targets_.end())
    {
        const auto etot = myft->second.find(eRMS::TOT);
        GMX_RELEASE_ASSERT(etot != myft->second.end(),
                           gmx::formatString("Cannot find etot for %s",
                                             iMolSelectName(ims).c_str()).c_str());
        etot->second.reset();
        const auto tc = targets_.find(ims);
        if (tc != targets_.end())
        {
            for (const auto &ft : tc->second)
            {
                if (ft.first != eRMS::TOT)
                { 
                    etot->second.increase(1.0, ft.second.chiSquaredWeighted());
                }
            }
        }
        // Weighting is already included.
        etot->second.setTotalWeight(1);
        // A failed evaluation, or one that is not finite, is rejected. A
        // target that is not a number makes the total not a number.
        if (failed || !std::isfinite(etot->second.chiSquared()))
        {
            failed = true;
            etot->second.setChiSquared(std::numeric_limits<double>::infinity());
        }
        if (msghandler->debug())
        {
            msghandler->writeDebug(gmx::formatString("node %d %s after sum chi2 %g tw %g\n", cr_->rank(), rmsName(eRMS::TOT),
                                                     etot->second.chiSquared(), etot->second.totalWeight()));
        }
    }
    return failed;
}

void StaticIndividualInfo::resetChiSquared(iMolSelect ims)
{
    const auto fts = targets_.find(ims);
    if (fts != targets_.end())
    {
        for (auto &ft : fts->second)
        {
            ft.second.reset();
        }
    }
}

void StaticIndividualInfo::fillFittingTargets(iMolSelect ims)
{
    std::map<eRMS, FittingTarget> ft;
    for ( auto &rms : geteRMSNames() )
    {
        FittingTarget    fft(rms.first, ims);
        ft.insert(std::pair<eRMS, FittingTarget>(rms.first, std::move(fft)));
    }
    targets_.insert(std::pair<iMolSelect, std::map<eRMS, FittingTarget>>(ims, std::move(ft)));
    auto etot = target(ims, eRMS::TOT);
    GMX_RELEASE_ASSERT(etot != nullptr, "Could not find etot");
    etot->setWeight(1);
}

void StaticIndividualInfo::propagateWeightFittingTargets()
{
    for(auto &ims : iMolSelectNames())
    {
        if (ims.first != iMolSelect::Train)
        {
            auto ft = fittingTargets(ims.first);
            if (ft != nullptr)
            {
                for(auto &rms : geteRMSNames())
                {
                    auto w = target(iMolSelect::Train, rms.first)->weight();
                    target(ims.first, rms.first)->setWeight(w);
                }
            }
        }
    }
}

/* * * * * * * * * * * * * * * * * * * * * *
* END: FittingTarget stuff                 *
* * * * * * * * * * * * * * * * * * * * * */

/* * * * * * * * * * * * * * * * * * * * * *
* BEGIN: Weighted temperature stuff        *
* * * * * * * * * * * * * * * * * * * * * */

std::vector<double> temperatureWeights(const std::vector<int> &ntrain,
                                       bool                    tempWeight)
{
    std::vector<double> weights(ntrain.size(), 1.0);
    if (tempWeight && !ntrain.empty())
    {
        const int nmax = *std::max_element(ntrain.begin(), ntrain.end());
        for (size_t j = 0; j < ntrain.size(); j++)
        {
            GMX_RELEASE_ASSERT(ntrain[j] > 0, "ntrain should be > 0 for all parameters");
            // The parameter with most copies has the temperature of
            // the simulation, the ones with fewer copies a lower one.
            weights[j] = std::sqrt((1.0*ntrain[j])/nmax);
        }
    }
    return weights;
}

void StaticIndividualInfo::computeWeightedTemperature(const bool tempWeight)
{
    weightedTemperature_ = temperatureWeights(ntrain_, tempWeight);
}

/* * * * * * * * * * * * * * * * * * * * * *
* END: Weighted temperature stuff        *
* * * * * * * * * * * * * * * * * * * * * */

void StaticIndividualInfo::generateOptimizationIndex(MsgHandler                *msghandler,
                                                     const MolGen              *mg,
                                                     const CommunicationRecord *cr)
{
    if (!cr->isHelper())
    {
        for(auto &fs : pd_.forcesConst())
        {
            if (mg->optimize(fs.first))
            {
                // Loop over "normal" parameters
                for(auto &fpl : fs.second.parametersConst())
                {
                    for(auto &param : fpl.second)
                    {
                        const std::string pf2 = interactionTypeToString(fs.first) + ":" + param.first;
                        if (mg->fit(param.first) || mg->fit(pf2))
                        {
                            if (param.second.isMutable() && param.second.ntrain() >= mg->mindata() &&
                                !mg->redundant(fs.first, fpl.first, param.first))
                            {
                                optIndex_.emplace_back(fs.first, fpl.first, param.first);
                            }
                            else if (msghandler && msghandler->debug())
                            {
                                msghandler->writeDebug(gmx::formatString("WARNING: Not enough data (%d/%d) to train %s-%s (mut %s)\n",
                                                                         param.second.ntrain(), mg->mindata(),
                                                                         fpl.first.id().c_str(), param.first.c_str(),
                                                                         mutabilityName(param.second.mutability()).c_str()));
                            }
                        }
                    }
                }
                // Now check combination rules
                const std::string exponent("exponent");
                for(const auto &crule : fs.second.combinationRules())
                {
                    if (fs.second.combinationRuleConst(crule.first).ffplConst().mutability() == Mutability::Bounded)
                    {
                        // Check both just exponent and interactionType specific version, in case
                        // only the exponent of VANDERWAALS is to be trained but not others.
                        const std::string pf2 = interactionTypeToString(fs.first) + ":" + exponent;
                        if (mg->fit(exponent) || mg->fit(pf2))
                        {
                            optIndex_.emplace_back(fs.first, crule.first, exponent);
                        }
                    }
                }

            }
        }
        for(auto &pt : pd_.particleTypesConst())
        {
            for(auto &p : pt.second.parametersConst())
            {
                if (p.second.isMutable() && mg->fit(p.first) && p.second.ntrain() > 0)
                {
                    optIndex_.emplace_back(pt.second.id().id(), p.first);
                }
            }
        }
        auto tw = msghandler ? msghandler->tw() : nullptr;
        if (tw)
        {
            tw->writeStringFormatted("There are %zu parameters to train.\n", optIndex_.size());
            tw->writeStringFormatted("Identifier             Parameter     Minimum     Maximum     Initial\n");
            auto fcs = pd_.forcesConst();
            for(auto &i : optIndex_)
            {
                const auto ff = fcs.find(i.iType());
                if (fcs.end() != ff)
                {
                    auto pp = ff->second.parametersConst();
                    const auto gg = pp.find(i.id());
                    if (pp.end() != gg)
                    {
                        const auto &fs = gg->second.find(i.parameterType());
                        if (gg->second.end() != fs)
                        {
                            tw->writeStringFormatted("%-20s %11s  %10g  %10g  %10g\n",
                                                     i.id().id().c_str(), i.parameterType().c_str(),
                                                     fs->second.minimum(), fs->second.maximum(),
                                                     fs->second.value());
                        }
                        else
                        {
                            GMX_THROW(gmx::InternalError(gmx::formatString("Cannot find %s in parameters",
                                                                           i.id().id().c_str())));
                        }
                    }
                    else
                    {
                        if (ff->second.combinationRuleExists(i.id().id()))
                        {
                            auto &fs = ff->second.combinationRuleConst(i.id().id()).ffplConst();
                            tw->writeStringFormatted("%-20s %11s  %10g  %10g  %10g\n",
                                                     i.id().id().c_str(), i.parameterType().c_str(),
                                                     fs.minimum(), fs.maximum(), fs.value());
                        }
                        else
                        {
                            GMX_THROW(gmx::InternalError(gmx::formatString("Cannot find %s in parameters",
                                                                           i.id().id().c_str())));
                        }
                    }
                }
                else if (InteractionType::CHARGE == i.iType())
                {
                    auto pt = pd_.findParticleType(i.particleType());
                    if (!pt->hasParameter(i.parameterType()))
                    {
                        GMX_THROW(gmx::InvalidInputError(gmx::formatString("No such parameter type '%s' for particle '%s'", i.parameterType().c_str(), i.particleType().c_str()).c_str()));
                    }
                    else
                    {
                        auto &pp = pt->parameterConst(i.parameterType());
                        tw->writeStringFormatted("%-15s %11s  %10g  %10g\n",
                                                 i.particleType().c_str(), i.parameterType().c_str(),
                                                 pp.minimum(), pp.maximum());
                    }
                }
                else
                {
                    GMX_THROW(gmx::InternalError(gmx::formatString("Incomprehensible parameter '%s' to train", i.name().c_str()).c_str()));
                }
            }
        }
        // Now send the data over to my helpers
        for(const int dst : cr->helpers())
        {
            cr->send(dst, static_cast<int>(optIndex_.size()));
            for(size_t i = 0; i < optIndex_.size(); i++)
            {
                optIndex_[i].send(cr, dst);
            }
        }
    }
    else
    {
        // Receive the data from my superior
        int src = cr->superior();
        GMX_RELEASE_ASSERT(src >= 0, "No superior");
        int nopt;
        cr->recv(src, &nopt);
        optIndex_.resize(nopt);
        for(int i = 0; i < nopt; i++)
        {
            optIndex_[i].receive(cr, src);
        }
    }
}

/* * * * * * * * * * * * * * * * * * * * * *
* END: OptimizationIndex stuff             *
* * * * * * * * * * * * * * * * * * * * * */

/* * * * * * * * * * * * * * * * * * * * * *
* BEGIN: Vector stuff                      *
* * * * * * * * * * * * * * * * * * * * * */

void StaticIndividualInfo::updateStepSize(size_t index,
                                          double fc)
{
    // TODO: Implement
    GMX_RELEASE_ASSERT(index < stepSize_.size(), "Index out of range");
    GMX_RELEASE_ASSERT(fc > 0.0, "Force constant not positive");
}

void StaticIndividualInfo::fillVectors(unsigned int mindata,
                                       double       step)
{
    if (cr_->isMasterOrMiddleMan())
    {
        for(auto &optIndex : optIndex_)
        {
            auto                iType = optIndex.iType();
            ForceFieldParameter p;
            if (iType == InteractionType::CHARGE)
            {
                if (pd_.hasParticleType(optIndex.particleType()))
                {
                    p = pd_.findParticleType(optIndex.particleType())->parameterConst(optIndex.parameterType());
                }
            }
            else if (pd_.interactionPresent(iType))
            {
                const auto fs = pd_.findForcesConst(iType);
                // First look in force parameters
                if (fs.parameterExists(optIndex.id()))
                {
                    p = fs.findParameterTypeConst(optIndex.id(), optIndex.parameterType());
                }
                else
                {
                    // Look in combination rules
                    if (fs.combinationRuleExists(optIndex.id().id()))
                    {
                        const auto pcr = fs.combinationRuleConst(optIndex.id().id());
                        p = pcr.ffplConst();
                    }
                }
            }
            if (p.ntrain() >= mindata)
            {
                defaultParam_.push_back(p.value());
                paramNames_.push_back(optIndex.name());
                paramNamesWOClass_.push_back(
                                             optIndex.name().substr(0, optIndex.name().rfind(" "))
                                             );
                mutability_.push_back(p.mutability());
                lowerBound_.push_back(p.minimum());
                upperBound_.push_back(p.maximum());
                stepSize_.push_back(step*(p.maximum()-p.minimum()));
                ntrain_.push_back(p.ntrain());
            }
        }
        for(int dest : cr_->helpers())
        {
            cr_->send(dest, defaultParam_);
            cr_->send(dest, lowerBound_);
            cr_->send(dest, upperBound_);
            cr_->send(dest, static_cast<int>(paramNames_.size()));
            for(size_t i = 0; i < paramNames_.size(); i++)
            {
                cr_->send(dest, paramNames_[i]);
                cr_->send(dest, paramNamesWOClass_[i]);
                cr_->send(dest, ntrain_[i]);
                const std::string mutab = mutabilityName(mutability_[i]);
                cr_->send(dest, mutab);
            }
        }
    }
    else
    {
        int src = cr_->superior();
        cr_->recv(src, &defaultParam_);
        cr_->recv(src, &lowerBound_);
        cr_->recv(src, &upperBound_);
        int nparam;
        cr_->recv(src, &nparam);
        for(int i = 0; i < nparam; i++)
        {
            std::string paramName, paramNameWOClass, mutab;
            cr_->recv(src, &paramName);
            cr_->recv(src, &paramNameWOClass);
            paramNames_.push_back(paramName);
            paramNamesWOClass_.push_back(paramNameWOClass);
            int nt;
            cr_->recv(src, &nt);
            ntrain_.push_back(nt);
            cr_->recv(src, &mutab);
            Mutability mmm;
            if (nameToMutability(mutab, &mmm))
            {
                mutability_.push_back(mmm);
            }
            else
            {
                GMX_THROW(gmx::InternalError(gmx::formatString("Received unintelligable string %s instead of a mutability", mutab.c_str()).c_str()));
            }
        }
    }
}

/* * * * * * * * * * * * * * * * * * * * * *
* END: Vector stuff                        *
* * * * * * * * * * * * * * * * * * * * * */

/* * * * * * * * * * * * * * * * * * * * * *
* BEGIN: ParamClassIndex stuff             *
* * * * * * * * * * * * * * * * * * * * * */

void StaticIndividualInfo::assignParamClassIndex()
{
    size_t notFound = ~0;
    paramClassIndex_.resize(paramNames_.size(), notFound);

    for (size_t i = 0; i < paramClass_.size(); i++)
    {
        for (size_t j = 0; j < paramNames_.size(); j++)
        {
            const auto tokenizedName = gmx::splitDelimitedString(paramNames_[j], ' ');
            if (tokenizedName[1] == paramClass_[i])
            {
                paramClassIndex_[j] = i;
            }
            else
            {
                const auto pclass = gmx::splitDelimitedString(paramClass_[i], ':');
                if (pclass.size() == 2)
                {
                    // We found a paramclass with interactiontype prepended.
                    if (tokenizedName[1] == pclass[1])
                    {
                        paramClassIndex_[j] = i;
                    }
                }
            }
        }
    }

    // Now check for params which were not assigned a class and generate an error
    for (size_t i = 0; i < paramClassIndex_.size(); i++)
    {
        if (paramClassIndex_[i] == notFound)
        {
            GMX_THROW(gmx::InvalidInputError(gmx::formatString("Parameter class %zu/%zu, paramName '%s'  was not found. There are %zu paramClass_ entries.",
                                                               i, paramClassIndex_.size(),
                                                               paramNames_[i].c_str(),
                                                               paramClass_.size())));
        }
    }
}

/* * * * * * * * * * * * * * * * * * * * * *
* END: ParamClassIndex stuff               *
* * * * * * * * * * * * * * * * * * * * * */

/* * * * * * * * * * * * * * * * * * * * * *
* BEGIN: File stuff                        *
* * * * * * * * * * * * * * * * * * * * * */

void StaticIndividualInfo::setOutputFiles(const char                     *xvgconv,
                                          const std::vector<std::string> &paramClass,
                                          const char                     *xvgepot)
{
    xvgconv_.assign(xvgconv);
    paramClass_ = paramClass;
    xvgepot_.assign(xvgepot);
}

void StaticIndividualInfo::makeIndividualDir()
{
    if (!prefix_.empty())
    {
        (void) std::filesystem::create_directory(prefix_);
    }
}

/* * * * * * * * * * * * * * * * * * * * * *
* END: File stuff                          *
* * * * * * * * * * * * * * * * * * * * * */

/* * * * * * * * * * * * * * * * * * * * * *
* BEGIN: Getters and setters               *
* * * * * * * * * * * * * * * * * * * * * */

double StaticIndividualInfo::getParamSpaceVolume(const bool logScale) const
{
    double aggregate = 0;
    for (size_t i = 0; i < nParam(); i++)
    {
        aggregate += std::log(upperBound_[i] - lowerBound_[i]);
    }
    return logScale ? aggregate : std::exp(aggregate);
}

/* * * * * * * * * * * * * * * * * * * * * *
* END: Getters and setters                 *
* * * * * * * * * * * * * * * * * * * * * */

} //namespace alexandria
