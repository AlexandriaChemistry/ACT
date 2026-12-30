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
 */

#include <algorithm>
#include <cstddef>
#include <cstdio>
#include <map>
#include <set>
#include <string>
#include <utility>
#include <vector>

#include "act/alexandria/molselect.h"
#include "act/alexandria/redundancy_input.h"
#include "act/alexandria/train_utility.h"
#include "act/basics/chargemodel.h"
#include "act/basics/dataset.h"
#include "act/basics/identifier.h"
#include "act/basics/interactiontype.h"
#include "act/basics/msg_handler.h"
#include "act/basics/mutability.h"
#include "act/forcefield/forcefield.h"
#include "act/forcefield/forcefield_parameterlist.h"
#include "act/forcefield/forcefield_xml.h"
#include "act/forcefield/particletype.h"
#include "act/forcefield/potential.h"
#include "act/forces/forcecomputer.h"
#include "act/import/chargemap.h"
#include "act/import/compound_reader.h"
#include "act/import/fetch_charges.h"
#include "act/molprop/molprop.h"
#include "act/molprop/molprop_util.h"
#include "act/molprop/molprop_xml.h"
#include "act/molprop/molpropobservable.h"
#include "act/topology/actmol.h"
#include "act/topology/actmol_low.h"
#include "act/utility/communicationrecord.h"
#include "act/utility/memory_check.h"
#include "gromacs/commandline/filenm.h"
#include "gromacs/commandline/pargs.h"
#include "gromacs/fileio/filetypes.h"
#include "gromacs/math/functions.h"
#include "gromacs/math/vectypes.h"
#include "gromacs/utility/basedefinitions.h"
#include "gromacs/utility/exceptions.h"
#include "gromacs/utility/gmxassert.h"
#include "gromacs/utility/gmxmpi.h"
#include "gromacs/utility/stringutil.h"
#include "molgen.h"

namespace alexandria
{

//! \brief Map eRMS enum to string
std::map<eRMS, const char *> ermsNames = {
    { eRMS::BOUNDS,     "BOUNDS"     },
    { eRMS::MU,         "MU"         },
    { eRMS::QUAD,       "QUAD"       },
    { eRMS::OCT,        "OCT"        },
    { eRMS::HEXADEC,    "HEXADEC"    },
    { eRMS::FREQUENCY,  "FREQUENCY"  },
    { eRMS::INTENSITY,  "INTENSITY"  },
    { eRMS::ESP,        "ESP"        },
    { eRMS::EPOT,       "EPOT"       },
    { eRMS::Interaction,"Interaction"},
    { eRMS::Electrostatics, "Electrostatics" },
    { eRMS::Exchange,   "Exchange"   },
    { eRMS::Dispersion, "Dispersion" },
    { eRMS::Induction,  "Induction"  },
    { eRMS::AllElec,    "AllElec"    },
    { eRMS::ExchInd,    "ExchInd"    },
    { eRMS::Vdw,        "Vdw"        },
    { eRMS::DeltaHF,    "DeltaHF"    },
    { eRMS::Force2,     "Force2"     },
    { eRMS::Polar,      "Polar"      },
    { eRMS::TOT,        "TOT"        }
};

const std::map<eRMS, const char *> &geteRMSNames()
{
    return ermsNames;
}

const char *rmsName(eRMS e)
{
  return ermsNames[e];
}

std::string FittingTarget::info() const
{
    std::string out;
    if (chiSquared_ > 0 && totalWeight_ > 0)
    {
        out = gmx::formatString("%-15s  %12.3f  TW: %10g  fc: %10g  weighted: %10g  %s\n",
                                rmsName(erms_), chiSquared_, totalWeight_,
                                weight_, chiSquaredWeighted(),
                                iMolSelectName(ims_).c_str());
    }
    return out;
}

MolGen::MolGen(const CommunicationRecord *cr)
{
    cr_ = cr;
}

void MolGen::addFilenames(std::vector<t_filenm> *filenms)
{
    filenms->push_back({ efXML, "-mp",      "allmols", ffREAD   });
}

void MolGen::addOptions(std::vector<t_pargs>          *pargs,
                        std::map<eRMS, FittingTarget> *targets)
{
    std::vector<t_pargs> pa_general =
    {
        { "-mindata", FALSE, etINT, {&mindata_},
          "Minimum number of data points to optimize force field parameters" },
        { "-qsymm",  FALSE, etBOOL, {&qsymm_},
          "Symmetrize the charges on symmetric groups, e.g. CH3, NH2. The list of groups to symmetrize is specified in the force field file." },
        { "-qcompound", FALSE, etBOOL, {&compoundCharges_},
          "Generate the charges of each compound once for each set of parameters, from one structure of the compound, and use them in all molecules with that compound, for instance in all dimers. The structure is that of the monomer in the [TT]-charges[tt] file, or else that of a monomer in the [TT]-mp[tt] file, or else that of the compound in the first molecule it is in. Without this flag the charges of each molecule are generated from its own structure, or are fixed if [TT]-charges[tt] is given." },
        { "-lb",  FALSE, etBOOL, {&loadBalance_},
          "Try to divide the computational load evenly over helpers." },
        { "-fit", FALSE, etSTR, {&fitString_},
          "Quoted list of parameters to fit,  e.g. 'alpha zeta'. The charges and widths of the second charges of particles, chargeVS and zetaVS, are fitted with charge and zeta, or on their own." },
        { "-fc_bound",    FALSE, etREAL, {targets->find(eRMS::BOUNDS)->second.weightPtr()},
          "Force constant in the penalty function for going outside the borders given with the fitting options. In particular this parameter penalizes 'unchemical' charges as determined by the bounds set in the force field file. This is applied to charges that are determined using the Alexandria Charge Model only." },
        { "-fc_epot",    FALSE, etREAL, {targets->find(eRMS::EPOT)->second.weightPtr()},
          "Force constant in the penalty function for the deviation of the potential energy of the compound from the reference." },
        { "-fc_inter",    FALSE, etREAL, {targets->find(eRMS::Interaction)->second.weightPtr()},
          "Force constant in the penalty function for the deviation of interaction energies of multimers from the reference." },
        { "-fc_elec",    FALSE, etREAL, {targets->find(eRMS::Electrostatics)->second.weightPtr()},
          "Force constant in the penalty function for the deviation of the electrostatic component of the interaction energies of multimers from the reference." },
        { "-fc_allelec",    FALSE, etREAL, {targets->find(eRMS::AllElec)->second.weightPtr()},
          "Force constant in the penalty function for the deviation of the sum of all energy components involving electrostatics, that is Coulomb, Induction, InductionCorrection, of the sum of SAPT energy terms Electrostatics and Induction for multimers from the reference." },
        { "-fc_exchind",   FALSE, etREAL, {targets->find(eRMS::ExchInd)->second.weightPtr()},
          "Force constant in the penalty function for the deviation of the sum of the exchange energy and the components involving induction, that is Exchange, Induction and InductionCorrection, of the sum of SAPT energy terms Exchange and Induction for multimers from the reference." },
        { "-fc_vdw",   FALSE, etREAL, {targets->find(eRMS::Vdw)->second.weightPtr()},
          "Force constant in the penalty function for the deviation of the van der Waals energy, the sum of the Exchange and Dispersion components, of the sum of SAPT energy terms Exchange and Dispersion for multimers from the reference. For potentials that describe both with the same parameters, such as Buffered 14-7, Wang-Buckingham or Generalized Buckingham." },
        { "-fc_disp",    FALSE, etREAL, {targets->find(eRMS::Dispersion)->second.weightPtr()},
          "Force constant in the penalty function for the deviation of the dispersion component of the interaction energies of multimers from the reference." },
        { "-fc_exch",    FALSE, etREAL, {targets->find(eRMS::Exchange)->second.weightPtr()},
          "Force constant in the penalty function for the deviation of the exchange component of the interaction energies of multimers from the reference." },
        { "-fc_induc",    FALSE, etREAL, {targets->find(eRMS::Induction)->second.weightPtr()},
          "Force constant in the penalty function for the deviation of the induction component of the interaction energies of multimers from the reference." },
        { "-fc_deltahf",  FALSE, etREAL, {targets->find(eRMS::DeltaHF)->second.weightPtr()},
          "Force constant in the penalty function for the deviation of the DeltaHF term that is part of the SAPT induction energy from the reference. If this option is not present, but the DeltaHF term from SAPT is present in the data, this will be added to the second order induction, which means force field parameters related to induction will be trained on the total induction." },
        { "-fc_force",  FALSE, etREAL, {targets->find(eRMS::Force2)->second.weightPtr()},
          "Force constant in the penalty function for the magnitude of the squared force on the atoms. For optimized structures the force on the atoms should be zero." },
        { "-fc_freq",  FALSE, etREAL, {targets->find(eRMS::FREQUENCY)->second.weightPtr()},
          "Force constant in the penalty function for the deviation of the vibrational frequencies from the reference." },
        { "-fc_inten",  FALSE, etREAL, {targets->find(eRMS::INTENSITY)->second.weightPtr()},
          "Force constant in the penalty function for the deviation of the infrared spectrum intensities, in km/mol, from the reference." },
        { "-fc_mu",    FALSE, etREAL, {targets->find(eRMS::MU)->second.weightPtr()},
          "Force constant in the penalty function for the deviation of the magnitude of the dipole components from the reference." },
        { "-fc_quad",  FALSE, etREAL, {targets->find(eRMS::QUAD)->second.weightPtr()},
          "Force constant in the penalty function for the deviation of the magnitude of the quadrupole components from the reference." },
        { "-fc_oct",  FALSE, etREAL, {targets->find(eRMS::OCT)->second.weightPtr()},
          "Force constant in the penalty function for the deviation of the magnitude of the octupole components from the reference." },
        { "-fc_hexadec",  FALSE, etREAL, {targets->find(eRMS::HEXADEC)->second.weightPtr()},
          "Force constant in the penalty function for the deviation of the magnitude of the hexadecapole components from the reference." },
        { "-fc_esp",   FALSE, etREAL, {targets->find(eRMS::ESP)->second.weightPtr()},
          "Force constant in the penalty function for the deviation of the magnitude of the electrostatic potential from the reference." },
        { "-fc_polar",  FALSE, etREAL, {targets->find(eRMS::Polar)->second.weightPtr()},
          "Force constant in the penalty function for deviation of the six independent components of the molecular polarizability tensor from the reference." },
        { "-ener_boltz_temp", FALSE, etREAL, { &ener_boltz_temp_},
          "Apply Boltzmann weighting of energies when using either the [TT]-fc_epot[tt] or [TT]-fc_einter[tt] flags. The weight will be determined from the difference in reference energy at the given data point and in the minimum. " },
        { "-maxpot", FALSE, etINT, { &maxpot_},
          "Fraction of ESP points to use when training on it. Number given in percent." },
        { "-watoms", FALSE, etREAL, { &watoms_},
          "Weight for the potential on the atoms in training on ESP. Should be 0 in most cases, except possibly when using Slater distributions." },
        { "-redundancy", FALSE, etENUM, { redundancy_ },
          "What to do with trained parameters that act only in a combination with others for the training set, see the manual: auto leaves out those that no trained observable depends on, such as the constants of bonded energies when no absolute energy is trained, and lists the other redundant ones, fix leaves out one parameter of each redundant combination as well, report only lists them." }
    };
    doAddOptions(pargs, pa_general.size(), pa_general.data());
}

bool MolGen::hasMolPropObservable(MolPropObservable mpo) const
{
    bool hasMPO = false;
    for(const auto &am : actmol_)
    {
        hasMPO = hasMPO || am.hasMolPropObservable(mpo);
    }
    return hasMPO;
}

bool MolGen::checkOptions(MsgHandler                *msghandler,
                          const ForceField          *pd,
                          ChargeGenerationAlgorithm  alg,
                          bool                       fixedCharges)
{
    // Names that the force field has no parameter for. A misspelled name,
    // or that of another potential, such as kb for a bond that has De,
    // would otherwise leave parameters untrained without the user noticing.
    std::vector<std::string> unknown;
    for(auto toFit = fit_.begin(); toFit != fit_.end(); )
    {
        InteractionType itype;
        if (!pd->typeToInteractionType(toFit->first, &itype))
        {
            unknown.push_back(toFit->first);
            toFit = fit_.erase(toFit);
        }
        else
        {
            std::set<InteractionType> elec = { InteractionType::ELECTROSTATICS, InteractionType::POLARIZATION,
                                               InteractionType::ELECTRONEGATIVITYEQUALIZATION, InteractionType::BONDCORRECTIONS };
            // The width of the charge distributions is that of the particle types
            bool zeta = (toFit->first == zetaName);
            // With charges copied from a charge file, the parameters of the
            // charge generation have no effect, and the charges would not
            // follow them. Polarizabilities change only the force constants
            // of the shells, not their charges, and can be trained.
            std::set<InteractionType> acm = { InteractionType::ELECTRONEGATIVITYEQUALIZATION,
                                              InteractionType::BONDCORRECTIONS, InteractionType::CHARGE };
            if (alg == ChargeGenerationAlgorithm::ESP && (elec.find(itype) != elec.end() || isVsite(itype) || zeta))
            {
                msghandler->msg(ACTStatus::Warning,
                                gmx::formatString("Cannot train parameter '%s' in conjunction with using the ESP algorithm for charge generation.",
                                                  toFit->first.c_str()));
                toFit = fit_.erase(toFit);
            }
            else if (fixedCharges && (acm.find(itype) != acm.end() || isVsite(itype) || zeta))
            {
                msghandler->msg(ACTStatus::Warning,
                                gmx::formatString("Cannot train parameter '%s' with the charges of a charge file (-charges), since the charges do not change.",
                                                  toFit->first.c_str()));
                toFit = fit_.erase(toFit);
            }
            else
            {
                msghandler->msg(ACTStatus::Verbose,
                                gmx::formatString("Found parameter '%s' to train, interactiontype '%s'",
                                                  toFit->first.c_str(), interactionTypeToString(itype).c_str()));
                toFit++;
            }
        }
    }
    if (unknown.empty())
    {
        return true;
    }
    // What can be trained instead, for each interaction of the force field
    std::string known = "  particle types: charge " + std::string(zetaName);
    for(const auto &fs : pd->forcesConst())
    {
        std::set<std::string> names;
        for(const auto &fp : fs.second.parametersConst())
        {
            for(const auto &param : fp.second)
            {
                names.insert(param.first);
            }
        }
        if (names.empty())
        {
            continue;
        }
        known += gmx::formatString("\n  %s", interactionTypeToString(fs.first).c_str());
        const auto function = potentialToString(fs.second.potential());
        if (!function.empty())
        {
            known += gmx::formatString(" (%s)", function.c_str());
        }
        known += ":";
        for(const auto &name : names)
        {
            known += " " + name;
        }
    }
    std::string names;
    for(const auto &name : unknown)
    {
        names += gmx::formatString(" '%s'", name.c_str());
    }
    msghandler->msg(ACTStatus::Error,
                    gmx::formatString("The force field has no parameter with the name%s%s given to -fit, nothing would be trained for %s. The parameters of this force field are:\n%s",
                                      unknown.size() > 1 ? "s" : "", names.c_str(),
                                      unknown.size() > 1 ? "them" : "it", known.c_str()));
    return false;
}

void MolGen::optionsFinished(MsgHandler *msghandler)
{
    if (nullptr != fitString_)
    {
        for(const auto &toFit : gmx::splitString(fitString_))
        {
            fit_.insert({ toFit, true });
        }
    }
    if (cr_->isMaster())
    {
        printf("There are %d threads/processes and %zu parameter types to optimize.\n", cr_->size(), fit_.size());
    }
    if (msghandler->debug())
    {
        msghandler->writeDebug(gmx::formatString("optionsFinished: mindata = %d \n", mindata_));
    }
}

void MolGen::fillIopt(const ForceField *pd,
                      MsgHandler       *msghandler)
// This is called in the read method, the filled structure is used for the optimize() method
{
    // The second charges and their widths, see ParticleType::chargeVS, are
    // trained with the charges and the widths, if particle types have them
    for(const auto &names : { std::pair<std::string, std::string>{ "charge", chargeVSName },
                              std::pair<std::string, std::string>{ zetaName, zetaVSName } })
    {
        const auto &particleTypes = pd->particleTypesConst();
        bool        haveVS        = std::any_of(particleTypes.begin(), particleTypes.end(),
                                                [&names](const auto &pt)
                                                { return pt.second.hasParameter(names.second); });
        if (fit(names.first) && !fit(names.second) && haveVS)
        {
            fit_.insert({ names.second, true });
            msghandler->msg(ACTStatus::Verbose,
                            gmx::formatString("Parameter %s is trained with %s\n",
                                              names.second.c_str(), names.first.c_str()));
        }
    }
    for(const auto &fit : fit_)
    {
        InteractionType itype;
        if (pd->typeToInteractionType(fit.first, &itype))
        {
            iOpt_.insert({ itype, true });
            msghandler->msg(ACTStatus::Verbose,
                            gmx::formatString("Adding parameter %s to fitting\n", fit.first.c_str()));
        }
        else
        {
            msghandler->msg(ACTStatus::Warning,
                            ACTMessage::MissingFFParameter, fit.first);
        }
    }
}

std::vector<std::string> MolGen::particleParametersToFit() const
{
    std::vector<std::string> names;
    for(const char *name : { "charge", zetaName, chargeVSName, zetaVSName })
    {
        if (fit(name))
        {
            names.emplace_back(name);
        }
    }
    return names;
}

void MolGen::checkDataSufficiency(MsgHandler *msghandler,
                                  ForceField *pd)
// Called in Read method
{
    if (targetSize_.find(iMolSelect::Train) == targetSize_.end())
    {
        return;
    }
    const auto nTrain = [this]()
    {
        return std::count_if(actmol_.begin(), actmol_.end(),
                             [](const ACTMol &m) { return m.datasetType() == iMolSelect::Train; });
    };
    // Removing a compound can take away the support for others, hence
    // repeat until no more compounds are removed.
    size_t nremoved = 0;
    do
    {
        // We check data sufficiency only for the training set
        size_t nmol = nTrain();
        if (msghandler->verbose())
        {
            msghandler->write(gmx::formatString("Will check data sufficiency for %zu training compounds.\n",
                                                nmol));
        }
        /* First set the ntrain values for all forces
         * present that should be optimized to zero.
         */
        for(auto &io : iOpt_)
        {
            if (io.second)
            {
                ForceFieldParameterList *fplist;
                if (pd->interactionPresent(io.first))
                {
                    // Loop over interactions
                    fplist = pd->findForces(io.first);
                    for(auto &force : *(fplist->parameters()))
                    {
                        for(auto &ff : force.second)
                        {
                            if (ff.second.isMutable())
                            {
                                ff.second.setNtrain(0);
                            }
                        }
                    }
                    // Loop over combination rules
                    for(const auto &crule : fplist->combinationRules())
                    {
                        if (fplist->combinationRule(crule.first)->ffplConst().mutability() == Mutability::Bounded)
                        {
                            // Set ntrain to something > 0 at once
                            fplist->combinationRule(crule.first)->ffpl()->setNtrain(1);
                        }
                    }
                }
                else
                {
                    GMX_RELEASE_ASSERT(io.first == InteractionType::CHARGE,
                                       "Death Horror Programming Error.");
                    // Loop over particles to find mutable charges
                    auto pv = pd->particleTypes();
                    for (auto &pt : *pv)
                    {
                        for(const auto &ccc : particleParametersToFit())
                        {
                            if (pt.second.hasParameter(ccc))
                            {
                                auto p = pt.second.parameter(ccc);
                                if (p->isMutable())
                                {
                                    p->setNtrain(0);
                                }
                            }
                        }
                    }
                }
            }
        }
        
        std::vector<InteractionType> atomicItypes = {
            InteractionType::POLARIZATION,
            InteractionType::ELECTROSTATICS,
            InteractionType::ELECTRONEGATIVITYEQUALIZATION,
            InteractionType::CHARGE
        };
        // If we use a combination rule for Van der Waals or QT, it should be
        // treated as an atomic type. If not, it should be a "bond"
        // potential.
        for(const auto itype : { InteractionType::VDW, InteractionType::VDWCORRECTION,
                                 InteractionType::INDUCTIONCORRECTION })
        {
            if (!pd->interactionPresent(itype))
            {
                continue;
            }
            auto forces    = pd->findForces(itype);
            const auto comb_rule = forces->combinationRules();
            if (!comb_rule.empty())
            {
                atomicItypes.push_back(itype);
            }
        }
        // Now loop over molecules and add interactions
        for(auto &mol : actmol_)
        {
            // We can only consider molecules in the training set here
            // since it is only for those that we will update the
            // parameters. That means that if there is no support in the
            // training set for a compound, we can not compute charges
            // or other parameters for the Test or Ignore set either.
            if (mol.datasetType() != iMolSelect::Train ||
                !mol.topology())
            {
                continue;
            }
            auto myatoms = mol.topology()->atoms();
            for(size_t i = 0; i < myatoms.size(); i++)
            {
                for(auto &itype : atomicItypes)
                {
                    if (optimize(itype))
                    {
                        auto atype  = pd->findParticleType(myatoms[i].ffType());
                        if (atype->hasInteractionType(itype))
                        {
                            auto fplist = pd->findForces(itype);
                            const auto subId  = atype->interactionTypeToIdentifier(itype);
                            if (!subId.id().empty())
                            {
                                for(auto &ff : *(fplist->findParameters(subId)))
                                {
                                    if (ff.second.isMutable())
                                    {
                                        ff.second.incrementNtrain();
                                    }
                                }
                            }
                        }
                        else if (itype == InteractionType::CHARGE)
                        {
                            for(const auto &ccc : particleParametersToFit())
                            {
                                if (atype->hasParameter(ccc))
                                {
                                    auto p = atype->parameter(ccc);
                                    if (p->isMutable())
                                    {
                                        p->incrementNtrain();
                                    }
                                }
                            }
                        }
                    }
                }
                for(const auto itype : { InteractionType::VDW, InteractionType::VDWCORRECTION,
                                         InteractionType::INDUCTIONCORRECTION })
                {
                    if (!pd->interactionPresent(itype))
                    {
                        continue;
                    }
                    auto forces    = pd->findForces(itype);
                    const auto comb_rule = forces->combinationRules();
                    if (!comb_rule.empty() && optimize(itype))
                    {
                        // This is a hack to allow fitting of a whole matrix of Van der Waals parameters.
                        for(size_t j = i+1; j < myatoms.size(); j++)
                        {
                            const auto iPType = pd->findParticleType(myatoms[i].ffType())->interactionTypeToIdentifier(itype).id();
                            const auto jPType = pd->findParticleType(myatoms[j].ffType())->interactionTypeToIdentifier(itype).id();
                            const auto vdwId  = Identifier({iPType, jPType}, { 1 }, forces->canSwap());
                            if (!forces->parameterExists(vdwId))
                            {
                                GMX_THROW(gmx::InternalError(gmx::formatString("Unknown pair %s-%s for %s",
                                                                               myatoms[i].ffType().c_str(),
                                                                               myatoms[j].ffType().c_str(),
                                                                               interactionTypeToString(itype).c_str()).c_str()));
                            }
                            for(auto &ff : *(forces->findParameters(vdwId)))
                            {
                                if (ff.second.isMutable())
                                {
                                    ff.second.incrementNtrain();
                                }
                            }
                        }
                    }
                }
            }
            // Now check bonds and bondcorrections
            auto top   = mol.topology();
            auto btype = InteractionType::BONDS;
            if (pd->interactionPresent(btype))
            {
                auto bonds = pd->findForces(btype);
                if (top->hasEntry(btype))
                {
                    for (const auto &topentry : top->entry(btype))
                    {
                        if (optimize(btype))
                        {
                            //! \todo check the loop over multiple ids
                            for(auto &ff : *(bonds->findParameters(topentry->id())))
                            {
                                if (ff.second.isMutable())
                                {
                                    ff.second.incrementNtrain();
                                }
                            }
                        }
                        
                        auto bcctype = InteractionType::BONDCORRECTIONS;
                        if (optimize(bcctype) && pd->interactionPresent(bcctype))
                        {
                            int ai = topentry->atomIndex(0);
                            int aj = topentry->atomIndex(1);
                            auto ztype  = InteractionType::ELECTRONEGATIVITYEQUALIZATION;
                            const auto iPType = pd->findParticleType(myatoms[ai].ffType())->interactionTypeToIdentifier(ztype).id();
                            const auto jPType = pd->findParticleType(myatoms[aj].ffType())->interactionTypeToIdentifier(ztype).id();
                            auto bcc   = pd->findForces(bcctype);
                            auto bccId = Identifier({iPType, jPType}, topentry->bondOrders(), bcc->canSwap());
                            if (!bcc->parameterExists(bccId))
                            {
                                bccId = Identifier({jPType, iPType}, topentry->bondOrders(), bcc->canSwap());
                                if (!bcc->parameterExists(bccId))
                                {
                                    GMX_THROW(gmx::InternalError(gmx::formatString("Unknown bondcorrection %s", bccId.id().c_str()).c_str()));
                                }
                            }
                            for(auto &ff : *(bcc->findParameters(bccId)))
                            {
                                if (ff.second.isMutable())
                                {
                                    ff.second.incrementNtrain();
                                }
                            }
                        }
                    }
                }
            }
            // Now angles and dihedrals
            const std::vector<InteractionType> atypes = {
                InteractionType::ANGLES, InteractionType::LINEAR_ANGLES,
                InteractionType::PROPER_DIHEDRALS,
                InteractionType::IMPROPER_DIHEDRALS,
                InteractionType::VSITE1,
                InteractionType::VSITE2,
                InteractionType::VSITE2FD,
                InteractionType::VSITE3,
                InteractionType::VSITE3S,
                InteractionType::VSITE3FD,
                InteractionType::VSITE3FAD,
                InteractionType::VSITE3OUT,
                InteractionType::VSITE3OUTS,
                InteractionType::VSITE4,
                InteractionType::VSITE4S,
                InteractionType::VSITE4S3
            };
            for (const auto &atype : atypes)
            {
                if (optimize(atype) && pd->interactionPresent(atype))
                {
                    auto angles = pd->findForces(atype);
                    if (top->hasEntry(atype))
                    {
                        for (const auto &topentry : top->entry(atype))
                        {
                            //! \todo check multiple ids
                            if (!angles->parameterExists(topentry->id()))
                            {
                                std::string swapped;
                                if (topentry->id().haveSwapped())
                                {
                                    swapped = topentry->id().swapped();
                                }
                                msghandler->msg(ACTStatus::Warning,
                                                gmx::formatString("Cannot find parameter '%s' CanSwap %s swapped '%s' in parameter list %s CanSwap %s\n",
                                                                  topentry->id().id().c_str(),
                                                                  canSwapToString(topentry->id().canSwap()).c_str(),
                                                                  swapped.c_str(),
                                                                  interactionTypeToString(atype).c_str(),
                                                                  canSwapToString(angles->canSwap()).c_str()));
                                continue;
                            }
                            for (auto &ff : *(angles->findParameters(topentry->id())))
                            {
                                if (msghandler->debug() && isVsite(atype))
                                {
                                    msghandler->msg(ACTStatus::Debug,
                                                    gmx::formatString("Found %s %s",
                                                                      interactionTypeToString(atype).c_str(),
                                                                      topentry->id().id().c_str()));
                                }
                                if (ff.second.isMutable())
                                {
                                    ff.second.incrementNtrain();
                                }
                            }
                        }
                    }
                }
            }
        }
        // Now loop over molecules and remove those without sufficient support
        std::vector<std::string> removeMol;
        for(auto &mol : actmol_)
        {
            // Now we check all molecules, including the Test and Ignore
            // set.
            bool keep = mol.topology() != nullptr;
            if (keep)
            {
                auto myatoms = mol.topology()->atoms();
                for(size_t i = 0; i < myatoms.size(); i++)
                {
                    auto atype = pd->findParticleType(myatoms[i].ffType());
                    for(auto &itype : atomicItypes)
                    {
                        if (optimize(itype))
                        {
                            if (atype->hasInteractionType(itype))
                            {
                                auto fplist = pd->findForces(itype);
                                const auto ztype  = atype->interactionTypeToIdentifier(itype);
                                if (!ztype.id().empty())
                                {
                                    for(auto &force : fplist->findParameterMapConst(ztype))
                                    {
                                        if (force.second.isMutable() &&
                                            force.second.ntrain() < mindata_)
                                        {
                                            if (msghandler->debug())
                                            {
                                                msghandler->msg(ACTStatus::Debug,
                                                                gmx::formatString("No support for %s - %s in %s. Ntrain is %d, should be at least %d.\n",
                                                                                  ztype.id().c_str(),
                                                                                  interactionTypeToString(itype).c_str(),
                                                                                  mol.getMolname().c_str(),
                                                                                  force.second.ntrain(),
                                                                                  mindata_));
                                            }
                                            keep = false;
                                            break;
                                        }
                                    }
                                }
                            }
                            else if (itype == InteractionType::CHARGE)
                            {
                                for(const auto &ccc : particleParametersToFit())
                                {
                                    if (!atype->hasParameter(ccc))
                                    {
                                        continue;
                                    }
                                    auto p = atype->parameter(ccc);
                                    if (p->isMutable() && p->ntrain() < mindata_)
                                    {
                                        if (msghandler->debug())
                                        {
                                            msghandler->msg(ACTStatus::Debug,
                                                            gmx::formatString("No support for %s - %s in %s. Ntrain is %d, should be at least %d.\n",
                                                                              ccc.c_str(),
                                                                              interactionTypeToString(itype).c_str(),
                                                                              mol.getMolname().c_str(),
                                                                              p->ntrain(),
                                                                              mindata_));
                                        }
                                        keep = false;
                                        break;
                                    }
                                }
                                if (!keep)
                                {
                                    break;
                                }
                            }
                        }
                        if (!keep)
                        {
                            break;
                        }
                    }
                    if (!keep)
                    {
                        break;
                    }
                }
            }
            if (!keep)
            {
                removeMol.push_back(mol.getIupac());
            }
        }
        if (msghandler->info() && !removeMol.empty())
        {
            msghandler->msg(ACTStatus::Warning,
                            gmx::formatString("Found %zu molecules without sufficient support, will remove them.\n",
                                              removeMol.size()));
        }
        for(auto &rmol : removeMol)
        {
            const auto moliter = std::find_if(actmol_.begin(), actmol_.end(),
                                              [rmol](ACTMol const &f)
                                              { return (rmol == f.getIupac()); });
            if (moliter == actmol_.end())
            {
                GMX_THROW(gmx::InternalError(gmx::formatString("Cannot find %s in actmol", rmol.c_str()).c_str()));
            }
            msghandler->msg(ACTStatus::Verbose,
                            gmx::formatString("Removing %s from %s set because of lacking support\n",
                                              rmol.c_str(),
                                              iMolSelectName(moliter->datasetType()).c_str()));
            actmol_.erase(moliter);
        }
        nremoved = removeMol.size();
    }
    while (nremoved > 0 && nTrain() > 0);
    countTargetSize();
    msghandler->write(gmx::formatString("There are %zu molecules left to optimize the parameters for.\n",
                                        nTargetSize(iMolSelect::Train)));
}

void MolGen::checkRedundancy(MsgHandler                          *msghandler,
                             const ForceField                    *pd,
                             const std::map<eRMS, FittingTarget> &targets)
{
    excluded_.clear();
    redundancyReport_ = RedundancyReport();
    // The first element is the choice once the options are parsed, the
    // default before that
    const std::string mode(redundancy_[0] ? redundancy_[0] : redundancy_[1]);
    // The helpers get the parameters to train from their middleman
    if (mode == "none" || cr_->isHelper())
    {
        return;
    }
    const auto epot     = targets.find(eRMS::EPOT);
    const bool absolute = targets.end() != epot && epot->second.weight() > 0;
    RedundancyCollector collector;
    for (const auto &mol : actmol_)
    {
        if (mol.datasetType() != iMolSelect::Train || !mol.topology())
        {
            continue;
        }
        bool hasE0 = false;
        for (const auto &exper : mol.experimentConst())
        {
            hasE0 = hasE0 || exper.hasProperty(MolPropObservable::DELTAE0);
        }
        collector.add(*pd, mol, absolute && hasE0);
    }
    RedundancyOptions options;
    // As in StaticIndividualInfo::generateOptimizationIndex
    options.trained = [this, pd](const ParameterKey &key)
    {
        const auto &p = pd->findForcesConst(key.itype).findParameterTypeConst(key.id, key.name);
        return (optimize(key.itype) &&
                (fit(key.name) || fit(interactionTypeToString(key.itype) + ":" + key.name)) &&
                p.isMutable() && p.ntrain() >= mindata_);
    };
    redundancyReport_ = analyseRedundancy(*pd, collector.fragments(), collector.compounds(), options);
    for (const auto &k : redundancyReport_.undetermined)
    {
        if (mode != "report")
        {
            excluded_.insert(k);
        }
    }
    if (mode == "fix")
    {
        for (const auto &d : redundancyReport_.directions)
        {
            excluded_.insert(d.fixed);
        }
    }
    if (cr_->isMaster() && msghandler)
    {
        msghandler->write(gmx::formatString("Redundancy of the trained parameters for %zu training compounds, %zu with a trained absolute energy:\n",
                                            collector.ncompounds(), collector.nabsolute()));
        msghandler->write(redundancyReportToString(redundancyReport_));
        msghandler->write(gmx::formatString("%zu parameters are not trained because of redundancy (-redundancy %s).\n",
                                            excluded_.size(), mode.c_str()));
    }
}

//! \brief Increase warning/error message count
static void incrementImmCount(std::map<ACTMessage, int> *map, ACTMessage imm) // Called in read method
{
    if (map->find(imm) == map->end())
    {
        map->insert({imm, 1});
    }
    else
    {
        map->find(imm)->second++;
    }
}

void MolGen::countTargetSize() // Called in read method
{
    targetSize_.clear();
    for(auto &m : actmol_)
    {
        auto ims = m.datasetType();
        const auto ts  = targetSize_.find(ims);
        if (ts == targetSize_.end())
        {
            targetSize_.insert(std::pair<iMolSelect, size_t>(ims, 1));
        }
        else
        {
            ts->second += 1;
        }
    }
}

//! \brief Estimage computational cost for computing chi2
static double computeCost(const ACTMol                         *actmol,
                          const std::map<eRMS, FittingTarget> &targets)
{
    // Estimate the cost of computing the chi squared for this compound.
    // Since the number of experiments can vary between molecules,
    // so can the cost. We take the cost to be proportional to the number
    // coulomb calculations.
    double w = 1;
    for(auto &myexp : actmol->experimentConst())
    {
        for(const auto &tg: targets)
        {
            switch(tg.first)
            {
            case eRMS::ESP:
                {
                    auto mpo = MolPropObservable::POTENTIAL;
                    if (myexp.hasProperty(mpo))
                    {
                        auto &eee = myexp.propertyConst(mpo);
                        for (size_t k = 0; k < eee.size(); k++)
                        {
                            auto esp = static_cast<const ElectrostaticPotential *>(eee[k].get());
                            w += esp->V().size();
                        }
                    }
                }
                break;
            case eRMS::EPOT:
                // All versus all interactions
                w += gmx::square(myexp.NAtom());
                break;
            case eRMS::Interaction:
            case eRMS::Electrostatics:
            case eRMS::Dispersion:
            case eRMS::Induction:
            case eRMS::DeltaHF:
            case eRMS::Exchange:
            case eRMS::AllElec:
            case eRMS::ExchInd:
            case eRMS::Vdw:
                // All versus all interactions for dimer and monomers separately
                w += 2*gmx::square(myexp.NAtom());
                break;
            case eRMS::Force2:
                // Since we typically do both energy and force, this one is for free
                break;
            case eRMS::Polar:
                // Does 7 energy calculations per polarizability
                w += 7*gmx::square(myexp.NAtom());
                break;
            case eRMS::BOUNDS:
                // Too small to measure
                break;
            case eRMS::MU:
            case eRMS::QUAD:
            case eRMS::OCT:
            case eRMS::HEXADEC:
            case eRMS::FREQUENCY:
            case eRMS::INTENSITY:
            case eRMS::TOT:
                break;
            }
        }
    }
    return w;
}

size_t MolGen::Read(MsgHandler                          *msghandler,
                    const std::vector<t_filenm>         &filenms,
                    ForceField                          *pd,
                    const MolSelect                     &gms,
                    const std::map<eRMS, FittingTarget> &targets,
                    CompoundReader                      *compR,
                    const ForceComputer                 *forceComp,
                    const std::function<void()>         &masterRead)
{
    int                              nwarn    = 0;
    std::map<ACTMessage, int>         imm_count;
    ACTMessage                        imm      = ACTMessage::OK;
    std::vector<alexandria::MolProp> mp;
    if (msghandler)
    {
        msghandler->writeDebug(memory_usage());
    }

    //  Now  we have read the forcefield and spread it to processors
    fillIopt(pd, msghandler);
    /* Reading Molecules from allmols.xml */
    auto molfn = opt2fn("-mp", filenms.size(),filenms.data());
    if (compoundCharges_ && compR->algorithm() != ChargeGenerationAlgorithm::EEM &&
        compR->algorithm() != ChargeGenerationAlgorithm::SQE)
    {
        // The same on all processors, which all know the algorithm
        msghandler->msg(ACTStatus::Warning,
                        gmx::formatString("Ignoring -qcompound, since the charges are not generated with EEM or SQE but with %s.",
                                          chargeGenerationAlgorithmName(compR->algorithm()).c_str()));
        compoundCharges_ = false;
    }
    // The molecules of the compounds for -qcompound, on the master
    std::vector<MolProp> compoundMPs;
    if (cr_->isMaster())
    {
        MolPropRead(msghandler, molfn, &mp);
        // Even if we did not read a file, we have to tell the other processors
        // about it.
        broadcastChargeMap(cr_, compR->chargeMap());

        if (msghandler)
    {
        msghandler->writeDebug(memory_usage());
    }
        for (auto &m : mp)
        {
            m.generateComposition();
        }
        // An inconsistent compound, for instance with the atoms of the
        // fragments of a dimer swapped, would give nonsensical coordinates,
        // and the atoms of a compound have to be in the same order in all
        // molecules, as in the monomers for the charges, if any, see
        // validateMolProps
        std::vector<MolProp> chargeMonomers;
        if (!compR->chargeFile().empty())
        {
            MolPropRead(msghandler, compR->chargeFile().c_str(), &chargeMonomers);
        }
        const auto validation = validateMolProps(msghandler, &mp,
                                                 chargeMonomers.empty() ? nullptr : &chargeMonomers,
                                                 ACTStatus::Warning);
        for (auto mpi = mp.begin(); mpi < mp.end(); )
        {
            bool valid = validation.invalid.count(mpi->getMolname()) == 0;
            if (!valid || !mpi->hasAllAtomTypes())
            {
                /*
                 * Here we remove a compound if we cannot generate it's
                 * composition, or if it is inconsistent.
                 */
                if (!valid)
                {
                    msghandler->msg(ACTStatus::Warning,
                                    gmx::formatString("Removing inconsistent compound %s", mpi->getMolname().c_str()));
                }
                mpi = mp.erase(mpi);
            }
            else
            {
                ++mpi;
            }
        }
        generate_index(&mp);
        if (compoundCharges_)
        {
            // The selected molecules, whose compounds need charges
            std::vector<const MolProp *> selected;
            for (const auto &sel : gms.imolSelect())
            {
                for (const auto &m : mp)
                {
                    if (m.getIupac() == sel.iupac() || m.getMolname() == sel.iupac())
                    {
                        selected.push_back(&m);
                        break;
                    }
                }
            }
            compoundMPs = compoundReferences(msghandler, selected, mp,
                                             chargeMonomers.empty() ? nullptr : &chargeMonomers);
        }

        if (msghandler)
    {
        msghandler->writeDebug(memory_usage());
    }
    }
    else
    {
        // Other processors receive the qmap from the master.
        broadcastChargeMap(cr_, compR->chargeMap());
    }
    if (compoundCharges_)
    {
        setupCompoundCharges(msghandler, pd, forceComp, compR->algorithm(), &compoundMPs);
    }
    /* Generate topology for Molecules and distribute them among the nodes */
    std::string      method, basis;
    std::map<MolPropObservable, iqmType> iqmMap = 
        {
            { MolPropObservable::DELTAE0,           iqmType::QM },
            { MolPropObservable::POTENTIAL,         iqmType::QM },
            { MolPropObservable::INTERACTIONENERGY, iqmType::QM },
            { MolPropObservable::ELECTROSTATICS,    iqmType::QM },
            { MolPropObservable::INDUCTION,         iqmType::QM },
            { MolPropObservable::EXCHANGE,          iqmType::QM },
            { MolPropObservable::DISPERSION,        iqmType::QM },
            { MolPropObservable::DIPOLE,            iqmType::QM },
            { MolPropObservable::QUADRUPOLE,        iqmType::QM },
            { MolPropObservable::OCTUPOLE,          iqmType::QM },
            { MolPropObservable::HEXADECAPOLE,      iqmType::QM },
            { MolPropObservable::POLARIZABILITY,    iqmType::QM },
            { MolPropObservable::CHARGE,            iqmType::QM }
        };
    int  root  = 0;
    // With -qcompound the charges of the compounds are copied to the
    // molecules each time they change, otherwise those of -charges, if any,
    // once
    const auto qmap  = compoundCharges_ ? compoundQ_ : compR->chargeMapConst();
    auto alg   = compR->algorithm();
    if (cr_->isMaster())
    {
        msghandler->msg(ACTStatus::Info,
                        gmx::formatString("Trying to generate topologies for %zu out of %zu molecules.",
                                          gms.nMol(), mp.size()));

        enum selStat { ssNotFound, ssOK, ssNoTopology };
        //! \todo: A double loop is not nice, alternative would be to make a map first
        // or to sort the molprop vector and then use a search algorithm,
        for (auto &sel : gms.imolSelect())
        {
            auto ss = ssNotFound;
            msghandler->msg(ACTStatus::Verbose,
                            gmx::formatString("Looking for %s in molprop file %s", sel.iupac().c_str(), molfn));
            for (auto mpi = mp.begin(); ssNotFound == ss && mpi < mp.end(); ++mpi)
            {
                if (mpi->getIupac() == sel.iupac() ||
                    mpi->getMolname() == sel.iupac())
                {
                    ss = ssOK;
                }
                else
                {
                    continue;
                }
                // Reset status to not let one compound ruin for all the others
                msghandler->resetStatus();
                // If we got here, we found the correct molprop
                msghandler->msg(ACTStatus::Debug, mpi->getMolname());
                // Copy the data
                alexandria::ACTMol actmol;
                actmol.Merge(&(*mpi));
                // Charges from a map, or read or given, may differ from those of the force field
                actmol.setChargesFromForceField(qmap.empty() && alg != ChargeGenerationAlgorithm::Read &&
                                                alg != ChargeGenerationAlgorithm::Custom);
                actmol.GenerateTopology(msghandler, pd, missingParameters::Error);
                if (!msghandler->ok())
                {
                    ss = ssNoTopology;
                    continue;
                }

                std::vector<gmx::RVec> coords = actmol.xOriginal();
                actmol.getExpProps(msghandler, pd, iqmMap, watoms_, maxpot_);
                if (!msghandler->ok())
                {
                    ss = ssNoTopology;
                    continue;
                }
                auto fragments = actmol.fragmentHandler();
                if (!qmap.empty())
                {
                    fragments->setCharges(msghandler, qmap, compoundCharges_);
                    if (msghandler->ok() && compoundCharges_)
                    {
                        setCompoundStructures(msghandler, &actmol);
                    }
                    if (msghandler->ok())
                    {
                        // Copy charges to the high-level topology as well
                        fragments->fetchCharges(actmol.atoms());
                    }
                    else
                    {
                        msghandler->msg(ACTStatus::Warning, ACTMessage::NoMolpropCharges, actmol.getMolname());
                    }
                    std::vector<gmx::RVec> forces(actmol.atomsConst().size());
                    actmol.updateQprops(pd, forceComp, &forces);
                }
                else
                {
                    std::vector<gmx::RVec> forces(actmol.atomsConst().size());
                    actmol.generateCharges(msghandler, pd, forceComp, alg,
                                           &coords, &forces, true);
                }
                if (!msghandler->ok())
                {
                    ss = ssNoTopology;
                    continue;
                }
                else
                {
                    // Only include the compound if we have all data.
                    actmol.set_datasetType(sel.status());
                    actmol.setWeight(sel.weight());

                    // actmol_ contains all molecules
                    actmol_.push_back(std::move(actmol));
                }
                incrementImmCount(&imm_count, imm);
            }
            if (ssNotFound == ss)
            {
                msghandler->msg(ACTStatus::Warning, ACTMessage::NoData,
                                gmx::formatString("Could not find %s in molprop file %s.",
                                                  sel.iupac().c_str(), molfn));
            }
        }
        if (msghandler)
    {
        msghandler->writeDebug(memory_usage());
    }
        countTargetSize();
        // The roles of the processes may be set only now
        if (masterRead)
        {
            masterRead();
        }
        // Now distribute the molecules over processors.
        //! \todo: Make sure the master has a bit less work to do
        // than the helpers and that in particular train
        // compounds are distributed equally otherwise.
        std::map<int, MPI_Comm> mycomms;
        int start = 1;
        if (cr_->nmiddlemen() > 1)
        {
            start = 0;
        }
        // The column of the master and those of its helpers
        for (int i = start; i <= cr_->nhelper_per_middleman(); i++)
        {
            mycomms.insert({ i, cr_->create_column_comm(i) });
        }
        int  actmolIndex = 0;
        auto cs         = CommunicationStatus::OK;
        int  bcint      = 1;
        if (actmol_.size() < static_cast<size_t>(1+cr_->nhelper_per_middleman()))
        {
            if (cr_->size() > 1)
            {
                // Send a 0 to all to signify that no compounds are coming
                bcint = 0;
                for (auto &mc : mycomms)
                {
                    cr_->bcast(&bcint, mc.second);
                }
                GMX_THROW(gmx::InvalidInputError(gmx::formatString("Fewer molecules (%zu) than processes per middle man (%d), the middle man and its helpers. Use a larger dataset or fewer helpers.", actmol_.size(), 1+cr_->nhelper_per_middleman()).c_str()));
            }
            else
            {
                GMX_THROW(gmx::InvalidInputError("No molecules to train on"));
            }
        }
        std::set<int> comm_used;
        std::vector<double> totalCost;
        totalCost.resize(1+cr_->nhelper_per_middleman(), 0);
        for(auto actmol = actmol_.begin(); actmol < actmol_.end() && CommunicationStatus::OK == cs; ++actmol)
        {
            // Local compounds are computed locally
            actmol->setSupport(eSupport::Local);
            // See if we need to send stuff around
            if (!mycomms.empty())
            {
                int comm_index;
                if (loadBalance_)
                {
                    comm_index = std::min_element(totalCost.begin(), totalCost.end()) - totalCost.begin();
                }
                else
                {
                    comm_index = actmolIndex % (1+cr_->nhelper_per_middleman());
                }
                totalCost[comm_index] += computeCost(&(*actmol), targets);
                if (cr_->nmiddlemen() > 1)
                {
                    // We always need to send the molecules to the middlemen
                    int myindex = 0;
                    // Send a 1 to signify more is coming
                    cr_->bcast(&bcint, mycomms[myindex]);
                    // Send the index of the target group
                    cr_->bcast(&comm_index, mycomms[myindex]);
                    // Send the molecule, packed into a single broadcast
                    cr_->startPackedBcast(mycomms[myindex], root);
                    cs = actmol->BroadCast(cr_, root, mycomms[myindex]);
                    cr_->finishPackedBcast();
                    if (CommunicationStatus::OK != cs)
                    {
                        GMX_THROW(gmx::InternalError(gmx::formatString("Could not broadcast %s to middlemen", actmol->getMolname().c_str()).c_str()));
                    }
                    comm_used.insert(myindex);
                }
                if (comm_index > 0)
                {
                    // We only send relevant molecules to the helpers
                    cr_->bcast(&bcint, mycomms[comm_index]);
                    cr_->bcast(&comm_index, mycomms[comm_index]);
                    cr_->startPackedBcast(mycomms[comm_index], root);
                    cs = actmol->BroadCast(cr_, root, mycomms[comm_index]);
                    cr_->finishPackedBcast();
                    if (CommunicationStatus::OK != cs)
                    {
                        GMX_THROW(gmx::InternalError(gmx::formatString("Could not broadcast %s to helpers", actmol->getMolname().c_str()).c_str()));
                    }
                    comm_used.insert(comm_index);
                    actmol->setSupport(eSupport::Remote);
                }
            }
            msghandler->msg(ACTStatus::Info,
                            gmx::formatString("Computing %s on %s nexp = %zu", actmol->getMolname().c_str(),
                                              eSupport::Local == actmol->support() ? "master" : "helper",
                                              actmol->experimentConst().size()));
            actmolIndex += 1;
        }
        if (CommunicationStatus::OK != cs)
        {
            GMX_THROW(gmx::InternalError("Error broadcasting molecules"));
        }
        bcint = 0;
        for (auto &cc : comm_used)
        {
            cr_->bcast(&bcint, mycomms[cc]);
        }
        //! \todo: Free mycomms
        if (msghandler)
    {
        msghandler->writeDebug(memory_usage());
    }
        // Print cost per helper
        if (msghandler->info())
        {
            msghandler->write("Computational cost estimate per helper:");
            for(size_t i = 0; i < totalCost.size(); i++)
            {
                msghandler->write(gmx::formatString("Helper %2lu  Cost %g\n", i, totalCost[i]));
            }
        }
    }
    else
    {
        /***********************************************
         *                                             *
         *  H E L P E R S & M I D D L E M E N          *
         *                                             *
         ***********************************************/
        // The roles of the processes may be set only now, when the master
        // has made its molecules
        if (masterRead)
        {
            masterRead();
            if (cr_->isIdle())
            {
                return 0;
            }
        }
        // Generate the correct communicator for this helper node.
        auto mycomm     = cr_->create_column_comm(cr_->rank() % (1 + cr_->nhelper_per_middleman()));
        int  bcint      = 0;
        cr_->bcast(&bcint, mycomm);
        while (1 == bcint)
        {
            alexandria::ACTMol actmol;
            if (msghandler->debug())
            {
                msghandler->writeDebug("Going to retrieve new compound\n");
            }
            int comm_index = 0;
            cr_->bcast(&comm_index, mycomm);
            cr_->startPackedBcast(mycomm, root);
            CommunicationStatus cs = actmol.BroadCast(cr_, root, mycomm);
            cr_->finishPackedBcast();
            if (CommunicationStatus::OK != cs)
            {
                imm = ACTMessage::CommProblem;
            }
            else if (msghandler->debug())
            {
                msghandler->writeDebug(gmx::formatString("Succesfully retrieved %s\n", actmol.getMolname().c_str()));
            }
            // Charges from a map, or read or given, may differ from those of the force field
            actmol.setChargesFromForceField(qmap.empty() && alg != ChargeGenerationAlgorithm::Read &&
                                            alg != ChargeGenerationAlgorithm::Custom);
            actmol.GenerateTopology(msghandler, pd, missingParameters::Error);

            std::vector<gmx::RVec> coords;
            if (msghandler->ok())
            {
                coords = actmol.xOriginal();
                actmol.getExpProps(msghandler, pd, iqmMap, watoms_, maxpot_);
            }
            if (msghandler->ok())
            {
                auto fragments = actmol.fragmentHandler();
                if (!qmap.empty())
                {
                    fragments->setCharges(msghandler, qmap, compoundCharges_);
                    if (msghandler->ok() && compoundCharges_)
                    {
                        setCompoundStructures(msghandler, &actmol);
                    }
                    if (msghandler->ok())
                    {
                        // Copy charges to the high-level topology as well
                        fragments->fetchCharges(actmol.atoms());
                    }
                    else
                    {
                        imm = ACTMessage::NoMolpropCharges;
                    }
                }
                else
                {
                    std::vector<gmx::RVec> forces(actmol.atomsConst().size());
                    actmol.generateCharges(msghandler, pd, forceComp, alg,
                                           &coords, &forces, true);
                }
            }
            if (cr_->isMiddleMan())
            {
                actmol.setSupport(eSupport::Remote);
                if (cr_->nhelper_per_middleman() == 0 ||
                    comm_index % (1+cr_->nhelper_per_middleman()) == 0)
                {
                    actmol.setSupport(eSupport::Local);
                }
            }
            else
            {
                actmol.setSupport(eSupport::Local);
            }
            incrementImmCount(&imm_count, imm);
            if (ACTMessage::OK == imm)
            {
                //! \todo Checks for energy should be done only when energy is a target for fitting.

                actmol_.push_back(std::move(actmol));
                if (cr_->isMiddleMan() && msghandler->debug())
                {
                    int nexp = actmol_.back().experimentConst().size();
                    msghandler->writeDebug(gmx::formatString("Computing %s on %s nexperiment %d\n", actmol_.back().getMolname().c_str(),
                                                             eSupport::Local == actmol.support() ? "middleman" : "helper", nexp));
                }
            }
            // See whether there is more data coming.
            cr_->bcast(&bcint, mycomm);
        }
        countTargetSize();
    }
    // After all molecules have been sent around let's check whether we have
    // support for them, at least on the middlemen but may be needed everywhere.
    //! \todo Check that this is correct.
    checkDataSufficiency(msghandler, pd);
    checkRedundancy(msghandler, pd, targets);
    // The atoms of each structure were needed for the topologies only, but
    // take more memory than anything else read, in every process. Only the
    // molprop file written after training needs them, see -mpout.
    bool writeMolprops = std::any_of(filenms.begin(), filenms.end(), [](const t_filenm &f)
                                     { return f.opt && std::string(f.opt) == "-mpout" && opt2bSet(f.opt, 1, &f); });
    if (!writeMolprops)
    {
        for (auto &m : actmol_)
        {
            for (auto &exper : *m.experiment())
            {
                exper.releaseAtoms();
            }
        }
    }

    // Some extra debug printing.
    if (msghandler->debug())
    {
        std::map<iMolSelect, int> nCount;
        nCount.insert({iMolSelect::Train, 0});
        nCount.insert({iMolSelect::Test, 0});
        for(const auto &m : actmol_)
        {
            if (m.support() == eSupport::Local)
            {
                auto ims = m.datasetType();
                nCount[ims] += 1;
            }
        }
        msghandler->writeDebug(gmx::formatString("Node %d Train: %d Test: %d #mols: %zu\n", cr_->rank(), nCount[iMolSelect::Train],
                                                 nCount[iMolSelect::Test], actmol_.size()));
    }
    if (nwarn > 0)
    {
        msghandler->msg(ACTStatus::Warning,
                        gmx::formatString("There were %d warnings because of zero error bars.", nwarn));
    }
    msghandler->msg(ACTStatus::Info,
                    gmx::formatString("Made topologies for %zu out of %zu molecules.",
                                      nTargetSize(iMolSelect::Train)+nTargetSize(iMolSelect::Test)+
                                      nTargetSize(iMolSelect::Ignore),
                                      mp.size()));
    if (msghandler->verbose())
    {
        for (const auto &imm : imm_count)
        {
            msghandler->write(gmx::formatString("%d molecules - %s.\n", imm.second,
                                                alexandria::actMessage(imm.first).c_str()));
        }
        if (imm_count.find(ACTMessage::OK) != imm_count.end())
        {
            if (imm_count.find(ACTMessage::OK)->second != static_cast<int>(mp.size()))
            {
                msghandler->write("Check alexandria.debug for more information.\nYou may have to use the -debug 1 flag.\n\n");
            }
        }
    }
    return actmol_.size();
}

void MolGen::setupCompoundCharges(MsgHandler                *msghandler,
                                  ForceField                *pd,
                                  const ForceComputer       *forceComp,
                                  ChargeGenerationAlgorithm  alg,
                                  std::vector<MolProp>      *refs)
{
    // Not MPI_COMM_WORLD, see broadcastChargeMap
    auto comm = cr_->comm_world();
    int  nref = refs->size();
    cr_->bcast(&nref, comm);
    compoundRefs_.clear();
    for (int i = 0; i < nref; i++)
    {
        MolProp  received;
        MolProp *mp = cr_->isMaster() ? &(*refs)[i] : &received;
        cr_->startPackedBcast(comm, 0);
        auto cs = mp->BroadCast(cr_, 0, comm);
        cr_->finishPackedBcast();
        if (CommunicationStatus::OK != cs)
        {
            GMX_THROW(gmx::InternalError("Could not broadcast the molecules of the compounds"));
        }
        ACTMol actmol;
        actmol.Merge(mp);
        actmol.setChargesFromForceField(alg != ChargeGenerationAlgorithm::Read &&
                                        alg != ChargeGenerationAlgorithm::Custom);
        actmol.GenerateTopology(msghandler, pd, missingParameters::Error);
        if (!msghandler->ok())
        {
            // The molecules with this compound are left out, since it has no charges
            msghandler->msg(ACTStatus::Warning, ACTMessage::Topology,
                            gmx::formatString("Cannot make the topology of compound %s for its charges",
                                              actmol.getMolname().c_str()));
            msghandler->resetStatus();
            continue;
        }
        compoundRefs_.push_back(std::move(actmol));
    }
    refs->clear();
    compoundAlg_   = alg;
    compoundQMade_ = false;
    (void) compoundChargeMap(msghandler, pd, forceComp, pd, 0);
    // The parameters may change before the first evaluation without a new
    // version, for instance with -random_init, so the first evaluation
    // generates the charges again
    compoundQMade_ = false;
}

void MolGen::setCompoundStructures(MsgHandler *msghandler, ACTMol *actmol) const
{
    auto *fh = actmol->fragmentHandler();
    for (size_t f = 0; f < fh->ids().size(); f++)
    {
        const auto ref = std::find_if(compoundRefs_.begin(), compoundRefs_.end(),
                                      [fh, f](const ACTMol &m) { return m.fragments()[0].inchi() == fh->ids()[f]; });
        if (ref == compoundRefs_.end() || !fh->setSharedStructure(f, ref->xOriginal()))
        {
            msghandler->msg(ACTStatus::Error, ACTMessage::NoMolpropCharges,
                            gmx::formatString("No structure of compound %s for the charges of %s",
                                              fh->ids()[f].c_str(), actmol->getMolname().c_str()));
            return;
        }
    }
}

const ChargeMap &MolGen::compoundChargeMap(MsgHandler          *msghandler,
                                           ForceField          *pd,
                                           const ForceComputer *forceComp,
                                           const void          *owner,
                                           size_t               version)
{
    if (compoundQMade_ && version == compoundQVersion_ && owner == compoundQOwner_)
    {
        return compoundQ_;
    }
    compoundQ_.clear();
    for (auto &ref : compoundRefs_)
    {
        // The parameters of the topologies, for instance of the virtual
        // sites and the shells, which the charges depend on as well
        ref.topologyPtr()->fillParameters(msghandler, pd, missingParameters::Error);
        for (auto &ft : ref.fragmentHandler()->topologiesPtr())
        {
            ft.fillParameters(msghandler, pd, missingParameters::Error);
        }
        std::vector<gmx::RVec> forces(ref.atomsConst().size(), { 0, 0, 0 });
        std::vector<gmx::RVec> coords = ref.xOriginal();
        ref.generateCharges(msghandler, pd, forceComp, compoundAlg_, &coords, &forces);
        if (!msghandler->ok())
        {
            // The molecules with this compound cannot get charges
            msghandler->msg(ACTStatus::Warning, ACTMessage::ChargeGeneration,
                            gmx::formatString("Cannot generate the charges of compound %s",
                                              ref.getMolname().c_str()));
            msghandler->resetStatus();
            continue;
        }
        std::vector<std::pair<Identifier, double>> q;
        for (const auto &a : ref.atomsConst())
        {
            q.emplace_back(a.id(), a.charge());
        }
        compoundQ_.insert({ ref.fragments()[0].inchi(), q });
    }
    compoundQVersion_ = version;
    compoundQOwner_   = owner;
    compoundQMade_    = true;
    return compoundQ_;
}

} // namespace alexandria
