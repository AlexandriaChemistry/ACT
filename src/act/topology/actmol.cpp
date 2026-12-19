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
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <map>
#include <memory>
#include <random>
#include <set>
#include <string>
#include <utility>
#include <vector>

#include "act/alexandria/gromacs_top.h"
#include "act/alexandria/pdbwriter.h"
#include "act/basics/act_particle.h"
#include "act/basics/chargemodel.h"
#include "act/basics/dataset.h"
#include "act/basics/interactiontype.h"
#include "act/basics/msg_handler.h"
#include "act/forcefield/forcefield_parameter.h"
#include "act/forcefield/potential.h"
#include "act/forces/conformationdata.h"
#include "act/forces/forcecomputer.h"
#include "act/forces/forces_simd.h"
#include "act/import/chargemap.h"
#include "act/import/import.h"
#include "act/molprop/composition.h"
#include "act/molprop/experiment.h"
#include "act/molprop/molprop.h"
#include "act/molprop/molpropobservable.h"
#include "act/molprop/multipole_names.h"
#include "act/qgen/qgen_acm.h"
#include "act/qgen/qgen_resp.h"
#include "act/topology/actmol_low.h"
#include "act/topology/coords_energy.h"
#include "act/topology/symmetrize_charges.h"
#include "act/utility/communicationrecord.h"
#include "act/utility/units.h"
#include "actmol.h"
#include "gromacs/fileio/pdbio.h"
#include "gromacs/gmxpreprocess/grompp-impl.h"
#include "gromacs/math/functions.h"
#include "gromacs/math/vec.h"
#include "gromacs/math/vectypes.h"
#include "gromacs/pbcutil/pbc.h"
#include "gromacs/utility/basedefinitions.h"
#include "gromacs/utility/exceptions.h"
#include "gromacs/utility/futil.h"
#include "gromacs/utility/gmxassert.h"
#include "gromacs/utility/gmxmpi.h"
#include "gromacs/utility/real.h"
#include "gromacs/utility/smalloc.h"
#include "gromacs/utility/stringutil.h"

namespace alexandria
{

ACTQprop::ACTQprop(const std::vector<ActAtom>   &atoms,
                   const std::vector<gmx::RVec> &x)
{
    GMX_RELEASE_ASSERT(!atoms.empty(), "No atoms when initializing ACTQprop");

    qPqm_.setQandX(atoms, x);
    qPact_.setQandX(atoms, x);
    qPact_.initializeMoments();
    for(const auto &aa : atoms)
    {
        bool b = (ActParticle::Atom == aa.pType());
        isAtom_.push_back(b);
    }
}

void ACTQprop::copyRespQ()
{
    GMX_RELEASE_ASSERT(!isAtom_.empty(), "No atoms when initializing ACTQprop");

    if (QgenResp_.nEsp() > 0)
    {
        std::vector<double> q = qPqm_.charge();
        int j = 0;
        for(size_t i = 0; i < isAtom_.size(); i++)
        {
            if (isAtom_[i])
            {
                GMX_RELEASE_ASSERT(QgenResp_.natoms() - j > 0, "Atom index out of range copying charges from RESP to Qprops");
                q[i] = QgenResp_.getCharge(j++);
            }
        }
        qPqm_.setQ(q);
        qPact_.setQ(q);
    }
}

ACTMol::ACTMol()
{
    clear_mat(box_);
    for (int m = 0; m < DIM; m++)
    {
        box_[m][m] = 10.0;
    }
}

void ACTMol::checkAtoms(MsgHandler       *msghandler,
                        const ForceField *pd)
{
    int atomnumberTotal = 0;
    auto myatoms = topology_.atoms();
    for (size_t i = 0; i < myatoms.size(); i++)
    {
        const auto atype = myatoms[i].ffType();
        if (!pd->hasParticleType(atype))
        {
            msghandler->msg(ACTStatus::Error, ACTMessage::MissingFFParameter,
                            gmx::formatString("Could not find a force field entry for atomtype %s atom %zu in compound '%s'", atype.c_str(), i+1, getMolname().c_str()));
        }
        else
        {
            atomnumberTotal += pd->findParticleType(atype)->atomnumber();
        }
    }
    if (!msghandler->ok())
    {
        return;
    }
    // Check multiplicity
    int multOk = atomnumberTotal + totalMultiplicity() + totalCharge();
    if (multOk % 2 == 0)
    {
        msghandler->msg(ACTStatus::Warning, ACTMessage::Multiplicity,
                        gmx::formatString("AtomnumberTotal %d, totalMultiplicity %d, totalCharge %d for %s", atomnumberTotal, totalMultiplicity(), totalCharge(),
                                          getMolname().c_str()));
        return;
    }
}

std::vector<gmx::RVec> ACTMol::experCoords(const std::vector<gmx::RVec> &xxx,
                                           bool                          vsites) const
{
    auto topol   = topology();
    auto myatoms = topol->atoms();
    // Called this function too early?
    if (myatoms.empty())
    {
        GMX_THROW(gmx::InternalError("No topology to generate coordinates."));
    }
    // Called this function too early?
    if (xxx.empty())
    {
        GMX_THROW(gmx::InternalError("Empty coordinate array passed."));
    }
    const gmx::RVec fzero = { 0, 0, 0 };
    std::vector<gmx::RVec> coords(myatoms.size(), fzero);
    int j = 0;
    for(size_t i = 0; i < myatoms.size(); i++)
    {
        if (myatoms[i].pType() == ActParticle::Atom)
        {
            // Read coords from the experimental structure without shells or vsites
            copy_rvec(xxx[j], coords[i]);
            j += 1;
        }
    }
    // We need to split the loop to do all the atoms first
    // since we cannot be sure about the order of atoms and shells.
    for(size_t i = 0; i < myatoms.size(); i++)
    {
        switch (myatoms[i].pType())
        {
        case ActParticle::Atom:
        case ActParticle::SigmaHole:
            // Do nothing
            break;
        case ActParticle::Shell:
        case ActParticle::Vsite:
            {
                auto cores = myatoms[i].parents();
                GMX_RELEASE_ASSERT(!cores.empty(), "Shell or vsite without parents");
                copy_rvec(coords[cores[0]], coords[i]);
            }
            break;
        }
    }
    if (vsites)
    {
        ForceComputer fcomp;
        fcomp.generateVsites(topol, &coords);
    }
    return coords;
}

bool ACTMol::hasMolPropObservable(MolPropObservable mpo) const
{
    bool hasMPO = false;
    for(const auto &exper : experimentConst())
    {
        hasMPO = hasMPO || exper.hasProperty(mpo);
    }
    return hasMPO;
}

std::vector<gmx::RVec> ACTMol::xOriginal() const
{
    if (xOriginal_.empty())
    {
        const Experiment *exper = findExperimentConst(JobType::OPT);
        if (nullptr == exper)
        {
            exper = findExperimentConst(JobType::TOPOLOGY);
        }
        if (nullptr == exper)
        {
            exper = findExperimentConst(JobType::SP);
            if (nullptr == exper)
            {
                GMX_THROW(gmx::InvalidInputError(gmx::formatString("No structure at all for '%s'", getMolname().c_str()).c_str()));
            }
        }
        xOriginal_ = experCoords(exper->getCoordinates());
    }
    return xOriginal_;
}

void ACTMol::collectCoordsEnergy(MsgHandler *msghandler)
{
    // The conformations are made anew
    for(auto &cd : conformationData_)
    {
        cd.invalidate();
    }
    std::map<MolPropObservable, InteractionType> interE = {
        { MolPropObservable::INTERACTIONENERGY,   InteractionType::EPOT                 },
        { MolPropObservable::ELECTROSTATICS,      InteractionType::ELECTROSTATICS       },
        { MolPropObservable::DISPERSION,          InteractionType::DISPERSION           },
        { MolPropObservable::EXCHANGE,            InteractionType::EXCHANGE             },
        { MolPropObservable::VDWCORRECTION,       InteractionType::VDWCORRECTION        },
        { MolPropObservable::INDUCTIONCORRECTION, InteractionType::INDUCTIONCORRECTION  },
        { MolPropObservable::INDUCTION,           InteractionType::INDUCTION            },
        { MolPropObservable::CHARGETRANSFER,      InteractionType::CHARGETRANSFER       }
    };
    std::map<MolPropObservable, InteractionType> intraE = {
        { MolPropObservable::DELTAE0, InteractionType::EPOT }
    };
    // Start of the second monomer, there is only one fragment if this is not a dimer
    auto &astart  = fragmentHandler()->atomStart();
    int  natom1   = astart.size() > 1 ? astart[1] : 0;
    size_t nDimer   = 0;
    size_t nMonomer = 0;
    for (const auto &exper : experimentConst())
    {
        // We compute either interaction energies or normal energies for one experiment
        if (isDimer())
        {
            bool doInter = false;
            for(auto &ie : interE)
            {
                if (exper.hasProperty(ie.first))
                {
                    doInter = true;
                }
            }
            // Not all data has corresponding coordinates, e.g. if it is from wet lab experiments.
            if (doInter && !exper.getCoordinates().empty())
            {
                // Copy coordinates
                const auto &exp_x = exper.getCoordinates();
                if (exp_x.empty())
                {
                    continue;
                }
                auto x = experCoords(exp_x);
                ++nDimer;
                for(auto &cd : conformationData_)
                {
                    cd.confs.resize(nDimer);
                }
                conformationData_[2].setX(nDimer-1, x);
                conformationData_[0].setX(nDimer-1, x.begin(), x.begin()+natom1);
                conformationData_[1].setX(nDimer-1, x.begin()+natom1, x.end());
                for(size_t k = 0; k < 2; k++)
                {
                    auto &cd = conformationData_[k];
                    cd.confs.back().xrelax = cd.x(nDimer-1).toRVec();
                }
                // Lowest energy for Boltzmann weighting
                double eMin = 1e8;
                // Copy energies for the correct QM observables
                for(const auto &ie : interE)
                {
                    if (exper.hasProperty(ie.first))
                    {
                        auto &propvec = exper.propertyConst(ie.first);
                        if (propvec.size() != 1)
                        {
                            msghandler->fatal(gmx::formatString("Expected just one QM value per experiment for %s iso %zu", mpo_name(ie.first), propvec.size()));
                        }
                        double eqm = propvec[0]->getValue();
                        conformationData_[2].confs.back().eMap[ie.second].setQM(eqm);
                        if (ie.second == InteractionType::EPOT)
                        {
                            eMin = std::min(eMin, eqm);
                        }
                    }
                }
                conformationData_[2].confs.back().eMin = eMin;
            }
        }
        else
        {
            // Copy coordinates
            const auto &exp_x = exper.getCoordinates();
            if (exp_x.empty())
            {
                continue;
            }
            const auto x = experCoords(exp_x);
            ++nMonomer;
            conformationData_[0].confs.resize(nMonomer);
            conformationData_[0].setX(nMonomer-1, x);
            // Lowest energy for Boltzmann weighting
            double eMin = 1e8;
            // Copy energies for the correct QM observables
            for(const auto &ie : intraE)
            {
                if (exper.hasProperty(ie.first))
                {
                    auto &propvec = exper.propertyConst(ie.first);
                    if (propvec.size() != 1)
                    {
                        msghandler->fatal(gmx::formatString("Expected just one QM value per experiment for %s iso %zu", mpo_name(ie.first), propvec.size()));
                    }
                    double eqm = propvec[0]->getValue();
                    conformationData_[0].confs.back().eMap[ie.second].setQM(propvec[0]->getValue());
                    // For monomers this corresponds to the eRMS::DeltaE0
                    if (ie.second == InteractionType::EPOT)
                    {
                        eMin = std::min(eMin, eqm);
                    }
                }
            }
            // Check for forces
            conformationData_[0].confs.back().fobs = exper.getForces();
            conformationData_[0].confs.back().eMin = eMin;
        }
    }
    // Boltzmann weighting uses a single reference energy shared by all
    // conformations of a molecule: the lowest QM potential energy. With that
    // choice the lowest-energy conformation has weight one and the others are
    // down-weighted by exp(-beta*(E - E_min)). The per-conformation eMin set
    // above holds each conformation's own energy, which would make every weight
    // exactly one, so here we overwrite it with the global minimum.
    {
        std::vector<CoordsEnergy> *allConf = isDimer() ? &conformationData_[2].confs : &conformationData_[0].confs;
        double                    globalMin = 1e8;
        for (auto &ce : *allConf)
        {
            const auto it = ce.eMap.find(InteractionType::EPOT);
            if (it != ce.eMap.end() && it->second.haveQM())
            {
                globalMin = std::min(globalMin, it->second.eqm());
            }
        }
        if (globalMin < 1e8)
        {
            for (auto &ce : *allConf)
            {
                ce.eMin = globalMin;
            }
        }
    }
    if (msghandler)
    {
        msghandler->msg(ACTStatus::Verbose,
                        gmx::formatString("Found %zu dimer(s) and %zu monomer(s) for %s",
                                          nDimer, nMonomer, getMolname().c_str()));
    }
}

void ACTMol::forceEnergyMaps(MsgHandler                                                        *msghandler,
                             const ForceField                                                  *pd,
                             const ForceComputer                                               *forceComp,
                             std::vector<std::vector<std::pair<double, double> > >             *forceMap,
                             std::vector<ACTEnergy>                                            *energyMap,
                             ACTEnergyMapVector                                                *interactionEnergyMap,
                             std::vector<std::pair<double, std::map<InteractionType, double>>> *energyComponentMap,
                             bool                                                               separateInductionCorrection)
{
    auto       myatoms = topology_.atoms();
    forceMap->clear();
    energyMap->clear();
    interactionEnergyMap->clear();
    energyComponentMap->clear();
    std::map<MolPropObservable, InteractionType> interE = { 
        { MolPropObservable::INTERACTIONENERGY, InteractionType::EPOT           },
        { MolPropObservable::ELECTROSTATICS,    InteractionType::ELECTROSTATICS },
        { MolPropObservable::DISPERSION,        InteractionType::DISPERSION     },
        { MolPropObservable::EXCHANGE,          InteractionType::EXCHANGE       },
        { MolPropObservable::VDWCORRECTION,     InteractionType::VDWCORRECTION  },
        { MolPropObservable::INDUCTIONCORRECTION, InteractionType::INDUCTIONCORRECTION  },
        { MolPropObservable::INDUCTION,         InteractionType::INDUCTION      },
        { MolPropObservable::CHARGETRANSFER,    InteractionType::CHARGETRANSFER }
    };
    if (!forceComp)
    {
        msghandler->fatal("No force computer supplied to ACTMol::forceEnergyMaps");
    }
    // The experiments with interaction energies and with energies, and
    // their coordinates. The conformations of each kind are computed together.
    std::vector<const Experiment *>     interExper, energyExper;
    std::vector<std::vector<gmx::RVec>> interCoords, energyCoords;
    for (const auto &exper : experimentConst())
    {
        // Not all data has corresponding coordinates, e.g. if it is from wet lab experiments.
        if (exper.getCoordinates().empty())
        {
            continue;
        }
        // We compute either interaction energies or normal energies for one experiment
        bool doInter = false;
        for(auto &ie : interE)
        {
            if (exper.hasProperty(ie.first))
            {
                doInter = true;
            }
        }
        if (doInter)
        {
            // Only a dimer has interaction energies
            if (isDimer())
            {
                interExper.push_back(&exper);
                interCoords.push_back(experCoords(exper.getCoordinates()));
            }
        }
        else if (exper.hasProperty(MolPropObservable::DELTAE0))
        {
            energyExper.push_back(&exper);
            energyCoords.push_back(experCoords(exper.getCoordinates()));
        }
    }
    if (!interCoords.empty())
    {
        // Complicated way of combined multiple terms into one observable
        std::map<InteractionType,  std::set<MolPropObservable>> combined = {
            { InteractionType::ALLELEC, { MolPropObservable::ELECTROSTATICS,
                                          MolPropObservable::INDUCTION,
                                          MolPropObservable::INDUCTIONCORRECTION } },
            { InteractionType::EXCHIND,  { MolPropObservable::EXCHANGE,
                                           MolPropObservable::INDUCTION,
                                           MolPropObservable::INDUCTIONCORRECTION } },
            { InteractionType::EXCHDISP, { MolPropObservable::EXCHANGE,
                                           MolPropObservable::DISPERSION } }
        };
        if (!separateInductionCorrection)
        {
            // The induction correction is summed into the ACT induction
            // (see ForceComputer::computeInteraction), so the QM reference
            // should include it as well.
            combined.insert({ InteractionType::INDUCTION,
                              { MolPropObservable::INDUCTION,
                                MolPropObservable::INDUCTIONCORRECTION } });
        }
        // The conformations of the molecule, which hold the reference data
        // for training, are replaced by computeInteraction. Hence they are
        // restored afterwards.
        std::vector<ConformationData> cdata(std::begin(conformationData_), std::end(conformationData_));
        std::vector<std::map<InteractionType, double>> einters;
        std::vector<double>                            epots;
        std::vector<std::vector<gmx::RVec>>            interactionForces;
        forceComp->computeInteraction(msghandler, pd, this, &interCoords,
                                      separateInductionCorrection,
                                      &einters, &epots, &interactionForces);
        std::move(cdata.begin(), cdata.end(), std::begin(conformationData_));
        for(size_t k = 0; k < interExper.size(); k++)
        {
            const auto  &exper  = *interExper[k];
            const auto  &einter = einters[k];
            ACTEnergyMap aemap;
            for (auto &ener : einter)
            {
                std::set<MolPropObservable> mpos;
                // Check whether one is enough or we have to look up multiple
                const auto combine = combined.find(ener.first);
                if (combine != combined.end())
                {
                    // Combine multiple QM observable
                    for(const auto &mpo : combine->second)
                    {
                        mpos.insert(mpo);
                    }
                }
                else
                {
                    // Find the correct QM observable
                    for(const auto &ie : interE)
                    {
                        if (ie.second == ener.first)
                        {
                            mpos.insert(ie.first);
                            break;
                        }
                    }
                }
                // Loop over sets of observable to combine QM data
                double my_qm    = 0;
                size_t foundQM  = 0;
                for(const auto &mpo : mpos)
                {
                    if (exper.hasProperty(mpo))
                    {
                        auto &propvec = exper.propertyConst(mpo);
                        if (propvec.size() != 1)
                        {
                            msghandler->fatal(gmx::formatString("Expected just one QM value per experiment for %s iso %zu", mpo_name(mpo), propvec.size()));
                        }
                        my_qm += propvec[0]->getValue();
                        foundQM    += 1;
                    }
                }
                //! \todo Store the interaction forces
                ACTEnergy my_all(exper.id(), exper.datafile());
                my_all.setACT(ener.second);
                if (foundQM == mpos.size() ||
                    (foundQM == mpos.size()-1 && !separateInductionCorrection))
                {
                    my_all.setQM(my_qm);
                }
                aemap.insert({ener.first, my_all});
            }
            if (!aemap.empty())
            {
                interactionEnergyMap->push_back(aemap);
            }
        }
    }
    if (!energyCoords.empty())
    {
        ConformationSet set;
        set.top = &topology_;
        set.setCoordinates(energyCoords);
        std::vector<std::map<InteractionType, double>> allEnergies;
        forceComp->computeTotal(msghandler, pd, &set, ShellOptions(), &allEnergies);
        for(size_t k = 0; k < energyExper.size(); k++)
        {
            const auto &exper    = *energyExper[k];
            auto       &energies = allEnergies[k];
            const auto  forces   = set.data.f(k);
            auto &eprops = exper.propertyConst(MolPropObservable::DELTAE0);
            if (eprops.size() > 1)
            {
                msghandler->fatal("Multiple energies for this experiment");
            }
            else if (eprops.size() == 1)
            {
                energyMap->emplace_back(exper.id(), exper.datafile(),
                                        eprops[0]->getValue(),
                                        energies[InteractionType::EPOT]);
                energyComponentMap->emplace_back(eprops[0]->getValue(), std::move(energies));
            }
        
            const std::vector<gmx::RVec> &fff = exper.getForces();
            if (!fff.empty())
            {
                size_t ifff = 0;
                std::vector<std::pair<double, double> > thisForce;
                for (size_t i = 0; i < myatoms.size(); i++)
                {
                    if (myatoms[i].pType() == ActParticle::Atom)
                    {
                        if (ifff >= fff.size())
                        {
                            msghandler->fatal(gmx::formatString("Inconsistency: there are %lu atoms and shells, but only %zu forces", myatoms.size(), fff.size()));
                        }
                        for(int m = 0; m < DIM; m++)
                        {
                            thisForce.emplace_back(fff[ifff][m], forces[i][m]);
                        }
                        ifff += 1;
                    }
                }
                forceMap->push_back(std::move(thisForce));
            }
        }
    }
}

/*! \brief Determine whether a molecule has linear coordinates
 * This routine will only work for subsequent atoms. 
 * \todo It should use bond information
 * \param[in] myatoms The atom class
 * \param[in] coords  The coordinates
 * \return Whether there are three subsequent atoms in the molecule on a line
 */
static bool isLinearMolecule(MsgHandler                   *msghandler,
                             const std::vector<ActAtom>   &myatoms,
                             const std::vector<gmx::RVec> &coords)
{
    std::vector<int> core;
    for(size_t i = 0; i < myatoms.size(); i++)
    {
        if (myatoms[i].pType() == ActParticle::Atom)
        {
            core.push_back(i);
        }
    }
    if (core.size() <= 2)
    {
        return true;
    }
    real th_toler = 175; // Degrees
    bool linear   = true;
    for(size_t c = 2; c < core.size(); c++)
    {
        linear = linear && is_linear(msghandler, coords[core[c-2]],
                                     coords[core[c-1]], 
                                     coords[core[c]], th_toler);
        if (!linear)
        {
            break;
        }
    }
    return linear;
}

void ACTMol::GenerateTopology(MsgHandler        *msghandler,
                              ForceField        *pd,
                              missingParameters  missing)
{
    std::string btype1, btype2;

    if (!atomsConst().empty())
    {
        msghandler->msg(ACTStatus::Warning,
                        "There is a topology already");
        return;
    }
    msghandler->msg(ACTStatus::Debug,
                    gmx::formatString("Generating topology for %s",
                                      getMolname().c_str()));

    generateComposition();
    if (NAtom() <= 0)
    {
        msghandler->msg(ACTStatus::Warning, ACTMessage::AtomTypes, "No atoms");
    }
    // The job type of the calculation the structure is taken from, see xOriginal
    for(auto jt : { JobType::OPT, JobType::TOPOLOGY, JobType::SP })
    {
        if (findExperimentConst(jt))
        {
            myJobType_ = jt;
            break;
        }
    }
    /* Store bonds in harmonic potential list first, update type later */
    if (msghandler->ok())
    {
        topology_.init(*bonds());
    }
    // Get the coordinates.
    std::vector<gmx::RVec> coords;// = xOriginal();

    if (msghandler->ok())
    {
        topology_.GenerateAtoms(msghandler, pd, this,  &coords);
    }
    if (msghandler->ok())
    {
        checkAtoms(msghandler, pd);
    }
    // Create fragments before adding shells!
    if (msghandler->ok())
    {
        auto fptr = fragmentPtr();
        if (!fptr->empty())
        {
            fraghandler_.setLeaveOutUnchargedPairs(chargesFromForceField_);
            fraghandler_.init(msghandler,
                              pd, coords, topology_.atoms(),
                              bondsConst(), fptr, missing);

            if (fraghandler_.topologies().empty())
            {
                msghandler->msg(ACTStatus::Error, ACTMessage::FragmentHandler,
                                getMolname());
            }
            else
            {
                // Finally, extract frequencies etc.
                getHarmonics();
            }
        }
        else
        {
            msghandler->msg(ACTStatus::Error, ACTMessage::FragmentHandler,
                            "No fragments");
        }
    }
    
    if (msghandler->ok())
    {
        topology_.setLeaveOutUnchargedPairs(chargesFromForceField_);
        topology_.build(msghandler, pd, &coords, 175.0, 5.0, missing);
        if (isDimer() && fraghandler_.atomStart().size() == 2)
        {
            // Interaction energies without polarization only need these
            topology_.separateIntermolecular(fraghandler_.atomStart()[1]);
        }
        // With polarization only the entries with shells change when
        // relaxing the shells
        topology_.separateShells();
        for(auto &top : fraghandler_.topologiesPtr())
        {
            top.separateShells();
        }
    }
    if (msghandler->ok())
    {
        auto myatoms = topology()->atoms();
        realAtoms_.clear();
        for(size_t i = 0; i < myatoms.size(); i++)
        {
            if (myatoms[i].pType() == ActParticle::Atom)
            {
                realAtoms_.push_back(i);
            }
        }
    }
    // Setup polinfo
    polinfo_.init(pd, topology());

    if (msghandler->ok() && missing != missingParameters::Generate)
    {
        std::vector<InteractionType> itUpdate;
        for(const auto &entry : topology_.entries())
        {
            itUpdate.push_back(entry.first);
        }
    }
    if (msghandler->ok())
    {
        checkAtoms(msghandler, pd);
    }
    if (msghandler->ok())
    {
        isLinear_ = isLinearMolecule(msghandler, topology_.atoms(), coords);
        // Symmetrize the atoms
        get_symmetrized_charges(&topology_, pd, nullptr, &symmetric_charges_);
        // Finally collect data for fast force calculations. Without
        // parameters there is nothing to compute, and the positions of
        // virtual sites cannot be constructed.
        if (missing != missingParameters::Generate)
        {
            collectCoordsEnergy(msghandler);
        }
    }
    else
    {
        msghandler->msg(ACTStatus::Error, gmx::formatString("Cannot make topology for %s", getMolname().c_str()));
    }
}

double ACTMol::bondOrder(int ai, int aj) const
{
    return topology_.findBond(ai, aj).bondOrder();
}

ACTMessage ACTMol::GenerateAcmCharges(MsgHandler             *msg_handler,
                                      ForceField             *pd,
                                      const ForceComputer    *forceComp,
                                      std::vector<gmx::RVec> *coords,
                                      std::vector<gmx::RVec> *forces,
                                      bool                    needCoords)
{
    std::vector<double> qold;
    fraghandler_.fetchCharges(msg_handler, &qold);
    if (qold.size() != atomsConst().size())
    {
        msg_handler->fatal(gmx::formatString("Cannot fetch old charges for %s. #atom %lu #qold %zu",
                                             getMolname().c_str(), atomsConst().size(), qold.size()));
    }
    ACTMessage imm       = ACTMessage::OK;
    if (fraghandler_.fixedCharges() || fraghandler_.sharedCharges())
    {
        // We do not need to derive charges again, since they were set once
        // already, or are copied from those of the compounds.
        return imm;
    }
    int       iter      = 0;
    bool      converged = true;
    double    EemRms    = 0;
    auto      natom     = atomsConst().size();
    std::map<InteractionType, double> energies;
    // With SQE the charges depend on the positions of the atoms and virtual
    // sites only, not on those of the shells, see QgenAcm::solveSQE. That
    // holds for EEM too if the fixed charges are assigned to the atoms, see
    // FixedCharges::Atom. If the caller does not need the relaxed shells,
    // only the virtual sites are constructed, as the force calculation
    // would, and one round suffices.
    bool shellsMatter = (needCoords ||
                         !((pd->interactionPresent(InteractionType::BONDCORRECTIONS) &&
                            pd->chargeGenerationAlgorithm() == ChargeGenerationAlgorithm::SQE) ||
                           FixedCharges::Atom == fixedCharges(pd)));
    if (!shellsMatter && topology_.hasVsites())
    {
        Coordinates x(*coords);
        forceComp->constructVsiteCoordinates(&topology_, &x);
        *coords = x.toRVec();
    }
    do
    {
        EemRms = 0;
        auto eqgen = fraghandler_.generateCharges(msg_handler, getMolname(),
                                                   *coords, pd, atoms(),
                                                   symmetric_charges_);
        if (eQgen::OK == eqgen)
        {
            // The purpose of this force calculation is to minimize shell
            // positions and to place virtual sites. For molecules that have
            // neither it is a no-op and would still incur a full (discarded)
            // energy evaluation, so skip it in that common case.
            if (shellsMatter && (haveShells() || topology_.hasVsites()))
            {
                forceComp->compute(msg_handler, pd, &topology_,
                                   coords, forces, &energies);
            }
            std::vector<double> qnew;
            fraghandler_.fetchCharges(msg_handler, &qnew);
            GMX_RELEASE_ASSERT(qold.size()==qnew.size(), "Cannot fetch new charges");
            for (size_t i = 0; i < qnew.size(); i++)
            {
                EemRms  += gmx::square(qnew[i] - qold[i]);
                qold[i]  = qnew[i];
            }
            EemRms   /= natom;
            converged = (EemRms < qTolerance_) || !haveShells() || !shellsMatter;
        }
        else if (eQgen::NOSUPPORT == eqgen)
        {
            imm = ACTMessage::MissingChargeGenerationParameters;
        }
        else
        {
            imm = ACTMessage::ChargeGeneration;
        }
        iter++;
    }
    while (imm == ACTMessage::OK && (!converged) && (iter < maxQiter_));
    if (ACTMessage::OK == imm)
    {
        if (!converged)
        {
            printf("Alexandria Charge Model did not converge to %g. rms: %g\n",
                   qTolerance_, sqrt(EemRms));
        }
        auto myatoms = atoms();
        for(size_t i = 0; i < natom; i++)
        {
            (*myatoms)[i].setCharge(qold[i]);
        }
        // Loop over qtype properties
        for(auto qp = qProps_.begin(); qp < qProps_.end(); ++qp)
        {
            qp->qPact()->setQ(atomsConst());
            //! \todo Is this correct? Should not each qp have it's own coordinates?
            //qp->qPact()->setX(*coords);
        }
    }
    return imm;
}

size_t ACTMol::setMultipoleConformations()
{
    auto &cd = conformationData_[3];
    std::vector<const std::vector<gmx::RVec> *> xs;
    for (const auto &qp : qProps_)
    {
        const auto &qm = qp.qPqmConst();
        if (qm.hasMultipole(MolPropObservable::DIPOLE) || qm.hasMultipole(MolPropObservable::QUADRUPOLE))
        {
            xs.push_back(&qp.qPactConst().x());
        }
    }
    // All structures again, setX resizes the arrays for another number
    cd.confs.clear();
    cd.confs.resize(xs.size());
    for (size_t c = 0; c < xs.size(); c++)
    {
        cd.setX(c, *xs[c]);
    }
    return xs.size();
}

void ACTMol::updateQprops(const ForceField          *pd,
                          const ForceComputer       *forceComp,
                          std::vector<gmx::RVec>    *forces)
{
    std::map<InteractionType, double> energies;
    auto myatoms = atoms();
    for(auto qp = qProps_.begin(); qp < qProps_.end(); ++qp)
    {
        auto qcalc = qp->qPact();
        qcalc->setQ(*myatoms);
        auto myx = qcalc->x();
        // Only needed to place virtual sites; for topologies without vsites it
        // would be a no-op and still incur a full (discarded) energy evaluation.
        if (topology_.hasVsites())
        {
            forceComp->compute(nullptr, pd, &topology_, &myx, forces, &energies);
        }
        //! \todo, likely we should not change the coordinates here, just the charges
        qcalc->setX(myx);
    }
}

void ACTMol::minimizeShells(MsgHandler                *msghandler,
                            const ForceField          *pd,
                            const ForceComputer       *forceComp,
                            std::vector<gmx::RVec>    *coords,
                            std::vector<gmx::RVec>    *forces)
{
    // If we have shells, we still have to minimize them,
    // but we may want to know the energies anyway.
    std::map<InteractionType, double> energies;
    forceComp->compute(msghandler, pd, &topology_, coords,
                       forces, &energies);
}

/*! \brief Check that particles without Coulomb pairs did not get a charge
 * \param[in] atoms     The particles with their charges
 * \param[in] uncharged Whether each was left out, see Topology::unchargedParticles
 * \param[in] molname   The molecule, for the message
 * \throws gmx::InternalError if one has a charge
 */
static void checkUncharged(const std::vector<ActAtom> &atoms,
                           const std::vector<char>    &uncharged,
                           const std::string          &molname)
{
    for (size_t i = 0; i < atoms.size() && i < uncharged.size(); i++)
    {
        if (uncharged[i] && (atoms[i].charge() != 0 || atoms[i].chargeVS() != 0))
        {
            GMX_THROW(gmx::InternalError(gmx::formatString("Particle %zu of %s gets charge %g, but its charge is fixed at zero in the force field, such that its Coulomb pairs were left out. Call ACTMol::setChargesFromForceField(false) before GenerateTopology.",
                                                           i + 1, molname.c_str(), atoms[i].charge()).c_str()));
        }
    }
}

void ACTMol::setCharges(MsgHandler        *msghandler,
                        const ForceField  *pd,
                        const std::string &qread)
{
    std::vector<double> qnew;
    const Experiment *exper = findExperimentConst(JobType::OPT);
    if (nullptr == exper)
    {
        exper  = findExperimentConst(JobType::TOPOLOGY);
    }
    auto myatoms = atoms();
    size_t nRealAtoms = 0;
    for (const auto &atom : *myatoms)
    {
        if (atom.pType() == ActParticle::Atom)
        {
            nRealAtoms += 1;
        }
    }
    if (nullptr != exper)
    {
        for (auto &ca : exper->calcAtomConst())
        {
            if (!ca.hasCharge(qread))
            {
                break;
            }
            qnew.push_back(ca.charge(qread));
        }
    }
    // All atoms need a charge
    if (qnew.size() != nRealAtoms)
    {
        msghandler->msg(ACTStatus::Error, ACTMessage::NoMolpropCharges,
                        getMolname());
        return;
    }
    size_t j = 0;
    for(size_t i = 0; i < myatoms->size(); i++)
    {
        if ((*myatoms)[i].pType() == ActParticle::Atom)
        {
            (*myatoms)[i].setCharge(qnew[j++]);
        }
    }
    // The charge of a shell is subtracted from its core, the atoms
    // have their charges by now
    for(size_t i = 0; i < myatoms->size(); i++)
    {
        if ((*myatoms)[i].pType() == ActParticle::Shell)
        {
            const auto &pId = (*myatoms)[i].ffType();
            if (!pd->hasParticleType(pId))
            {
                msghandler->msg(ACTStatus::Error, ACTMessage::AtomTypes,
                                getMolname());
                return;
            }
            auto q    = pd->findParticleType(pId)->charge();
            auto core = (*myatoms)[i].parents()[0];
            (*myatoms)[i].setCharge(q);
            (*myatoms)[core].setCharge((*myatoms)[core].charge()-q);
        }
    }
    checkUncharged(*myatoms, topology_.unchargedParticles(), getMolname());
    fraghandler_.setCharges(*myatoms);
}

void ACTMol::setCharges(MsgHandler       *msghandler,
                        const ForceField *pd)
{
    auto myatoms = atoms();
    msghandler->msg(ACTStatus::Info,
                    gmx::formatString("Using charges from force field for %s", getMolname().c_str()));
    for (size_t i = 0; i < myatoms->size(); i++)
    {
        const auto atype = (*myatoms)[i].ffType();
        auto ptype = pd->findParticleType(atype);
        auto qval  = ptype->parameterConst("charge").value();
        (*myatoms)[i].setCharge(qval);
    }
    fraghandler_.setCharges(*myatoms);
}

void ACTMol::setCharges(const std::vector<double> &qcustom)
{
    auto myatoms = atoms();
    if (qcustom.size() != myatoms->size())
    {
        GMX_THROW(gmx::InvalidInputError(gmx::formatString("%zu charges for %zu particles of %s", qcustom.size(), myatoms->size(), getMolname().c_str()).c_str()));
    }
    for (size_t i = 0; i < myatoms->size(); i++)
    {
        (*myatoms)[i].setCharge(qcustom[i]);
    }
    checkUncharged(*myatoms, topology_.unchargedParticles(), getMolname());
    fraghandler_.setCharges(*myatoms);
}

void ACTMol::setCharges(MsgHandler       *msghandler,
                        const ChargeMap  &qmap,
                        bool              shared)
{
    fraghandler_.setCharges(msghandler, qmap, shared);
    if (!fraghandler_.fetchCharges(atoms()))
    {
        msghandler->msg(ACTStatus::Error,
                        gmx::formatString("Mismatch in number of atoms between fragmenthandler and topology"));
    }
    checkUncharged(*atoms(), topology_.unchargedParticles(), getMolname());
}
                        
void ACTMol::generateCharges(MsgHandler                *msghandler,
                             ForceField                *pd,
                             const ForceComputer       *forceComp,
                             ChargeGenerationAlgorithm  algorithm,
                             std::vector<gmx::RVec>    *coords,
                             std::vector<gmx::RVec>    *forces,
                             bool                       updateQProps,
                             bool                       needCoords)
{
    if (algorithm == ChargeGenerationAlgorithm::Read ||
        algorithm == ChargeGenerationAlgorithm::Custom ||
        algorithm == ChargeGenerationAlgorithm::NONE)
    {
        return;
    }
    bool converged   = false;

    //! \todo check whether this needed
    std::map<InteractionType, double> energies;
    auto myatoms = atoms();
    fraghandler_.setChargeGenerationAlgorithm(algorithm);
    switch (algorithm)
    {
    case ChargeGenerationAlgorithm::ESP:
        {
            // With shells, the charges change by a factor of 5 to 10
            // less in each iteration, molecules such as butanol need
            // about ten iterations.
            int    maxiter = 25;
            int    iter    = 0;
            // Only fit charges to the first ESP dataset.
            bool   foundESP = false;
            
            // Init Qgresp should be called before this!
            for(auto qp = qProps_.begin(); qp < qProps_.end() && !foundESP; ++qp)
            {
                auto qresp = qp->qgenResp();
                if (qresp->nEsp() == 0)
                {
                    continue;
                }
                foundESP = true;
                qresp->setAtomSymmetry(symmetric_charges_);
                double epsilonr;
                epsilonr = pd->epsilonr();
                // Use the coordinate belonging to this RESP data
                auto myx = qresp->coords();
                forceComp->compute(msghandler, pd, &topology_, &myx,
                                   forces, &energies);
                qresp->updateAtomCoords(myx);
                qresp->optimizeCharges(msghandler, epsilonr);
                qresp->calcPot(msghandler, epsilonr);
                qp->copyRespQ();
                do
                {
                    // Check whether charges have changed
                    double dq2 = 0;
                    for (size_t i = 0; i < myatoms->size(); i++)
                    {
                        //! \todo what about shells?
                        double qrq = qresp->getCharge(i);
                        dq2 += gmx::square((*myatoms)[i].charge() - qrq);
                        (*myatoms)[i].setCharge(qrq);
                    }
                    // Copy charges to topology
                    forceComp->compute(msghandler, pd, &topology_, &myx,
                                       forces, &energies);
                    qresp->updateAtomCoords(myx);
                    qresp->optimizeCharges(msghandler, epsilonr);
                    qresp->calcPot(msghandler, epsilonr);
                    qp->copyRespQ();
                    // If the system is polarizable we need to iterate until convergence since different charges
                    // will give different shell positions which in turn will give different shell positions.
                    converged = (dq2 < qTolerance_) || !pd->polarizable();
                    iter++;
                }
                while ((!converged) && (iter < maxiter));
                if (converged)
                {
                    for (size_t i = 0; i < myatoms->size(); i++)
                    {
                        (*myatoms)[i].setCharge(qresp->getCharge(i));
                    }
                    //! \todo not sure whether this is needed but why not.
                    *coords = myx;
                    // Copy charges to fragments
                    fraghandler_.setCharges(*myatoms);
                }
                else
                {
                    msghandler->msg(ACTStatus::Error, ACTMessage::ChargeGeneration,
                                    getMolname());
                    return;
                }
            }
            if (!foundESP)
            {
                msghandler->msg(ACTStatus::Error, ACTMessage::ChargeGeneration,
                                "No ESP data found to fit charges to, check your input.");
            }
        }
        break;
    case ChargeGenerationAlgorithm::EEM:
    case ChargeGenerationAlgorithm::SQE:
        {
            // Without charges the compound cannot be used
            auto imm = GenerateAcmCharges(msghandler, pd, forceComp, coords, forces, needCoords);
            if (ACTMessage::OK != imm)
            {
                msghandler->msg(ACTStatus::Error, imm, getMolname());
            }
        }
        break;
    default:
        break;
    }
    if (msghandler->ok() && updateQProps)
    {
        updateQprops(pd, forceComp, forces);
    }
}

void ACTMol::PrintConformation(const char                   *fn,
                               const std::vector<gmx::RVec> &coords,
                               bool                          writeShells,
                               const matrix                  box)
{
    const auto title = gmx::formatString("%s processed by ACT - The Alexandria Chemistry Toolkit", getMolname().c_str());

    int        model_nr      = 1;
    char       chain         = ' ';
    auto       itype         = InteractionType::BONDS;
    auto       top           = topology();
    // The bonds with whole orders, as a PDB file has them: an aromatic
    // ring as a Kekule structure, see wholeBondOrders
    std::vector<PdbBond> conect;
    if (top->hasEntry(itype))
    {
        // The atoms alone, without shells and virtual sites
        const auto      &particles = top->atoms();
        std::vector<int> atomOf(particles.size(), -1);
        std::vector<int> elements;
        std::vector<gmx::RVec> xatoms;
        for (size_t i = 0; i < particles.size(); i++)
        {
            if (particles[i].pType() == ActParticle::Atom)
            {
                atomOf[i] = static_cast<int>(elements.size());
                elements.push_back(particles[i].atomicNumber());
                xatoms.push_back(coords[i]);
            }
        }
        std::vector<std::pair<int, int>> pairs;
        std::vector<double>              orders;
        for (const auto &b : top->entry(itype))
        {
            conect.push_back({ b->atomIndex(0), b->atomIndex(1), 1 });
            pairs.emplace_back(atomOf[b->atomIndex(0)], atomOf[b->atomIndex(1)]);
            orders.push_back(b->bondOrder());
        }
        const bool onAtoms = std::all_of(pairs.begin(), pairs.end(),
                                         [](const auto &p) { return p.first >= 0 && p.second >= 0; });
        const auto whole   = onAtoms ? wholeBondOrders(elements, xatoms, pairs, orders, totalCharge())
                                     : std::vector<int>();
        // Without whole orders each bond is listed once, as a single bond
        for (size_t k = 0; k < whole.size() && k < conect.size(); k++)
        {
            conect[k].order = whole[k];
        }
    }
    auto       epbc          = epbcNONE;
    if (det(box_) > 0)
    {
        epbc = epbcXYZ;
    }
    FILE *fp = gmx_ffopen(fn, "w");
    if (writeShells)
    {
        pdbWriter(fp, title.c_str(), topology_.atoms(), 
                  coords, topology_.residueNames(),
                  epbc, box, chain, model_nr, {},
                  conect);
    }
    else
    {
        pdbWriter(fp, title.c_str(), topology_.atoms(),
                  coords, topology_.residueNames(),
                  epbc, box, chain, model_nr, realAtoms_,
                  conect, true);
    }
    gmx_ffclose(fp);
}

//! \brief Add information on a tensor to the commercials
static void add_tensor(std::vector<std::string> *commercials,
                       const std::string        &title,
                       const char               *unit,
                       const std::vector<double> &Q)
{
    double fac = convertFromGromacs(1.0, unit);
    commercials->emplace_back("");
    commercials->push_back(title);
    commercials->push_back(gmx::formatString("  ( %6.2f %6.2f %6.2f )", fac*Q[0], fac*Q[1], fac*Q[2]));
    commercials->push_back(gmx::formatString("  (        %6.2f %6.2f )", fac*Q[3], fac*Q[4]));
    commercials->push_back(gmx::formatString("  (               %6.2f )", fac*Q[5]));
}

std::string ACTMol::levelOfTheory()
{
    std::string s;
    if (!method_.empty() && !basis_.empty())
    {
        s = method_ + "/" + basis_;
    }
    return s;
}

std::vector<std::string> ACTMol::generateCommercials(MsgHandler                   *msghandler,
                                                     const ForceField             *pd,
                                                     const ForceComputer          *forceComp,
                                                     const std::vector<gmx::RVec> &coords)
{
    double                   T = -1;
    const std::string        myref;
    const std::string        mylot       = levelOfTheory();
    std::vector<std::string> commercials;

    commercials.emplace_back("");
    commercials.push_back(gmx::formatString("Molecule information for %s", getMolname().c_str()));
    commercials.emplace_back("-----------------------------------------------");
    commercials.push_back(gmx::formatString("Formula      = %s", formula().c_str()));
    commercials.push_back(gmx::formatString("Total Mass   = %.3f (Da)", totalMass()));
    commercials.push_back(gmx::formatString("Total Charge = %d (e)", totalCharge()));
    commercials.push_back(gmx::formatString("Multiplicity = %d", totalMultiplicity()));

    for(auto qp = qProps_.begin(); qp < qProps_.end(); ++qp)
    {    
        auto qcalc = qp->qPact();
        const auto qelec = qp->qPqmConst();
        qcalc->setQ(atomsConst());
        qcalc->setX(coords);
        qcalc->initializeMoments();
        qcalc->calcMoments();
        
        T = -1;
        for(auto &mpo : mpoMultiPoles)
        {
            MolecularMultipole *gp = nullptr;
            for(const auto jt : { JobType::OPT, JobType::TOPOLOGY })
            {
                if (hasQMProperty(mpo, T, jt))
                {
                    gp = static_cast<MolecularMultipole *>(qmProperty(mpo, T, jt).get());
                    break;
                }
            }
            if (gp)
            {
                if (qelec.hasMultipole(mpo))
                {
                    const auto mymu = qelec.getMultipole(msghandler, mpo);
                    commercials.emplace_back("");
                    commercials.push_back(gmx::formatString("%s %s (%s)\n",
                                                            mylot.c_str(), mpo_name(mpo), gp->getUnit()));
                    for(auto &fmp : formatMultipole(mpo, mymu))
                    {
                        commercials.push_back(fmp);
                    }
                }
                if (qcalc->hasMultipole(mpo))
                {
                    const auto mymu = qcalc->getMultipole(msghandler, mpo);
                    commercials.emplace_back("");
                    commercials.push_back(gmx::formatString("Alexandria %s (%s)\n", mpo_name(mpo), gp->getUnit()));
                    for(auto &fmp : formatMultipole(mpo, mymu))
                    {
                        commercials.push_back(fmp);
                    }
                }
            }
        }
    
        if (pd->polarizable())
        {
            qcalc->calcPolarizability(msghandler, pd, topology(), forceComp);
            auto acalc = qcalc->polarizabilityTensor();
            const std::vector<double> ac = { acalc[XX][XX], acalc[XX][YY], acalc[XX][ZZ],
                                       acalc[YY][YY], acalc[YY][ZZ], acalc[ZZ][ZZ] };
            auto unit = mpo_unit2(MolPropObservable::POLARIZABILITY);
            add_tensor(&commercials, "Alexandria Polarizability components (A^3)", unit, ac);
            double fac = convertFromGromacs(1.0, unit);

            commercials.push_back(gmx::formatString("Alexandria Isotropic Polarizability: %.2f (A^3)\n",
                                                    fac*qcalc->isotropicPolarizability()));
            commercials.push_back(gmx::formatString("Alexandria Anisotropic Polarizability: %.2f (A^3)\n",
                                                    fac*qcalc->anisotropicPolarizability()));
        
            T = -1;
            if (qelec.hasPolarizability())
            {
                auto aelec = qelec.polarizabilityTensor();
                const std::vector<double> ae = { aelec[XX][XX], aelec[XX][YY], aelec[XX][ZZ],
                                           aelec[YY][YY], aelec[YY][ZZ], aelec[ZZ][ZZ] };

                add_tensor(&commercials, gmx::formatString("%s + Polarizability components (A^3)", mylot.c_str()),
                           unit, ae);
                commercials.push_back(gmx::formatString("%s Isotropic Polarizability: %.2f (A^3)\n",
                                                        mylot.c_str(), fac*qelec.isotropicPolarizability()));
                commercials.push_back(gmx::formatString("%s Anisotropic Polarizability: %.2f (A^3)\n",
                                                        mylot.c_str(), fac*qelec.anisotropicPolarizability()));
            }
        }
    }
    commercials.emplace_back("-----------------------------------------------");
    return commercials;
}

void ACTMol::PrintTopology(MsgHandler                   *msg_handler,
                           const char                   *fn,
                           const ForceField             *pd,
                           const ForceComputer          *forceComp,
                           const std::vector<gmx::RVec> &coords,
                           bool                          bITP)
{
    t_mols  printmol;
    FILE   *fp = gmx_ffopen(fn, "w");

    if (!getMolname().empty())
    {
        printmol.name = strdup(getMolname().c_str());
    }
    else if (!formula().empty())
    {
        printmol.name = strdup(formula().c_str());
    }
    else
    {
        printmol.name = strdup("Unknown");
    }

    printmol.nr = 1;
    auto commercials = generateCommercials(msg_handler, pd, forceComp, coords);

    print_top_header(msg_handler, fp, pd, &topology_, commercials, bITP);
    // With more than one compound each is a molecule in GROMACS. Their
    // names are those in the name of the system, separated by #, or
    // else the names or formulae of the compounds.
    bool        written   = false;
    const auto &compounds = fraghandler_.topologies();
    if (compounds.size() > 1)
    {
        auto names = gmx::splitDelimitedString(printmol.name, '#');
        if (names.size() != compounds.size())
        {
            names.clear();
            for (const auto &f : fragments())
            {
                names.push_back(f.iupac().empty() ? f.formula() : f.iupac());
            }
        }
        written = write_top_compounds(msg_handler, fp, printmol.name, names, compounds,
                                      &topology_, pd, !bITP);
    }
    if (!written)
    {
        write_top(msg_handler, fp, printmol.name, &topology_, pd);
        if (!bITP)
        {
            print_top_mols(fp, printmol.name, 1, &printmol);
        }
    }
    if (msg_handler->verbose())
    {
        for (auto itype : topology_.interactionTypes())
        {
            if (!pd->interactionPresent(itype))
            {
                continue;
            }
            auto  &fs    = pd->findForcesConst(itype);
            auto   ftype = fs.potential();
            size_t n     = topology_.nonBondedPairs().hasType(itype) ?
                topology_.nonBondedPairs().range(itype).size() : topology_.entry(itype).size();
            printf("There are %4zu %s interactions\n", n, potentialToString(ftype).c_str());
        }
        for (auto i = commercials.begin(); (i < commercials.end()); ++i)
        {
            printf("%s\n", i->c_str());
        }
    }

    sfree(printmol.name);
    
    gmx_ffclose(fp);
}

void ACTMol::GenerateCube(MsgHandler                   *msghandler,
                          const ForceField             *pd,
                          const std::vector<gmx::RVec> &coords,
                          const ForceComputer          *forceComp,
                          real                          spacing,
                          real                          border,
                          const char                   *reffn,
                          const char                   *pcfn,
                          const char                   *pdbdifffn,
                          const char                   *potfn,
                          const char                   *rhofn,
                          const char                   *hisfn,
                          const char                   *difffn,
                          const char                   *diffhistfn,
                          const gmx_output_env_t       *oenv)
{
    auto  iChargeDistributionType = pd->chargeDistribution();
    
    if (potfn || hisfn || rhofn || difffn || pdbdifffn)
    {
        char   *act_version = (char *)"act v0.99b";
        double  epsilonr;
        epsilonr = pd->epsilonr();
        int index = 0;
        for(auto qc = qProps_.begin(); qc < qProps_.end(); ++qc)
        {
            const auto qref  = qc->qPqmConst();
            auto qresp = qc->qgenResp();
            if (0 < qresp->nEsp())
            {
                // We have ESP data!
                auto qcalc = qc->qPact();
                // This code will overwrite files if there are more than one ESP data set
                qcalc->setQ(atomsConst());
                //! \todo Check but we should likely not update coords
                // qcalc->setX(coords);
                // Relax shells, position vsites etc. etc.
                auto myx = qresp->coords();
                std::vector<gmx::RVec>            forces(atomsConst().size());
                std::map<InteractionType, double> energies;
                forceComp->compute(msghandler, pd, topology(),
                                   &myx, &forces, &energies);
                qresp->updateAtomCoords(myx);
                qresp->updateAtomCharges(msghandler, atomsConst());
                qresp->updateZeta(atomsConst(), pd);
                qresp->calcPot(msghandler, epsilonr);
                qresp->potcomp(pcfn, oenv);
                if (pdbdifffn)
                {
                    // The number of the data set goes in front of the file name
                    std::filesystem::path pdbx(pdbdifffn);
                    pdbx.replace_filename(gmx::formatString("%d_%s", index++,
                                                            pdbx.filename().string().c_str()));
                    qresp->writePdbComparison(atomsConst(), pdbx.string());
                }
                /* This has to be done before the grid is f*cked up by
                   writing a cube file */
                QgenResp qCalc(*qresp);
                QgenResp grref(*qresp);
            
                if (reffn)
                {
                    grref.setAtomInfo(msghandler, atomsConst(), pd, totalCharge());
                    grref.updateAtomCoords(coords);
                    grref.setAtomSymmetry(symmetric_charges_);
                    grref.readCube(reffn, FALSE);
                    qCalc.copyGrid(grref);
                }
                else
                {
                    qCalc.makeGrid(spacing, border, coords);
                }
                qCalc.calcPot(msghandler, epsilonr);
                if (rhofn)
                {
                    const std::string buf = gmx::formatString("Electron density generated by %s based on %s charges",
                                                              act_version, 
                                                              chargeDistributionTypeName(iChargeDistributionType).c_str());
                    qCalc.calcRho();
                    qCalc.writeRho(rhofn, buf, oenv);
                }
                if (potfn)
                {
                    const std::string buf = gmx::formatString("Potential generated by %s based on %s charges",
                                                              act_version,
                                                              chargeDistributionTypeName(iChargeDistributionType).c_str());
                    qCalc.writeCube(potfn, buf, oenv);
                }
                if (hisfn)
                {
                    const std::string buf = gmx::formatString("Potential generated by %s based on %s charges",
                                                              act_version,
                                                              chargeDistributionTypeName(iChargeDistributionType).c_str());
                    qCalc.writeHisto(hisfn, buf, oenv);
                }
                if (difffn || diffhistfn)
                {
                    const std::string buf = gmx::formatString("Potential difference generated by %s based on %s charges",
                                                              act_version,
                                                              chargeDistributionTypeName(iChargeDistributionType).c_str());
                    
                    qCalc.writeDiffCube(&grref, difffn, diffhistfn, buf, oenv, 0);
                }
            }
        }
    }
}
        
void ACTMol::getHarmonics()
{
    for(auto &mpo : { MolPropObservable::FREQUENCY, 
                      MolPropObservable::INTENSITY })
    {
        for (const auto &ee : experimentConst())
        {
            if (ee.hasMolPropObservable(mpo))
            {
                const std::vector<std::unique_ptr<GenericProperty> > &harm = ee.propertyConst(mpo);
                for(auto &ff : harm[0]->getVector())
                {
                    if (mpo == MolPropObservable::FREQUENCY)
                    {
                        ref_frequencies_.push_back(ff);
                    }
                    else
                    {
                        ref_intensities_.push_back(ff);
                    }
                }
                break;
            }
        }
    }
}

void ACTMol::getExpProps(MsgHandler                                 *msghandler,
                         const ForceField                           *pd,
                         const std::map<MolPropObservable, iqmType> &iqm,
                         real                                        watoms,
                         int                                         maxESP)
{
    const std::vector<double> vec;
    const std::string   myref;
    const std::string   mylot;
    
    auto &myatoms = atomsConst();
    if (myatoms.empty())
    {
        msghandler->msg(ACTStatus::Error,
                        gmx::formatString("No atoms to fetch experimental properties for %s.",
                                          getMolname().c_str()));
        return;
    }
    bool foundNothing = true;
    msghandler->msg(ACTStatus::Debug,
                    gmx::formatString("Found %zu experiments for %s",
                                      experimentConst().size(),
                                      getMolname().c_str()));
    for (const auto &myexp : experimentConst())
    {
        bool     qprop = false;
        const auto&     xcoords = myexp.getCoordinates();
        if (xcoords.empty())
        {
            msghandler->msg(ACTStatus::Warning,
                            gmx::formatString("No atomic coordinates for %s in experiment %s/%s datafile %s",
                                              getMolname().c_str(),
                                              myexp.getMethod().c_str(), myexp.getBasisset().c_str(),
                                              myexp.getDatafile().c_str()));
            continue;
        }
        const auto xatom = experCoords(xcoords);
        ACTQprop actq(myatoms, xatom);
        auto     qelec = actq.qPqm();
        auto     qcalc = actq.qPact();
        auto    &props = myexp.propertiesConst();
        setBasisset(myexp.getBasisset());
        setMethod(myexp.getMethod());
        for (auto &prop : props)
        {
            // Check whether this property is in the "Wanted" list
            if (!iqm.empty())
            {
                const auto iter = iqm.find(prop.first);
                if (iqm.end() == iter)
                {
                    continue;
                }
            }
            // Fetch the property from this experiment
            auto &gp = myexp.propertyConst(prop.first);
            msghandler->msg(ACTStatus::Debug,
                            gmx::formatString("Found %zu %s values for %s",
                                              gp.size(),
                                              mpo_name(prop.first),
                                              getMolname().c_str()));
            switch (prop.first)
            {
            case MolPropObservable::POTENTIAL:
                {
                    auto qgr = actq.qgenResp();
                    qgr->setChargeDistributionType(pd->chargeDistribution());
                    qgr->setAtomInfo(msghandler, atomsConst(), pd, totalCharge());
                    qgr->updateAtomCoords(xatom);
                    qgr->setAtomSymmetry(symmetric_charges_);
                    qgr->summary(msghandler);
                    size_t natoms = nRealAtoms();
                        
                    // The same points in each run, in each process and on
                    // each platform: the seed is made of the names of the
                    // molecule and the calculation, and the numbers of the
                    // generator are used as they are, since the standard
                    // distributions differ between libraries
                    uint32_t seed = 2166136261U;
                    for (const std::string &name : { getMolname(), myexp.getMethod(), myexp.getBasisset(),
                                                     myexp.getDatafile() })
                    {
                        for (const unsigned char ch : name)
                        {
                            seed = (seed ^ ch)*16777619U;
                        }
                        seed = (seed ^ 0xffU)*16777619U;
                    }
                    std::mt19937 gen(seed);
                    const auto   uniform = [](std::mt19937 &g)
                    {
                        return (static_cast<double>(g()) + 0.5)/4294967296.0;
                    };
                    double       cutoff  = 0.01*maxESP;

                    auto &eee = prop.second;
                    for (size_t k = 0; k < eee.size(); k++)
                    {
                        auto *esp = static_cast<const ElectrostaticPotential *>(eee[k].get());
                        auto  xyz = esp->xyz();
                        auto  V   = esp->V();
                        for(size_t ll = 0; ll < V.size(); ll++)
                        {
                            auto val = uniform(gen);
                            if ((ll >= natoms || watoms > 0) && val <= cutoff)
                            {
                                qgr->addEspPoint(xyz[ll][XX], xyz[ll][YY], xyz[ll][ZZ], V[ll]);
                            }
                        }
                        msghandler->msg(ACTStatus::Debug,
                                        gmx::formatString("Found %zu potential points for %s",
                                                          V.size(), getMolname().c_str()));
                    }
                    qprop = true;
                }
                break;
            case MolPropObservable::DIPOLE:
            case MolPropObservable::QUADRUPOLE:
            case MolPropObservable::OCTUPOLE:
            case MolPropObservable::HEXADECAPOLE:
                {
                    for(auto mygp = gp.begin(); mygp < gp.end(); ++mygp)
                    {
                        auto *multprop = static_cast<const MolecularMultipole *>(mygp->get());
                        qelec->setMultipole(msghandler, prop.first, multprop->getVector());
                        qprop = true;
                    }
                }
                break;
            case MolPropObservable::POLARIZABILITY:
                {
                    for(auto mygp = gp.begin(); mygp < gp.end(); ++mygp)
                    {
                        auto *polprop = static_cast<const MolecularPolarizability *>(mygp->get());
                        qelec->setPolarizabilityTensor(polprop->getTensor());
                        qprop = true;
                    }
                }
                break;
            case MolPropObservable::INTERACTIONENERGY:
                {
                    for(auto mygp = gp.begin(); mygp < gp.end(); ++mygp)
                    {
                        auto *ieprop = static_cast<const MolecularEnergy *>(mygp->get());
                        energy_.insert(std::pair<MolPropObservable, double>(prop.first, ieprop->getValue()));
                        foundNothing = false;
                    }
                }
                break;
            case MolPropObservable::ELECTROSTATICS:
            case MolPropObservable::INDUCTION:
            case MolPropObservable::EXCHANGE:
            case MolPropObservable::VDWCORRECTION:
            case MolPropObservable::INDUCTIONCORRECTION:
            case MolPropObservable::DISPERSION:
            case MolPropObservable::DELTAE0:
            case MolPropObservable::DHFORM:
            case MolPropObservable::DGFORM:
            case MolPropObservable::ZPE:
                {
                    for(auto mygp = gp.begin(); mygp < gp.end(); ++mygp)
                    {
                        auto *eprop = static_cast<const MolecularEnergy *>(mygp->get());
                        energy_.insert(std::pair<MolPropObservable, double>(prop.first, eprop->getValue()));
                        foundNothing = false;
                    }
                }
                break;
            case MolPropObservable::CHARGE:
            case MolPropObservable::FREQUENCY:
            case MolPropObservable::INTENSITY:
            case MolPropObservable::HF:
            case MolPropObservable::CHARGETRANSFER:
            case MolPropObservable::DSFORM:
            case MolPropObservable::ENTROPY:
            case MolPropObservable::STRANS:
            case MolPropObservable::SROT:
            case MolPropObservable::SVIB:
            case MolPropObservable::SELEC:
            case MolPropObservable::CP:
            case MolPropObservable::CV:
            case MolPropObservable::CVTRANS:
            case MolPropObservable::CVROT:
            case MolPropObservable::CVVIB:
            case MolPropObservable::CVELEC:
                break;
            case MolPropObservable::COORDINATES:
                foundNothing = false;
                break;
            }
        }
        if (qprop)
        {
            //! \todo Check whether this is needed. Likely it is here, since it is the first time.
            qcalc->setQandX(atomsConst(), xatom);
            qcalc->initializeMoments();
            qcalc->calcMoments(msghandler);
            qProps_.push_back(std::move(actq));
            foundNothing = false;
        }
    }
    if (foundNothing)
    {
        ACTQprop actq(topology()->atoms(), xOriginal());
        qProps_.push_back(std::move(actq));
        msghandler->msg(ACTStatus::Warning, ACTMessage::NoData, 
                        gmx::formatString("Did not find any data for %s", getMolname().c_str()));
    }
}

CommunicationStatus ACTMol::BroadCast(const CommunicationRecord *cr, int root, MPI_Comm comm)
{
    auto cs = MolProp::BroadCast(cr, root, comm);
    if (CommunicationStatus::OK == cs)
    {
        int ims = static_cast<int>(dataset_type_);
        cr->bcast(&ims, comm);
        set_datasetType(static_cast<iMolSelect>(ims));
    }
    return cs;
}

} // namespace alexandria
