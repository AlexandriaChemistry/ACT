/*
 * This source file is part of the Alexandria Chemistry Toolkit.
 *
 * Copyright (C) 2022-2026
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
 * \author David van der Spoel <david.vanderspoel@icm.uu.se>
 */
#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>
#include <random>
#include <string>
#include <vector>

#include "act/alexandria/alex_modules.h"
#include "act/alexandria/confighandler.h"
#include "act/alexandria/molhandler.h"
#include "act/alexandria/train_utility.h"
#include "act/basics/act_particle.h"
#include "act/basics/chargemodel.h"
#include "act/basics/interactiontype.h"
#include "act/basics/msg_handler.h"
#include "act/forcefield/forcefield_xml.h"
#include "act/forcefield/potential.h"
#include "act/forces/forcecomputer.h"
#include "act/forces/forcecomputerstatistics.h"
#include "act/forces/simd_information.h"
#include "act/import/compound_reader.h"
#include "act/import/import.h"
#include "act/molprop/molprop_xml.h"
#include "act/properties/b2data.h"
#include "act/properties/dimergenerator.h"
#include "act/properties/princ.h"
#include "act/properties/ringpolymer.h"
#include "act/statistics/statistics.h"
#include "act/topology/actmol.h"
#include "act/utility/jsontree.h"
#include "act/utility/memory_check.h"
#include "act/utility/output_environment.h"
#include "act/utility/stringutil.h"
#include "act/utility/timings.h"
#include "gromacs/commandline/filenm.h"
#include "gromacs/commandline/pargs.h"
#include "gromacs/fileio/filetypes.h"
#include "gromacs/fileio/oenv.h"
#include "gromacs/fileio/xvgr.h"
#include "gromacs/math/functions.h"
#include "gromacs/math/units.h"
#include "gromacs/math/vec.h"
#include "gromacs/math/vectypes.h"
#include "gromacs/mdtypes/md_enums.h"
#include "gromacs/utility/basedefinitions.h"
#include "gromacs/utility/exceptions.h"
#include "gromacs/utility/gmxassert.h"
#include "gromacs/utility/real.h"
#include "gromacs/utility/stringutil.h"
#include "secondvirial.h"

namespace alexandria
{

//! Map b2Type to string
const std::map<b2Type, std::string> b2Type2str = {
    { b2Type::Classical, "B2(Classical)" },
    { b2Type::Force, "B2(Force)" },
    { b2Type::Torque1, "B2(Torque1)" },
    { b2Type::Torque2, "B2(Torque2)" },
    { b2Type::Total, "B2(Total)" }
};                    

const std::string &b2TypeToString(b2Type b2t)
{
    return b2Type2str.find(b2t)->second;
}

void forceFieldSummary(JsonTree      *jtree,
                       const ForceField *pd)
{
    jtree->addObject(JsonTree("Force field file", pd->filename()));
    jtree->addObject(JsonTree("Created", pd->timeStamp()));
    jtree->addObject(JsonTree("Checksum", pd->checkSum()));
    jtree->addObject(JsonTree("Polarizable", yesno_names[pd->polarizable()]));
    jtree->addObject(JsonTree("Charge generation", 
                              chargeGenerationAlgorithmName(pd->chargeGenerationAlgorithm())));
    // The same for van der Waals and Coulomb
    int nexcl = std::max(0, pd->nexcl());
    jtree->addObject(JsonTree("# vanderwaals exclusions", nexcl));
    jtree->addObject(JsonTree("# coulomb exclusions", nexcl));
    double epsilonr;
    epsilonr = pd->epsilonr();
    jtree->addObject(JsonTree("Relative dielectric constant epsilon_r", epsilonr));
    jtree->addObject(JsonTree("# particle types", static_cast<int>(pd->getNatypes())));
    
    JsonTree ftree("InteractionTypes");
    for(const auto &fs : pd->forcesConst())
    {
        auto itype = fs.first;
        auto &ffpl = fs.second;
        if (!ffpl.parametersConst().empty())
        {
            JsonTree fftree(interactionTypeToString(itype));
            const auto function = potentialToString(ffpl.potential());
            if (!function.empty())
            {
                fftree.addObject(JsonTree("Force function", function));
            }
            fftree.addObject(JsonTree("# entries", static_cast<int>(ffpl.parametersConst().size())));
            ftree.addObject(fftree);
        }
    }
    if (!ftree.empty())
    {
        jtree->addObject(ftree);
    }
}

void ReRunner::addOptions(std::vector<t_pargs>      *pargs,
                          std::vector<t_filenm>     *filenm,
                          std::vector<const char *> *desc)
{
    std::vector<t_pargs> pa = {
        { "-T1",     FALSE, etREAL, {&T1_},
          "Starting temperature for second virial calculations." },
        { "-T2",     FALSE, etREAL, {&T2_},
          "Starting temperature for second virial calculations." },
        { "-dT",     FALSE, etREAL, {&deltaT_},
          "Temperature increment for calculation of second virial." },
        { "-totalOnly", FALSE, etBOOL, {&totalOnly_},
          "Plot the total B2(T) only and not the components" },
        { "-dbdt", FALSE, etBOOL, {&derivatives_},
          "Compute the first and second temperature derivatives of the second virial and of its quantum corrections, from the same dimers as the second virial itself. They are in the log and the json file, and plotted with [TT]-db2[tt]. With [TT]-nbeads[tt] only those of the total, which need the forces of the dimers at three scalings of the ring polymers." },
        { "-block", FALSE, etINT, {&blockSize_},
          "Largest number of distances of an orientation that are computed together, the distances are divided into blocks of equal size. 0 means all of them. Blocks of a few hundred distances fit in the cache of a core, which is faster than computing all distances at once, in particular when many processes share a processor." },
        { "-emin", FALSE, etREAL, {&eMin_},
          "Dimers with a lower interaction energy (kJ/mol) are treated as overlapping atoms, with a Mayer function of -1. In models without repulsion on all charged sites, such as TIP5P, a charge can come arbitrarily close to an opposite charge of the other compound, with an energy that goes to minus infinity, and the second virial would diverge. The number of these dimers is reported." },
        { "-nbeads", FALSE, etINT, {&nbeads_},
          "Number of beads of the ring polymers of flexible monomers. With 0 the monomers are rigid, and the first order quantum corrections for the forces and torques are added to the classical second virial. With 1 the monomers are flexible and the second virial is classical, as with [TT]-flex[tt]. With more beads the nuclear quantum effects of all motions are included by a path integral, without further corrections. For water at room temperature 32 beads are needed, and more at lower temperatures." },
        { "-npolymers", FALSE, etINT, {&npolymers_},
          "Number of structures (ring polymers) of each flexible monomer that are sampled at each temperature, on each process. Each orientation uses a random one of them." },
        { "-pidt", FALSE, etREAL, {&piTimeStep_},
          "Time step (ps) of the path integral molecular dynamics that samples the flexible monomers." },
        { "-pitau", FALSE, etREAL, {&piTau_},
          "Time constant (ps) of the thermostat of the centroid of the ring polymers of flexible monomers. The other modes of the ring polymers are critically damped." },
        { "-piequil", FALSE, etINT, {&piEquil_},
          "Number of steps of the dynamics of the flexible monomers before the first structure is used." },
        { "-pistride", FALSE, etINT, {&piStride_},
          "Number of steps of the dynamics of the flexible monomers between structures. With 0 all structures are the minimized monomer, which with [TT]-nbeads[tt] 1 gives the classical second virial of rigid monomers, for testing." }
    };
    pargs->push_back(pa[0]);
    if (computeB2_)
    {
        for(size_t i = 1; i < pa.size(); i++)
        {
            pargs->push_back(pa[i]);
        }
    
        const std::vector<t_filenm> fnm = {
            { efXVG, "-eh", "mayer",      ffOPTWR },
            { efXVG, "-b2", "B2T",        ffOPTWR },
            { efXVG, "-pmf", "pmf",       ffOPTWR },
            { efXVG, "-db2", "dB2dT",     ffOPTWR }
        };
        for(const auto &fn : fnm)
        {
            filenm->push_back(fn);
        }
    }
    gendimers_.addOptions(pargs, filenm, desc);
}

void ReRunner::finishOptions(const std::vector<t_filenm> &filenm)
{
    if (computeB2_)
    {
        const char *mayer = opt2fn_null("-eh", filenm.size(), filenm.data());
        mayerFile_        = mayer ? mayer : "";
        // The second virial as a function of the temperature is in the log
        // and the json file; it is plotted only when -b2 is given
        const char *b2    = opt2fn_null("-b2", filenm.size(), filenm.data());
        b2File_           = b2 ? b2 : "";
        const char *pmf   = opt2fn_null("-pmf", filenm.size(), filenm.data());
        pmfFile_          = pmf ? pmf : "";
        const char *db2   = opt2fn_null("-db2", filenm.size(), filenm.data());
        db2File_          = db2 ? db2 : "";
    }
    gendimers_.finishOptions(filenm);
    if (computeB2_ && gendimers_.flexible() && 0 == nbeads_)
    {
        // Classical flexible monomers
        nbeads_ = 1;
    }
    validate();
}

void ReRunner::validate() const
{
    if (!computeB2_)
    {
        return;
    }
    if (!std::isfinite(T1_) || T1_ <= 0)
    {
        GMX_THROW(gmx::InvalidInputError(gmx::formatString("The value %g of -T1 should be more than zero", T1_)));
    }
    if (!std::isfinite(T2_) || T2_ < T1_)
    {
        GMX_THROW(gmx::InvalidInputError(gmx::formatString("The value %g of -T2 should not be less than %g of -T1", T2_, T1_)));
    }
    // A step that is not above zero gives the two temperatures only
    if (!std::isfinite(deltaT_))
    {
        GMX_THROW(gmx::InvalidInputError("The value of -dT is not a number"));
    }
    if (blockSize_ < 0)
    {
        GMX_THROW(gmx::InvalidInputError(gmx::formatString("The value %d of -block should be zero or more", blockSize_)));
    }
    if (!std::isfinite(eMin_))
    {
        GMX_THROW(gmx::InvalidInputError("The value of -emin is not a number"));
    }
    if (nbeads_ < 0)
    {
        GMX_THROW(gmx::InvalidInputError(gmx::formatString("The value %d of -nbeads should be zero or more", nbeads_)));
    }
    if (nbeads_ > 0)
    {
        if (npolymers_ < 1)
        {
            GMX_THROW(gmx::InvalidInputError(gmx::formatString("The value %d of -npolymers should be one or more", npolymers_)));
        }
        if (!std::isfinite(piTimeStep_) || piTimeStep_ <= 0)
        {
            GMX_THROW(gmx::InvalidInputError(gmx::formatString("The value %g of -pidt should be more than zero", piTimeStep_)));
        }
        if (!std::isfinite(piTau_) || piTau_ <= 0)
        {
            GMX_THROW(gmx::InvalidInputError(gmx::formatString("The value %g of -pitau should be more than zero", piTau_)));
        }
        if (piEquil_ < 0)
        {
            GMX_THROW(gmx::InvalidInputError(gmx::formatString("The value %d of -piequil should be zero or more", piEquil_)));
        }
        if (piStride_ < 0)
        {
            GMX_THROW(gmx::InvalidInputError(gmx::formatString("The value %d of -pistride should be zero or more", piStride_)));
        }
        if (gendimers_.hasTrajectory())
        {
            GMX_THROW(gmx::InvalidInputError("Flexible monomers (-nbeads, -flex) cannot be combined with dimers from a trajectory (-traj)"));
        }
    }
}

const std::vector<double> &ReRunner::temperatures()
{
    if (Temperatures_.empty())
    {
        Temperatures_.push_back(T1_);
        if (deltaT_ > 0)
        {
            double T = T1_+deltaT_;
            while (T <= T2_)
            {
                Temperatures_.push_back(T);
                T += deltaT_;
            }
        }
        else
        {
            Temperatures_.push_back(T2_);
        }
    }
    return Temperatures_;
}


void ReRunner::addB2(JsonTree *jtree)
{
    auto &T = temperatures();
    if (b2t_.empty() || b2t_[b2Type::Total].size() != T.size())
    {
        return;
    }
    JsonTree b2tree("Second virial coefficients");
    b2tree.addObject(JsonTree("Unit", "cm^3/mol"));
    bool flexible = nbeads_ > 0 && b2err_.size() == T.size();
    if (derivatives_)
    {
        b2tree.addObject(JsonTree("Unit of dB2/dT", "cm^3/(mol K)"));
        b2tree.addObject(JsonTree("Unit of d2B2/dT2", "cm^3/(mol K^2)"));
    }
    if (flexible)
    {
        b2tree.addObject(JsonTree("Beads", nbeads_));
    }
    for(size_t ii = 0; ii < T.size(); ii++)
    {
        JsonTree ttree(gmx::formatString("T = %g K", T[ii]));
        if (flexible)
        {
            // The path integral has no components
            ttree.addObject(JsonTree(b2TypeToString(b2Type::Total), b2t_[b2Type::Total][ii]));
            ttree.addObject(JsonTree("Standard error", b2err_[ii]));
            if (derivatives_ && db2err_.size() == T.size())
            {
                ttree.addObject(JsonTree("dB2/dT", db2dT_[b2Type::Total][ii]));
                ttree.addObject(JsonTree("Standard error of dB2/dT", db2err_[ii]));
                ttree.addObject(JsonTree("d2B2/dT2", d2b2dT2_[b2Type::Total][ii]));
                ttree.addObject(JsonTree("Standard error of d2B2/dT2", d2b2err_[ii]));
            }
        }
        else
        {
            for(const auto &b2b : b2Type2str)
            {
                ttree.addObject(JsonTree(b2b.second, b2t_[b2b.first][ii]));
            }
            if (derivatives_ && db2dT_[b2Type::Total].size() == T.size())
            {
                JsonTree d1("dB2/dT");
                JsonTree d2("d2B2/dT2");
                for(const auto &b2b : b2Type2str)
                {
                    d1.addObject(JsonTree(b2b.second, db2dT_[b2b.first][ii]));
                    d2.addObject(JsonTree(b2b.second, d2b2dT2_[b2b.first][ii]));
                }
                ttree.addObject(d1);
                ttree.addObject(d2);
            }
        }
        b2tree.addObject(ttree);
    }
    jtree->addObject(b2tree);
}

void ReRunner::plotB2temp(const char *b2file)
{
    if (!b2file || strlen(b2file) == 0)
    {
        return;
    }
    auto T = temperatures();
    if (b2t_.empty() || b2t_[b2Type::Total].size() != T.size())
    {
        fprintf(stderr, "Internal inconsistency. There are %zu temperatures and %zu B2 values.\n",
                T.size(), b2t_.size());
        return;
    }
    FILE *b2p = xvgropen(b2file, "Second virial coefficient",
                         "Temperature (K)", "B2(T) cm^3/mol", oenv_);
    if (nbeads_ > 0 && b2err_.size() == T.size())
    {
        // Flexible monomers: the total and its standard error
        const std::vector<std::string> legend = { "Total", "Standard error" };
        xvgrLegend(b2p, legend, oenv_);
        for(size_t ii = 0; ii < T.size(); ii++)
        {
            fprintf(b2p, "%10g  %10g  %10g\n", T[ii], b2t_[b2Type::Total][ii], b2err_[ii]);
        }
    }
    else if (totalOnly_)
    {
        for(size_t ii = 0; ii < T.size(); ii++)
        {
            fprintf(b2p, "%10g  %10g\n", T[ii], b2t_[b2Type::Total][ii]);
        }
    }
    else
    {
        const std::vector<std::string> legend = {
            "Total", "Classical", "Force", "Torque1", "Torque2"
        };
        xvgrLegend(b2p, legend, oenv_);
        for(size_t ii = 0; ii < T.size(); ii++)
        {
            fprintf(b2p, "%10g  %10g  %10g  %10g  %10g  %10g\n", T[ii], 
                    b2t_[b2Type::Total][ii], b2t_[b2Type::Classical][ii],
                    b2t_[b2Type::Force][ii], b2t_[b2Type::Torque1][ii],
                    b2t_[b2Type::Torque2][ii]);
        }
    }
    xvgrclose(b2p);
}

void ReRunner::plotB2Derivatives(const std::string &file)
{
    auto T = temperatures();
    if (file.empty() || db2dT_[b2Type::Total].size() != T.size())
    {
        return;
    }
    if (db2err_.size() == T.size())
    {
        // Flexible monomers: the derivatives of the total and their standard errors
        FILE *fp = xvgropen(file.c_str(), "Temperature derivatives of the second virial",
                            "Temperature (K)", "cm^3/(mol K), cm^3/(mol K^2)", oenv_);
        const std::vector<std::string> legend = { "dB2/dT Total", "Standard error",
                                                  "d2B2/dT2 Total", "Standard error" };
        xvgrLegend(fp, legend, oenv_);
        for(size_t ii = 0; ii < T.size(); ii++)
        {
            fprintf(fp, "%10g  %12.6g  %12.6g  %12.6g  %12.6g\n", T[ii], db2dT_[b2Type::Total][ii], db2err_[ii],
                    d2b2dT2_[b2Type::Total][ii], d2b2err_[ii]);
        }
        xvgrclose(fp);
        return;
    }
    FILE *fp = xvgropen(file.c_str(), "Temperature derivatives of the second virial",
                        "Temperature (K)", "cm^3/(mol K), cm^3/(mol K^2)", oenv_);
    std::vector<b2Type> types = { b2Type::Total };
    if (!totalOnly_)
    {
        types = { b2Type::Total, b2Type::Classical, b2Type::Force, b2Type::Torque1, b2Type::Torque2 };
    }
    const std::map<b2Type, std::string> names = {
        { b2Type::Total, "Total" }, { b2Type::Classical, "Classical" }, { b2Type::Force, "Force" },
        { b2Type::Torque1, "Torque1" }, { b2Type::Torque2, "Torque2" }
    };
    std::vector<std::string> legend;
    for(const char *d : { "dB2/dT", "d2B2/dT2" })
    {
        for(auto t : types)
        {
            legend.push_back(gmx::formatString("%s %s", d, names.at(t).c_str()));
        }
    }
    xvgrLegend(fp, legend, oenv_);
    for(size_t ii = 0; ii < T.size(); ii++)
    {
        fprintf(fp, "%10g", T[ii]);
        for(const auto *d : { &db2dT_, &d2b2dT2_ })
        {
            for(auto t : types)
            {
                fprintf(fp, "  %12.6g", d->at(t)[ii]);
            }
        }
        fprintf(fp, "\n");
    }
    xvgrclose(fp);
}

void ReRunner::writeB2Derivatives(MsgHandler *msghandler)
{
    auto T = temperatures();
    if (db2dT_[b2Type::Total].size() != T.size())
    {
        return;
    }
    for(int d = 0; d < 2; d++)
    {
        const auto &values = d == 0 ? db2dT_ : d2b2dT2_;
        msghandler->write(d == 0 ? "\nFirst temperature derivative of the second virial coefficient dB2/dT (cm^3/(mol K))"
                                 : "\nSecond temperature derivative of the second virial coefficient d2B2/dT2 (cm^3/(mol K^2))");
        auto header = gmx::formatString("Temperature");
        for(const auto &b2b : b2Type2str)
        {
            header += gmx::formatString("  %16s", b2b.second.c_str());
        }
        msghandler->write(header);
        for(size_t ii = 0; ii < T.size(); ii++)
        {
            std::string out = gmx::formatString("%11.2f", T[ii]);
            for(const auto &b2b : b2Type2str)
            {
                out += gmx::formatString("  %16.6g", values.at(b2b.first)[ii]);
            }
            msghandler->write(out);
        }
    }
}

/*! \brief Make the coordinates of all particles from those of the atoms
 *
 * If there are as many input coordinates as particles, they are used as
 * they are. Otherwise the input has the atoms only, and the other particles
 * get the coordinates of their parent atom.
 * \param[in]  atoms  The particles
 * \param[in]  x      The input coordinates
 * \param[out] coords The coordinates of all particles, its memory is used again
 */
static void allParticleCoords(const std::vector<ActAtom>   &atoms,
                              const std::vector<gmx::RVec> &x,
                              std::vector<gmx::RVec>       *coords)
{
    if (x.size() == atoms.size())
    {
        coords->assign(x.begin(), x.end());
        return;
    }
    coords->clear();
    size_t index = 0;
    for(size_t i = 0; i < atoms.size(); i++)
    {
        if (atoms[i].pType() == ActParticle::Atom)
        {
            if (index >= x.size())
            {
                GMX_THROW(gmx::InvalidInputError(gmx::formatString("Number of (generated) coordinates in trajectory (%zu) does not match molecule file (%zu)", x.size(), atoms.size()).c_str()));
            }
            coords->push_back(x[index++]);
        }
        else if (!atoms[i].parents().empty() && atoms[i].parents()[0] < static_cast<int>(i))
        {
            coords->push_back((*coords)[atoms[i].parents()[0]]);
        }
        else
        {
            // Will be constructed, e.g. a virtual site
            coords->emplace_back(0, 0, 0);
        }
    }
    if (index != x.size())
    {
        GMX_THROW(gmx::InvalidInputError(gmx::formatString("Number of (generated) coordinates in trajectory (%zu) does not match molecule file (%zu)", x.size(), atoms.size()).c_str()));
    }
}

void ReRunner::rerun(MsgHandler       *msghandler,
                     const ForceField *pd,
                     ACTMol           *actmol,
                     bool              verbose)
{
    std::vector<std::vector<gmx::RVec>> dimers;
    gendimers_.read(&dimers);
    msghandler->write(gmx::formatString("Doing energy calculation for %zu structures from %s\n",
                                        dimers.size(), gendimers_.trajname()));

    if (verbose && msghandler)
    {
        msghandler->writeDebug(memory_usage());
    }
    gmx_stats edist;
    // Coordinates of all particles of each structure
    const auto &atoms = actmol->atomsConst();
    std::vector<std::vector<gmx::RVec>> allCoords(dimers.size());
    for (size_t i = 0; i < dimers.size(); i++)
    {
        allParticleCoords(atoms, dimers[i], &allCoords[i]);
    }
    // Compute the energies of all structures at once
    std::vector<std::map<InteractionType, double>> allEnergies;
    {
        ConformationSet set;
        set.top = actmol->topology();
        set.setCoordinates(allCoords);
        forceComp_->computeTotal(msghandler, pd, &set, ShellOptions(), &allEnergies);
        for(size_t c = 0; c < allCoords.size(); c++)
        {
            allCoords[c] = set.data.x(c).toRVec();
        }
    }
    for (size_t idim = 0; idim < allCoords.size(); idim++)
    {
        const auto &coords   = allCoords[idim];
        auto       &energies = allEnergies[idim];
        std::string out = gmx::formatString("%5zu", idim);
        if (eInter_)
        {
            auto atomStart  = actmol->fragmentHandler()->atomStart();
            std::vector<gmx::RVec> com        = { { 0, 0, 0 }, { 0, 0, 0 } };
            std::vector<double>    mtot       = { 0, 0 };
            const auto &tops  = actmol->fragmentHandler()->topologies();
            for(int kk = 0; kk < 2; kk++)
            {
                auto natom = tops[kk].atoms().size();
                for(size_t i = atomStart[kk]; i < atomStart[kk]+natom; i++)
                {
                    gmx::RVec mr1;
                    auto      mi = atoms[i].mass();
                    svmul(mi, coords[i], mr1);
                    mtot[kk] += mi;
                    // Compute center of mass of compound kk
                    rvec_inc(com[kk], mr1);
                }
                GMX_RELEASE_ASSERT(mtot[kk] > 0, "Zero mass");
                for(size_t m = 0; m < DIM; m++)
                {
                    // Normalize
                    com[kk][m] /= mtot[kk];
                }
            }
            gmx::RVec dcom;
            rvec_sub(com[0], com[1], dcom);
            double rcom = norm(dcom);
            out += gmx::formatString(" r %g", rcom);
            for (auto &EE: energies)
            {
                out += gmx::formatString(" %s %g", interactionTypeToString(EE.first).c_str(), EE.second);
            }
            edist.add_point(rcom, energies[InteractionType::EPOT], 0, 0);
        }
        else
        {
            for(const auto &ee : energies)
            {
                out += gmx::formatString("  %s %8g", interactionTypeToString(ee.first).c_str(), ee.second);
            }
        }
        if (msghandler->info())
        {
            msghandler->write(out);
        }
    }
    if (verbose && msghandler)
    {
        msghandler->writeDebug(memory_usage());
    }
}

int ReRunner::distributeOrientations(CommunicationRecord                    *cr,
                                     MsgHandler                             *msghandler,
                                     const std::vector<std::vector<double>> &allRand,
                                     int                                     start,
                                     int                                     end)
{
    static const size_t timer = Timings::instance().index("Distributing orientations");
    const ScopedTimer   scoped(timer);
    int nper  = (end - start) / cr->size();
    int nrest = (end - start) % cr->size();
    int nmine = 0;
    if (cr->isMaster())
    {
        // The random numbers of each node in one message, with
        // the number of them for each orientation.
        std::vector<int>    counts;
        std::vector<double> numbers;
        for(int dst = 1; dst < cr->size(); dst++)
        {
            counts.clear();
            numbers.clear();
            int nn = start + nrest + dst*nper;
            for(int j = 0; j < nper; j++)
            {
                counts.push_back(allRand[nn + j].size());
                numbers.insert(numbers.end(), allRand[nn + j].begin(), allRand[nn + j].end());
            }
            cr->send(dst, counts);
            cr->send(dst, numbers);
        }
        nmine = nper + nrest;
        for(int j = 0; j < nmine; j++)
        {
            gendimers_.addRandomNumbers(allRand[start + j]);
        }
        msghandler->write(gmx::formatString("Will generate %d dimers on helpers and %d on master.", nper, nmine));
    }
    else
    {
        int                 src = cr->superior();
        std::vector<int>    counts;
        std::vector<double> numbers;
        cr->recv(src, &counts);
        cr->recv(src, &numbers);
        nmine = counts.size();
        auto q = numbers.begin();
        for(int count : counts)
        {
            gendimers_.addRandomNumbers(std::vector<double>(q, q + count));
            q += count;
        }
    }
    return nmine;
}

/*! \brief Plot the Mayer functions of some temperatures
 * \param[in] file         The file name
 * \param[in] oenv         GROMACS output environment
 * \param[in] temperatures The temperatures
 * \param[in] dist         The distances
 * \param[in] mayer        The Mayer function at each temperature and distance
 */
static void plotMayerCurves(const std::string                      &file,
                            gmx_output_env_t                       *oenv,
                            const std::vector<double>              &temperatures,
                            const std::vector<double>              &dist,
                            const std::vector<std::vector<double>> &mayer)
{
    FILE *fp = xvgropen(file.c_str(), "Mayer function", "r (nm)",
                        "< exp[-U12/kBT]-1 >", oenv);
    std::vector<std::string> label;
    for(auto T : temperatures)
    {
        label.push_back(gmx::formatString("T = %g K", T));
    }
    xvgrLegend(fp, label, oenv);
    for(size_t i = 0; i < dist.size(); i++)
    {
        fprintf(fp, "%10g", dist[i]);
        for(const auto &m : mayer)
        {
            fprintf(fp, "  %10g", i < m.size() ? m[i] : 0.0);
        }
        fprintf(fp, "\n");
    }
    xvgrclose(fp);
}

/*! \brief The standard error of the mean of independent parts
 * \param[in] parts The value of each part, at least two
 * \return the standard error of their average
 */
static double standardError(const std::vector<double> &parts)
{
    double n    = parts.size();
    double mean = 0, var = 0;
    for(auto b : parts)
    {
        mean += b/n;
    }
    for(auto b : parts)
    {
        var += gmx::square(b - mean);
    }
    return std::sqrt(var/(n*(n - 1)));
}

void ReRunner::runB2PathIntegral(CommunicationRecord *cr,
                                 MsgHandler          *msghandler,
                                 const ForceField    *pd,
                                 ACTMol              *actmol,
                                 int                  maxdimer)
{
    // Number of parts of the orientations for the standard error
    constexpr size_t nStatBlocks = 8;
    const auto &tops = actmol->fragmentHandler()->topologies();
    if (tops.size() != 2)
    {
        GMX_THROW(gmx::InvalidInputError(gmx::formatString("The second virial needs two compounds, there are %zu", tops.size())));
    }
    const std::vector<double>    masses    = { tops[0].mass(), tops[1].mass() };
    const std::vector<gmx::RVec> noInertia = { { 0, 0, 0 }, { 0, 0, 0 } };
    // The orientations are computed in rounds, as for rigid monomers, see runB2
    std::vector<int> rounds;
    if (RandAlg::Gauss == gendimers_.randAlg())
    {
        maxdimer = gendimers_.numberOfOrientations(maxdimer);
    }
    else
    {
        for(int n = 1024; n < maxdimer; n *= 2)
        {
            rounds.push_back(n);
        }
    }
    rounds.push_back(maxdimer);
    // The same orientations at all temperatures
    std::vector<std::vector<double>> allRand;
    if (cr->isMaster())
    {
        static const size_t timer = Timings::instance().index("Random numbers");
        const ScopedTimer   scoped(timer);
        gendimers_.generateRandomNumbers(maxdimer);
        allRand = gendimers_.allRandom();
        gendimers_.clearAllRandom();
    }
    auto Temperature = temperatures();
    for(const auto &b2b : b2Type2str)
    {
        b2t_[b2b.first].assign(Temperature.size(), 0.0);
    }
    b2err_.assign(Temperature.size(), 0.0);
    db2dT_.clear();
    d2b2dT2_.clear();
    db2err_.clear();
    d2b2err_.clear();
    if (derivatives_)
    {
        // Only the derivatives of the total
        db2dT_[b2Type::Total].assign(Temperature.size(), 0.0);
        d2b2dT2_[b2Type::Total].assign(Temperature.size(), 0.0);
        db2err_.assign(Temperature.size(), 0.0);
        d2b2err_.assign(Temperature.size(), 0.0);
    }

    auto               &timings       = Timings::instance();
    static const size_t prepareTimer  = timings.index("Dimer generation");
    static const size_t samplingTimer = timings.index("Ring polymer sampling");
    static const size_t energyTimer   = timings.index("Interaction energies");
    static const size_t addTimer      = timings.index("B2 accumulation");
    static const size_t sumTimer      = timings.index("B2 aggregation");
    static const size_t b2Timer       = timings.index("B2 integration");
    static const size_t outputTimer   = timings.index("B2 output");
    timings.start(prepareTimer);
    gendimers_.prepare(msghandler, pd, actmol);
    timings.stop(prepareTimer);
    if (gendimers_.outCoords() && cr->isMaster())
    {
        msghandler->msg(ACTStatus::Warning,
                        "The dimers of flexible monomers are not written to a file (-ox).");
    }
    const size_t P        = nbeads_;
    const size_t natom[2] = { tops[0].atoms().size(), tops[1].atoms().size() };
    const size_t natoms   = natom[0] + natom[1];
    if (natoms != actmol->atomsConst().size())
    {
        GMX_THROW(gmx::InternalError("The dimer does not have the particles of its two compounds"));
    }
    const size_t        ndist = gendimers_.ndist();
    std::vector<double> dist(ndist);
    for(size_t i = 0; i < ndist; i++)
    {
        dist[i] = gendimers_.distance(i);
    }
    // The beads of some distances are computed together, see -block
    size_t block = std::max<size_t>(ndist, 1);
    if (blockSize_ > 0)
    {
        size_t bmax   = std::max<size_t>(static_cast<size_t>(blockSize_)/P, 1);
        size_t nblock = std::max<size_t>((ndist + bmax - 1)/bmax, 1);
        block         = std::max<size_t>((ndist + nblock - 1)/nblock, 1);
    }
    // The beads of a block of distances as conformations of the dimer.
    // The shells start from where they are in the monomers, the forces
    // are only needed for relaxing them.
    ConformationSet set;
    set.top = actmol->topology();
    // The same dimers with the distances of the beads to their centroids
    // scaled, for the second temperature derivative
    ConformationSet scaledSet;
    scaledSet.top = actmol->topology();
    ShellOptions shellOptions;
    shellOptions.resetShells = false;
    shellOptions.energyTerms = false;
    // The forces give the temperature derivative, see below
    shellOptions.forces      = derivatives_;
    // Different random numbers for each process, temperature and purpose
    std::uint32_t baseSeed = gendimers_.seed();
    if (0 == baseSeed)
    {
        std::random_device rd;
        baseSeed = rd();
    }
    const auto seedFor = [&](size_t iTemp, int what)
    {
        std::seed_seq seq{ baseSeed, static_cast<std::uint32_t>(cr->rank()),
                           static_cast<std::uint32_t>(iTemp), static_cast<std::uint32_t>(what) };
        std::vector<std::uint32_t> seeds(1);
        seq.generate(seeds.begin(), seeds.end());
        // Not zero, and it fits in an int
        return static_cast<int>(seeds[0] >> 1) + 1;
    };
    // Kept to use the memory again
    std::vector<gmx::RVec>    xflat[2], xrot[2];
    std::vector<double>       dimEnergy(ndist), dimWeight(ndist);
    StructureDerivatives      dimStructure;
    std::vector<double>       scaledVirial[2] = { std::vector<double>(ndist), std::vector<double>(ndist) };
    if (derivatives_)
    {
        dimStructure.efluct.resize(ndist);
        dimStructure.ubeta.resize(ndist);
        dimStructure.phi2.resize(ndist);
        dimStructure.chi.resize(ndist);
    }
    // The centroids of the particles of the monomers, and whether they have a mass
    std::vector<gmx::DVec>    centroid[2];
    std::vector<bool>         massive[2];
    for(int kk = 0; kk < 2; kk++)
    {
        for(const auto &atom : tops[kk].atoms())
        {
            massive[kk].push_back(atom.mass() > 0);
        }
    }
    std::vector<size_t>       dimIndex(ndist);
    const std::vector<double>    noForce2[2] = { std::vector<double>(ndist, 0.0), std::vector<double>(ndist, 0.0) };
    const std::vector<gmx::RVec> noTorque[2] = { std::vector<gmx::RVec>(ndist, { 0, 0, 0 }),
                                                 std::vector<gmx::RVec>(ndist, { 0, 0, 0 }) };
    for(size_t i = 0; i < ndist; i++)
    {
        dimIndex[i] = i;
    }
    // Results on the master
    std::vector<std::vector<double>> b2rounds(rounds.size(), std::vector<double>(Temperature.size(), 0.0));
    std::vector<std::vector<double>> mayerCurves, mayerErrors;
    size_t                           nsoft = 0;
    double                           fmax  = -1, Tmax = 0;
    // Conversion to regular units cm^3/mol.
    const double fac  = AVOGADRO*1e-21;
    // Beads with a lower interaction energy are overlapping atoms
    const double eMin = eMin_;
    if (cr->isMaster())
    {
        msghandler->write(gmx::formatString("\nSecond virial coefficient of flexible monomers with %zu bead%s: %s.",
                                            P, P == 1 ? "" : "s",
                                            P == 1 ? "classical statistics" : "path integral"));
        msghandler->write(gmx::formatString("At each temperature %d structures of each compound are sampled on each process, %d steps of %g ps apart after %d steps.",
                                            npolymers_, piStride_, piTimeStep_, piEquil_));
    }
    for(size_t iTemp = 0; iTemp < Temperature.size(); iTemp++)
    {
        double T    = Temperature[iTemp];
        double beta = 1.0/(BOLTZ*T);
        // The structures of the monomers at this temperature
        std::vector<RingPolymer> pool[2];
        std::vector<double>      averages;
        timings.start(samplingTimer);
        for(int kk = 0; kk < 2; kk++)
        {
            RingPolymerSettings settings;
            settings.nbeads      = nbeads_;
            settings.temperature = T;
            settings.timeStep    = piTimeStep_;
            settings.centroidTau = piTau_;
            settings.seed        = seedFor(iTemp, kk);
            settings.curvature   = derivatives_;
            RingPolymerSampler sampler(pd, &tops[kk], forceComp_, settings);
            sampler.start(msghandler, gendimers_.monomerCoordinates(kk));
            const auto aver = sampler.sample(msghandler, piEquil_, piStride_, npolymers_, &pool[kk]);
            averages.insert(averages.end(), { aver.n, aver.epot, aver.ekin, aver.gyration2 });
        }
        timings.stop(samplingTimer);
        // The averages of the energy estimators of the structures of all
        // processes, for the temperature derivative
        // The second derivative to beta of minus the logarithm of the
        // weight of a ring polymer, apart from a constant, see
        // StructureDerivatives: with the distances to the centroids
        // scaled by the square root of beta, the derivative of beta V is
        // V plus half the centroid gradient, the second derivative 1.5
        // times the latter plus a quarter of the centroid curvature, over
        // beta, each averaged over the beads.
        const auto secondS = [P, beta](const RingPolymer &rp)
        {
            return (-0.75*rp.virial + 0.25*rp.curvature)/(P*beta);
        };
        // For each compound the number of structures, the sums of the
        // energy estimator, of its square and of secondS
        std::vector<double> emean(8, 0.0);
        if (derivatives_)
        {
            for(int kk = 0; kk < 2; kk++)
            {
                for(const auto &rp : pool[kk])
                {
                    emean[4*kk]     += 1;
                    emean[4*kk + 1] += rp.energy;
                    emean[4*kk + 2] += rp.energy*rp.energy;
                    emean[4*kk + 3] += secondS(rp);
                }
            }
            cr->sumd_master(static_cast<int>(emean.size()), emean.data());
            if (cr->isMaster())
            {
                // The averages, and the variance of the energy estimator
                for(int kk = 0; kk < 2; kk++)
                {
                    double n = std::max(emean[4*kk], 1.0);
                    emean[4*kk + 1] /= n;
                    emean[4*kk + 2]  = emean[4*kk + 2]/n - gmx::square(emean[4*kk + 1]);
                    emean[4*kk + 3] /= n;
                }
            }
            cr->bcast(&emean, cr->comm_world());
        }
        cr->sumd_master(static_cast<int>(averages.size()), averages.data());
        if (cr->isMaster())
        {
            msghandler->write(gmx::formatString("\nTemperature %g K", T));
            for(int kk = 0; kk < 2; kk++)
            {
                const double *a = averages.data() + 4*kk;
                if (a[0] > 0)
                {
                    msghandler->write(gmx::formatString("Compound %d: potential energy %.3f kJ/mol, kinetic energy %.3f kJ/mol, spread of the beads %.4f nm, from %.0f structures.",
                                                        kk + 1, a[1]/a[0], a[2]/a[0], std::sqrt(a[3]/a[0]), a[0]));
                }
            }
        }
        // The orientations, in parts for the standard error
        gendimers_.resetRandom();
        std::mt19937        pick(seedFor(iTemp, 2));
        std::vector<B2Data> b2blocks(nStatBlocks, B2Data(ndist, { T }, eMin_, derivatives_));
        size_t              norient = 0;
        int                 ndone   = 0;
        for(size_t iround = 0; iround < rounds.size(); iround++)
        {
            int nround = rounds[iround];
            int ndimer = distributeOrientations(cr, msghandler, allRand, ndone, nround);
            for(int iRotation = 0; iRotation < ndimer; iRotation++)
            {
                // A structure of each monomer, and which beads are at the
                // same imaginary time: the beads of a ring polymer can be
                // numbered from any of them
                timings.start(prepareTimer);
                // Each part of the orientations has its own part of the
                // structures, consecutive ones, such that the parts are
                // independent and the standard error includes the sampling
                // of the structures
                size_t             part  = norient % nStatBlocks;
                const RingPolymer *rp[2] = { nullptr, nullptr };
                for(int kk = 0; kk < 2; kk++)
                {
                    const auto &mypool = pool[kk];
                    size_t      npool  = mypool.size();
                    size_t      first  = 0, count = npool;
                    if (npool >= nStatBlocks)
                    {
                        first = (part*npool)/nStatBlocks;
                        count = ((part + 1)*npool)/nStatBlocks - first;
                    }
                    rp[kk] = &mypool[first + pick() % count];
                }
                size_t shift = pick() % P;
                for(int kk = 0; kk < 2; kk++)
                {
                    xflat[kk].resize(P*natom[kk]);
                    for(size_t k = 0; k < P; k++)
                    {
                        std::copy(rp[kk]->x[k].begin(), rp[kk]->x[k].end(), xflat[kk].begin() + k*natom[kk]);
                    }
                }
                double weight = gendimers_.rotateNext(xflat, xrot);
                if (derivatives_)
                {
                    for(int kk = 0; kk < 2; kk++)
                    {
                        centroid[kk].assign(natom[kk], { 0, 0, 0 });
                        for(size_t k = 0; k < P; k++)
                        {
                            for(size_t a = 0; a < natom[kk]; a++)
                            {
                                for(int m = 0; m < DIM; m++)
                                {
                                    centroid[kk][a][m] += xrot[kk][k*natom[kk] + a][m]/P;
                                }
                            }
                        }
                    }
                }
                timings.stop(prepareTimer);
                timings.start(energyTimer);
                for(size_t b0 = 0; b0 < ndist; b0 += block)
                {
                    size_t nd    = std::min(block, ndist - b0);
                    size_t nconf = nd*P;
                    // The dimers of this block, with the distances of all
                    // particles to their centroids scaled by lambda
                    const auto computeDimers = [&](ConformationSet *cset, double lambda)
                    {
                        auto &cdata = cset->data;
                        cdata.confs.resize(nconf);
                        if (cdata.arrays.nconf != nconf || cdata.arrays.natom != natoms)
                        {
                            cdata.arrays.resize(nconf, natoms);
                        }
                        // The integer coordinates are set without rounding to
                        // real, such that the structures of the monomers do not
                        // depend on the distance
                        for(size_t id = 0; id < nd; id++)
                        {
                            double d = dist[b0 + id];
                            for(size_t k = 0; k < P; k++)
                            {
                                const auto xc = cdata.x(id*P + k);
                                for(int kk = 0; kk < 2; kk++)
                                {
                                    size_t           kb  = kk == 0 ? k : (k + shift) % P;
                                    size_t           off = kk == 0 ? 0 : natom[0];
                                    const gmx::RVec *x   = xrot[kk].data() + kb*natom[kk];
                                    for(size_t a = 0; a < natom[kk]; a++)
                                    {
                                        for(int m = 0; m < DIM; m++)
                                        {
                                            double xm = static_cast<double>(x[a][m]);
                                            if (lambda != 1)
                                            {
                                                xm = centroid[kk][a][m] + lambda*(xm - centroid[kk][a][m]);
                                            }
                                            // Translate molecule 1, leave 0 at the origin
                                            if (kk == 1 && m == ZZ)
                                            {
                                                xm += d;
                                            }
                                            xc[off + a][m] = xm;
                                        }
                                    }
                                }
                            }
                        }
                        cset->invalidate();
                        forceComp_->computeTotal(msghandler, pd, cset, shellOptions, nullptr);
                    };
                    // The centroid virial of the dimers of distance id
                    const auto dimerVirial = [&](const ConformationData &cdata, size_t id)
                    {
                        double virial = 0;
                        for(size_t k = 0; k < P; k++)
                        {
                            const auto f = cdata.f(id*P + k);
                            for(int kk = 0; kk < 2; kk++)
                            {
                                size_t           kb  = kk == 0 ? k : (k + shift) % P;
                                size_t           off = kk == 0 ? 0 : natom[0];
                                const gmx::RVec *x   = xrot[kk].data() + kb*natom[kk];
                                for(size_t a = 0; a < natom[kk]; a++)
                                {
                                    if (massive[kk][a])
                                    {
                                        for(int m = 0; m < DIM; m++)
                                        {
                                            virial += (x[a][m] - centroid[kk][a][m])*f[off + a][m];
                                        }
                                    }
                                }
                            }
                        }
                        return virial;
                    };
                    computeDimers(&set, 1.0);
                    auto &data = set.data;
                    if (derivatives_)
                    {
                        // The curvature of the energy along the distances to the
                        // centroids, from the virial at scaled distances
                        for(int sc = 0; sc < 2; sc++)
                        {
                            double step = RingPolymerSampler::curvatureStep;
                            computeDimers(&scaledSet, sc == 0 ? 1 + step : 1 - step);
                            for(size_t id = 0; id < nd; id++)
                            {
                                scaledVirial[sc][id] = dimerVirial(scaledSet.data, id);
                            }
                        }
                    }
                    const auto epot = data.energies.find(InteractionType::EPOT);
                    for(size_t id = 0; id < nd; id++)
                    {
                        // The average over the beads of the interaction
                        // energy: the dimer minus the monomers
                        double usum    = 0;
                        bool   overlap = false;
                        for(size_t k = 0; k < P; k++)
                        {
                            size_t c = id*P + k;
                            if (!epot.has(c))
                            {
                                GMX_THROW(gmx::InternalError("No potential energy for a dimer"));
                            }
                            double u = epot.act[c] - rp[0]->epot[k] - rp[1]->epot[(k + shift) % P];
                            overlap  = overlap || u < eMin;
                            usum    += u;
                        }
                        double u = usum/P;
                        if (overlap)
                        {
                            // Overlapping atoms in one of the beads
                            u = std::min(u, 2*eMin - 1);
                        }
                        dimEnergy[b0 + id] = u;
                        dimWeight[b0 + id] = weight;
                        if (derivatives_)
                        {
                            // The terms of the structures, see
                            // StructureDerivatives. The fluctuations of the
                            // monomers are the same at all distances.
                            double e1 = rp[0]->energy - emean[1] + rp[1]->energy - emean[5];
                            double s2 = secondS(*rp[0]) - emean[3] + secondS(*rp[1]) - emean[7];
                            dimStructure.efluct[b0 + id] = e1;
                            dimStructure.chi[b0 + id]    = s2 - (e1*e1 - emean[2] - emean[6]);
                            // The beads move away from their centroids with
                            // the square root of beta, which changes the
                            // interaction energy by the centroid virial and
                            // curvature of the intermolecular forces: those
                            // of the dimer minus those of the monomers
                            double virial    = dimerVirial(data, id) - rp[0]->virial - rp[1]->virial;
                            double curvature = -(scaledVirial[0][id] - scaledVirial[1][id])/(2*RingPolymerSampler::curvatureStep);
                            curvature       -= rp[0]->curvature + rp[1]->curvature;
                            // beta times the derivative of the energy to beta
                            double ubeta = -0.5*virial/P;
                            dimStructure.ubeta[b0 + id] = ubeta;
                            // The second derivative of beta times the energy
                            dimStructure.phi2[b0 + id]  = (1.5*ubeta + 0.25*curvature/P)/beta;
                        }
                    }
                }
                timings.stop(energyTimer);
                const ScopedTimer scoped(addTimer);
                b2blocks[part].addOrientation(dimIndex, dist, dimEnergy, noForce2, noTorque, dimWeight,
                                              derivatives_ ? &dimStructure : nullptr);
                norient += 1;
            }
            ndone = nround;
            // Sum over the processes, keeping the sums of this process for
            // the next rounds. The second virial of each part gives the
            // standard error of that of all of them.
            timings.start(sumTimer);
            B2Data              b2total(ndist, { T }, eMin_, derivatives_);
            std::vector<double> bpart, dbpart, d2bpart;
            // The Mayer function of each part, for its standard error
            std::vector<std::vector<double>> mayerParts;
            b2total.setDistances(dist);
            for(auto &b2block : b2blocks)
            {
                B2Data part = b2block;
                part.setDistances(dist);
                part.aggregate(cr);
                if (cr->isMaster())
                {
                    if (part.nDimer() > 0)
                    {
                        double Bclass, BqmForce, BqmTorque1, BqmTorque2;
                        part.integrate(msghandler, 0, beta, masses, noInertia,
                                       &Bclass, &BqmForce, &BqmTorque1, &BqmTorque2);
                        bpart.push_back(Bclass*fac);
                        mayerParts.push_back(part.mayer(0));
                        if (derivatives_)
                        {
                            B2Data::Terms first, second;
                            part.integrateDerivatives(msghandler, 0, masses, noInertia, &first, &second);
                            dbpart.push_back(first.classical*fac);
                            d2bpart.push_back(second.classical*fac);
                        }
                    }
                    b2total.add(&part);
                }
            }
            timings.stop(sumTimer);
            if (cr->isMaster())
            {
                const ScopedTimer scoped(b2Timer);
                double Bclass, BqmForce, BqmTorque1, BqmTorque2;
                b2total.integrate(msghandler, 0, beta, masses, noInertia,
                                  &Bclass, &BqmForce, &BqmTorque1, &BqmTorque2);
                double b2  = Bclass*fac;
                double err = 0;
                if (bpart.size() == nStatBlocks)
                {
                    err = standardError(bpart);
                }
                b2rounds[iround][iTemp]    = b2;
                b2t_[b2Type::Total][iTemp] = b2;
                b2err_[iTemp]              = err;
                msghandler->write(gmx::formatString("Second virial coefficient from %d dimer orientations: %.2f +/- %.2f cm^3/mol",
                                                    nround, b2, err));
                if (derivatives_)
                {
                    // Only the first derivative, the classical one is the
                    // total, since there are no quantum corrections
                    B2Data::Terms first, second;
                    b2total.integrateDerivatives(msghandler, 0, masses, noInertia, &first, &second);
                    double db2   = first.classical*fac;
                    double d2b2  = second.classical*fac;
                    double derr  = 0;
                    double d2err = 0;
                    if (dbpart.size() == nStatBlocks)
                    {
                        derr  = standardError(dbpart);
                        d2err = standardError(d2bpart);
                    }
                    db2dT_[b2Type::Total][iTemp]   = db2;
                    d2b2dT2_[b2Type::Total][iTemp] = d2b2;
                    db2err_[iTemp]                 = derr;
                    d2b2err_[iTemp]                = d2err;
                    msghandler->write(gmx::formatString("Temperature derivatives dB2/dT: %.4g +/- %.2g cm^3/(mol K), d2B2/dT2: %.4g +/- %.2g cm^3/(mol K^2)",
                                                        db2, derr, d2b2, d2err));
                }
                if (b2total.nOverlap() > 0)
                {
                    msghandler->msg(ACTStatus::Warning,
                                    gmx::formatString("%.0f of %.0f dimers have a bead with an energy below %g kJ/mol and are treated as overlapping atoms, see -emin.",
                                                      b2total.nOverlap(), b2total.nDimer(), eMin_));
                }
                if (iround + 1 == rounds.size())
                {
                    // The standard error of the Mayer function at each distance
                    std::vector<double> ferr(ndist, 0.0);
                    if (mayerParts.size() == nStatBlocks)
                    {
                        for(size_t i = 0; i < ndist; i++)
                        {
                            double mean = 0, var = 0;
                            for(const auto &mp : mayerParts)
                            {
                                mean += mp[i]/nStatBlocks;
                            }
                            for(const auto &mp : mayerParts)
                            {
                                var += gmx::square(mp[i] - mean);
                            }
                            ferr[i] = std::sqrt(var/(nStatBlocks*(nStatBlocks - 1)));
                        }
                    }
                    mayerErrors.push_back(ferr);
                    mayerCurves.push_back(b2total.mayer(0));
                    // Below the shortest distance the Mayer function is taken as -1
                    double f = b2total.mayerAtShortestDistance(0);
                    if (f > -1 + 1e-6)
                    {
                        nsoft += 1;
                        if (f > fmax)
                        {
                            fmax = f;
                            Tmax = T;
                        }
                    }
                }
            }
        }
    }
    if (!cr->isMaster())
    {
        return;
    }
    const ScopedTimer scoped(outputTimer);
    if (nsoft > 0)
    {
        msghandler->msg(ACTStatus::Warning,
                        gmx::formatString("The Mayer function at the shortest distance %g nm is larger than -1 at %zu temperature(s), up to %g at %g K. Since it is taken as -1 below that distance, please decrease -mindist.",
                                          gendimers_.mindist(), nsoft, fmax, Tmax));
    }
    msghandler->write(gmx::formatString("\nSecond virial coefficient (cm^3/mol) of flexible monomers with %zu bead%s from %d dimer orientations",
                                        P, P == 1 ? "" : "s", maxdimer));
    auto title = gmx::formatString("%11s  %16s  %16s", "Temperature",
                                   b2TypeToString(b2Type::Total).c_str(), "Standard error");
    if (derivatives_)
    {
        title += gmx::formatString("  %16s  %16s  %16s  %16s", "dB2/dT", "Standard error", "d2B2/dT2", "Standard error");
    }
    msghandler->write(title);
    for(size_t iTemp = 0; iTemp < Temperature.size(); iTemp++)
    {
        auto line = gmx::formatString("%11.2f  %16.2f  %16.2f", Temperature[iTemp],
                                      b2t_[b2Type::Total][iTemp], b2err_[iTemp]);
        if (derivatives_)
        {
            line += gmx::formatString("  %16.5g  %16.2g  %16.5g  %16.2g", db2dT_[b2Type::Total][iTemp], db2err_[iTemp],
                                      d2b2dT2_[b2Type::Total][iTemp], d2b2err_[iTemp]);
        }
        msghandler->write(line);
    }
    if (derivatives_)
    {
        msghandler->write("dB2/dT in cm^3/(mol K) and d2B2/dT2 in cm^3/(mol K^2) include the change of the structures of the monomers with the temperature, from the centroid virial and curvature of the ring polymers.");
    }
    if (RandAlg::Gauss == gendimers_.randAlg())
    {
        msghandler->write("With a grid of orientations the standard error includes the differences between parts of the grid.");
    }
    // Convergence of the total B2 with the number of orientations
    msghandler->write("\nConvergence of the total second virial coefficient (cm^3/mol) with the number of dimer orientations");
    auto header = gmx::formatString("%10s", "Dimers");
    for(auto T : Temperature)
    {
        header += gmx::formatString("  %10.2f", T);
    }
    msghandler->write(header);
    for(size_t r = 0; r < b2rounds.size(); r++)
    {
        auto out = gmx::formatString("%10d", rounds[r]);
        for(auto b : b2rounds[r])
        {
            out += gmx::formatString("  %10.2f", b);
        }
        msghandler->write(out);
    }
    if (!mayerFile_.empty())
    {
        plotMayerCurves(mayerFile_, oenv_, Temperature, dist, mayerCurves);
    }
    if (!pmfFile_.empty())
    {
        plotPotentialOfMeanForce(pmfFile_, oenv_, Temperature, dist, mayerCurves, mayerErrors);
    }
    if (!b2File_.empty())
    {
        plotB2temp(b2File_.c_str());
    }
    plotB2Derivatives(db2File_);
}

void ReRunner::runB2(CommunicationRecord *cr,
                     MsgHandler          *msghandler,
                     const ForceField    *pd,
                     ACTMol              *actmol,
                     int                  maxdimer)
{
    if (nbeads_ > 0)
    {
        // Flexible monomers
        runB2PathIntegral(cr, msghandler, pd, actmol, maxdimer);
        return;
    }
    // Compute the relative masses
    const std::vector<double> masses = {
        actmol->fragmentHandler()->topologies()[0].mass(),
        actmol->fragmentHandler()->topologies()[1].mass()
    };
    std::vector<dimer_coords> dimers;
    // The orientations are computed in rounds of 1024, 2048, 4096, ...
    // until maxdimer, each round adding to the data of the previous ones,
    // such that the convergence with the number of orientations can be
    // followed. All orientations together are the same as in one round.
    // A grid of orientations is only complete in one round.
    std::vector<int> rounds;
    if (RandAlg::Gauss == gendimers_.randAlg())
    {
        maxdimer = gendimers_.numberOfOrientations(maxdimer);
    }
    else
    {
        for(int n = 1024; n < maxdimer; n *= 2)
        {
            rounds.push_back(n);
        }
    }
    rounds.push_back(maxdimer);
    // The master generates the random numbers of all orientations and hands
    // them out in each round. Different nodes get different random numbers.
    // For each dimer, 2 x 3 = 6 random numbers are needed.
    std::vector<std::vector<double>> allRand;
    if (cr->isMaster())
    {
        static const size_t timer = Timings::instance().index("Random numbers");
        const ScopedTimer   scoped(timer);
        gendimers_.generateRandomNumbers(maxdimer);
        allRand = gendimers_.allRandom();
        gendimers_.clearAllRandom();
    }
    // Will be used to obtain a seed for the random number engine for bootstrapping
    std::random_device                 bsRand;
    // Standard mersenne_twister_engine seeded with rd()
    const std::mt19937                 bsGen(bsRand());
    const std::uniform_int_distribution<int> bsDistr(0, gendimers_.ndist());

    // Temperature array.
    auto   Temperature = temperatures();
    for(const auto &b2b : b2Type2str)
    {
        b2t_.insert({b2b.first, {}});
        b2t_[b2b.first].resize(Temperature.size());
    }
    // Temporary arrays for weighted properties.
    B2Data b2data(gendimers_.ndist(), Temperature, eMin_, derivatives_);
    if (derivatives_)
    {
        for(const auto &b2b : b2Type2str)
        {
            db2dT_[b2b.first].assign(Temperature.size(), 0.0);
            d2b2dT2_[b2b.first].assign(Temperature.size(), 0.0);
        }
    }
    
    const gmx::RVec rvnul = { 0, 0, 0 };
    // Moments of inertia, averaged over all dimers. The sum is over many
    // dimers, in double precision.
    std::vector<gmx::RVec> inertia    = { rvnul, rvnul };
    std::vector<gmx::DVec> inertiaSum = { { 0, 0, 0 }, { 0, 0, 0 } };
    size_t                 nInertia   = 0;
    // The other parts are timed where they are done
    auto               &timings      = Timings::instance();
    static const size_t prepareTimer = timings.index("Dimer generation");
    static const size_t energyTimer  = timings.index("Interaction energies");
    static const size_t torqueTimer  = timings.index("Forces and torques");
    static const size_t addTimer     = timings.index("B2 accumulation");
    static const size_t sumTimer     = timings.index("B2 aggregation");
    static const size_t b2Timer      = timings.index("B2 integration");
    static const size_t outputTimer  = timings.index("B2 output");
    // First time around before generating
    timings.start(prepareTimer);
    gendimers_.prepare(msghandler, pd, actmol);
    timings.stop(prepareTimer);
    // Collect all generated dimer coordinates for -ox output (only when requested)
    std::vector<std::vector<gmx::RVec>> allCoords;
    // The data of all nodes of all rounds so far, on the master
    B2Data b2total(gendimers_.ndist(), Temperature, eMin_, derivatives_);
    // The total B2 of each round, for the convergence table
    std::vector<std::vector<double>> b2rounds;
    // The molecules of the dimers, the same in all dimers
    const auto &atoms     = actmol->atomsConst();
    const auto &atomStart = actmol->fragmentHandler()->atomStart();
    const auto &tops      = actmol->fragmentHandler()->topologies();
    size_t                 natom[2];
    std::vector<int>       molIndex[2];
    std::vector<real>      molMass[2];
    // Coordinates relative to the center of mass
    std::vector<gmx::RVec> xCom[2];
    // Principal axes and moments of inertia of the current dimer
    matrix                 trans[2];
    gmx::RVec              inertia1[2];
    for(int kk = 0; kk < 2; kk++)
    {
        natom[kk] = tops[kk].atoms().size();
        for(size_t i = atomStart[kk]; i < atomStart[kk]+natom[kk]; i++)
        {
            // Store atom index relative to molecule start
            molIndex[kk].push_back(i-atomStart[kk]);
            molMass[kk].push_back(atoms[i].mass());
        }
        xCom[kk].resize(natom[kk]);
    }
    // Squared forces and torques on the molecules, energies, distances,
    // distance indices and weights of the dimers of an orientation
    std::vector<double>    force2Mol[2];
    std::vector<gmx::RVec> torqueMol[2];
    std::vector<double>    dimEnergy, dimDist, dimWeight;
    std::vector<size_t>    dimIndex;
    // Coordinates of all particles, interaction energies and forces of the
    // dimers of an orientation, kept such that their memory is used again
    std::vector<std::vector<gmx::RVec>> allCoordsShells;
    DimerInteractions                   inter;
    // Per molecule the center of mass, the total force, the torques and the
    // principal axes of the dimers of an orientation, with the dimers in the
    // inner loop like in inter, and the coordinates relative to the center
    // of mass of one molecule
    std::vector<double> comDim[2], forceDim[2], torqueDim[2], torqueRotDim[2], transDim[2];
    std::vector<double> xcDim;
    int ndone = 0;
    for(auto nround : rounds)
    {
        int ndimer = distributeOrientations(cr, msghandler, allRand, ndone, nround);
        //! Loop over my dimers, completely independently
        for(int iRotation = 0; iRotation < ndimer; iRotation++)
        {
            // Generate a new set of dimers for all distances
            if (!gendimers_.hasTrajectory())
            {
                const ScopedTimer scoped(prepareTimer);
                gendimers_.generateDimers(msghandler, &dimers);
                if (gendimers_.outCoords())
                {
                    for (auto &d : dimers)
                    {
                        allCoords.push_back(d.coords);
                    }
                }
            }
            size_t ndimAll = dimers.size();
            for(int kk = 0; kk < 2; kk++)
            {
                force2Mol[kk].resize(ndimAll);
                torqueMol[kk].resize(ndimAll);
            }
            dimIndex.resize(ndimAll);
            dimDist.resize(ndimAll);
            dimEnergy.resize(ndimAll);
            dimWeight.resize(ndimAll);
            // The dimers are computed in blocks of distances of equal size, see -block
            size_t block = std::max<size_t>(ndimAll, 1);
            if (blockSize_ > 0)
            {
                size_t bmax   = static_cast<size_t>(blockSize_);
                size_t nblock = std::max<size_t>((ndimAll + bmax - 1)/bmax, 1);
                block         = std::max<size_t>((ndimAll + nblock - 1)/nblock, 1);
            }
            for(size_t b0 = 0; b0 < ndimAll; b0 += block)
            {
                size_t ndim = std::min(block, ndimAll - b0);
                // Coordinates of all particles of the dimers
                timings.start(energyTimer);
                allCoordsShells.resize(ndim);
                for (size_t i = 0; i < ndim; i++)
                {
                    allParticleCoords(atoms, dimers[b0+i].coords, &allCoordsShells[i]);
                }
                // Compute the interaction energies and forces of the dimers at once.
                // Only the total energy is used, so the induction correction
                // is not computed separately, which takes two more relaxations
                // of the shells.
                forceComp_->computeInteraction(msghandler, pd, actmol, allCoordsShells, false, &inter);
                timings.stop(energyTimer);
                // Loop over dimers
                timings.start(torqueTimer);
                // The dimers are in the inner loop of the arrays, such that the
                // loops over them can be vectorized
                size_t        st      = inter.stride;
                const double *xs      = inter.x.data();
                const double *fs      = inter.f.data();
                bool          verbose = msghandler->verbose();
                for(int kk = 0; kk < 2; kk++)
                {
                    double mtot = 0;
                    for(size_t i = atomStart[kk]; i < atomStart[kk]+natom[kk]; i++)
                    {
                        mtot += atoms[i].mass();
                    }
                    GMX_RELEASE_ASSERT(mtot > 0, "Zero mass");
                    // Compute center of mass and total force of compound kk
                    auto &com  = comDim[kk];
                    auto &ftot = forceDim[kk];
                    com.assign(DIM*st, 0.0);
                    ftot.assign(DIM*st, 0.0);
                    for(size_t i = atomStart[kk]; i < atomStart[kk]+natom[kk]; i++)
                    {
                        double mi = atoms[i].mass();
                        for(int m = 0; m < DIM; m++)
                        {
                            const double *x  = xs + (DIM*i+m)*st;
                            const double *f  = fs + (DIM*i+m)*st;
                            double       *cm = com.data() + m*st;
                            double       *fm = ftot.data() + m*st;
                            for(size_t c = 0; c < ndim; c++)
                            {
                                double mr = mi*x[c];
                                cm[c] += mr;
                                fm[c] += f[c];
                            }
                        }
                    }
                    for(size_t k = 0; k < DIM*ndim; k++)
                    {
                        // Normalize, the rows are ndim apart here
                        com[(k/ndim)*st + k%ndim] /= mtot;
                    }
                    // Compute the coordinates relative to the center of mass
                    xcDim.resize(DIM*natom[kk]*st);
                    for(size_t j = 0; j < natom[kk]; j++)
                    {
                        for(int m = 0; m < DIM; m++)
                        {
                            const double *x  = xs + (DIM*(atomStart[kk]+j)+m)*st;
                            const double *cm = com.data() + m*st;
                            double       *xc = xcDim.data() + (DIM*j+m)*st;
                            for(size_t c = 0; c < ndim; c++)
                            {
                                xc[c] = x[c] - cm[c];
                            }
                        }
                    }
                    // Compute moments of inertia and transformation matrix.
                    // Rigid molecules are only translated between the dimers
                    // of an orientation, so their principal axes are the same.
                    auto &transk = transDim[kk];
                    transk.resize(DIM*DIM*st);
                    for(size_t c = 0; c < ndim; c++)
                    {
                        if (0 == b0 + c)
                        {
                            auto &xc = xCom[kk];
                            for(size_t j = 0; j < natom[kk]; j++)
                            {
                                for(int m = 0; m < DIM; m++)
                                {
                                    xc[j][m] = xcDim[(DIM*j+m)*st + c];
                                }
                            }
                            clear_rvec(inertia1[kk]);
                            clear_mat(trans[kk]);
                            principal_comp(molIndex[kk], molMass[kk], xc, &trans[kk], &inertia1[kk]);
                        }
                        for(int m = 0; m < DIM; m++)
                        {
                            inertiaSum[kk][m] += inertia1[kk][m];
                        }
                        for(int a = 0; a < DIM; a++)
                        {
                            for(int b = 0; b < DIM; b++)
                            {
                                transk[(DIM*a+b)*st + c] = trans[kk][a][b];
                            }
                        }
                    }
                    // Move to inertial frame.
                    // The trans matrix should convert that coordinate to the inertial frame,
                    // but what about the force on the atoms? It likely has to be rotated in the
                    // same manner. After that, the torque can be computed.
                    // Before doing the rotations, the sum of the torque vectors is zero.
                    // Since the rotations are different for both molecules, this does not
                    // hold after the rotations are done.
                    //! \todo: write out the math.
                    auto &trot = torqueRotDim[kk];
                    trot.assign(DIM*st, 0.0);
                    for(size_t j = 0; j < natom[kk]; j++)
                    {
                        const double *xc = xcDim.data() + DIM*j*st;
                        const double *f  = fs + DIM*(atomStart[kk]+j)*st;
                        for(size_t c = 0; c < ndim; c++)
                        {
                            const dvec xi = { xc[c], xc[st+c], xc[2*st+c] };
                            const dvec fc = { f[c], f[st+c], f[2*st+c] };
                            // Rotate coordinates and force vector, in
                            // double precision as the input
                            dvec ri = { 0, 0, 0 }, fi = { 0, 0, 0 }, ti;
                            for(int a = 0; a < DIM; a++)
                            {
                                for(int b = 0; b < DIM; b++)
                                {
                                    double tab = transk[(DIM*a+b)*st + c];
                                    ri[a] += tab*xi[b];
                                    fi[a] += tab*fc[b];
                                }
                            }
                            // Compute torque on this atom
                            dcprod(ri, fi, ti);
                            // Update total torque
                            for(int m = 0; m < DIM; m++)
                            {
                                trot[m*st + c] += ti[m];
                            }
                        }
                    }
                    // The torque in the original frame is only printed
                    if (verbose)
                    {
                        auto &tq = torqueDim[kk];
                        tq.assign(DIM*st, 0.0);
                        for(size_t j = 0; j < natom[kk]; j++)
                        {
                            const double *xc = xcDim.data() + DIM*j*st;
                            const double *f  = fs + DIM*(atomStart[kk]+j)*st;
                            for(size_t c = 0; c < ndim; c++)
                            {
                                dvec xi = { xc[c], xc[st+c], xc[2*st+c] };
                                dvec fc = { f[c], f[st+c], f[2*st+c] };
                                dvec ti;
                                dcprod(xi, fc, ti);
                                for(int m = 0; m < DIM; m++)
                                {
                                    tq[m*st + c] += ti[m];
                                }
                            }
                        }
                    }
                }
                nInertia += ndim;
                for (size_t idim = 0; idim < ndim; idim++)
                {
                    auto      einter       = inter.einter[idim];
                    auto      epot         = inter.epot[idim];
                    gmx::RVec f[2], com[2], torque[2], torqueRot[2];
                    for(int kk = 0; kk < 2; kk++)
                    {
                        for(int m = 0; m < DIM; m++)
                        {
                            f[kk][m]         = forceDim[kk][m*st + idim];
                            com[kk][m]       = comDim[kk][m*st + idim];
                            torque[kk][m]    = verbose ? torqueDim[kk][m*st + idim] : 0;
                            torqueRot[kk][m] = torqueRotDim[kk][m*st + idim];
                        }
                        force2Mol[kk][b0+idim] = iprod(f[kk], f[kk]);
                        torqueMol[kk][b0+idim] = torqueRot[kk];
                    }
                    // Check consistency from the rotation algorithm.
                    rvec dx;
                    rvec_sub(com[0], com[1], dx);
                    double rcom = norm(dx);
                    if (std::abs(rcom - dimers[b0+idim].dist) > 1e-4)
                    {
                        msghandler->fatal(gmx::formatString(" rcom calculated %g from input %g",
                                                            rcom, dimers[b0+idim].dist));
                    }
                    rcom = dimers[b0+idim].dist;
                    if (msghandler->verbose())
                    {
                        std::string out = gmx::formatString(" r %g epot %g einter %g", rcom, epot, einter);
                        out += gmx::formatString(" Force %g %g %g Torque[0] %g %g %g Torque[1] %g %g %g Rotated Torque[0] %g %g %g Rotated Torque[1] %g %g %g",
                                                 f[0][XX], f[0][YY], f[0][ZZ],
                                                 torque[0][XX], torque[0][YY], torque[0][ZZ],
                                                 torque[1][XX], torque[1][YY], torque[1][ZZ],
                                                 torqueRot[0][XX], torqueRot[0][YY], torqueRot[0][ZZ],
                                                 torqueRot[1][XX], torqueRot[1][YY], torqueRot[1][ZZ]);
                        msghandler->write(out);
                    }
                    dimIndex[b0+idim]  = dimers[b0+idim].index;
                    dimDist[b0+idim]   = rcom;
                    dimEnergy[b0+idim] = einter;
                    dimWeight[b0+idim] = dimers[b0+idim].weight;
                    if (msghandler->verbose())
                    {
                        msghandler->write(gmx::formatString("epot %g einter %g diff %g", epot, einter, epot-einter));
                    }
                }
                // Per particle the center of mass and the force 10, the coordinates
                // relative to it 3 and the torques 54, per molecule the normalization
                // with three divisions, the moments of inertia and the squared
                // force 23, and the distance between the centers of mass with its
                // square root 13. The principal axes are not counted.
                timings.addFlops(ndim*(67.0*(natom[0] + natom[1]) + 2*23 + 13));
                timings.stop(torqueTimer);
            }
            if (msghandler->verbose())
            {
                msghandler->write("");
            }
            // Now we have computed energies, forces and torques for all
            // dimers of this orientation. Time to update the intermediate structure
            const ScopedTimer scoped(addTimer);
            b2data.addOrientation(dimIndex, dimDist, dimEnergy, force2Mol, torqueMol, dimWeight);
        }
        ndone = nround;
        for(int kk = 0; kk < 2 && nInertia > 0; kk++)
        {
            for(int m = 0; m < DIM; m++)
            {
                inertia[kk][m] = inertiaSum[kk][m]/nInertia;
            }
        }
        // Sum b2data over processors, keeping the sums of this node
        // for the next rounds
        timings.start(sumTimer);
        b2total = b2data;
        b2total.aggregate(cr);
        timings.stop(sumTimer);

        if (cr->isMaster())
        {
            const ScopedTimer scoped(b2Timer);
            msghandler->write(gmx::formatString("\nSecond virial coefficient (cm^3/mol) from %d dimer orientations", nround));
            if (b2total.nOverlap() > 0)
            {
                msghandler->msg(ACTStatus::Warning,
                                gmx::formatString("%.0f of %.0f dimers have an energy below %g kJ/mol and are treated as overlapping atoms, see -emin.",
                                                  b2total.nOverlap(), b2total.nDimer(), eMin_));
            }
            auto header = gmx::formatString("Temperature");
            for(const auto &b2b : b2Type2str)
            {
                header += gmx::formatString("  %16s", b2b.second.c_str());
            }
            msghandler->write(header);
            std::vector<double> btotal;
            for(size_t iTemp = 0; iTemp < Temperature.size(); iTemp++)
            {
                auto T      = Temperature[iTemp];
                double beta = 1.0/(BOLTZ*T);
                // Now compute the components
                double Bclass, BqmForce, BqmTorque1, BqmTorque2;
                b2total.integrate(msghandler, iTemp, beta, masses, inertia,
                                  &Bclass, &BqmForce, &BqmTorque1, &BqmTorque2);
                if (msghandler->ok())
                {
                    // Conversion to regular units cm^3/mol.
                    double fac  = AVOGADRO*1e-21;
                    //! \todo: Fix the torque contribution
                    double bqt  = (BqmTorque1+BqmTorque2)*0.5;
                    double Btot = (Bclass + BqmForce + bqt)*fac;
                    // Add to bootstrapping statistics
                    b2t_[b2Type::Classical][iTemp] = Bclass*fac;
                    b2t_[b2Type::Force][iTemp]     = BqmForce*fac;
                    b2t_[b2Type::Torque1][iTemp]   = BqmTorque1*fac;
                    b2t_[b2Type::Torque2][iTemp]   = BqmTorque2*fac;
                    b2t_[b2Type::Total][iTemp]     = Btot;
                    if (derivatives_)
                    {
                        // The same combination of the terms as the total
                        B2Data::Terms first, second;
                        b2total.integrateDerivatives(msghandler, iTemp, masses, inertia, &first, &second);
                        for(int d = 0; d < 2; d++)
                        {
                            auto       &out = d == 0 ? db2dT_ : d2b2dT2_;
                            const auto &t   = d == 0 ? first : second;
                            out[b2Type::Classical][iTemp] = t.classical*fac;
                            out[b2Type::Force][iTemp]     = t.force*fac;
                            out[b2Type::Torque1][iTemp]   = t.torque1*fac;
                            out[b2Type::Torque2][iTemp]   = t.torque2*fac;
                            out[b2Type::Total][iTemp]     = (t.classical + t.force + 0.5*(t.torque1 + t.torque2))*fac;
                        }
                    }

                    std::string out = gmx::formatString("%11.2f", T);
                    for(const auto &b2b : b2Type2str)
                    {
                        out += gmx::formatString("  %16.2f", b2t_[b2b.first][iTemp]);
                    }
                    msghandler->write(out);
                }
                btotal.push_back(b2t_[b2Type::Total][iTemp]);
            }
            b2rounds.push_back(btotal);
        }
    }

    const ScopedTimer scoped(outputTimer);
    // Gather generated dimer coordinates from all nodes and write to -ox file
    if (gendimers_.outCoords() && !gendimers_.hasTrajectory())
    {
        // The coordinates of each node in one message, with the number
        // of them for each dimer
        std::vector<int>       counts;
        std::vector<gmx::RVec> coords;
        if (!cr->isMaster())
        {
            int dest = cr->superior();
            for (auto &d : allCoords)
            {
                counts.push_back(d.size());
                coords.insert(coords.end(), d.begin(), d.end());
            }
            cr->send(dest, counts);
            cr->send(dest, coords);
        }
        else
        {
            for (int src = 1; src < cr->size(); src++)
            {
                cr->recv(src, &counts);
                cr->recv(src, &coords);
                auto x = coords.begin();
                for (int count : counts)
                {
                    allCoords.emplace_back(x, x + count);
                    x += count;
                }
            }
            gendimers_.writeCoords(actmol, allCoords);
        }
    }

    if (cr->isMaster())
    {
        // Below the shortest distance the Mayer function is taken as -1,
        // which is only correct if it is -1 at that distance
        size_t nsoft = 0;
        double fmax  = -1, Tmax = 0;
        for(size_t iTemp = 0; iTemp < Temperature.size(); iTemp++)
        {
            double f = b2total.mayerAtShortestDistance(iTemp);
            if (f > -1 + 1e-6)
            {
                nsoft += 1;
                if (f > fmax)
                {
                    fmax = f;
                    Tmax = Temperature[iTemp];
                }
            }
        }
        if (nsoft > 0)
        {
            msghandler->msg(ACTStatus::Warning,
                            gmx::formatString("The Mayer function at the shortest distance %g nm is larger than -1 at %zu temperature(s), up to %g at %g K. Since it is taken as -1 below that distance, please decrease -mindist.",
                                              gendimers_.mindist(), nsoft, fmax, Tmax));
        }
        // Convergence of the total B2 with the number of orientations
        msghandler->write("\nConvergence of the total second virial coefficient (cm^3/mol) with the number of dimer orientations");
        auto header = gmx::formatString("%10s", "Dimers");
        for(auto T : Temperature)
        {
            header += gmx::formatString("  %10.2f", T);
        }
        msghandler->write(header);
        for(size_t r = 0; r < b2rounds.size(); r++)
        {
            auto out = gmx::formatString("%10d", rounds[r]);
            for(auto b : b2rounds[r])
            {
                out += gmx::formatString("  %10.2f", b);
            }
            msghandler->write(out);
        }
        // Store Mayer functions if requested.
        if (!mayerFile_.empty())
        {
            b2total.plotMayer(mayerFile_.c_str(), oenv_);
        }
        // The potential of mean force along the distance
        if (!pmfFile_.empty())
        {
            b2total.plotPmf(pmfFile_, oenv_);
        }
        // Print B2(T) if requested
        if (!b2File_.empty())
        {
            plotB2temp(b2File_.c_str());
        }
        // The temperature derivatives, with -dbdt
        if (derivatives_)
        {
            writeB2Derivatives(msghandler);
            plotB2Derivatives(db2File_);
        }
    }
    // The orientations that were used, with -dbgGD
    gendimers_.printStatistics(msghandler);
}

/*! \brief Tool to compute second virial
 * \param[in] argc Number of arguments on the cmd line
 * \param[in] argv The actual arguments
 * \return 0 if ok, 1 otherwise
 */
void B2Options::check() const
{
    if (forceFieldFile.empty())
    {
        GMX_THROW(gmx::InvalidInputError("There is no force field file (-ff)"));
    }
    if (std::string(compounds.fileName()).empty() && std::string(compounds.smiles()).empty() &&
        std::string(compounds.dbName()).empty())
    {
        GMX_THROW(gmx::InvalidInputError("There is no dimer: give a structure file (-f) or a compound of the charge file (-db)"));
    }
    if (maxDimers < 1)
    {
        GMX_THROW(gmx::InvalidInputError(gmx::formatString("The value %d of -maxdimer should be one or more", maxDimers)));
    }
    if (!std::isfinite(shellTolerance) || shellTolerance <= 0)
    {
        GMX_THROW(gmx::InvalidInputError(gmx::formatString("The value %g of -shelltoler should be more than zero",
                                                           shellTolerance)));
    }
    if (shellMaxIter < 1)
    {
        GMX_THROW(gmx::InvalidInputError(gmx::formatString("The value %d of -shellMaxIter should be one or more",
                                                           shellMaxIter)));
    }
    rerun.validate();
}

int runSecondVirial(CommunicationRecord *cr,
                    MsgHandler          *msghandler,
                    const B2Options     &options,
                    gmx_output_env_t    *oenv)
{
    options.check();
    // Time the phases of the program, see printTimings.
    PhaseTimer phase("Startup");
    int        status = 0;
    const bool json   = !options.jsonFile.empty();
    // A program without a command line has no output environment for the
    // xvg files
    const OutputEnvironment output(oenv);
    // The rerunner keeps the force computer and the results
    auto       rerun = options.rerun;
    ForceField        pd;
    readForceField(options.forceFieldFile, &pd, msghandler);

    (void) pd.verifyCheckSum(msghandler);
    double epsilonr = 1;
    epsilonr = pd.epsilonr();

    ForceComputer forceComp(options.shellTolerance, options.shellMaxIter, epsilonr);

    JsonTree jtree("SecondVirialCoefficient");
    if (msghandler->info())
    {
        forceFieldSummary(&jtree, &pd);
    }

    std::vector<ACTMol> actmols;
    // Reading changes the reader
    auto                compR = options.compounds;
    compR.read(msghandler, pd, &forceComp, &actmols);
    if (actmols.empty())
    {
        fprintf(stderr, "Could not read or process molecules. Please check the log file for more information.\n");
        return 1;
    }
    auto &actmol = actmols[0];

    if (msghandler->ok() && status == 0)
    {
        if (msghandler->debug())
        {
            actmol.topology()->dump(msghandler->twDebug());
        }
        phase.next("Second virial");
        rerun.setFunctions(&forceComp, output.get());
        rerun.runB2(cr, msghandler, &pd, &actmol, options.maxDimers);
        if (json && cr->isMaster())
        {
            rerun.addB2(&jtree);
        }
    }
    if (pd.polarizable())
    {
        // The number of shell iterations per force calculation, summed
        // over the processes
        ForceComputerStatistics fcStats;
        const auto stats = fcStats.statistics(cr, &forceComp, 0, true);
        if (cr->isMaster())
        {
            msghandler->write(stats);
        }
    }
    phase.next("Output");
    bool writeJson = json && cr->isMaster();
    if (!writeJson)
    {
        int indent = 0;
        msghandler->write(jtree.writeString(json, &indent));
    }
    phase.stop();
    // The timings go into the json file, or else only into the log file
    const auto peak = theoreticalPeakPerCore();
    printTimings(cr, cr->isMaster() ? msghandler->tw() : nullptr, phase.wallTime(),
                 writeJson ? &jtree : nullptr, &peak);
    if (writeJson)
    {
        jtree.write(options.jsonFile, json);
    }
    return status;
}

int b2(int argc, char *argv[])
{
    std::vector<const char *> desc = {
        "alexandria b2 will generate conformations of dimers. The",
        "corresponding charges (molprop) file, used for generating the topology",
        "needs to contain information about",
        "the compounds in the dimer. Based on dimer energies the second",
        "virial coefficient will be estimated, and printed in the log file",
        "for each temperature. With [TT]-eh[tt] the Mayer curves are plotted",
        "and with [TT]-b2[tt] the second virial as a function of temperature.[PAR]",
        "To run the program you need to provide a pdb file with two monomeric",
        "compounds that have support in the force field and that are present",
        "in the charges file.[PAR]",
        "By default the monomers are rigid, and first order quantum corrections",
        "are added to the classical second virial. With [TT]-nbeads[tt] the",
        "monomers are flexible: their structures are sampled at each",
        "temperature by path integral molecular dynamics of ring polymers,",
        "with shells relaxed and virtual sites constructed for each bead.",
        "One bead gives the classical second virial of flexible monomers,",
        "more beads include the nuclear quantum effects of all motions.",
        "The total is then given with its standard error.[PAR]",
        "With [TT]-pmf[tt] the potential of mean force along the distance",
        "between the centers of mass is written, W(r) = -kT ln(1+f(r)), in",
        "which f is the Mayer function: the average over the orientations and,",
        "for flexible monomers, their structures. With [TT]-nbeads[tt] it has",
        "a standard error. At low temperature few orientations dominate the",
        "average and many dimers are needed.[PAR]",
        "With [TT]-json[tt], part of the output, including the second virial",
        "coefficients with all digits, is written in json format to the given",
        "file, b2.json by default."
    };

    std::vector<t_filenm>     fnm = {
        { efXML,  "-ff",     "aff",     ffREAD  },
        { efJSON, "-json",   "b2",      ffOPTWR }
    };
    gmx_output_env_t         *oenv;
    B2Options                 options;
    real                      shellToler       = options.shellTolerance;
    int                       maxdimers        = options.maxDimers;
    int                       shellMaxIter     = options.shellMaxIter;
    std::vector<t_pargs>      pa = {
        { "-maxdimer", FALSE, etINT, {&maxdimers},
          "Number of dimer orientations to generate if you do not provide a trajectory. For each of these a distance scan will be performed." },
        { "-shelltoler", FALSE, etREAL, {&shellToler},
          "Tolerance for shell force optimization (mean square force)." },
        { "-shellMaxIter", FALSE, etINT, {&shellMaxIter},
          "Max number of iterations for minimizing shell positions" }
    };
    CommunicationRecord cr;
    cr.init(cr.size());
    options.rerun.addOptions(&pa, &fnm, &desc);
    options.compounds.addOptions(&pa, &fnm, &desc);
    MsgHandler          msghandler;
    msghandler.addOptions(&pa, &fnm, "b2");
    if (!parse_common_args(&argc, argv, 0,
                           fnm.size(), fnm.data(), pa.size(), pa.data(),
                           desc.size(), desc.data(), 0, nullptr, &oenv))
    {
        return 1;
    }
    msghandler.optionsFinished(fnm, &cr);
    if (cr.isMaster())
    {
        print_header(msghandler.tw(), pa, fnm);
    }
    try
    {
        options.rerun.finishOptions(fnm);
        options.compounds.optionsFinished(&msghandler, fnm);
        if (!msghandler.ok())
        {
            return 1;
        }
        options.forceFieldFile = opt2fn("-ff", fnm.size(), fnm.data());
        const char *jsonFile   = opt2fn_null("-json", fnm.size(), fnm.data());
        options.jsonFile       = jsonFile ? jsonFile : "";
        options.maxDimers      = maxdimers;
        options.shellTolerance = shellToler;
        options.shellMaxIter   = shellMaxIter;
        return runSecondVirial(&cr, &msghandler, options, oenv);
    }
    catch (const gmx::InvalidInputError &ex)
    {
        fprintf(stderr, "%s\n", ex.what());
        return 1;
    }
}

} // namespace alexandria
