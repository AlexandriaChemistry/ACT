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
#include <cctype>
#include <cmath>
#include <cstddef>
#include <map>
#include <numeric>
#include <string>
#include <vector>

#include "act/basics/act_particle.h"
#include "act/basics/chargemodel.h"
#include "act/basics/identifier.h"
#include "act/basics/interactiontype.h"
#include "act/basics/msg_handler.h"
#include "act/basics/mutability.h"
#include "act/coulombintegrals/gaussian_integrals.h"
#include "act/coulombintegrals/slater_integrals.h"
#include "act/forcefield/forcefield.h"
#include "act/forcefield/forcefield_parameter.h"
#include "act/forcefield/particletype.h"
#include "act/forcefield/potential.h"
#include "act/forces/vsitehandler.h"
#include "act/molprop/molprop.h"
#include "act/molprop/topologyentry.h"
#include "act/topology/actatom.h"
#include "act/topology/topology.h"
#include "act/utility/regression.h"
#include "gromacs/math/units.h"
#include "gromacs/math/vec.h"
#include "gromacs/math/vectypes.h"
#include "gromacs/utility/exceptions.h"
#include "gromacs/utility/fatalerror.h"
#include "gromacs/utility/stringutil.h"
#include "qgen_acm.h"

namespace alexandria
{

//! The names of the treatments of the fixed charges
static const std::map<FixedCharges, std::string> fixedChargesNames = {
    { FixedCharges::Uniform, "uniform" },
    { FixedCharges::Atom,    "atom"    }
};

const std::string &fixedChargesName(FixedCharges fc)
{
    return fixedChargesNames.find(fc)->second;
}

FixedCharges nameToFixedCharges(const std::string &name)
{
    for (const auto &fc : fixedChargesNames)
    {
        if (fc.second == name)
        {
            return fc.first;
        }
    }
    GMX_THROW(gmx::InvalidInputError(gmx::formatString("Unknown value '%s' of option %s, it should be %s or %s",
                                                       name.c_str(), fixedChargesOption,
                                                       fixedChargesName(FixedCharges::Uniform).c_str(),
                                                       fixedChargesName(FixedCharges::Atom).c_str()).c_str()));
}

FixedCharges fixedCharges(const ForceField *pd)
{
    const auto entype = InteractionType::ELECTRONEGATIVITYEQUALIZATION;
    if (pd->interactionPresent(entype))
    {
        const auto &eem = pd->findForcesConst(entype);
        if (eem.optionExists(fixedChargesOption))
        {
            return nameToFixedCharges(eem.optionValue(fixedChargesOption));
        }
    }
    return FixedCharges::Uniform;
}

QgenAcm::QgenAcm(MsgHandler                 *msghandler,
                 const ForceField           *pd,
                 const std::vector<ActAtom> &atoms,
                 const std::vector<Bond>    &bonds,
                 int                         qtotal)
{
    auto entype = InteractionType::ELECTRONEGATIVITYEQUALIZATION;
    if (!pd->interactionPresent(entype))
    {
        return;
    }
    ChargeDistributionType_ = pd->chargeDistribution();
    // The width of the charge distribution of particle types without it
    static const ForceFieldParameter pointCharge("1/nm", 0, 0, 0, 0, 0, Mutability::Fixed, true, true);
    bHaveShell_ = pd->polarizable();
    perAtom_    = FixedCharges::Atom == fixedCharges(pd);
    eQGEN_      = eQgen::OK;
    natom_      = atoms.size();
    qtotal_     = qtotal;

    const auto &eem = pd->findForcesConst(entype);
    auto bctype = InteractionType::BONDCORRECTIONS;
    // Note: BONDCORRECTIONS (bctype) are currently not used in this ACM setup.
    std::vector<std::string> acmtypes;
    for (size_t i = 0; i < atoms.size(); i++)
    {
        auto atype = pd->findParticleType(atoms[i].ffType());
        atomicNumber_.push_back(atype->atomnumber());
        const auto qparm = atype->parameterConst("charge");
        if (atype->hasInteractionType(entype))
        {
            const auto &acmtype = atype->interactionTypeToIdentifier(entype);
            if (acmtype.id().empty())
            {
                msghandler->fatal(gmx::formatString("No ACM information for %s",
                                              atype->id().id().c_str()));
            }
            acmtypes.push_back(acmtype.id());
        }
        else
        {
            acmtypes.emplace_back("");
        }
        // For EEM we need only the Mutability::ACM particles, but if we use SQE
        // we need all atoms connected by bonds. As a result when using SQE the
        // non-ACM particles would need to be used in the SQE algorithm as well.
        // This needs an updated algorithm, for instance with holonomic constraints
        // on the charges.
        // For now, we will crash with a fatal error.
        if (atype->hasInteractionType(entype) && qparm.mutability() == Mutability::ACM)
        {
            eta_.push_back(eem.findParameterTypeConst(acmtypes.back(), "eta").value());
            auto myrow = std::min(atype->row(), SLATER_MAX);
            row_.push_back(myrow);
            chi0_.push_back(eem.findParameterTypeConst(acmtypes.back(), "chi").value());
            nonFixed_.push_back(i);
            q_.push_back(0.0);
        }
        else
        {
            fixed_.push_back(i);
            q_.push_back(atoms[i].charge());
            charge_.push_back(&atype->parameterConst("charge"));
            eta_.push_back(0.0);
            chi0_.push_back(0.0);
            row_.push_back(0);
        }
        if (ChargeDistributionType_ != ChargeDistributionType::Point)
        {
            const auto *qdist = atype->hasParameter(zetaName) ? &atype->parameterConst(zetaName) : &pointCharge;
            zeta_.push_back(qdist->value());
            qdist_id_.push_back(qdist);
        }
        else
        {
            zeta_.push_back(0.0);
        }
        if (atype->hasInteractionType(entype))
        {
            //! \todo this code does not make sense, if there is no BCC, the EEM
            // values will not be stored and updated.
            const auto acmtype = atype->interactionTypeToIdentifier(entype);
            const auto *acm = eem.findParametersPtrConst(acmtype);
            acm_id_.push_back(acm);
        }
        else
        {
            //! \todo check whether this actually can occur
            acm_id_.push_back(nullptr);
        }
    }
    // Second charges are fixed charges at the position of their atom,
    // treated like fixed virtual sites. They are stored after the atoms.
    for (size_t i = 0; i < atoms.size(); i++)
    {
        auto atype = pd->findParticleType(atoms[i].ffType());
        if (!atype->hasChargeVS())
        {
            continue;
        }
        parentVS_.push_back(i);
        typeVS_.push_back(atype);
        fixed_.push_back(q_.size());
        q_.push_back(atype->chargeVS());
        charge_.push_back(&atype->parameterConst(chargeVSName));
        eta_.push_back(0.0);
        chi0_.push_back(0.0);
        row_.push_back(0);
        acm_id_.push_back(nullptr);
        if (ChargeDistributionType_ != ChargeDistributionType::Point)
        {
            const auto *qdist = &atype->parameterConst(zetaVSName);
            zeta_.push_back(qdist->value());
            qdist_id_.push_back(qdist);
        }
        else
        {
            zeta_.push_back(0.0);
        }
    }
    // By only working on compounds that have nonFixed particles,
    // we can allow completely fixed compounds to be used, for
    // instance a particular water model.
    if (pd->interactionPresent(bctype) && !nonFixed_.empty())
    {
        // Reject compounds where real atoms have fixed charges mixed with
        // ACM charges, since the bond indices assume all real atoms are
        // in the nonFixed_ set (positions 0..nonFixed_.size()-1).
        // Fixed shells and fixed vsites are allowed.
        for (size_t i : fixed_)
        {
            if (i < natom_ && atoms[i].pType() == ActParticle::Atom)
            {
                msghandler->fatal("Compounds with part of the atoms having fixed charges are not supported.");
            }
        }
        const auto &fs = pd->findForcesConst(bctype);
        for (const auto &b : bonds)
        {
            if (!acmtypes.empty())
            {
                if (static_cast<size_t>(b.aI()) >= nonFixed_.size() ||
                    static_cast<size_t>(b.aJ()) >= nonFixed_.size())
                {
                    msghandler->fatal("Compounds with part of the atoms having fixed charges are not supported.");
                }
                const auto &ai = acmtypes[nonFixed_[b.aI()]];
                const auto &aj = acmtypes[nonFixed_[b.aJ()]];
                Identifier bccId( { ai, aj }, { b.bondOrder() }, fs.canSwap());
                double dcf = 1;
                if (!fs.parameterExists(bccId))
                {
                    if (CanSwap::Yes == fs.canSwap())
                    {
                        eQGEN_ = eQgen::NOSUPPORT;
                        return;
                    }
                    else
                    {
                        bccId = Identifier( { aj, ai }, { b.bondOrder() }, fs.canSwap());
                        dcf = -1;
                    }
                }
                if (!fs.parameterExists(bccId))
                {
                    // Without it, all bonds would be done without corrections
                    eQGEN_ = eQgen::NOSUPPORT;
                    return;
                }
                bcc_.push_back(fs.findParametersPtrConst(bccId));
                dchi_factor_.push_back(dcf);
            }
        }
    }

    rhs_.resize(nonFixed_.size() + 1, 0);
    Jcc_.resize(nonFixed_.size() + 1, {0});
    x_.resize(q_.size(), {0, 0, 0});

    for (size_t ii = 0; ii < nonFixed_.size()+1; ii++)
    {
        Jcc_[ii].resize(nonFixed_.size() + 1, 0);
    }
}

void QgenAcm::updateParameters()
{
    if (!zeta_.empty())
    {
        // Zeta must exist for atoms and shells in this case
        for (size_t i = 0; i < qdist_id_.size(); i++)
        {
            zeta_[i] = qdist_id_[i]->value();
        }
    }
    // ACM typically for atoms only
    for (size_t i = 0; i < acm_id_.size(); i++)
    {
        if (acm_id_[i])
        {
            chi0_[i] = acm_id_[i]->find("chi")->second.value();
            eta_[i]  = acm_id_[i]->find("eta")->second.value();
        }
    }
    // Update fixed charges
    for (size_t i = 0 ; i < fixed_.size(); i++)
    {
        //! \todo if fixed charges are in the atoms struct we do not need to look them up
        q_[fixed_[i]] = charge_[i]->value();
    }
}

//! \return Coulomb for a point charge without units
static double Coulomb_PP(double r)
{
    return 1/r;
}

void QgenAcm::dump(MsgHandler                 *msg_handler,
                   const std::vector<ActAtom> *atoms) const
{
    if (msg_handler && msg_handler->debug() && eQGEN_ == eQgen::OK)
    {
        auto tw = msg_handler->twDebug();
        if (!tw)
        {
            return;
        }
        rvec  mu = { 0, 0, 0 };
        std::vector<std::string> msgs;
        msgs.push_back(gmx::formatString("Jcc_ matrix:"));
        for (size_t i = 0; i < nonFixed_.size(); i++)
        {
            std::string msg;
            for (size_t j = 0; j <= i; j++)
            {
                msg += gmx::formatString("  %6.2f", Jcc_[i][j]);
            }
            msgs.push_back(msg);
        }
        msgs.emplace_back("\n");
        msgs.emplace_back("RHS_ matrix:");
        for (size_t i = 0; i < nonFixed_.size(); i++)
        {
            msgs.push_back(gmx::formatString("%2zu RHS_ = %10g\n", i, rhs_[i]));
        }
        msgs.emplace_back("\n");

        msgs.emplace_back("                                          Core                 Shell\n");
        msgs.emplace_back("Res  Atom   Nr       J0    chi0  row   q   zeta        row    q     zeta\n");
        for (size_t i = 0; i < atoms->size(); i++)
        {
            for (auto m = 0; m < DIM; m++)
            {
                mu[m] += (*atoms)[i].totalCharge() * x_[i][m] * ENM2DEBYE;
            }
            auto msg = gmx::formatString("%4s %4s%5lu %8g %8g",
                                             "",
                                         (*atoms)[i].name().c_str(), i+1, eta_[i], chi0_[i]);
            msg += gmx::formatString(" %3d %8.5f %8.4f\n", row_[i], q_[i], zeta_[i]);
            msgs.push_back(msg);
        }
        msgs.emplace_back("\n");
        msgs.push_back(gmx::formatString("|mu| = %8.3f ( %8.3f  %8.3f  %8.3f )\n\n",
                                         norm(mu), mu[XX], mu[YY], mu[ZZ]));
        for (const auto &msg: msgs)
        {
            tw->writeLine(msg);
        }
    }
}

const char *QgenAcm::status() const
{
    std::map<eQgen, const char *> stat = {
        { eQgen::OK,           "Charge generation finished correctly" },
        { eQgen::NOTCONVERGED, "Charge generation did not converge." },
        { eQgen::NOSUPPORT,    "No charge generation support for (some of) the atomtypes." },
        { eQgen::MATRIXSOLVER, "A problem occurred solving a matrix equation." },
        { eQgen::INCORRECTMOL, "Molecule information inconsistent, e.g. missing bonds" },
        { eQgen::ERROR,        "Unknown error in charge generation" }
    };
    return stat[eQGEN_];
}

double QgenAcm::calcJ(const rvec xI,
                      const rvec xJ,
                      double     zetaI,
                      double     zetaJ,
                      int        rowI,
                      int        rowJ)
{
    rvec   dx;
    double r    = 0;
    double eTot = 0;
    rvec_sub(xI, xJ, dx);
    r = norm(dx);
    
    if (r == 0 && ChargeDistributionType_ == ChargeDistributionType::Point)
    {
        gmx_fatal(FARGS, "Zero distance between atoms!\n");
    }
    switch (ChargeDistributionType_)
    {
    case ChargeDistributionType::Point:
        {
            eTot = Coulomb_PP(r);
            break;
        }
    case ChargeDistributionType::Gaussian:
        {
            eTot = Coulomb_GG(r, zetaI, zetaJ);
            break;
        }
    case ChargeDistributionType::Slater:
        {
            eTot = Coulomb_SS(r, rowI, rowJ, zetaI, zetaJ);
            break;
        }
    }
    return (ONE_4PI_EPS0*eTot)/(ELECTRONVOLT);
}

void QgenAcm::calcJcc()
{
    auto Jcc = 0.0;
    for (size_t n = 0; n < nonFixed_.size(); n++)
    {
        auto i = nonFixed_[n];
        for (size_t m = n; m < nonFixed_.size(); m++)
        {
            auto j = nonFixed_[m];
            if (j != i)
            {
                Jcc = calcJ(x_[i],
                            x_[j],
                            zeta_[i],
                            zeta_[j],
                            row_[i],
                            row_[j]);
                Jcc_[n][m] = Jcc_[m][n] = (0.5 * Jcc);
            }
            else
            {
                auto j0 = eta_[j];
                Jcc_[n][n] = (j0 > 0) ? j0 : 0;
            }
        }
    }
}

double QgenAcm::calcJcs(MsgHandler                 *msg_handler,
                        int                         core_ndx,
                        const std::vector<ActAtom> &atoms)
{
    double Jcs     = 0;
    for (size_t i = 0; i < fixed_.size(); i++)
    {
        auto fixed_ndx = fixed_[i];
        // Exclude interaction between a particle and its own shell
        const auto myshells = atoms[core_ndx].shells();
        if (std::find(myshells.begin(), myshells.end(), fixed_ndx) 
            == myshells.end())
        {
            Jcs += (q_[fixed_ndx]*calcJ(x_[core_ndx],
                                        x_[fixed_ndx],
                                        zeta_[core_ndx],
                                        zeta_[fixed_ndx],
                                        row_[core_ndx],
                                        row_[fixed_ndx]));  
            if (msg_handler && msg_handler->debug())
            {
                msg_handler->writeDebug(gmx::formatString("calcJcs: core_ndx: %d fixed_ndx: %d shell_charge: %0.1f", 
                                                          core_ndx, fixed_ndx, q_[fixed_ndx]));
            }
        }
    }
    if (msg_handler && msg_handler->debug())
    {
        msg_handler->writeDebug(gmx::formatString("Jcs:%0.3f\n", Jcs));
    }
    return Jcs;
}

void QgenAcm::calcRhs(MsgHandler                 *msg_handler,
                      const std::vector<ActAtom> &atoms)
{
    // Compute total fixed charge
    double qfixed = 0.0;
    for (size_t i = 0; i < fixed_.size(); i++)
    {
        qfixed += q_[fixed_[i]];
    }
    if (perAtom_)
    {
        // The unknowns are the net charges of the ACM particles. Their
        // shells and virtual sites are part of those, what remains are
        // fixed charges elsewhere.
        qfixed = 0;
        for (const auto &ext : qExternal_)
        {
            qfixed += ext.second;
        }
    }
    for (size_t i = 0; i < nonFixed_.size(); i++)
    {
        auto nfi = nonFixed_[i];
        // Electronegativity
        rhs_[i]  = -chi0_[nfi]; 
        //! \todo Check this stuff: Delta_Eta * q0
        // rhs_[i] += eta_[nfi]*q0_[i];
        if (perAtom_)
        {
            for (const auto &ext : qExternal_)
            {
                rhs_[i] -= 0.5*ext.second*calcJ(x_[nfi], x_[ext.first],
                                                zeta_[nfi], zeta_[ext.first],
                                                row_[nfi], row_[ext.first]);
            }
        }
        else if (bHaveShell_)
        {
            // Core-Shell interaction
            rhs_[i] -= 0.5*calcJcs(msg_handler, nfi, atoms);
            // Hardness of atom multiplied by charge of shell(s)
            for(auto shellId : atoms[nfi].shells())
            {
                rhs_[i] -= eta_[nfi]*q_[shellId];
            }
        }
    }
    if (msg_handler && msg_handler->debug())
    {
        msg_handler->writeDebug(gmx::formatString("QgenACM: qtotal_ = %d qfixed = %g", qtotal_, qfixed));
    }
    rhs_[nonFixed_.size()] = qtotal_ - qfixed;
}

void QgenAcm::copyChargesToAtoms(std::vector<ActAtom> *atoms)
{
    for (size_t i = 0; i < atoms->size(); i++)
    {
        (*atoms)[i].setCharge(q_[i]);
    }
    for (size_t k = 0; k < parentVS_.size(); k++)
    {
        (*atoms)[parentVS_[k]].setChargeVS(q_[natom_+k], typeVS_[k]->zetaVS(), typeVS_[k]->rowVS());
    }
}

void QgenAcm::updatePositions(MsgHandler                   *msg_handler,
                              const std::vector<gmx::RVec> &x)
{
    if (x.size() != natom_)
    {
        msg_handler->fatal(gmx::formatString("Arrays not equally long. New %zu Old %zu. Help!", x.size(), natom_));
    }
    for (size_t i = 0; i < x.size(); i++)
    {
        copy_rvec(x[i], x_[i]);
    }
    // The second charges are on their atoms
    for (size_t k = 0; k < parentVS_.size(); k++)
    {
        copy_rvec(x_[parentVS_[k]], x_[natom_+k]);
    }
}

/*! \brief Move the charge on shells and virtual sites to the particles that hold them
 *
 * The charge of a shell goes to its atom and that of a virtual site to
 * the particles it is constructed from, in parts given by the weights.
 * \param[in]     atoms   The particles
 * \param[in]     weights The weights of the virtual sites, see vsiteWeights
 * \param[in,out] load    The charge on each particle. It may be longer
 *                        than atoms, what is beyond is left alone.
 */
static void moveChargeToHolders(const std::vector<ActAtom>     &atoms,
                                const std::vector<VsiteWeight> &weights,
                                std::vector<double>            *load)
{
    // A shell may be on a virtual site, and a virtual site could be
    // constructed from other sites, hence more than one round.
    const int maxRound = 4;
    for (int round = 0; round < maxRound; round++)
    {
        bool moved = false;
        for (size_t i = 0; i < atoms.size(); i++)
        {
            for (auto shell : atoms[i].shells())
            {
                if ((*load)[shell] != 0)
                {
                    (*load)[i]    += (*load)[shell];
                    (*load)[shell] = 0;
                    moved          = true;
                }
            }
        }
        std::vector<double> spread(atoms.size(), 0.0);
        for (const auto &w : weights)
        {
            spread[w.particle] += w.weight*(*load)[w.vsite];
        }
        for (const auto &w : weights)
        {
            if ((*load)[w.vsite] != 0)
            {
                (*load)[w.vsite] = 0;
                moved            = true;
            }
        }
        for (size_t i = 0; i < atoms.size(); i++)
        {
            (*load)[i] += spread[i];
        }
        if (!moved)
        {
            break;
        }
    }
}

std::vector<double> netAtomCharges(const Topology               *top,
                                   const std::vector<gmx::RVec> &x)
{
    const auto          &atoms = top->atoms();
    std::vector<double>  net;
    net.reserve(atoms.size());
    for (const auto &atom : atoms)
    {
        // With the second charge, which is on the atom
        net.push_back(atom.totalCharge());
    }
    std::vector<VsiteWeight> weights;
    if (top->hasVsites())
    {
        weights = vsiteWeights(top, x);
    }
    moveChargeToHolders(atoms, weights, &net);
    return net;
}

void QgenAcm::assignFixedCharges(const std::vector<ActAtom>   &atoms,
                                 const std::vector<gmx::RVec> &x,
                                 const Topology               *top)
{
    // The fixed charge that each particle holds
    std::vector<double> load(q_.size(), 0.0);
    for (auto k : fixed_)
    {
        load[k] = q_[k];
    }
    // The second charges are on their atoms
    for (size_t k = 0; k < parentVS_.size(); k++)
    {
        load[parentVS_[k]] += load[natom_+k];
        load[natom_+k]      = 0;
    }
    std::vector<VsiteWeight> weights;
    if (top && top->hasVsites())
    {
        weights = vsiteWeights(top, x);
    }
    moveChargeToHolders(atoms, weights, &load);
    std::vector<int> acmIndex(q_.size(), -1);
    for (size_t i = 0; i < nonFixed_.size(); i++)
    {
        acmIndex[nonFixed_[i]] = i;
    }
    qAssigned_.assign(nonFixed_.size(), 0.0);
    qExternal_.clear();
    for (size_t i = 0; i < load.size(); i++)
    {
        if (acmIndex[i] >= 0)
        {
            qAssigned_[acmIndex[i]] = load[i];
        }
        else if (load[i] != 0)
        {
            qExternal_.emplace_back(i, load[i]);
        }
    }
}

void QgenAcm::solveEEM(MsgHandler *msg_handler)
{
    std::vector<double> q;
    size_t              nelem = nonFixed_.size();

    q.resize(nelem+1, 0.0);
    MatrixWrapper lhs(nelem+1, nelem+1);

    for (size_t i = 0; i < nelem; i++)
    {
        for (size_t j = 0; j < nelem; j++)
        {
            lhs.set(i, j, Jcc_[i][j]);
        }
        lhs.set(i, i, Jcc_[i][i]);
        lhs.set(i, nelem, 1);
        lhs.set(nelem, i, -1);
    }
    lhs.set(nelem, nelem, 0);

    int info = lhs.solve(rhs_, &q);

    if (info == 0)
    {
        for (size_t i = 0; i < nelem; i++)
        {
            // With FixedCharges::Atom the solution is the net charge
            q_[nonFixed_[i]] = q[i] - (perAtom_ ? qAssigned_[i] : 0.0);
        }
        double qtot = std::accumulate(q_.begin(), q_.end(), 0.0);
        
        if (msg_handler && (fabs(qtot - qtotal_) > 1e-2))
        {
            msg_handler->msg(ACTStatus::Warning,
                             gmx::formatString("qtot = %g, it should be %d rhs[%zu] = %g\n",
                                               qtot, qtotal_, nelem, rhs_[nelem]));
        }
    }
    else
    {
        if (msg_handler)
        {
            msg_handler->msg(ACTStatus::Warning,
                             gmx::formatString("The electronegativity equalization matrix of %zu atoms is singular or not finite, %d of the charges are not determined.", nelem, info));
        }
        eQGEN_ = eQgen::MATRIXSOLVER;
    }    
}

/*! \brief The number of independent rings in the graph of the bonds
 *
 * The number of bonds that connect two atoms that the bonds before it
 * connect already, which is the number of bonds minus the number of
 * atoms plus the number of fragments.
 * \param[in] natom The number of atoms
 * \param[in] bonds The bonds between them
 * \return the number of independent rings
 */
static int independentRings(size_t natom, const std::vector<Bond> &bonds)
{
    std::vector<size_t> root(natom);
    for (size_t i = 0; i < natom; i++)
    {
        root[i] = i;
    }
    const auto find = [&root](size_t i)
    {
        while (root[i] != i)
        {
            root[i] = root[root[i]];
            i       = root[i];
        }
        return i;
    };
    int nrings = 0;
    for (const auto &b : bonds)
    {
        const size_t ri = find(b.aI());
        const size_t rj = find(b.aJ());
        if (ri == rj)
        {
            nrings += 1;
        }
        else
        {
            root[ri] = rj;
        }
    }
    return nrings;
}

void QgenAcm::solveSQE(MsgHandler              *msg_handler,
                       const std::vector<Bond> &bonds)
{
    std::vector<double> myq(nonFixed_.size(), 0.0);
    int    info   = 0;
    size_t nbonds = bonds.size();
    if (nbonds > 0)
    {
        MatrixWrapper lhs(nbonds, nbonds);
        std::vector<double> rhs(nbonds, 0.0);

        std::vector<double> delta_chis;
        // First fill the matrix
        for (size_t bij = 0; bij < nbonds; bij++)
        {
            auto ai      = bonds[bij].aI();
            auto aj      = bonds[bij].aJ();
            
            double delta_chi = 0;
            double delta_eta = 0;
            if (bcc_.size() == nbonds)
            {
                delta_chi = bcc_[bij]->find("delta_chi")->second.value() * dchi_factor_[bij];
                delta_eta = bcc_[bij]->find("delta_eta")->second.value();
            }
            if (eQgen::OK != eQGEN_)
            {
                return;
            }
            if (msg_handler && msg_handler->debug())
            {
                msg_handler->writeDebug(gmx::formatString("Delta_chi %10g Delta_Eta %10g\n",
                                                          delta_chi, delta_eta));
            }
            // The bonds use the original numbering, to get to the ACM data
            // we have to map to numbers including shells.
            delta_chis.push_back(delta_chi);
            
            for (size_t bkl = 0; bkl < nbonds; bkl++)
            {
                auto ak  = bonds[bkl].aI();
                auto al  = bonds[bkl].aJ();
            
                double J = (Jcc_[ai][ak] - Jcc_[ai][al] - Jcc_[aj][ak] + Jcc_[aj][al]);
                if (bij == bkl)
                {
                    J += delta_eta;
                }
                lhs.set(bij, bkl, J);
            }
        }
        if (msg_handler && msg_handler->debug())
        {
            std::string msg = "Jsqe\n";
            for(size_t i = 0; i < nbonds; i++)
            {
                for(size_t j = 0; j <= i; j++)
                {
                    msg += gmx::formatString(" %7.2f", lhs.get(i, j));
                }
                msg += "\n";
            }
            msg_handler->writeDebug(msg);
        }
        // Now fill the right hand side
        std::vector<double> chi_corr;
        chi_corr.resize(nonFixed_.size(), 0.0);
        for(size_t i = 0; i < nonFixed_.size(); i++)
        {
            int  ai  = static_cast<int>(i);
            auto nfi = nonFixed_[ai];
            chi_corr[i] += chi0_[nfi];
            for (size_t bij = 0; bij < nbonds; bij++)
            {
                if (ai == bonds[bij].aI())
                {
                    chi_corr[i] += delta_chis[bij];
                }
                else if (ai == bonds[bij].aJ())
                {
                    chi_corr[i] -= delta_chis[bij];
                }
            }
            double qcorr = (1.0*qtotal_)/nonFixed_.size();
            for(size_t l = 0; l < nonFixed_.size(); l++)
            {
                chi_corr[i] += Jcc_[i][l]*qcorr;
            }
            //! \todo Check this! Only to be done when there are shells!
            //if (false && nonFixed_.size() < static_cast<size_t>(natom_))
            //{
            //   chi_corr[i] += eta_[nfi] * q_[myShell_.find(nfi)->second];
            //   chi_corr[i] += 0.5*calcJcs(nfi);
            //}
        }
        for (size_t bij = 0; bij < nbonds; bij++)
        {
            auto ai    = bonds[bij].aI();
            auto aj    = bonds[bij].aJ();
            rhs[bij]   = chi_corr[aj] - chi_corr[ai];
        }
        
        std::vector<double> pij(nbonds, 0.0); 
        info = lhs.solve(rhs, &pij);
        // The charge that goes round a ring does not change the charges
        // of the atoms, such that without bond hardness the equations do
        // not determine one of the split charges for each independent
        // ring. The solver gives the split charges of smallest norm then,
        // and the charges of the atoms are those of all the solutions.
        // Anything else that is not determined is an error.
        if (info < 0 || info > independentRings(nonFixed_.size(), bonds))
        {
            if (msg_handler)
            {
                msg_handler->msg(ACTStatus::Warning,
                                 gmx::formatString("The split charge equilibration matrix of %zu bonds is singular, %d of the split charges are not determined.", nbonds, info));
            }
            eQGEN_ = eQgen::MATRIXSOLVER;
            return;
        }
        if (msg_handler && msg_handler->debug())
        {
            msg_handler->writeDebug("rhs: ");
            std::string msg;
            for(auto &p: rhs)
            {
                msg += gmx::formatString(" %8g", p);
            }
            msg_handler->writeDebug(msg);

            msg_handler->writeDebug("pij: ");
            msg.clear();
            for(auto &p: pij)
            {
                msg += gmx::formatString(" %8g", p);
            }
            msg_handler->writeDebug(msg);
        }
        for (size_t bij = 0; bij < nbonds; bij++)
        {
            auto ai  = bonds[bij].aI();
            auto aj  = bonds[bij].aJ();
            myq[ai] += pij[bij];
            myq[aj] -= pij[bij];
        }
    }
    double qfixed = qtotal_;
    if (perAtom_)
    {
        // The bond transfers give the net charges of the atoms, each of
        // which holds the fixed charge assigned to it. Only what could not
        // be assigned is taken from all atoms.
        for (const auto &ext : qExternal_)
        {
            qfixed -= ext.second;
        }
    }
    else
    {
        for (size_t i = 0; i < fixed_.size(); i++)
        {
            qfixed -= q_[fixed_[i]];
        }
    }
    for (size_t i = 0; i < nonFixed_.size(); i++)
    {
        auto nfi = nonFixed_[i];
        q_[nfi] = myq[i] + qfixed/nonFixed_.size() - (perAtom_ ? qAssigned_[i] : 0.0);
    }

    // Including the second charges
    double qtot    = 0;
    for (size_t i = 0; i < q_.size(); i++)
    {
        qtot += q_[i];
    }
    if (msg_handler && msg_handler->debug())
    {
        msg_handler->writeDebug("q: ");
        std::string msg;
        for (auto &qq : q_)
        {
            msg += gmx::formatString(" %9g", qq);
        }
        msg_handler->writeDebug(msg);
        if (fabs(qtot - qtotal_) > 1e-2)
        {
            msg_handler->msg(ACTStatus::Warning,
                             gmx::formatString("qtot = %g, it should be %d\n",
                                               qtot, qtotal_));
        }
    }
}

bool QgenAcm::sqeOnGpu(const ForceField        *pd,
                       const std::vector<Bond> &bonds,
                       const Topology          *top) const
{
    if (nonFixed_.empty())
    {
        return true;
    }
    // The GPU has Slater charges of the first row only, see slater1s.h;
    // those of row 0 are point charges, as in calcJ
    bool qgpu = (ChargeDistributionType_ == ChargeDistributionType::Gaussian ||
                 ChargeDistributionType_ == ChargeDistributionType::Point ||
                 (ChargeDistributionType_ == ChargeDistributionType::Slater &&
                  std::all_of(nonFixed_.begin(), nonFixed_.end(),
                              [this](int i) { return row_[i] <= 1; })));
    return (eQgen::OK == eQGEN_ &&
            pd->interactionPresent(InteractionType::BONDCORRECTIONS) &&
            pd->chargeGenerationAlgorithm() == ChargeGenerationAlgorithm::SQE && qgpu &&
            (bcc_.empty() || bcc_.size() == bonds.size()) &&
            // The GPU needs the fixed charges of the atoms as functions of the parameters
            sqeAssigned(pd, top, nullptr));
}

bool QgenAcm::sqeAssigned(const ForceField         *pd,
                          const Topology           *top,
                          std::vector<SqeAssigned> *assigned) const
{
    if (!perAtom_ || fixed_.empty())
    {
        return true;
    }
    if (nullptr == top || top->atoms().size() != natom_)
    {
        return false;
    }
    const auto &atoms = top->atoms();
    // As assignFixedCharges: the atom of each shell, and the site of each particle
    std::vector<int> owner(natom_, -1);
    for (size_t i = 0; i < natom_; i++)
    {
        for (auto shell : atoms[i].shells())
        {
            owner[shell] = i;
        }
    }
    struct Site
    {
        InteractionType      itype;
        const TopologyEntry *entry;
    };
    std::vector<Site> site(natom_, { InteractionType::VSITE1, nullptr });
    for (const auto &entry : top->entries())
    {
        if (!isVsite(entry.first))
        {
            continue;
        }
        for (const auto &vs : entry.second)
        {
            site[vs->atomIndices().back()] = { entry.first, vs.operator->() };
        }
    }
    std::vector<int> acmIndex(natom_, -1);
    for (size_t i = 0; i < nonFixed_.size(); i++)
    {
        acmIndex[nonFixed_[i]] = i;
    }
    // The particle that holds the charge of a particle, through its shells
    const auto holder = [&owner](int p)
                        {
                            for (int round = 0; round < 4 && owner[p] >= 0; round++)
                            {
                                p = owner[p];
                            }
                            return p;
                        };
    for (size_t k = 0; k < fixed_.size(); k++)
    {
        // The second charges are on their atoms
        size_t p0 = fixed_[k];
        int    p  = holder(p0 < natom_ ? p0 : parentVS_[p0 - natom_]);
        if (nullptr == site[p].entry)
        {
            if (acmIndex[p] >= 0 && assigned)
            {
                assigned->push_back({ static_cast<size_t>(acmIndex[p]), k, 1.0,
                                      { nullptr, nullptr, nullptr }, { 0, 0, 0 } });
            }
            // Otherwise an atom with a fixed charge keeps it
            continue;
        }
        std::vector<VsiteLinearWeight> weights;
        if (!vsiteLinearWeights(site[p].itype, site[p].entry->atomIndices(), &weights))
        {
            if (0 == charge_[k]->value() && Mutability::Fixed == charge_[k]->mutability())
            {
                // Nothing to assign, now or later
                continue;
            }
            return false;
        }
        // The force field parameters of this site
        const ForceFieldParameterMap  *ffparam = nullptr;
        std::vector<const char *>      names;
        if (assigned)
        {
            const auto &fs     = pd->findForcesConst(site[p].itype);
            const auto &params = fs.parametersConst();
            const auto  ffiter = params.find(site[p].entry->id());
            if (params.end() != ffiter)
            {
                ffparam = &ffiter->second;
            }
            names = potentialToParameterName(fs.potential());
        }
        for (const auto &lw : weights)
        {
            int t = holder(lw.particle);
            if (site[t].entry)
            {
                // A site constructed from sites
                return false;
            }
            if (acmIndex[t] < 0 || nullptr == assigned)
            {
                continue;
            }
            SqeAssigned sa = { static_cast<size_t>(acmIndex[t]), k, lw.constant,
                               { nullptr, nullptr, nullptr }, { 0, 0, 0 } };
            for (int m = 0; m < 3; m++)
            {
                if (lw.index[m] < 0)
                {
                    continue;
                }
                if (nullptr == ffparam || static_cast<size_t>(lw.index[m]) >= names.size())
                {
                    return false;
                }
                const auto pp = ffparam->find(names[lw.index[m]]);
                if (ffparam->end() == pp)
                {
                    return false;
                }
                sa.param[m]  = &pp->second;
                sa.factor[m] = lw.factor[m];
            }
            assigned->push_back(sa);
        }
    }
    return true;
}

void QgenAcm::sqeSources(SqeSources       *src,
                         size_t            nbonds,
                         const ForceField *pd,
                         const Topology   *top) const
{
    for (auto nfi : nonFixed_)
    {
        src->chi.push_back(&acm_id_[nfi]->find("chi")->second);
        src->eta.push_back(&acm_id_[nfi]->find("eta")->second);
        src->zeta.push_back(qdist_id_.empty() ? nullptr : qdist_id_[nfi]);
    }
    for (size_t b = 0; b < nbonds; b++)
    {
        bool bcc = bcc_.size() == nbonds;
        src->dchi.push_back(bcc ? &bcc_[b]->find("delta_chi")->second : nullptr);
        src->deta.push_back(bcc ? &bcc_[b]->find("delta_eta")->second : nullptr);
        src->dchiFactor.push_back(bcc ? dchi_factor_[b] : 0.0);
    }
    for (size_t i = 0; i < fixed_.size(); i++)
    {
        src->fixedCharges.push_back(charge_[i]);
    }
    if (!sqeAssigned(pd, top, &src->assigned))
    {
        GMX_THROW(gmx::InternalError("The fixed charges of the atoms are not functions of the force field parameters, check sqeOnGpu before sqeSources"));
    }
}

void QgenAcm::updateFixedCharges(std::vector<ActAtom> *atoms)
{
    updateParameters();
    for (auto i : fixed_)
    {
        if (static_cast<size_t>(i) < natom_)
        {
            (*atoms)[i].setCharge(q_[i]);
        }
    }
    for (size_t k = 0; k < parentVS_.size(); k++)
    {
        (*atoms)[parentVS_[k]].setChargeVS(q_[natom_+k], typeVS_[k]->zetaVS(), typeVS_[k]->rowVS());
    }
}

eQgen QgenAcm::generateCharges(MsgHandler                   *msg_handler,
                               const std::string            &molname,
                               const ForceField             *pd,
                               std::vector<ActAtom>         *atoms,
                               const std::vector<gmx::RVec> &x,
                               const std::vector<Bond>      &bonds,
                               const Topology               *top)
{
    if (nonFixed_.empty())
    {
        return eQgen::OK;
    }
    if (msg_handler)
    {
        msg_handler->msg(ACTStatus::Verbose,
                         gmx::formatString("Generating charges for %s using %s algorithm\n",
                                           molname.c_str(), 
                                           chargeGenerationAlgorithmName(pd->chargeGenerationAlgorithm()).c_str()));
    }
    if (eQgen::OK == eQGEN_)
    {
        updateParameters();
        updatePositions(msg_handler, x);
        if (perAtom_)
        {
            assignFixedCharges(*atoms, x, top);
        }
        calcJcc();
        if (pd->interactionPresent(InteractionType::BONDCORRECTIONS) &&
            pd->chargeGenerationAlgorithm() == ChargeGenerationAlgorithm::SQE)
        {
            solveSQE(msg_handler, bonds);
        }
        else
        {
            calcRhs(msg_handler, *atoms);
            solveEEM(msg_handler);
        }
        if (eQgen::OK == eQGEN_)
        {
            copyChargesToAtoms(atoms);
            dump(msg_handler, atoms);
        }
    }
    return eQGEN_;
}

} // namespace
