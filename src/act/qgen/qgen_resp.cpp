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

#include <atomic>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <string>
#include <vector>

#include "act/basics/chargemodel.h"
#include "act/basics/msg_handler.h"
#include "act/basics/mutability.h"
#include "act/coulombintegrals/gaussian_integrals.h"
#include "act/coulombintegrals/slater_integrals.h"
#include "act/forcefield/forcefield.h"
#include "act/forcefield/particletype.h"
#include "act/statistics/statistics.h"
#include "act/topology/actatom.h"
#include "act/utility/regression.h"
#include "act/utility/timings.h"
#include "act/utility/units.h"
#include "gromacs/fileio/xvgr.h"
#include "gromacs/math/functions.h"
#include "gromacs/math/units.h"
#include "gromacs/math/vec.h"
#include "gromacs/math/vectypes.h"
#include "gromacs/utility/fatalerror.h"
#include "gromacs/utility/gmxassert.h"
#include "gromacs/utility/stringutil.h"
#include "qgen_resp.h"

namespace alexandria
{

void QgenResp::updateAtomCoords(const std::vector<gmx::RVec> &x)
{
    x_.resize(nAtom_);
    for (size_t i = 0; i < nAtom_; i++)
    {
        x_[i] = x[i];
    }
}

void QgenResp::updateAtomCharges(MsgHandler                 *msghandler,
                                 const std::vector<ActAtom> &atoms)
{
    if (nAtom_ != atoms.size())
    {
        msghandler->fatal(gmx::formatString("Inconsistency between number of resp atoms %zu and topology atoms %lu", nAtom_, atoms.size()));
    }
    qshell_  = 0;
    for (size_t i = 0; i < nAtom_; i++)
    {
        q_[i] = atoms[i].charge();
        if (!mutable_[i])
        {
            q_[i]    = charge_[i]->value();
            qshell_ += q_[i];
        }
        // The second charges are fixed
        qVS_[i]  = atoms[i].chargeVS();
        qshell_ += qVS_[i];
    }
}

void QgenResp::setAtomInfo(MsgHandler                   *msg_handler,
                           const std::vector<ActAtom>   &atoms,
                           const alexandria::ForceField *pd,
                           const int                     qtotal)
{
    if (nAtom_ != 0)
    {
        msg_handler->msg(ACTStatus::Warning,
                         "setAtomInfo called more than once. Ignoring second time.");
        return;
    }
    GMX_RELEASE_ASSERT(nAtom_ == 0 || (nAtom_ == atoms.size()),
                       gmx::formatString("Changing the number of atoms from %lu to %lu", nAtom_, atoms.size()).c_str());
    nAtom_   = atoms.size();
    qtot_    = qtotal;
    qshell_  = 0;
    bool haveZeta = pd->chargeDistribution() != ChargeDistributionType::Point;
    nFixed_ = 0;
    for (size_t i = 0; i < atoms.size(); i++)
    {
        auto atype = pd->findParticleType(atoms[i].ffType());
        const auto &qparm = atype->parameterConst("charge");
        q_.push_back(qparm.value());
        charge_.push_back(&qparm);
        atomnumber_.push_back(atoms[i].atomicNumber());
        row_.push_back(atype->row());
        if (haveZeta)
        {
            zeta_.push_back(atype->hasParameter(zetaName) ? atype->parameterConst(zetaName).value() : 0.0);
        }
        else
        {
            zeta_.push_back(0.0);
        }
        
        mutable_.push_back(qparm.mutability() == Mutability::ACM);
        if (qparm.mutability() != Mutability::ACM)
        {
            nFixed_++;
            qshell_ += q_[i];
        }
        // A second charge at the position of the atom, as a virtual site
        // on top of it would be, see ForceField::convertVsite1
        qVS_.push_back(atoms[i].chargeVS());
        zetaVS_.push_back(haveZeta ? atoms[i].zetaVS() : 0.0);
        rowVS_.push_back(atoms[i].rowVS());
        qshell_ += qVS_.back();
    }
}

void QgenResp::summary(MsgHandler *msg_handler)
{
    if (msg_handler)
    {
        msg_handler->msg(ACTStatus::Info,
                         gmx::formatString("There are %zu ESP value and %zu atoms for (R)ESP fitting if requested.", nEsp(), nAtom_));
        std::string msg;
        for (size_t i = 0; (i < nAtom_); i++)
        {
            msg += gmx::formatString(" %zu", symmetricAtoms_[i]);
        }
        msg_handler->msg(ACTStatus::Info, msg);
    }
}

void QgenResp::setAtomSymmetry(const std::vector<int> &symmetricAtoms)
{
    std::string msg = gmx::formatString("Please pass me a correct symmetric atoms vector. There are %zu symmetricAtoms and %zu RespAtoms",
                                        symmetricAtoms.size(),
                                        nAtom_);
    GMX_RELEASE_ASSERT(symmetricAtoms.empty() ||
                       symmetricAtoms.size() == nAtom_,
                       msg.c_str());

    if (symmetricAtoms.empty())
    {
        for (size_t i = 0; i < nAtom_; i++)
        {
            symmetricAtoms_.push_back(i);
        }
    }
    else
    {
        for(auto s : symmetricAtoms)
        {
            symmetricAtoms_.push_back(s);
        }
    }
    uniqueQ_ = 0;
    fitQ_    = 0;
    for (size_t i = 0; i < nAtom_; i++)
    {
        if (mutable_[i])
        {
            fitQ_ += 1;
            if (i - symmetricAtoms_[i] == 0)
            {
                uniqueQ_ += 1;
            }
        }
    }
}

void QgenResp::writeHisto(const std::string      &fn,
                          const std::string      &title,
                          const gmx_output_env_t *oenv)
{
    FILE       *fp;
    gmx_stats   gs;
    std::vector<double> x, y;
    int         nbin = 100;

    if (fn.empty())
    {
        return;
    }
    for (size_t i = 0; (i < nEsp()); i++)
    {
        gs.add_point(i, convertFromGromacs(ep_[i].vCalc(), "Hartree/e"), 0, 0);
    }

    gs.make_histogram(0, &nbin, eHisto::Y, true, &x, &y);

    fp = xvgropen(fn.c_str(), title.c_str(), "Pot (1/a.u.)", "()", oenv);
    for (int i = 0; (i < nbin); i++)
    {
        fprintf(fp, "%10g  %10g\n", x[i], y[i]);
    }
    xvgrclose(fp);
}

void QgenResp::copyGrid(const QgenResp &src)
{
    int m;

    for (m = 0; (m < DIM); m++)
    {
        origin_[m] = src.origin_[m];
        space_[m]  = src.space_[m];
        nxyz_[m]   = src.nxyz_[m];
    }
    int nesp = src.nEsp();
    ep_.clear();
    for (m = 0; (m < nesp); m++)
    {
        ep_.push_back(src.ep_[m]);
    }
}

void QgenResp::addEspPoint(double x, double y,
                           double z, double V)
{
    const gmx::RVec rv(x, y, z);
    ep_.emplace_back(rv, V);
}

void QgenResp::regularizeCharges(MsgHandler *msg_handler)
{
    double qtot   = 0;
    for (size_t ii = 0; ii < nAtom_; ii++)
    {
        if (mutable_[ii])
        {
            qtot += q_[ii];
        }
    }
    double dq = (qtot_ - (qtot + qshell_))/(nAtom_-nFixed_);
    // If the algorithm works well, dq should be negligable.
    if (msg_handler && fabs(dq) > 0.01)
    {
        msg_handler->msg(ACTStatus::Warning,
                         gmx::formatString("Found qtot %g, should be %d. Subtracting %g from each atom.", qtot+qshell_, qtot_, dq));
    }
    for (size_t ii = 0; ii < nAtom_; ii++)
    {
        if (mutable_[ii])
        {
            q_[ii] += dq;
        }
    }
}

void QgenResp::calcStatistics(MsgHandler *msg_handler)
{
    double pot2 = 0, sum2 = 0, ip = 0, calc2 = 0;
    mae_ = 0;
    mse_ = 0;
    for (size_t i = 0; (i < nEsp()); i++)
    {
        double vesp  = ep_[i].v();
        double vcalc = ep_[i].vCalc();
        double diff  = vesp - vcalc;
        if (msg_handler && msg_handler->debug() && (i < 4*nAtom_))
        {
            msg_handler->writeDebug(gmx::formatString("ESP %zu QM: %g FIT: %g DIFF: %g\n",
                                                      i, ep_[i].v(), ep_[i].vCalc(), diff));
        }
        mae_  += std::fabs(diff);
        mse_  += diff;
        sum2  += gmx::square(diff);
        pot2  += gmx::square(vesp);
        ip    += vesp*vcalc;
        calc2 += gmx::square(vcalc);
    }
    if (nEsp() > 0)
    {
        mae_ /= nEsp();
        mse_ /= nEsp();
    }
    if (nEsp() > 0)
    {
        rms_     = convertFromGromacs(sqrt(sum2/nEsp()), "Hartree/e");
    }
    else
    {
        rms_     = 0;
    }
    rrms_     = sqrt(sum2/pot2);
    double denom = std::sqrt(pot2*calc2);
    if (denom > 0)
    {
        cosangle_ = ip/denom;
    }
    else
    {
        cosangle_ = 0.0;
    }
}

double QgenResp::getStatistics(MsgHandler *msg_handler,
                               double     *rrms,
                               double     *cosangle,
                               double     *mae,
                               double     *mse)
{
    calcStatistics(msg_handler);
    *rrms     = rrms_;
    *cosangle = cosangle_;
    *mse      = mse_;
    *mae      = mae_;
    return rms_;
}

/*! \brief Compute electrostatic potential
 * due to an atom at a grid point
 * \param[in] chargeType The charge distribution type
 * \param[in] espx       The position of the grid point
 * \param[in] rax        The position of the atom
 * \param[in] zeta       The distribution width of the charge
 * \param[in] row        Row in the periodic table (Slaters only)
 */
static double calcJ(MsgHandler            *msg_handler,
                    ChargeDistributionType chargeType,
                    const rvec             espx,
                    const rvec             rax,
                    double                 zeta,
                    int                    row)
{
    rvec   dx;
    double r    = 0;
    double eTot = 0;

    rvec_sub(espx, rax, dx);
    r = norm(dx);
    if (zeta <= 0)
    {
        chargeType = ChargeDistributionType::Point;
    }
    if (chargeType == ChargeDistributionType::Point && r == 0)
    {
        gmx_fatal(FARGS, "Zero distance between the atom and the grid. Zeta = %g", zeta);
    }
    if (ChargeDistributionType::Gaussian == chargeType)
    {
        eTot = Nuclear_GG(r, zeta);
    }
    else if (ChargeDistributionType::Slater == chargeType)
    {
        eTot = Nuclear_SS(r, row, zeta);
    }
    else
    {
        if (r == 0)
        {
            msg_handler->fatal(gmx::formatString("r = 0 when computing Coulomb potential in %s, %d.", __FILE__, __LINE__));
        }
        eTot = (1.0/r);
    }
    return ONE_4PI_EPS0*eTot;
}

/*! \brief Floating point operations of calcJ, see Timings::addFlops
 * The distance 13 with its square root and the potential of a point
 * charge 6 with its division, or of a Gaussian one 97 with the error
 * function. Slater distributions are not counted.
 * \param[in] chargeType The charge distribution type
 * \param[in] zeta       The distribution width of the charge
 */
static double calcJFlops(ChargeDistributionType chargeType, double zeta)
{
    if (zeta <= 0 || ChargeDistributionType::Point == chargeType)
    {
        return 19;
    }
    return ChargeDistributionType::Gaussian == chargeType ? 110 : 0;
}

namespace
{

//! Bytes of all EspKernelTables of this process
std::atomic<size_t> espKernelBytes { 0 };

//! The limit of the bytes of all EspKernelTables of this process
size_t espKernelLimit()
{
    static const size_t limit = []()
    {
        const char *env = std::getenv("ACT_ESP_KERNEL_MB");
        double      mb  = env ? std::strtod(env, nullptr) : 256.0;
        return mb > 0 ? static_cast<size_t>(mb*1024*1024) : static_cast<size_t>(0);
    }();
    return limit;
}

} // namespace

void EspKernelTable::clear()
{
    espKernelBytes -= bytes_;
    bytes_  = 0;
    ncolumn = 0;
    std::vector<double>().swap(values);
    columnVS.clear();
    x.clear();
    zeta.clear();
    zetaVS.clear();
    row.clear();
    rowVS.clear();
}

bool EspKernelTable::reserve(size_t npoint, size_t ncol)
{
    const size_t need = npoint*ncol*sizeof(double);
    if (need != bytes_)
    {
        clear();
        if (espKernelBytes.fetch_add(need) + need > espKernelLimit())
        {
            espKernelBytes -= need;
            return false;
        }
        bytes_ = need;
    }
    values.resize(npoint*ncol);
    ncolumn = ncol;
    return true;
}

bool QgenResp::updateKernel(MsgHandler *msg_handler, double *flops)
{
    *flops = 0;
    // The layout: one column per atom and one per second charge
    bool layout = (!kernel_.values.empty() && kernel_.type == ChargeDistributionType_ &&
                   kernel_.x.size() == nAtom_ && kernel_.values.size() == nEsp()*kernel_.ncolumn);
    for (size_t j = 0; layout && j < nAtom_; j++)
    {
        layout = (qVS_[j] == 0 || kernel_.columnVS[j] >= 0);
    }
    if (!layout)
    {
        std::vector<int> columnVS(nAtom_, -1);
        size_t           ncol = nAtom_;
        for (size_t j = 0; j < nAtom_; j++)
        {
            if (qVS_[j] != 0)
            {
                columnVS[j] = static_cast<int>(ncol++);
            }
        }
        if (!kernel_.reserve(nEsp(), ncol))
        {
            return false;
        }
        kernel_.columnVS = std::move(columnVS);
        kernel_.type     = ChargeDistributionType_;
    }
    // The columns to compute: the atom, and whether it is its second charge
    std::vector<std::pair<size_t, bool>> todo;
    for (size_t j = 0; j < nAtom_; j++)
    {
        bool sameX = layout;
        for (int m = 0; sameX && m < DIM; m++)
        {
            sameX = (kernel_.x[j][m] == x_[j][m]);
        }
        if (!sameX || kernel_.zeta[j] != zeta_[j] || kernel_.row[j] != row_[j])
        {
            todo.emplace_back(j, false);
            *flops += calcJFlops(ChargeDistributionType_, zeta_[j]);
        }
        // Also if the second charge is zero now, since x is that of both
        if (kernel_.columnVS[j] >= 0 &&
            (!sameX || kernel_.zetaVS[j] != zetaVS_[j] || kernel_.rowVS[j] != rowVS_[j]))
        {
            todo.emplace_back(j, true);
            *flops += calcJFlops(ChargeDistributionType_, zetaVS_[j]);
        }
    }
    *flops *= nEsp();
    if (todo.empty())
    {
        return true;
    }
    const size_t ncol = kernel_.ncolumn;
    for (size_t i = 0; i < nEsp(); i++)
    {
        const auto espx = ep_[i].esp();
        double    *k    = kernel_.values.data() + i*ncol;
        for (const auto &t : todo)
        {
            const size_t j = t.first;
            if (t.second)
            {
                k[kernel_.columnVS[j]] = calcJ(msg_handler, ChargeDistributionType_, espx,
                                               x_[j], zetaVS_[j], rowVS_[j]);
            }
            else
            {
                k[j] = calcJ(msg_handler, ChargeDistributionType_, espx, x_[j], zeta_[j], row_[j]);
            }
        }
    }
    kernel_.x      = x_;
    kernel_.zeta   = zeta_;
    kernel_.zetaVS = zetaVS_;
    kernel_.row    = row_;
    kernel_.rowVS  = rowVS_;
    return true;
}

void QgenResp::calcPot(MsgHandler *msg_handler,
                       double      epsilonr,
                       bool        keepKernel)
{
    // With the potentials of unit charges, of which only those that
    // changed are computed, only the charges are multiplied with them
    double kernelFlops = 0;
    bool   useKernel   = keepKernel && updateKernel(msg_handler, &kernelFlops);
    // The operations for one ESP point
    double flops = 0;
    for (size_t j = 0; j < nAtom_; j++)
    {
        flops += (useKernel ? 0 : calcJFlops(ChargeDistributionType_, zeta_[j])) + 4;
        if (qVS_[j] != 0)
        {
            flops += (useKernel ? 0 : calcJFlops(ChargeDistributionType_, zetaVS_[j])) + 4;
        }
    }
    Timings::instance().addFlops(flops*nEsp() + kernelFlops);
    double scale_factor = 1.0/epsilonr;
    
    // Loop over ESP points
    for (size_t i = 0; i < nEsp(); i++)
    {
        double vv    = 0;
        double qtot  = 0;
        auto   espx  = ep_[i].esp();
        
        if (useKernel)
        {
            // The same operations as below, with the potentials of the table
            const double *k = kernel_.values.data() + i*kernel_.ncolumn;
            for (size_t j = 0; j < nAtom_; j++)
            {
                qtot += q_[j];
                vv += (scale_factor*q_[j]*k[j]);
                if (qVS_[j] != 0)
                {
                    qtot += qVS_[j];
                    vv   += scale_factor*qVS_[j]*k[kernel_.columnVS[j]];
                }
            }
        }
        else
        {
            // Loop over RESP atoms
            for (size_t j = 0; j < nAtom_; j++)
            {
                auto epot = calcJ(msg_handler, ChargeDistributionType_, espx, x_[j], zeta_[j],
                                  row_[j]);
                qtot += q_[j];
                vv += (scale_factor*q_[j]*epot);
                if (qVS_[j] != 0)
                {
                    qtot += qVS_[j];
                    vv   += scale_factor*qVS_[j]*calcJ(msg_handler, ChargeDistributionType_, espx,
                                                       x_[j], zetaVS_[j], rowVS_[j]);
                }
            }
        }
        if (msg_handler && msg_handler->debug())
        {
            msg_handler->writeDebug(gmx::formatString("CalcESP[%lu]: vv = %8.5f qtot = %g Vqm = %8.5f\n",
                                                      i, vv, qtot, ep_[i].v()));
        }
        ep_[i].setVCalc(vv);
    }
}

void QgenResp::optimizeCharges(MsgHandler *msg_handler,
                               double      epsilonr)
{
    /*
       Increase number of rows for the symmetric atoms. E.g.
       if we know that atoms 2, 3 and 4 have the same charge we
       add two equation q2 - q3 = 0 and q2 - q4 = 0.
       One extra row is needed to reproduce the total charge.
     */
    int                   nrow     = nEsp() + 1 + fitQ_ - uniqueQ_;
    int                   factor   = nEsp()*50;
    int                   ncolumn  = fitQ_;
    if (ncolumn == 0)
    {
        msg_handler->msg(ACTStatus::Warning, "No charges to fit with RESP. Check your input.");
        return;
    }
    MatrixWrapper         lhs(ncolumn, nrow);
    std::vector<double>   rhs;
    // The potential of a charge is divided by the relative dielectric
    // constant, as in calcPot.
    double                scale_factor = 1.0/epsilonr;

    if (nEsp() < fitQ_)
    {
        msg_handler->fatal(gmx::formatString("Only %zu ESP points for %zu atoms. Cannot generate charges.", nEsp(), nAtom_));
    }
    
    // The operations of the matrix for one ESP point, those of solving it
    // are not counted, see Timings::addFlops
    double flops = 0;
    for (size_t ii = 0; ii < nAtom_; ii++)
    {
        flops += calcJFlops(ChargeDistributionType_, zeta_[ii]) + 2;
        if (qVS_[ii] != 0)
        {
            flops += calcJFlops(ChargeDistributionType_, zetaVS_[ii]) + 3;
        }
    }
    Timings::instance().addFlops(flops*nEsp());
    // Algorithm as described in Ghahremanpour et al., JCTC 14 (2018)
    // pp. 5553-5566.
    for (size_t j = 0; j < nEsp(); j++)
    {
        // Initialize the right  hand side with the QM potential
        rhs.push_back(ep_[j].v());
        // Get grid point coordinates
        auto espx  = ep_[j].esp();
        size_t i = 0;
        for (size_t ii = 0; ii < nAtom_; ii++)
        {
            // Compute potential due to this partice at grid
            // position j
            auto pot = scale_factor*calcJ(msg_handler, ChargeDistributionType_, espx, x_[ii],
                                          zeta_[ii], row_[ii]);
            // If this is a mutable atom
            //! \todo check with symmetric charges and virtual sites
            if (mutable_[ii])
            {
                GMX_RELEASE_ASSERT(i < fitQ_, "trying to change wrong atom");
                lhs.set(i, j, lhs.get(i, j) + pot);
                i++;
            }
            else
            {
                // Typically for a shell, reduce right hand side by the
                // product of the calcJ function and the charge on  the
                // shell. Note that this is not written explicitly in the
                // JCTC paper (the charge is not mentioned).
                rhs[j] -= pot*q_[ii];
            }
            // The second charges are fixed as well
            if (qVS_[ii] != 0)
            {
                rhs[j] -= scale_factor*qVS_[ii]*calcJ(msg_handler, ChargeDistributionType_, espx,
                                                      x_[ii], zetaVS_[ii], rowVS_[ii]);
            }
        }
    }
    // Now fix the total charge
    size_t i = 0;
    for (size_t ii = 0; ii < nAtom_; ii++)
    {
        if (mutable_[ii])
        {
            lhs.set(i, nEsp(), factor);
            i++;
        }
    }
    rhs.push_back(factor * (qtot_ - qshell_)); // Add the total charge
    
    if (msg_handler && msg_handler->debug())
    {
        for (size_t j = 0; j < 4*nAtom_; j++)
        {
            auto espx = ep_[j].esp();
            msg_handler->writeDebug(gmx::formatString("ESP[%zu] espx = %g espy = %g espz = %g V= %g  rhs=%g\n",
                                                      j, espx[XX], espx[YY], espx[ZZ], ep_[j].v(), rhs[j]));
        }
    }

    // Add the equations to ascertain symmetric charges
    // We store the index of the mutable cores in ii1.
    std::map<int, int> ii1;
    int                i1   = 0;
    for (size_t i = 0; i < nAtom_; i++)
    {
        if (mutable_[i])
        {
            ii1.insert({i, i1});
            i1++;
        }
    }
    size_t j1 = rhs.size();
    for (size_t i = 0; i < nAtom_; i++)
    {
        if (symmetricAtoms_[i] < i)
        {
            lhs.set(ii1[i], j1, factor);
            lhs.set(ii1[symmetricAtoms_[i]], j1, -factor);
            rhs.push_back(0);
            j1++;
        }

    }
    GMX_RELEASE_ASSERT(j1 == rhs.size(), "Inconsistency adding equations for symmetric charges");
    GMX_RELEASE_ASSERT(j1 - nrow == 0, gmx::formatString("Something fishy adding equations for symmetric charges. j1 = %zu, nrow = %d", j1, nrow).c_str());
    if (msg_handler && msg_handler->debug())
    {
        msg_handler->writeDebug(gmx::formatString("ncolumn = %d nrow = %d point = %zu nfixed = %zu nUnique = %d\n",
                                                  ncolumn, nrow, nEsp(), fitQ_, uniqueQ_));
        for (int i = 0; i < nrow; i++)
        {
            std::string msg = gmx::formatString("ROW: %d", i);
            for (int j = 0; j < ncolumn; j++)
            {
                msg += gmx::formatString("  %8g", lhs.get(j, i));
            }
            msg += gmx::formatString("  RHS: %8g\n", rhs[i]);
            msg_handler->writeDebug(msg);
        }
        msg_handler->writeDebug(gmx::formatString("QCore in the r.h.s:%2g\n", rhs[nrow-1]));
        msg_handler->writeDebug(gmx::formatString("Qtot:%2d\n",   qtot_));
        msg_handler->writeDebug(gmx::formatString("QShell:%g\n", qshell_));
    }
    // Fit the charge
    std::vector<double> q;
    q.resize(ncolumn, -123.0);
    const int info = lhs.solve(rhs, &q);
    if (info != 0 && msg_handler)
    {
        // The charges are those of smallest norm that fit the potential
        // then, or zero if there are numbers that are not finite.
        msg_handler->msg(ACTStatus::Warning,
                         gmx::formatString("The electrostatic potential on %zu points does not determine %d of the %d charges to fit, or it contains numbers that are not finite.",
                                           nEsp(), info, ncolumn));
    }
    if (msg_handler && msg_handler->debug())
    {
        msg_handler->writeDebug("Fitted Charges from optimizeCharges:\n");
    }
    i = 0;
    for (size_t ii = 0; ii < nAtom_; ii++)
    {
        if (mutable_[ii])
        {
            q_[ii] = q[i];
            if (msg_handler && msg_handler->debug())
            {
                msg_handler->writeDebug(gmx::formatString("q[%zu] = %0.3f\n", i, q_[ii]));
            }
            i++;
        }
    }
    regularizeCharges(msg_handler);
}

void QgenResp::updateZeta(const std::vector<ActAtom> &atoms,
                          const ForceField              *pd)
{
    for (size_t i = 0; i < nAtom_; i++)
    {
        auto atype = pd->findParticleType(atoms[i].ffType());
        zeta_[i]   = atype->hasParameter(zetaName) ? atype->parameterConst(zetaName).value() : 0.0;
        zetaVS_[i] = atoms[i].zetaVS();
    }
}

} // namespace
