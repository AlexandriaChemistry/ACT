/*
 * This source file is part of the Alexandria Chemistry Toolkit.
 *
 * Copyright (C) 2024-2026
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
#include <cmath>
#include <cstdio>
#include <cstring>
#include <sstream>
#include <string>
#include <vector>

#include "act/basics/msg_handler.h"
#include "act/forces/forces_explicit_simd.h"
#include "act/forces/simd_information.h"
#include "act/utility/simpson.h"
#include "act/utility/timings.h"
#include "b2data.h"
#include "gromacs/fileio/oenv.h"
#include "gromacs/fileio/xvgr.h"
#include "gromacs/math/functions.h"
#include "gromacs/math/units.h"
#include "gromacs/math/vectypes.h"
#include "gromacs/utility/exceptions.h"
#include "gromacs/utility/gmxassert.h"
#include "gromacs/utility/stringutil.h"

namespace alexandria
{

B2Data::B2Data(int                        nbins,
               const std::vector<double> &temperatures,
               double                     eMin,
               bool                       derivatives) : derivatives_(derivatives), eMin_(eMin)
{
    nsum_         = derivatives ? static_cast<size_t>(nSumDerivatives) : static_cast<size_t>(nSum);
    temperatures_ = temperatures;
    nbins_        = nbins;
    size_t width  = explicitSimdWidth<double>();
    tstride_      = ((temperatures.size() + width - 1)/width)*width;
    sums_.resize(nbins_*tstride_*nsum_, 0.0);
    mayer_.resize(temperatures.size());
    for(auto T : temperatures)
    {
        beta_.push_back(T == 0 ? 0.0 : 1.0/(BOLTZ*T));
        allFinite_ = allFinite_ && T != 0;
    }
    g_.resize(temperatures.size());
    betaPadded_ = beta_;
    betaPadded_.resize(tstride_, 0.0);
    dist_.resize(nbins, -1);
    for(auto T : temperatures)
    {
        if (T == 0)
        {
            fprintf(stderr, "Please provide a finite temperature to compute second virial.\n");
        }
    }
}

void B2Data::dump(MsgHandler *msghandler)
{
    flush();
    if (msghandler)
    {
        std::ostringstream oss;
        for(size_t i = 0; i < nbins_; i++)
        {
            oss << " " << sum(i, 0, sumN);
        }
        msghandler->writeDebug(oss.str());
    }
}

template<typename Func>
void B2Data::forEachSum(Func func)
{
    flush();
    for(auto &x : sums_)
    {
        func(x);
    }
    func(nDimer_);
    func(nOverlap_);
}

void B2Data::aggregate(CommunicationRecord *cr)
{
    // All sums of all processes are added with a reduction on the master,
    // in parallel on the processes rather than by the master alone, which
    // took most of the time with many processes.
    std::vector<double> buf;
    forEachSum([&buf](double &x) { buf.push_back(x); });
    cr->sumd_master(static_cast<int>(buf.size()), buf.data());
    if (cr->isMaster())
    {
        size_t k = 0;
        forEachSum([&buf, &k](double &x) { x = buf[k++]; });
    }
}

void B2Data::add(B2Data *other)
{
    flush();
    other->flush();
    if (other->sums_.size() != sums_.size() || other->temperatures_ != temperatures_ ||
        other->derivatives_ != derivatives_)
    {
        GMX_THROW(gmx::InternalError("Adding second virial data for other distances or temperatures"));
    }
    for(size_t i = 0; i < sums_.size(); i++)
    {
        sums_[i] += other->sums_[i];
    }
    for(size_t i = 0; i < dist_.size(); i++)
    {
        if (other->dist_[i] >= 0)
        {
            dist_[i] = other->dist_[i];
        }
    }
    nDimer_   += other->nDimer_;
    nOverlap_ += other->nOverlap_;
}

void B2Data::setDistances(const std::vector<double> &dist)
{
    if (dist.size() != dist_.size())
    {
        GMX_THROW(gmx::InternalError(gmx::formatString("There are %zu distances for %zu bins", dist.size(), dist_.size()).c_str()));
    }
    dist_ = dist;
}

void B2Data::addData(size_t iTemp, size_t index, double dist,
                     double exp_U12, double exp_F0, double exp_F1,
                     const gmx::RVec exp_tau0, const gmx::RVec exp_tau1,
                     double weight)
{
    // After the orientations added before
    flush();
    if (iTemp >= temperatures_.size())
    {
        GMX_THROW(gmx::InternalError(gmx::formatString("iTemp = %zu, should be less than %zu", iTemp, temperatures_.size()).c_str()));
    }
    if (index >= nbins_)
    {
        GMX_THROW(gmx::InternalError(gmx::formatString("index = %zu, should be less than %zu", index, nbins_).c_str()));
    }
    dist_[index]               = dist;
    sum(index, iTemp, sumU12) += weight*exp_U12;
    sum(index, iTemp, sumF0)  += weight*exp_F0;
    sum(index, iTemp, sumF1)  += weight*exp_F1;
    for(int m = 0; m < DIM; m++)
    {
        sum(index, iTemp, sumT0+m) += weight*exp_tau0[m];
        sum(index, iTemp, sumT1+m) += weight*exp_tau1[m];
    }
    sum(index, iTemp, sumN)   += weight;
}

void B2Data::addOrientation(const std::vector<size_t>    &index,
                            const std::vector<double>    &dist,
                            const std::vector<double>    &energy,
                            const std::vector<double>     force2[2],
                            const std::vector<gmx::RVec>  torque[2],
                            const std::vector<double>    &weight,
                            const StructureDerivatives   *structure)
{
    size_t ndimer = index.size();
    if (dist.size() != ndimer || energy.size() != ndimer || weight.size() != ndimer ||
        force2[0].size() != ndimer || force2[1].size() != ndimer ||
        torque[0].size() != ndimer || torque[1].size() != ndimer ||
        (structure && (structure->efluct.size() != ndimer ||
                       (!structure->ubeta.empty() && structure->ubeta.size() != ndimer) ||
                       (!structure->phi2.empty() && structure->phi2.size() != ndimer) ||
                       structure->chi.size() != structure->phi2.size())))
    {
        GMX_THROW(gmx::InternalError("Inconsistent number of dimers"));
    }
    if (structure && !derivatives_)
    {
        GMX_THROW(gmx::InternalError("The derivatives of the structures need the sums of the derivatives"));
    }
    // Whether the dimers are in the order of their distances
    bool inOrder = true;
    for(size_t ii = 0; ii < ndimer; ii++)
    {
        if (index[ii] >= dist_.size())
        {
            GMX_THROW(gmx::InternalError(gmx::formatString("index = %zu, should be less than %zu", index[ii], dist_.size()).c_str()));
        }
        dist_[index[ii]] = dist[ii];
        inOrder          = inOrder && index[ii] == ii;
    }
    // Dimers with an energy below eMin_ are overlapping atoms
    for(size_t ii = 0; ii < ndimer; ii++)
    {
        if (energy[ii] < eMin_)
        {
            nOverlap_ += 1;
        }
    }
    nDimer_ += ndimer;
    if (!inOrder)
    {
        // Added at once, after the orientations before it
        flush();
        const Orientation one = { energy, weight, { force2[0], force2[1] }, { torque[0], torque[1] },
                                  structure ? *structure : StructureDerivatives() };
        addRange(one, index.data(), 0, ndimer);
        return;
    }
    // Kept until maxPending_ orientations are there, see flush
    if (pending_.size() <= npending_)
    {
        pending_.resize(npending_ + 1);
    }
    auto &o = pending_[npending_++];
    o.energy.assign(energy.begin(), energy.end());
    o.weight.assign(weight.begin(), weight.end());
    for(int kk = 0; kk < 2; kk++)
    {
        o.force2[kk].assign(force2[kk].begin(), force2[kk].end());
        o.torque[kk].assign(torque[kk].begin(), torque[kk].end());
    }
    if (structure)
    {
        o.structure = *structure;
    }
    else
    {
        o.structure.efluct.clear();
        o.structure.ubeta.clear();
        o.structure.phi2.clear();
        o.structure.chi.clear();
    }
    if (npending_ == maxPending_)
    {
        flush();
    }
}

void B2Data::addTerms(const Orientation &o,
                      size_t             ii,
                      double             w,
                      const double      *g,
                      double            *s,
                      size_t             stride,
                      size_t             nT)
{
    // Terms with a Boltzmann factor of zero add zero, the sums are
    // never negative zero, so adding zero does not change them.
    // The loops over the temperatures can be vectorized.
    double f0 = o.force2[0][ii];
    double f1 = o.force2[1][ii];
    for(size_t t = 0; t < nT; t++)
    {
        s[sumU12*stride + t] += w*(g[t]-1);
    }
    // Gray and Gubbins Eqn. 3.272
    for(size_t t = 0; t < nT; t++)
    {
        s[sumF0*stride + t] += w*(g[t] > 0 ? g[t]*f0 : 0.0);
    }
    for(size_t t = 0; t < nT; t++)
    {
        s[sumF1*stride + t] += w*(g[t] > 0 ? g[t]*f1 : 0.0);
    }
    // Gray and Gubbins Eqn. 3.282
    for(int kk = 0; kk < 2; kk++)
    {
        for(int m = 0; m < DIM; m++)
        {
            double  tau = o.torque[kk][ii][m];
            double *st  = s + ((kk == 0 ? sumT0 : sumT1) + m)*stride;
            for(size_t t = 0; t < nT; t++)
            {
                st[t] += w*(g[t] > 0 ? g[t]*tau*tau : 0.0);
            }
        }
    }
    for(size_t t = 0; t < nT; t++)
    {
        s[sumN*stride + t] += w;
    }
    if (!derivatives_)
    {
        return;
    }
    // The energy times the terms above and its square times them, for the
    // temperature derivatives: U g for the Mayer function, U g F^2 and
    // U g tau^2 for the others. With g zero they are zero.
    double u = o.energy[ii];
    for(int k = sumU12; k < sumN; k++)
    {
        double x = w;
        if (k == sumF0 || k == sumF1)
        {
            x *= o.force2[k - sumF0][ii];
        }
        else if (k >= sumT0)
        {
            int    kk  = (k >= sumT1) ? 1 : 0;
            double tau = o.torque[kk][ii][k - (kk == 0 ? sumT0 : sumT1)];
            x *= tau*tau;
        }
        double *s1 = s + (sumUg + k)*stride;
        double *s2 = s + (sumU2g + k)*stride;
        for(size_t t = 0; t < nT; t++)
        {
            double ug = g[t] > 0 ? u*g[t]*x : 0.0;
            s1[t] += ug;
            s2[t] += g[t] > 0 ? u*ug : 0.0;
        }
    }
    const auto &sd = o.structure;
    if (!sd.efluct.empty())
    {
        // The change of the distribution of the structures with the
        // temperature and of the energy of the structures with beta, see
        // StructureDerivatives. The sums above have u g and u^2 g, for
        // f' = -g Phi' and f'' = g (Phi'^2 - Phi'') the differences are
        // added. The first derivative sum has the opposite sign.
        double  e    = sd.efluct[ii];
        double  ub   = sd.ubeta.empty() ? 0.0 : sd.ubeta[ii];
        double  phi1 = u + ub;
        double *s1   = s + (sumUg + sumU12)*stride;
        for(size_t t = 0; t < nT; t++)
        {
            s1[t] += w*(e*(g[t] - 1) + (g[t] > 0 ? ub*g[t] : 0.0));
        }
        if (!sd.phi2.empty())
        {
            double  gterm = phi1*phi1 - u*u - sd.phi2[ii] + 2*phi1*e;
            double  chi   = sd.chi[ii];
            double *s2    = s + (sumU2g + sumU12)*stride;
            for(size_t t = 0; t < nT; t++)
            {
                s2[t] += w*((g[t] > 0 ? g[t]*gterm : 0.0) - (g[t] - 1)*chi);
            }
        }
    }
}

void B2Data::addRange(const Orientation &o,
                      const size_t      *index,
                      size_t             i0,
                      size_t             i1)
{
    size_t ntemp = 0;
    for(auto beta : beta_)
    {
        ntemp += (beta > 0) ? 1 : 0;
    }
    // The dimers in the outer loop, such that the sums of a distance, of
    // all temperatures, are contiguous. Each sum gets one term.
    size_t  nT       = beta_.size();
    double *g        = g_.data();
    bool    simd     = useExplicitSimd();
    size_t  nsimd    = 0;
    for(size_t ii = i0; ii < i1; ii++)
    {
        size_t  j       = index ? index[ii] : ii;
        double  w       = o.weight[ii];
        double  energy  = o.energy[ii];
        bool    overlap = energy < eMin_;
        if (simd)
        {
            // The weighted squared forces and torques, as the sums
            // sumF0 to sumT1+ZZ, which follow each other
            double wx[8] = { w*o.force2[0][ii], w*o.force2[1][ii] };
            bool   finite = std::isfinite(wx[0]) && std::isfinite(wx[1]);
            for(int kk = 0; kk < 2; kk++)
            {
                for(int m = 0; m < DIM; m++)
                {
                    double tau       = o.torque[kk][ii][m];
                    wx[2 + DIM*kk + m] = w*(tau*tau);
                    finite           = finite && std::isfinite(wx[2 + DIM*kk + m]);
                }
            }
            // Otherwise the terms at temperatures with a Boltzmann factor
            // of zero would not be zero
            if (finite && o.structure.efluct.empty() &&
                addB2TermsExplicitSimd(tstride_, betaPadded_.data(), energy, overlap, w, wx,
                                       &sum(j, 0, 0), tstride_, derivatives_))
            {
                nsimd += 1;
                continue;
            }
        }
        // The Boltzmann factors at all temperatures. Not vectorized, since
        // a vector exp is not faster here, but can differ from exp in the
        // last bit. Gray and Gubbins Eqn. 3.261
#if defined(__clang__)
#pragma clang loop vectorize(disable)
#endif
        for(size_t iTemp = 0; iTemp < nT; iTemp++)
        {
            double yb = energy*beta_[iTemp];
            g[iTemp]  = (!overlap && yb < 700) ? std::exp(-yb) : 0;
        }
        double *s = &sum(j, 0, 0);
        if (!allFinite_)
        {
            // Temperatures of zero are left out
            for(size_t iTemp = 0; iTemp < nT; iTemp++)
            {
                if (beta_[iTemp] != 0)
                {
                    addTerms(o, ii, w, g + iTemp, s + iTemp, tstride_, 1);
                }
            }
        }
        else
        {
            addTerms(o, ii, w, g, s, tstride_, nT);
        }
    }
    // Per dimer and temperature: the Boltzmann factor with the exponential
    // 31, the Mayer function 3, the forces 6, the torques 24 and the weight 1,
    // see Timings::addFlops. With explicit SIMD the forces and torques are
    // multiplied by the weight once per dimer, 14, and added with 2 per
    // temperature.
    // The derivatives add 4 per sum, 36 per dimer and temperature.
    double perTemp = derivatives_ ? 36.0 : 0.0;
    Timings::instance().addFlops((65.0 + perTemp)*(i1 - i0 - nsimd)*ntemp + nsimd*(14.0 + (51.0 + perTemp)*ntemp));
}

void B2Data::flush()
{
    if (npending_ == 0)
    {
        return;
    }
    // A block of distances of all pending orientations at all temperatures,
    // such that the sums of the block stay in the cache while the terms of
    // all orientations are added. Each sum gets the terms in the order of
    // the orientations, as without the blocks, such that the sums are the
    // same. Without the blocks, the sums of all distances and temperatures
    // are read and written for each orientation, which is limited by the
    // memory bandwidth.
    constexpr size_t block = 16;
    size_t nmax = 0;
    for(size_t b = 0; b < npending_; b++)
    {
        nmax = std::max(nmax, pending_[b].energy.size());
    }
    for(size_t i0 = 0; i0 < nmax; i0 += block)
    {
        for(size_t b = 0; b < npending_; b++)
        {
            const auto &o  = pending_[b];
            size_t      i1 = std::min(i0 + block, o.energy.size());
            if (i0 < i1)
            {
                addRange(o, nullptr, i0, i1);
            }
        }
    }
    npending_ = 0;
}

void B2Data::integrate(MsgHandler *msghandler,
                       int iTemp, double beta,
                       const std::vector<double>    &mass,
                       const std::vector<gmx::RVec> &inertia,
                       double *Bclass, double *BqmForce,
                       double *BqmTorque1, double *BqmTorque2)
{
    flush();
    // Constant for quantum corrections
    double    hbarfac  = beta*gmx::square(beta*PLANCK/(2*M_PI))/24;
    // Initiate arrays
    mayer_[iTemp].resize(nbins_, -1);
    std::vector<double> myBforce(nbins_, 0);
    std::vector<double> myBtorq[2];
    for(int kk = 0; kk < 2; kk++)
    {
        myBtorq[kk].resize(nbins_, 0);
    }
    for(size_t ii = 0; ii < nbins_; ii++)
    {
        double n = sum(ii, iTemp, sumN);
        if (n > 0)
        {
            double Unew = sum(ii, iTemp, sumU12)/n;
            mayer_[iTemp][ii] = Unew;
            for(int kk = 0; kk < 2; kk++)
            {
                // Weighted square force
                // We follow Eqn. 9 in Schenter, JCP 117 (2002) 6573
                myBforce[ii] += sum(ii, iTemp, sumF0+kk)/(mass[kk]*n);
                // Contributions from torque
                for(int m = 0; m < DIM; m++)
                {
                    if (inertia[kk][m] > 0)
                    {
                        myBtorq[kk][ii] += sum(ii, iTemp, (kk == 0 ? sumT0 : sumT1)+m)/(n*inertia[kk][m]);
                    }
                }
            }
        }
        else
        {
            if (msghandler)
            {
                msghandler->msg(ACTStatus::Error,
                                gmx::formatString("No data for point %zu (dist %g) to integrate Mayer function", ii, dist_[ii]));
            }
        }
    }
    *Bclass     = -0.5*simpsonIntegrate(msghandler, true, dist_, mayer_[iTemp]);
    // Below the shortest distance the Mayer function is -1, which gives
    // the volume of a sphere with that radius times one half
    double xmin = dist_.empty() ? 0.0 : dist_[0];
    *Bclass    += (2.0*M_PI/3.0)*xmin*xmin*xmin;
    *BqmForce   =  0.5*hbarfac*simpsonIntegrate(msghandler, true, dist_, myBforce);
    *BqmTorque1 = hbarfac*simpsonIntegrate(msghandler, true, dist_, myBtorq[0]);
    *BqmTorque2 = hbarfac*simpsonIntegrate(msghandler, true, dist_, myBtorq[1]);
}

void B2Data::integrateDerivatives(MsgHandler                   *msghandler,
                                  int                           iTemp,
                                  const std::vector<double>    &mass,
                                  const std::vector<gmx::RVec> &inertia,
                                  Terms                        *first,
                                  Terms                        *second)
{
    if (!derivatives_)
    {
        GMX_THROW(gmx::InternalError("The sums of the temperature derivatives of the second virial were not kept"));
    }
    flush();
    *first  = Terms();
    *second = Terms();
    double T    = temperatures_[iTemp];
    double beta = beta_[iTemp];
    if (beta <= 0)
    {
        return;
    }
    // The averages of the terms of integrate and their first and second
    // derivatives with respect to beta at each distance: d/dbeta of
    // <g X> is -<U g X>, the second derivative <U^2 g X>.
    const int   base[3] = { 0, sumUg, sumU2g };
    const double sign[3] = { 1, -1, 1 };
    std::vector<double> mayer[3], force[3], torque[2][3];
    for(int d = 0; d < 3; d++)
    {
        mayer[d].assign(nbins_, 0.0);
        force[d].assign(nbins_, 0.0);
        torque[0][d].assign(nbins_, 0.0);
        torque[1][d].assign(nbins_, 0.0);
    }
    for(size_t ii = 0; ii < nbins_; ii++)
    {
        double n = sum(ii, iTemp, sumN);
        if (n <= 0)
        {
            // Reported by integrate
            continue;
        }
        for(int d = 0; d < 3; d++)
        {
            double f = sign[d]/n;
            // The Mayer function g - 1, its derivatives are those of g
            mayer[d][ii] = f*sum(ii, iTemp, base[d] + sumU12);
            for(int kk = 0; kk < 2; kk++)
            {
                force[d][ii] += f*sum(ii, iTemp, base[d] + sumF0 + kk)/mass[kk];
                for(int m = 0; m < DIM; m++)
                {
                    if (inertia[kk][m] > 0)
                    {
                        torque[kk][d][ii] += f*sum(ii, iTemp, base[d] + (kk == 0 ? sumT0 : sumT1) + m)/inertia[kk][m];
                    }
                }
            }
        }
    }
    // The terms as functions of beta, as in integrate, and their derivatives.
    // The quantum corrections are c beta^3 times an average.
    double c       = gmx::square(PLANCK/(2*M_PI))/24;
    const double h[3]    = { c*beta*beta*beta, 3*c*beta*beta, 6*c*beta };
    Terms  dbeta[3];
    for(int d = 1; d < 3; d++)
    {
        dbeta[d].classical = -0.5*simpsonIntegrate(msghandler, true, dist_, mayer[d]);
    }
    double a[4][3];
    for(int d = 0; d < 3; d++)
    {
        a[0][d] = 0.5*simpsonIntegrate(msghandler, true, dist_, force[d]);
        a[1][d] = simpsonIntegrate(msghandler, true, dist_, torque[0][d]);
        a[2][d] = simpsonIntegrate(msghandler, true, dist_, torque[1][d]);
    }
    double *terms1[3] = { &dbeta[1].force, &dbeta[1].torque1, &dbeta[1].torque2 };
    double *terms2[3] = { &dbeta[2].force, &dbeta[2].torque1, &dbeta[2].torque2 };
    for(int q = 0; q < 3; q++)
    {
        *terms1[q] = h[1]*a[q][0] + h[0]*a[q][1];
        *terms2[q] = h[2]*a[q][0] + 2*h[1]*a[q][1] + h[0]*a[q][2];
    }
    // dbeta/dT = -beta/T, d^2beta/dT^2 = 2 beta/T^2
    double b1 = -beta/T;
    double b2 = 2*beta/(T*T);
    const auto convert = [b1, b2](double d1, double d2, double *t1, double *t2)
    {
        *t1 = b1*d1;
        *t2 = b1*b1*d2 + b2*d1;
    };
    convert(dbeta[1].classical, dbeta[2].classical, &first->classical, &second->classical);
    convert(dbeta[1].force, dbeta[2].force, &first->force, &second->force);
    convert(dbeta[1].torque1, dbeta[2].torque1, &first->torque1, &second->torque1);
    convert(dbeta[1].torque2, dbeta[2].torque2, &first->torque2, &second->torque2);
}

void plotPotentialOfMeanForce(const std::string                      &file,
                              gmx_output_env_t                       *oenv,
                              const std::vector<double>              &temperatures,
                              const std::vector<double>              &dist,
                              const std::vector<std::vector<double>> &mayer,
                              const std::vector<std::vector<double>> &mayerError)
{
    if (file.empty() || mayer.empty() || mayer.size() != temperatures.size())
    {
        return;
    }
    bool errors = mayerError.size() == mayer.size();
    FILE *fp = xvgropen(file.c_str(), "Potential of mean force", "r (nm)",
                        "W (kJ/mol)", oenv);
    std::vector<std::string> label;
    for(auto T : temperatures)
    {
        label.push_back(gmx::formatString("T = %g K", T));
        if (errors)
        {
            label.push_back(gmx::formatString("Standard error at %g K", T));
        }
    }
    xvgrLegend(fp, label, oenv);
    // The Mayer function is a sum of Boltzmann factors minus one, such
    // that one plus it is known to about 1e-16 only
    const double gmin = 1e-12;
    for(size_t i = 0; i < dist.size(); i++)
    {
        // Where the atoms overlap in nearly all dimers there is no value
        bool known = true;
        for(const auto &m : mayer)
        {
            known = known && i < m.size() && std::isfinite(m[i]) && 1 + m[i] > gmin;
        }
        if (!known)
        {
            continue;
        }
        fprintf(fp, "%10g", dist[i]);
        for(size_t j = 0; j < mayer.size(); j++)
        {
            double kT = BOLTZ*temperatures[j];
            double g  = 1 + mayer[j][i];
            fprintf(fp, "  %12g", -kT*std::log(g));
            if (errors)
            {
                fprintf(fp, "  %12g", i < mayerError[j].size() ? kT*mayerError[j][i]/g : 0.0);
            }
        }
        fprintf(fp, "\n");
    }
    xvgrclose(fp);
}

void B2Data::plotPmf(const std::string &file,
                     gmx_output_env_t  *oenv) const
{
    plotPotentialOfMeanForce(file, oenv, temperatures_, dist_, mayer_, {});
}

void B2Data::plotMayer(const char                *fmayer,
                       gmx_output_env_t          *oenv)
{
    if (!fmayer || strlen(fmayer) == 0)
    {
        return;
    }
    GMX_RELEASE_ASSERT(mayer_.size() == temperatures_.size(), "Mismatch between Mayer and temperatures");
    FILE *fp = xvgropen(fmayer, "Mayer function", "r (nm)",
                        "< exp[-U12/kBT]-1 >", oenv);
    std::vector<std::string> label;
    for(auto T : temperatures_)
    {
        if (T != 0)
        {
            label.push_back(gmx::formatString("T = %g K", T));
        }
    }
    xvgrLegend(fp, label, oenv);
    for(size_t i = 0; i < mayer_[0].size(); i++)
    {
        fprintf(fp, "%10g", dist_[i]);
        for(size_t j = 0; j < mayer_.size(); j++)
        {
            fprintf(fp, "  %10g", mayer_[j][i]);
        }
        fprintf(fp, "\n");
    }
    xvgrclose(fp);
}

} // namespace

