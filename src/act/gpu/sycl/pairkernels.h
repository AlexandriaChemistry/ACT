/*
 * This source file is part of the Alexandria Chemistry Toolkit.
 *
 * Copyright (C) 2026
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
 * Pair potentials for the GPU kernels, as the explicit SIMD routines in
 * forces_explicit_simd.cpp compute them, in single precision. Each
 * computes the energy terms and the scalar force divided by the distance,
 * which is added to the force on the first particle times the distance
 * vector from the second to the first, and subtracted from the other.
 * \author David van der Spoel <david.vanderspoel@icm.uu.se>
 */
#ifndef ACT_GPU_SYCL_PAIRKERNELS_H
#define ACT_GPU_SYCL_PAIRKERNELS_H

#include <sycl/sycl.hpp>

#include "act/forces/ttdamping.h"
#include "gpu.h"
#include "slater1s.h"

namespace alexandria
{

namespace gpu
{

//! The unit of the coordinates in nm, 2^-56, see coordinate.h
constexpr double coordinateUnitNm = 1.0/72057594037927936.0;

//! The number of units of the coordinates in a nm, 2^56
constexpr double coordinateScaleNm = 72057594037927936.0;

//! 1/sqrt(pi)
constexpr float invSqrtPi = 0.564189583547756287f;

//! The mathematical functions of SYCL, for the functions of combinationkernels.h and slater1s.h
struct SyclMath
{
    //! \return the square root of x
    static double sqrt(double x) { return sycl::sqrt(x); }
    //! \return x to the power y
    static double pow(double x, double y) { return sycl::pow(x, y); }
    //! \return the absolute value of x
    static double abs(double x) { return sycl::fabs(x); }
    //! \return the exponential function of x
    static float exp(float x) { return sycl::exp(x); }
    //! \return the exponential function of x
    static double exp(double x) { return sycl::exp(x); }
    //! \return the natural logarithm of x
    static double log(double x) { return sycl::log(x); }
    //! \return the natural logarithm of 1 + x, precise for a small x
    static double log1p(double x) { return sycl::log1p(x); }
    //! \return the hyperbolic sine of x
    static double sinh(double x) { return sycl::sinh(x); }
};

/*! \brief Scalar force divided by r of two Gaussian charges, without charges
 * As gaussianForceOverR in forces_simd.cpp in single precision: below
 * x^2 = 0.16 the series is more accurate than the difference of the terms.
 * \param[in] zeta Width of the combined distribution
 * \param[in] rinv Inverse distance
 * \param[in] x    zeta times the distance
 * \param[in] erfx The error function of x
 * \return the scalar force divided by r
 */
inline float gaussianForceOverR(float zeta, float rinv, float x, float erfx)
{
    float x2 = x*x;
    if (x2 < 0.16f)
    {
        return zeta*zeta*zeta*2*invSqrtPi*
            (2.0f/3.0f + x2*(-2.0f/5.0f + x2*(1.0f/7.0f + x2*(-1.0f/27.0f + x2*(1.0f/132.0f)))));
    }
    return (erfx*rinv - 2*invSqrtPi*zeta*sycl::exp(-x2))*rinv*rinv;
}

/*! \brief Energy and scalar force divided by r of one term of a Coulomb interaction
 * As Coulomb::compute in forces_explicit_simd.cpp: particles on top of each
 * other only have an energy with Gaussian charges, and no force.
 * \param[in]  qq    The charge product
 * \param[in]  zeta  The combined width, zero for point charges
 * \param[in]  rsq   The distance squared
 * \param[in]  rinv  The inverse distance, not used if rsq is zero
 * \param[out] fscal The scalar force divided by r, added to
 * \return the energy
 */
inline float coulombTerm(float qq, float zeta, float rsq, float rinv, float *fscal)
{
    if (zeta == 0)
    {
        if (rsq > 0)
        {
            *fscal += qq*rinv*rinv*rinv;
            return qq*rinv;
        }
        return 0;
    }
    if (rsq > 0)
    {
        float rz   = zeta*rsq*rinv;
        float erfz = sycl::erf(rz);
        *fscal    += qq*gaussianForceOverR(zeta, rinv, rz, erfz);
        return qq*erfz*rinv;
    }
    return qq*2*zeta*invSqrtPi;
}

/*! \brief Tang-Toennies damped dispersion
 * As ttDispersion in forces_explicit_simd.cpp in single precision. The
 * polynomial of the terms beyond ttTerms, see ttTailCoefficients, is
 * evaluated in nested form, without a table in the kernel.
 * \param[in]    bDisp Exponent of the damping
 * \param[in]    ctt   C6, C8 and C10
 * \param[in]    r     The distance
 * \param[in]    rinv  The inverse distance
 * \param[inout] fscal The scalar force divided by the distance, added to
 * \return the dispersion energy
 */
inline float ttDispersion(float bDisp, const float *ctt, float r, float rinv, float *fscal)
{
    float rinv2  = rinv*rinv;
    float bDispr = bDisp*r;
    float ebr    = sycl::exp(-bDispr);
    float rinvn  = rinv2*rinv2*rinv2;
    float edisp  = 0;
    float fdisp  = 0;
    // The damping function for C_2m is f_2m = 1 - exp(-br) sum_k=0^2m (br)^k/k!
    // The sum is accumulated in fk, with terms[k] holding (br)^k/k!
    float terms[ttTerms+1];
    terms[0] = 1;
    for (int k = 0; k < ttTerms; k++)
    {
        terms[k+1] = terms[k]*bDispr*(1.0f/(k+1));
    }
    // For small br, f_2m = exp(-br) sum_k>2m (br)^k/k!, with the terms beyond
    // ttTerms (br)^(ttTerms+1)/(ttTerms+1)! times
    // 1 + br/(ttTerms+2) (1 + br/(ttTerms+3) (1 + ...))
    float tail = 1;
    for (int j = ttTailTerms-ttTerms-1; j >= 1; j--)
    {
        tail = 1 + tail*bDispr*(1.0f/(ttTerms+1+j));
    }
    tail *= terms[ttTerms]*bDispr*(1.0f/(ttTerms+1));
    bool  useTail = bDispr < static_cast<float>(ttTailMax);
    float fk      = 1;
    int   k       = 0;
    for (int m = 3; m <= 5; m++)
    {
        int nn = 2*m;
        for (; k < nn; k++)
        {
            fk += terms[k+1];
        }
        float tk = tail;
        for (int j = ttTerms; j > nn; j--)
        {
            tk += terms[j];
        }
        float damp = useTail ? ebr*tk : 1 - ebr*fk;
        float ed   = -damp*ctt[m-3]*rinvn;
        edisp += ed;
        fdisp += ed*nn*rinv;
        // The derivative of the sum is b times the sum up to 2m-1,
        // the terms up to 2m-1 cancel against the derivative of exp(-br).
        fdisp += ctt[m-3]*rinvn*bDisp*ebr*terms[nn];
        rinvn *= rinv2;
    }
    *fscal += fdisp*rinv;
    return edisp;
}

/*! \brief Compute one pair interaction
 * The parameters are those of PairEntry for the kernel.
 * \param[in]  kernel The potential
 * \param[in]  p      The parameters
 * \param[in]  rsq    The distance squared
 * \param[out] e      The energy terms, see PairKernel
 * \return the scalar force divided by the distance, zero for particles on
 *         top of each other
 */
inline float pairInteraction(PairKernel kernel, const float *p, float rsq, float *e)
{
    e[0] = 0;
    e[1] = 0;
    e[2] = 0;
    float fscal = 0;
    // An interaction without parameters, kept such that the lists keep their
    // length, see inactivePair; Coulomb has no such interactions
    if (!chargeKernel(kernel) && p[7] != 0)
    {
        return 0;
    }
    switch (kernel)
    {
    case PairKernel::Coulomb:
    {
        // The charge products in p[0..3], the widths in p[4..7]
        float rinv = rsq > 0 ? sycl::rsqrt(rsq) : 0.0f;
        e[0] = coulombTerm(p[0], p[4], rsq, rinv, &fscal);
        for (int k = 1; k < 4; k++)
        {
            if (p[k] != 0)
            {
                e[0] += coulombTerm(p[k], p[4+k], rsq, rinv, &fscal);
            }
        }
        return rsq > 0 ? fscal : 0.0f;
    }
    case PairKernel::CoulombSlater:
    {
        // The charge products in p[0..3], the widths of the two charges of
        // the first particle in p[4..5] and of the second in p[6..7]
        float rinv = rsq > 0 ? sycl::rsqrt(rsq) : 0.0f;
        e[0] = slaterTerm<SyclMath>(p[0], p[4], p[6], rsq, rinv, &fscal);
        for (int k = 1; k < 4; k++)
        {
            if (p[k] != 0)
            {
                e[0] += slaterTerm<SyclMath>(p[k], p[4+k/2], p[6+k%2], rsq, rinv, &fscal);
            }
        }
        return rsq > 0 ? fscal : 0.0f;
    }
    case PairKernel::Polarization:
    {
        // Force constant, distance and force constant of the quartic term
        if (!(rsq > 0))
        {
            // A shell on top of its core has no energy and no force
            return 0;
        }
        float ksh = p[0];
        e[0]  = 0.5f*ksh*rsq;
        fscal = -ksh;
        if (p[2] > 0)
        {
            float dr   = sycl::sqrt(rsq);
            float ddr  = sycl::fmax(dr - p[1], 0.0f);
            float ddr2 = ddr*ddr;
            e[0]  += p[2]*ddr2*ddr2;
            fscal -= 4*p[2]*ddr2*ddr/dr;
        }
        return fscal;
    }
    case PairKernel::LJ12_6:
    {
        // 4 epsilon sigma^6 and 4 epsilon sigma^12
        float rinv2 = 1.0f/rsq;
        float rinv6 = rinv2*rinv2*rinv2;
        float disp  = -p[0]*rinv6;
        float rep   = p[1]*rinv6*rinv6;
        e[0] = rep;
        e[1] = disp;
        return (12*rep + 6*disp)*rinv2;
    }
    case PairKernel::LJ14_7:
    {
        // 1/sigma, epsilon, gamma, delta
        float gamma1  = p[2] + 1;
        float rinv    = sycl::rsqrt(rsq);
        float rstar   = rsq*rinv*p[0];
        float rstar2  = rstar*rstar;
        float rstar6  = rstar2*rstar2*rstar2;
        float deltars = p[3] + rstar;
        float invdrs  = 1.0f/deltars;
        float t       = (p[3] + 1)*invdrs;
        float t2      = t*t;
        float repfac  = p[1]*t2*t2*t2*t;
        float invgr7  = 1.0f/(p[2] + rstar6*rstar);
        e[0] = repfac*gamma1*invgr7;
        e[1] = -2*repfac;
        // rstar6*invgr7 as 1/(rstar + gamma/rstar6), which does not overflow
        // for a tiny sigma, see lj14_7One in forces_simd.cpp
        float rstar6gr7 = 1.0f/(rstar + p[2]/rstar6);
        float f147 = 7*repfac*(gamma1*rstar6gr7*deltars*invgr7 + gamma1*invgr7 - 2)*p[0]*invdrs;
        return f147*rinv;
    }
    case PairKernel::WangBuckingham:
    {
        // sigma^6, 3/(gamma+3), dispersion prefactor, gamma, 1/sigma
        float rinv     = sycl::rsqrt(rsq);
        float r        = rsq*rinv;
        float r5       = rsq*rsq*r;
        float inv6     = 1.0f/(p[0] + r5*r);
        float erep_exp = p[1]*sycl::exp(p[3]*(1 - r*p[4]));
        float vdisp    = -p[2]*p[0]*inv6;
        float fdisp    = vdisp*6*r5*inv6;
        e[0] = -vdisp*erep_exp;
        e[1] = vdisp;
        return (-fdisp*erep_exp - vdisp*erep_exp*p[3]*p[4] + fdisp)*rinv;
    }
    case PairKernel::DoubleExponential:
    case PairKernel::BornMayer:
    {
        // The prefactor and the exponent, as bornMayer
        float rinv = sycl::rsqrt(rsq);
        float eexp = p[0]*sycl::exp(-p[1]*rsq*rinv);
        e[0] = eexp;
        return p[1]*eexp*rinv;
    }
    case PairKernel::TangToennies:
    case PairKernel::TT2b:
    {
        // Born-Mayer repulsion and damped dispersion, as TT2b in
        // forces_explicit_simd.cpp
        float rinv = sycl::rsqrt(rsq);
        float r    = rsq*rinv;
        float erep = p[0]*sycl::exp(-p[1]*r);
        e[0]  = erep;
        fscal = p[1]*erep*rinv;
        e[1]  = ttDispersion(p[2], p+3, r, rinv, &fscal);
        return fscal;
    }
    case PairKernel::SlaterISA:
    case PairKernel::SlaterISATT:
    {
        // As slaterISA in forces_explicit_simd.cpp, with Tang-Toennies
        // dispersion as TT2b for SlaterISATT
        float rinv  = sycl::rsqrt(rsq);
        float r     = rsq*rinv;
        float br    = p[1]*r;
        float aterm = p[0]*sycl::exp(-br);
        float eexp  = aterm*(br*br*(1.0f/3.0f) + br + 1);
        e[0]  = eexp;
        fscal = (p[1]*eexp - p[1]*aterm*((2.0f/3.0f)*br + 1))*rinv;
        if (kernel == PairKernel::SlaterISATT)
        {
            e[1] = ttDispersion(p[2], p+3, r, rinv, &fscal);
        }
        return fscal;
    }
    case PairKernel::Buckingham:
    {
        // Prefactor and exponent of the repulsion, C6
        float rinv  = sycl::rsqrt(rsq);
        float rinv2 = rinv*rinv;
        float erep  = p[0]*sycl::exp(-p[1]*rsq*rinv);
        float edisp = -p[2]*rinv2*rinv2*rinv2;
        e[0] = erep;
        e[1] = edisp;
        return (p[1]*erep + 6*edisp*rinv)*rinv;
    }
    case PairKernel::LJ8_6:
    {
        // 4 epsilon sigma^6 and 3 epsilon sigma^8
        float rinv2 = 1.0f/rsq;
        float rinv6 = rinv2*rinv2*rinv2;
        float disp  = -p[0]*rinv6;
        float rep   = p[1]*rinv6*rinv2;
        e[0] = rep;
        e[1] = disp;
        return (8*rep + 6*disp)*rinv2;
    }
    case PairKernel::LJ12_6_4:
    {
        // 4 epsilon sigma^6, 4 epsilon sigma^12 and gamma
        float rinv2 = 1.0f/rsq;
        float rinv4 = rinv2*rinv2;
        float rinv6 = rinv4*rinv2;
        float mid   = -p[2]*rinv4;
        float disp  = -p[0]*rinv6;
        float rep   = p[1]*rinv6*rinv6;
        e[0] = rep;
        e[1] = disp;
        e[2] = mid;
        return (12*rep + 6*disp + 4*mid)*rinv2;
    }
    case PairKernel::GeneralizedBuckingham:
    {
        // rmin, epsilon, gamma and delta, as generalizedBhamOne in forces_simd.cpp
        float rinv       = sycl::rsqrt(rsq);
        float delta6     = 6 + p[3];
        float delta6gam2 = delta6 + 2*p[2];
        float rstar      = rsq*rinv/p[0];
        float rstar2     = rstar*rstar;
        float rstar5     = rstar2*rstar2*rstar;
        float rstardelta = sycl::pow(rstar, p[3]);
        float sixterm    = 1 + rstar5*rstar;
        float delterm    = 1 + rstardelta;
        float expterm    = sycl::exp(p[2]*(1 - rstar));
        float sixdenom   = 1/(2*p[2]*sixterm);
        e[0] = p[1]*delta6*expterm*sixdenom;
        e[1] = -p[1]*(delta6gam2*sixdenom + 1/delterm);
        // rstar5/sixterm and rstardelta/delterm written such that they do not
        // overflow for a large r/rmin, as generalizedBhamOne in forces_simd.cpp
        float rs5six = 1/(rstar + 1/rstar5);
        float rsddel = 1/(1 + 1/rstardelta);
        float fgbham = (p[1]*((-6*(delta6*(1 - expterm) + 2*p[2])*rs5six)/(p[2]*sixterm) +
                              (delta6*expterm)/sixterm - (2*p[3]*rsddel)/(rstar*delterm)))/(2*p[0]);
        return fgbham*rinv;
    }
    case PairKernel::QuarticBond:
    {
        // Length and the coefficients of the powers of the deviation
        float rinv = sycl::rsqrt(rsq);
        float dr   = rsq*rinv - p[0];
        e[0] = p[1] + dr*(p[2] + dr*(p[3] + dr*(p[4] + dr*p[5])));
        return -(p[2] + dr*(2*p[3] + dr*(3*p[4] + dr*(4*p[5]))))*rinv;
    }
    case PairKernel::HarmonicBond:
    {
        float rinv = sycl::rsqrt(rsq);
        float dr   = rsq*rinv - p[0];
        e[0] = 0.5f*p[1]*dr*dr + p[2];
        return -p[1]*dr*rinv;
    }
    case PairKernel::CubicBond:
    {
        // Not beyond the maximum of the potential
        float r2   = sycl::fmin(rsq, p[4]);
        float rinv = sycl::rsqrt(r2);
        float r    = r2*rinv;
        e[0] = p[2]*(r - p[0])*(r - p[0])*(p[1] - r) - p[3];
        return rinv*p[2]*(p[0] + 2*p[1] - 3*r)*(p[0] - r);
    }
    case PairKernel::MorseBond:
    {
        float dr      = sycl::sqrt(rsq);
        float expterm = sycl::exp(-p[1]*(dr - p[0]));
        float one_exp = 1 - expterm;
        e[0] = p[2]*(one_exp*one_exp - 1) + p[3];
        return 2*p[2]*p[1]*expterm*(expterm - 1)/dr;
    }
    case PairKernel::HuaBond:
    {
        float dr      = sycl::sqrt(rsq);
        float expterm = sycl::exp(-p[1]*(dr - p[0]));
        float exp2    = (1 - expterm)/(1 - p[3]*expterm);
        float denom   = p[3]*expterm - 1;
        e[0] = p[2]*(exp2*exp2 - 1);
        return 2*p[2]*p[1]*expterm*(expterm - 1)*(p[3] - 1)/(dr*denom*denom*denom);
    }
    }
    return 0;
}

} // namespace gpu

} // namespace alexandria

#endif
