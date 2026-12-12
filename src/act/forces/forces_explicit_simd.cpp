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
 * Pair potentials, harmonic angles, and Fourier and improper dihedrals
 * for many conformations at once with explicit SIMD.
 *
 * The SIMD type and math functions come from simd_math.h, such that this
 * code is the same for all processors.
 * The SIMD lanes hold different conformations. The parameters of each
 * interaction are prepared once, before looping over the conformations.
 * The loop over interactions is the outer loop. The other order, with
 * the energies kept in registers, was tried as well, but it is much
 * slower for many conformations, since the coordinates of one block of
 * conformations are then spread over few cache sets.
 *
 * Each potential is a struct with two functions, prepare and compute,
 * see LJ12_6 for the documentation. The formulas are those of the
 * corresponding xxxOne functions in forces_simd.cpp, which compute the
 * same potentials for one conformation and are the reference.
 * \author David van der Spoel <david.vanderspoel@icm.uu.se>
 */
#include "actpre.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <vector>

#include "act/basics/coordinate.h"
#include "act/forcefield/potential.h"
#include "act/forces/simd_math.h"
#include "act/forces/ttdamping.h"
#include "act/molprop/topologyentry.h"
#include "act/topology/actatom.h"
#include "act/topology/nonbondedpairs.h"
#include "config.h"
#include "forces_explicit_simd.h"
#include "gromacs/utility/real.h"

#ifdef ACT_HAVE_SIMD

#include <type_traits>
#include <utility>

#include "act/coulombintegrals/gaussian_integrals.h"
#include "act/forcefield/forcefield_parametername.h"
#include "gromacs/math/functions.h"
#include "gromacs/math/units.h"
#include "gromacs/math/vectypes.h"
#include "pairunroll.h"

namespace alexandria
{

namespace
{

//! Number of prepared parameters per interaction, unless the kernel has another, see pairParams
constexpr int maxPairParams = 8;

/*! \brief A pair interaction with prepared parameters
 * \tparam N The number of parameters
 */
template <int N>
struct PairParamsN
{
    //! Offset of the coordinates of the first atom
    size_t i;
    //! Offset of the coordinates of the second atom
    size_t j;
    //! The parameters
    double p[N];
    //! The variant of the kernel, see pairVariants
    int    variant;
};

//! A pair interaction with the usual number of prepared parameters
using PairParams = PairParamsN<maxPairParams>;

/*! \brief The differences of the coordinates of two particles in conformations c to c + width - 1
 * The differences are computed from the integers, see coordinate.h, then
 * converted to nm, such that they are exact up to the rounding to T.
 * \tparam    T The floating point type of the result
 * \param[in] a The coordinates of the first particle in conformation c
 * \param[in] b The coordinates of the second particle in conformation c
 * \return a - b in nm
 */
template <typename T>
static inline simd::Simd<T> loadDifference(const Coordinate *a, const Coordinate *b)
{
    if constexpr (std::is_same_v<T, double>)
    {
        return simd::integerDifferenceDouble(a, b)*simd::SimdDouble(coordinateUnit);
    }
    else
    {
        return simd::integerDifferenceFloat(a, b)*simd::SimdFloat(static_cast<float>(coordinateUnit));
    }
}

/*! \brief Add energies of conformations c to c + width - 1 to those in double precision
 * In single precision each energy is rounded once, then summed in double
 * precision, such that the sums of many interactions and their differences
 * are as accurate as in double precision.
 * \param[inout] p The energies of the conformations
 * \param[in]    e The energies to add
 */
static inline void addEnergy(double *p, simd::SimdDouble e)
{
    simd::store(p, simd::load(p) + e);
}

//! \copydoc addEnergy(double *, simd::SimdDouble)
static inline void addEnergy(double *p, simd::SimdFloat e)
{
    simd::addToDouble(p, e);
}

/*! \brief Add a*b to energies, see addEnergy
 * In double precision with a fused multiply-add.
 * \param[inout] p The energies of the conformations
 * \param[in]    a The first factor
 * \param[in]    b The second factor
 */
static inline void fmaEnergy(double *p, simd::SimdDouble a, simd::SimdDouble b)
{
    simd::store(p, simd::fma(a, b, simd::load(p)));
}

//! \copydoc fmaEnergy(double *, simd::SimdDouble, simd::SimdDouble)
static inline void fmaEnergy(double *p, simd::SimdFloat a, simd::SimdFloat b)
{
    simd::addToDouble(p, a*b);
}

//! Lennard-Jones 12-6
struct LJ12_6
{
    /*! \brief Prepare the parameters of one interaction
     * \param[in]  b        The interaction
     * \param[in]  atoms    The atoms
     * \param[in]  epsilonr Relative dielectric constant
     * \param[out] p        The parameters
     * \return false if there is no interaction
     */
    template <typename E>
    static bool prepare(const E &b, const std::vector<ActAtom> &, double, double *p)
    {
        auto sig6 = gmx::power6(b.params()[lj12_6SIGMA]);
        p[0]      = 4*b.params()[lj12_6EPSILON]*sig6;
        p[1]      = p[0]*sig6;
        return true;
    }
    /*! \brief Compute the interaction
     * \param[in]    p     The parameters
     * \param[in]    rsq   The distance squared
     * \param[inout] e     The energy terms to add to
     * \param[out]   fscal The scalar force divided by the distance
     */
    template <typename S>
    static void compute(const double *p, S rsq, S *e, S *fscal)
    {
        S rinv2 = 1.0/rsq;
        S rinv6 = rinv2*rinv2*rinv2;
        S disp  = -p[0]*rinv6;
        S rep   = p[1]*rinv6*rinv6;
        e[0]  += rep;
        e[1]  += disp;
        *fscal = (12.0*rep + 6.0*disp)*rinv2;
    }
};

//! Lennard-Jones 12-6-4
struct LJ12_6_4
{
    //! \copydoc LJ12_6::prepare
    template <typename E>
    static bool prepare(const E &b, const std::vector<ActAtom> &, double, double *p)
    {
        auto sig6 = gmx::power6(b.params()[lj12_6_4SIGMA]);
        p[0]      = 4*b.params()[lj12_6_4EPSILON]*sig6;
        p[1]      = p[0]*sig6;
        p[2]      = b.params()[lj12_6_4GAMMA];
        return true;
    }
    //! \copydoc LJ12_6::compute
    template <typename S>
    static void compute(const double *p, S rsq, S *e, S *fscal)
    {
        S rinv2 = 1.0/rsq;
        S rinv4 = rinv2*rinv2;
        S rinv6 = rinv4*rinv2;
        S mid   = -p[2]*rinv4;
        S disp  = -p[0]*rinv6;
        S rep   = p[1]*rinv6*rinv6;
        e[0]  += rep;
        e[1]  += disp;
        e[2]  += mid;
        *fscal = (12.0*rep + 6.0*disp + 4.0*mid)*rinv2;
    }
};

//! Lennard-Jones 8-6
struct LJ8_6
{
    //! \copydoc LJ12_6::prepare
    template <typename E>
    static bool prepare(const E &b, const std::vector<ActAtom> &, double, double *p)
    {
        auto sigma = b.params()[lj8_6SIGMA];
        p[0]       = 4*b.params()[lj8_6EPSILON]*gmx::power6(sigma);
        p[1]       = 0.75*p[0]*sigma*sigma;
        return true;
    }
    //! \copydoc LJ12_6::compute
    template <typename S>
    static void compute(const double *p, S rsq, S *e, S *fscal)
    {
        S rinv2 = 1.0/rsq;
        S rinv6 = rinv2*rinv2*rinv2;
        S disp  = -p[0]*rinv6;
        S rep   = p[1]*rinv6*rinv2;
        e[0]  += rep;
        e[1]  += disp;
        *fscal = (8.0*rep + 6.0*disp)*rinv2;
    }
};

//! Buffered 14-7
struct LJ14_7
{
    //! \copydoc LJ12_6::prepare
    template <typename E>
    static bool prepare(const E &b, const std::vector<ActAtom> &, double, double *p)
    {
        auto &params  = b.params();
        auto  sigma   = params[lj14_7SIGMA];
        auto  epsilon = params[lj14_7EPSILON];
        p[0] = 1/sigma;
        p[1] = epsilon;
        p[2] = params[lj14_7GAMMA];
        p[3] = params[lj14_7DELTA];
        return epsilon > 0 && sigma > 0;
    }
    //! \copydoc LJ12_6::compute
    template <typename S>
    static void compute(const double *p, S rsq, S *e, S *fscal)
    {
        double     gamma1    = p[2] + 1;
        S rinv      = simd::invsqrt(rsq);
        S rstar     = rsq*rinv*p[0];
        S rstar2    = rstar*rstar;
        S rstar6    = rstar2*rstar2*rstar2;
        S deltars   = p[3] + rstar;
        S invdrs    = 1.0/deltars;
        S t         = (p[3] + 1)*invdrs;
        S t2        = t*t;
        S repfac    = p[1]*t2*t2*t2*t;
        S invgr7    = 1.0/(p[2] + rstar6*rstar);
        e[0]  += repfac*gamma1*invgr7;
        e[1]  += -2.0*repfac;
        // Since epsilon*delta1^7/deltars^8 = repfac/deltars. The factor
        // rstar6*invgr7 is written as 1/(rstar + gamma/rstar6), which does
        // not overflow for a tiny sigma, see lj14_7One in forces_simd.cpp.
        S rstar6gr7 = 1.0/(rstar + p[2]*(1.0/rstar6));
        S f147      = 7.0*repfac*(gamma1*rstar6gr7*deltars*invgr7 + gamma1*invgr7 - 2.0)*p[0]*invdrs;
        *fscal = f147*rinv;
    }
};

//! Born-Mayer, used also in Tang-Toennies
template <typename S>
static S bornMayer(double aexp, double bexp, S r, S rinv, S *fscal)
{
    S eexp = aexp*simd::exp(-bexp*r);
    *fscal += bexp*eexp*rinv;
    return eexp;
}

//! Slater-ISA, used also in Slater-ISA-Tang-Toennies
template <typename S>
static S slaterISA(double aexp, double bexp, S r, S rinv, S *fscal)
{
    const double third = 1.0/3.0;
    S   br    = bexp*r;
    S   aterm = aexp*simd::exp(-br);
    S   eexp  = aterm*(br*br*third + br + 1.0);
    *fscal += (bexp*eexp - bexp*aterm*(2.0*third*br + 1.0))*rinv;
    return eexp;
}

/*! \brief Tang-Toennies damped dispersion
 * \param[in]    bDisp Exponent of the damping
 * \param[in]    ctt   C6, C8 and C10
 * \param[in]    r     Distance
 * \param[in]    rinv  Inverse distance
 * \param[inout] fscal Scalar force divided by the distance to add to
 * \return The dispersion energy
 */
template <typename S>
static S ttDispersion(double bDisp, const double *ctt, S r, S rinv, S *fscal)
{
    S rinv2  = rinv*rinv;
    S bDispr = bDisp*r;
    S ebr    = simd::exp(-bDispr);
    S rinvn  = rinv2*rinv2*rinv2;
    S edisp  = 0.0;
    S fdisp  = 0.0;
    // The damping function for C_2m is f_2m = 1 - exp(-br) sum_k=0^2m (br)^k/k!
    // The sum is accumulated in fk, with terms[k] holding (br)^k/k!
    S terms[ttTerms+1];
    terms[0] = 1.0;
    for (int k = 0; k < ttTerms; k++)
    {
        terms[k+1] = terms[k]*bDispr*(1.0/(k+1));
    }
    // For small br, as in TT_Dispersion in forces_simd.cpp
    S tail = ttTailCoefficients.back();
    for (int j = ttTailTerms-ttTerms-2; j >= 0; j--)
    {
        tail = simd::fma(tail, bDispr, S(ttTailCoefficients[j]));
    }
    tail = tail*terms[ttTerms]*bDispr*(1.0/(ttTerms+1));
    const auto useTail = bDispr < ttTailMax;
    S fk      = 1.0;
    int        k       = 0;
    for (int m = 3; m <= 5; m++)
    {
        int nn = 2*m;
        for (; k < nn; k++)
        {
            fk += terms[k+1];
        }
        S tk = tail;
        for (int j = ttTerms; j > nn; j--)
        {
            tk += terms[j];
        }
        S damp = simd::select(useTail, ebr*tk, 1.0 - ebr*fk);
        S ed   = -damp*ctt[m-3]*rinvn;
        edisp += ed;
        fdisp += ed*static_cast<double>(nn)*rinv;
        // The derivative of the sum is b times the sum up to 2m-1,
        // the terms up to 2m-1 cancel against the derivative of exp(-br).
        fdisp += ctt[m-3]*rinvn*bDisp*ebr*terms[nn];
        rinvn *= rinv2;
    }
    *fscal += fdisp*rinv;
    return edisp;
}

//! Born-Mayer
struct BornMayer
{
    //! \copydoc LJ12_6::prepare
    template <typename E>
    static bool prepare(const E &b, const std::vector<ActAtom> &, double, double *p)
    {
        // Charge transfer correction, according to Eqn. 20, Walker et al.
        // https://doi.org/10.1002/jcc.26954
        p[0] = -b.params()[expA];
        p[1] = b.params()[expB];
        return true;
    }
    //! \copydoc LJ12_6::compute
    template <typename S>
    static void compute(const double *p, S rsq, S *e, S *fscal)
    {
        S rinv = simd::invsqrt(rsq);
        *fscal = 0.0;
        e[0]  += bornMayer(p[0], p[1], rsq*rinv, rinv, fscal);
    }
};

//! Slater-ISA
struct SlaterISA
{
    //! \copydoc LJ12_6::prepare
    template <typename E>
    static bool prepare(const E &b, const std::vector<ActAtom> &, double, double *p)
    {
        p[0] = b.params()[expA];
        p[1] = b.params()[expB];
        return true;
    }
    //! \copydoc LJ12_6::compute
    template <typename S>
    static void compute(const double *p, S rsq, S *e, S *fscal)
    {
        S rinv = simd::invsqrt(rsq);
        *fscal = 0.0;
        e[0]  += slaterISA(p[0], p[1], rsq*rinv, rinv, fscal);
    }
};

//! Double exponential (MacDaniel-Schmidt)
struct DoubleExponential
{
    //! \copydoc LJ12_6::prepare
    template <typename E>
    static bool prepare(const E &b, const std::vector<ActAtom> &, double, double *p)
    {
        p[0] = b.params()[dexpA2] - b.params()[dexpA1];
        p[1] = b.params()[dexpB];
        return true;
    }
    //! \copydoc LJ12_6::compute
    template <typename S>
    static void compute(const double *p, S rsq, S *e, S *fscal)
    {
        S rinv = simd::invsqrt(rsq);
        *fscal = 0.0;
        e[0]  += bornMayer(p[0], p[1], rsq*rinv, rinv, fscal);
    }
};

//! Wang-Buckingham
struct WangBuckingham
{
    //! \copydoc LJ12_6::prepare
    template <typename E>
    static bool prepare(const E &b, const std::vector<ActAtom> &, double, double *p)
    {
        auto &params  = b.params();
        auto  sigma   = params[wbhSIGMA];
        auto  epsilon = params[wbhEPSILON];
        auto  gamma   = params[wbhGAMMA];
        auto  gamma_3 = 3.0/(gamma + 3.0);
        p[0] = gmx::power6(sigma);
        p[1] = gamma_3;
        // Prefactor of the dispersion
        p[2] = 2*epsilon/(1.0 - gamma_3);
        p[3] = gamma;
        p[4] = 1/sigma;
        return epsilon > 0 && gamma > 0 && sigma > 0;
    }
    //! \copydoc LJ12_6::compute
    template <typename S>
    static void compute(const double *p, S rsq, S *e, S *fscal)
    {
        // Modified Buckingham: JCTC  Volume: 9  Page: 452  Year: 2012
        S rinv     = simd::invsqrt(rsq);
        S r        = rsq*rinv;
        S r5       = rsq*rsq*r;
        S inv6     = 1.0/(p[0] + r5*r);
        S erep_exp = p[1]*simd::exp(p[3]*(1.0 - r*p[4]));
        S vdisp    = -p[2]*p[0]*inv6;
        S fdisp    = vdisp*6.0*r5*inv6;
        e[0]  += -vdisp*erep_exp;
        e[1]  += vdisp;
        *fscal = (-fdisp*erep_exp - vdisp*erep_exp*p[3]*p[4] + fdisp)*rinv;
    }
};

/*! \brief Generalized Buckingham
 * As generalizedBhamOne in forces_simd.cpp, Werhahn et al. Chem. Phys.
 * Lett. 619 (2015) 133-138, Eqn. 6, with the power of the real exponent
 * delta from simd::pow.
 */
struct GeneralizedBuckingham
{
    //! \copydoc LJ12_6::prepare
    template <typename E>
    static bool prepare(const E &b, const std::vector<ActAtom> &, double, double *p)
    {
        auto &params  = b.params();
        auto  rmin    = params[gbhRMIN];
        auto  epsilon = params[gbhEPSILON];
        auto  gamma   = params[gbhGAMMA];
        auto  delta   = params[gbhDELTA];
        p[0] = 1/rmin;
        p[1] = epsilon;
        p[2] = gamma;
        p[3] = delta;
        // 6 + delta and 6 + delta + 2 gamma
        p[4] = 6 + delta;
        p[5] = 6 + delta + 2*gamma;
        return epsilon > 0 && gamma > 0 && rmin > 0 && delta > 0;
    }
    //! \copydoc LJ12_6::compute
    template <typename S>
    static void compute(const double *p, S rsq, S *e, S *fscal)
    {
        const double epsilon = p[1];
        const double gamma   = p[2];
        const double delta   = p[3];
        const double delta6  = p[4];
        S rinv       = simd::invsqrt(rsq);
        S rstar      = rsq*rinv*p[0];
        S rstar2     = rstar*rstar;
        S rstar5     = rstar2*rstar2*rstar;
        S rstardelta = simd::pow(rstar, delta);
        S sixterm    = 1.0 + rstar5*rstar;
        S delterm    = 1.0 + rstardelta;
        S expterm    = simd::exp(gamma*(1.0 - rstar));
        S sixinv     = 1.0/sixterm;
        S delinv     = 1.0/delterm;
        S sixdenom   = sixinv*(0.5/gamma);
        e[0] += (epsilon*delta6)*expterm*sixdenom;
        e[1] += -epsilon*(p[5]*sixdenom + delinv);
        // The factors rstar5/sixterm and rstardelta/delterm are written such
        // that they do not overflow for a tiny rmin, see generalizedBhamOne
        // in forces_simd.cpp.
        S rs5six = 1.0/(rstar + 1.0/rstar5);
        S rsddel = 1.0/(1.0 + 1.0/rstardelta);
        S fgbham = (epsilon*0.5*p[0])*
            ((-6.0/gamma)*(delta6*(1.0 - expterm) + 2*gamma)*rs5six*sixinv +
             delta6*expterm*sixinv - (2*delta)*rsddel*delinv/rstar);
        *fscal = fgbham*rinv;
    }
};

//! Buckingham
struct Buckingham
{
    //! \copydoc LJ12_6::prepare
    template <typename E>
    static bool prepare(const E &b, const std::vector<ActAtom> &, double, double *p)
    {
        p[0] = b.params()[bhA];
        p[1] = b.params()[bhB];
        p[2] = b.params()[bhC6];
        return p[0] > 0 && p[1] > 0 && p[2] > 0;
    }
    //! \copydoc LJ12_6::compute
    template <typename S>
    static void compute(const double *p, S rsq, S *e, S *fscal)
    {
        S rinv  = simd::invsqrt(rsq);
        S rinv2 = rinv*rinv;
        S erep  = p[0]*simd::exp(-p[1]*rsq*rinv);
        S edisp = -p[2]*rinv2*rinv2*rinv2;
        e[0]  += erep;
        e[1]  += edisp;
        *fscal = (p[1]*erep + 6.0*edisp*rinv)*rinv;
    }
};

//! Tang-Toennies
struct TangToennies
{
    //! \copydoc LJ12_6::prepare
    template <typename E>
    static bool prepare(const E &b, const std::vector<ActAtom> &, double, double *p)
    {
        auto &params = b.params();
        p[0] = params[ttA];
        p[1] = params[ttB];
        p[2] = params[ttC6];
        p[3] = params[ttC8];
        p[4] = params[ttC10];
        return true;
    }
    //! \copydoc LJ12_6::compute
    template <typename S>
    static void compute(const double *p, S rsq, S *e, S *fscal)
    {
        S rinv = simd::invsqrt(rsq);
        S r    = rsq*rinv;
        *fscal = 0.0;
        e[0]  += bornMayer(p[0], p[1], r, rinv, fscal);
        e[1]  += ttDispersion(p[1], p+2, r, rinv, fscal);
    }
};

//! Tang-Toennies with separate exponents
struct TT2b
{
    //! \copydoc LJ12_6::prepare
    template <typename E>
    static bool prepare(const E &b, const std::vector<ActAtom> &, double, double *p)
    {
        auto &params = b.params();
        p[0] = params[tt2bA];
        p[1] = params[tt2bBexch];
        p[2] = params[tt2bBdisp];
        p[3] = params[tt2bC6];
        p[4] = params[tt2bC8];
        p[5] = params[tt2bC10];
        return true;
    }
    //! \copydoc LJ12_6::compute
    template <typename S>
    static void compute(const double *p, S rsq, S *e, S *fscal)
    {
        S rinv = simd::invsqrt(rsq);
        S r    = rsq*rinv;
        *fscal = 0.0;
        e[0]  += bornMayer(p[0], p[1], r, rinv, fscal);
        e[1]  += ttDispersion(p[2], p+3, r, rinv, fscal);
    }
};

//! Slater-ISA with Tang-Toennies dispersion
struct SlaterISATT
{
    //! \copydoc LJ12_6::prepare
    template <typename E>
    static bool prepare(const E &b, const std::vector<ActAtom> &, double, double *p)
    {
        auto &params = b.params();
        p[0] = params[SIttA];
        p[1] = params[SIttBexch];
        p[2] = params[SIttBdisp];
        p[3] = params[SIttC6];
        p[4] = params[SIttC8];
        p[5] = params[SIttC10];
        return true;
    }
    //! \copydoc LJ12_6::compute
    template <typename S>
    static void compute(const double *p, S rsq, S *e, S *fscal)
    {
        S rinv = simd::invsqrt(rsq);
        S r    = rsq*rinv;
        *fscal = 0.0;
        e[0]  += slaterISA(p[0], p[1], r, rinv, fscal);
        e[1]  += ttDispersion(p[2], p+3, r, rinv, fscal);
    }
};

//! Coulomb between point or Gaussian charges
struct Coulomb
{
    /*! \brief Scalar force divided by r of two Gaussian charges, without charges
     * This is (erf(x)/r - 2 zeta exp(-x^2)/sqrt(pi))/r^2 with x = zeta r, in
     * which the terms are nearly equal for small x. Below x^2 = 0.005 the
     * series zeta^3 (2/sqrt(pi)) (2/3 - 2x^2/5 + x^4/7 - x^6/27 + x^8/132)
     * is used, where it is more accurate than the difference.
     * \param[in] zeta   Width of the combined distribution
     * \param[in] rinv   Inverse distance
     * \param[in] rz     zeta times the distance
     * \param[in] erfrz  The error function of rz
     * \param[in] exprz2 The exponential of minus rz squared
     * \return the scalar force divided by r
     */
    template <typename S>
    static S gaussianForceOverR(double zeta, S rinv, S rz, S erfrz, S exprz2)
    {
        S x2     = rz*rz;
        S series = zeta*zeta*zeta*2*invsqrt_pi*
            (2.0/3.0 + x2*(-2.0/5.0 + x2*(1.0/7.0 + x2*(-1.0/27.0 + x2*(1.0/132.0)))));
        return simd::select(x2 < 0.005, series,
                            (erfrz*rinv - 2*invsqrt_pi*zeta*exprz2)*rinv*rinv);
    }
    /*! \copydoc LJ12_6::prepare
     * Each particle may have a second charge at the same position with its
     * own width, see ActAtom::chargeVS, such that there are up to four terms,
     * stored as pairs of the charge product and the combined width. Terms
     * without charge are stored with a zero charge product, except the first.
     */
    template <typename E>
    static bool prepare(const E &b, const std::vector<ActAtom> &atoms, double epsilonr, double *p)
    {
        auto &gindices = b.atomIndices();
        const auto &atomi = atoms[gindices[0]];
        const auto &atomj = atoms[gindices[1]];
        const double qi[2] = { atomi.charge(), atomi.chargeVS() };
        const double qj[2] = { atomj.charge(), atomj.chargeVS() };
        const double zi[2] = { atomi.zeta(), atomi.zetaVS() };
        const double zj[2] = { atomj.zeta(), atomj.zetaVS() };
        for(int a = 0; a < 2; a++)
        {
            for(int c = 0; c < 2; c++)
            {
                double *pk = p + 2*(2*a + c);
                pk[0] = ONE_4PI_EPS0*qi[a]*qj[c]/epsilonr;
                pk[1] = combinedWidth(zi[a], zj[c]);
            }
        }
        return true;
    }
    /*! \brief Width of the combined Gaussian, as in Coulomb_GG, zero for point charges
     * \param[in] zi Width of the first charge, zero for a point charge
     * \param[in] zj Width of the second charge, zero for a point charge
     * \return The combined width
     */
    static double combinedWidth(double zi, double zj)
    {
        if (zi == 0 || zj == 0)
        {
            return zi + zj;
        }
        return zi*zj/std::sqrt(zi*zi + zj*zj);
    }
    /*! \brief The number of variants of compute, see pairVariants
     * Variant 0 is any pair, 1 a pair with one point charge each and 2 a
     * pair with one Gaussian charge each. Without second charges, the
     * common case, the variants 1 and 2 do not test the charges in the
     * loop over conformations.
     */
    static constexpr int nvariant = 3;
    /*! \brief The variant for an interaction
     * \param[in] p The parameters, see prepare
     * \return the variant
     */
    static int variant(const double *p)
    {
        if (p[2] != 0 || p[4] != 0 || p[6] != 0)
        {
            return 0;
        }
        return (p[1] == 0) ? 1 : 2;
    }
    /*! \copydoc LJ12_6::compute
     * \tparam V The variant, see nvariant. The variants 1 and 2 do the
     *           same operations as variant 0 does for them.
     */
    template <int V, typename S>
    static void compute(const double *p, S rsq, S *e, S *fscal)
    {
        // Particles on top of each other only have an energy with Gaussian charges
        const auto overlap = !(rsq > 0.0);
        S rinv    = simd::invsqrt(rsq);
        if constexpr (V == 1)
        {
            auto qq = p[0];
            e[0]  += simd::select(overlap, 0.0, qq*rinv);
            *fscal = simd::select(overlap, 0.0, qq*rinv*rinv*rinv);
            return;
        }
        else if constexpr (V == 2)
        {
            auto       qq   = p[0];
            auto       zeta = p[1];
            S rz   = zeta*rsq*rinv;
            S exprz2;
            S erfrz = simd::erfAndExp(rz, &exprz2);
            e[0]  += simd::select(overlap, qq*2*zeta*invsqrt_pi, qq*erfrz*rinv);
            *fscal = simd::select(overlap, 0.0,
                                  qq*gaussianForceOverR(zeta, rinv, rz, erfrz, exprz2));
            return;
        }
        for(int k = 0; k < 4; k++)
        {
            auto qq   = p[2*k];
            auto zeta = p[2*k+1];
            if (k > 0 && qq == 0)
            {
                continue;
            }
            S ek, fk;
            if (zeta == 0)
            {
                ek = simd::select(overlap, 0.0, qq*rinv);
                fk = simd::select(overlap, 0.0, qq*rinv*rinv*rinv);
            }
            else
            {
                S rz    = zeta*rsq*rinv;
                // The exponential for the force comes with the error function
                S exprz2;
                S erfrz = simd::erfAndExp(rz, &exprz2);
                ek = simd::select(overlap, qq*2*zeta*invsqrt_pi, qq*erfrz*rinv);
                fk = simd::select(overlap, 0.0,
                                  qq*gaussianForceOverR(zeta, rinv, rz, erfrz, exprz2));
            }
            e[0]  += ek;
            *fscal = (k == 0) ? fk : *fscal + fk;
        }
    }
};

/*! \brief The number of terms of the Taylor series of the Coulomb integral of two 1s Slater charges, see CoulombSlater
 * In single precision 18 terms are used for s < 2, as on the GPU, see
 * slater1s.h, in double precision 22 terms for s < 1.
 */
constexpr int slaterTaylorMax = 22;

/*! \brief The coefficients of the Taylor series of the Coulomb integral of two 1s Slater charges
 * r J = sum_n s^n p_n with s = (zi + zj) r, see slater1s.h. They depend on
 * x = delta^2, delta = (zi - zj)/(zi + zj), and have a factor
 * y^k = (1 - x)^k, which is given without the difference.
 * \param[in]  x The square of the relative difference of the widths
 * \param[in]  y 1 - x, as 4 zi zj/(zi + zj)^2
 * \param[out] p The coefficients p_1 to p_slaterTaylorMax, p[0] is not used
 */
static void slaterTaylor(double x, double y, double p[slaterTaylorMax + 1])
{
    const double y3 = y*y*y;
    const double y4 = y3*y;
    p[0] = 0;
    p[1] = y*(5.0/16.0 + x*(-1.0/16.0));
    p[2] = 0;
    p[3] = y3*(-1.0/96.0);
    p[4] = 0;
    p[5] = y4*(1.0/1920.0);
    p[6] = 0;
    p[7] = y4*(-1.0/16128.0 + x*(1.0/80640.0));
    p[8] = y4*(1.0/40320.0);
    p[9] = y4*(-1.0/165888.0 + x*(-1.0/414720.0 + x*(1.0/5806080.0)));
    p[10] = y4*(1.0/907200.0 + x*(1.0/907200.0));
    p[11] = y4*(-1.0/6082560.0 + x*(-1.0/3379200.0 + x*(-1.0/23654400.0 + x*(1.0/638668800.0))));
    p[12] = y4*(1.0/47900160.0 + x*(1.0/17107200.0 + x*(1.0/47900160.0)));
    p[13] = y4*(-1.0/431308800.0 + x*(-1.0/107827200.0 + x*(-1.0/167731200.0 + x*(-1.0/2264371200.0 + x*(1.0/99632332800.0)))));
    p[14] = y4*(1.0/4358914560.0 + x*(1.0/807206400.0 + x*(1.0/807206400.0 + x*(1.0/4358914560.0))));
    p[15] = y4*(-1.0/48771072000.0 + x*(-1.0/6967296000.0 + x*(-1.0/4877107200.0 + x*(-1.0/14631321600.0 + x*(-1.0/321889075200.0 + x*(1.0/20922789888000.0))))));
    p[16] = y4*(1.0/597793996800.0 + x*(1.0/67931136000.0 + x*(1.0/35223552000.0 + x*(1.0/67931136000.0 + x*(1.0/597793996800.0)))));
    p[17] = y4*(-1.0/7959438950400.0 + x*(-1.0/736985088000.0 + x*(-1.0/294794035200.0 + x*(-1.0/397971947520.0 + x*(-1.0/1945640632320.0 + x*(-1.0/63233320550400.0 + x*(1.0/5690998849536000.0)))))));
    p[18] = y4*(1.0/114328101888000.0 + x*(1.0/8794469376000.0 + x*(1.0/2798240256000.0 + x*(1.0/2798240256000.0 + x*(1.0/8794469376000.0 + x*(1.0/114328101888000.0))))));
    p[19] = y4*(-1.0/1761377019494400.0 + x*(-1.0/114375131136000.0 + x*(-1.0/29652811776000.0 + x*(-1.0/22875026227200.0 + x*(-1.0/50325057699840.0 + x*(-1.0/363458750054400.0 + x*(-1.0/16355643752448000.0 + x*(1.0/1946321606541312000.0))))))));
    p[20] = y4*(1.0/28963119144960000.0 + x*(1.0/1609062174720000.0 + x*(1.0/346567237632000.0 + x*(1.0/212666259456000.0 + x*(1.0/346567237632000.0 + x*(1.0/1609062174720000.0 + x*(1.0/28963119144960000.0)))))));
    p[21] = y4*(-1.0/506164132970496000.0 + x*(-1.0/24334814085120000.0 + x*(-1.0/4424511651840000.0 + x*(-1.0/2212255825920000.0 + x*(-1.0/2781121609728000.0 + x*(-1.0/9038645231616000.0 + x*(-1.0/90386452316160000.0 + x*(-1.0/5377993912811520000.0 + x*(1.0/817455074747351040000.0)))))))));
    p[22] = y4*(1.0/9366672731480064000.0 + x*(1.0/393557677793280000.0 + x*(1.0/61220083212288000.0 + x*(1.0/25429880718950400.0 + x*(1.0/25429880718950400.0 + x*(1.0/61220083212288000.0 + x*(1.0/393557677793280000.0 + x*(1.0/9366672731480064000.0))))))));
}

/*! \brief Coulomb between Slater charges of the first row and point charges
 * As coulombSlaterOne with Coulomb_SS, for particles whose charges are
 * all of row 0, point charges whatever their width, or of row 1, see
 * slaterFirstRow. The integrals are computed in the forms of slater1s.h,
 * which keep their precision for close widths and at short distances: a
 * Taylor series in s = (zi + zj) r for short distances, otherwise the
 * terms of both charges for widths that differ a factor of two or more,
 * and the form with the functions k_n for the others. In single precision
 * the same series and thresholds are used as on the GPU, in double
 * precision longer series, such that the relative error is about 1e-15.
 * Which forms a term has follows from the widths only and is decided when
 * the parameters are prepared; the forms that depend on the distance are
 * all computed and selected for each conformation.
 */
struct CoulombSlater
{
    //! The kinds of terms
    enum Form { None = -1, Point = 0, SlaterPoint = 1, Direct = 2, Bessel = 3 };
    //! The number of prepared numbers of a term
    static constexpr int nterm = 13 + 2*slaterTaylorMax;
    //! The number of prepared parameters, for four terms
    static constexpr int nparam = 4*nterm;
    //! Offsets of the numbers in a term
    enum Offset { QQ = 0, FORM = 1, ZI = 2, ZJ = 3, ZS = 4, C0 = 5, C1 = 6, C2 = 7, C3 = 8, C4 = 9, EN = 13 };

    //! Store the form of a term
    static void setForm(double *t, Form form) { t[FORM] = static_cast<double>(static_cast<int>(form)); }

    //! \return the form of a term
    static int form(const double *t) { return static_cast<int>(t[FORM]); }

    //! The precision dependent constants of the forms
    template <typename S>
    struct Constants
    {
        //! Whether this is double precision
        static constexpr bool dbl = std::is_same_v<typename simd::ScalarOf<S>::type, double>;
        //! Below this s the Taylor series is used
        static constexpr double seriesMax = dbl ? 1.0 : 2.0;
        //! The number of terms of the Taylor series
        static constexpr int    seriesTerms = dbl ? slaterTaylorMax : 18;
        //! The number of terms of the series of the k_n
        static constexpr int    besselTerms = dbl ? 11 : 8;
        //! Below this d the series of the k_n are used
        static constexpr double besselMax = 2.0;
        //! The number of terms of the series of tau3
        static constexpr int    tauTerms = dbl ? 18 : 11;
        //! Below this y the series of tau3 is used
        static constexpr double tauMax = 1.5;
    };

    /*! \brief The coefficients of the series of tau3(y) exp(y)/y^3, sum_{k>=3} y^(k-3)/k!, highest order first
     * \tparam N The number of terms
     */
    template <int N>
    static constexpr std::array<double, N> tauSeries()
    {
        std::array<double, N> c{};
        double factorial = 2;
        for (int k = 3; k < 3 + N; k++)
        {
            factorial *= k;
            c[N - 1 - (k - 3)] = 1/factorial;
        }
        return c;
    }

    /*! \brief The coefficients of the series of k_n(d) in d^2, sum_j d^2j/(2^j j! (2n+2j+1)!!), highest order first
     * \tparam N The number of terms
     * \param[in] n The order
     */
    template <int N>
    static constexpr std::array<double, N> besselSeries(int n)
    {
        std::array<double, N> c{};
        double even = 1;
        double odd  = 1;
        for (int q = 3; q <= 2*n + 1; q += 2)
        {
            odd *= q;
        }
        for (int j = 0; j < N; j++)
        {
            if (j > 0)
            {
                even *= 2*j;
                odd  *= 2*n + 2*j + 1;
            }
            c[N - 1 - j] = 1/(even*odd);
        }
        return c;
    }

    //! Evaluate a polynomial, the coefficients highest order first
    template <typename S, size_t N>
    static S horner(S x, const std::array<double, N> &c)
    {
        S p(c[0]);
        for (size_t i = 1; i < N; i++)
        {
            p = simd::fma(p, x, c[i]);
        }
        return p;
    }

    /*! \brief tau3(y)/y^3 with tau3(y) = 1 - exp(-y) (1 + y + y^2/2), and exp(-y)
     * The series for y below tauMax, which has only positive terms.
     */
    template <typename S>
    static S tau3(S y, S *ey)
    {
        using C = Constants<S>;
        static constexpr auto series = tauSeries<C::tauTerms>();
        *ey      = simd::exp(-y);
        S ys     = simd::max(y, S(C::tauMax));
        S closed = (1.0 - (*ey)*(1.0 + ys*(1.0 + 0.5*ys)))/(ys*ys*ys);
        return simd::select(y < C::tauMax, (*ey)*horner(y, series), closed);
    }

    /*! \brief Prepare one term
     * \param[in]  qq The charge product, with the constant of Coulomb's law
     * \param[in]  wi The width of the first charge, zero for a point charge
     * \param[in]  wj The width of the second charge, zero for a point charge
     * \param[out] t  The term, nterm numbers
     */
    static void prepareTerm(double qq, double wi, double wj, double *t)
    {
        t[QQ]     = qq;
        double zi = std::max(wi, wj);
        double zj = std::min(wi, wj);
        t[ZI]     = zi;
        t[ZJ]     = zj;
        if (zi == 0)
        {
            setForm(t, Point);
            return;
        }
        if (zj == 0)
        {
            setForm(t, SlaterPoint);
            t[C0]   = 2*zi;
            return;
        }
        double zs = zi + zj;
        double dl = (zi - zj)/zs;
        double x  = dl*dl;
        double tq = zj/zi;
        t[ZS]     = zs;
        if (tq < 0.5)
        {
            double t2  = tq*tq;
            double t4  = t2*t2;
            double om  = 1 - t2;
            double inv = 1/(om*om*om);
            setForm(t, Direct);
            t[C0]   = t4*(3 - t2)*inv;
            t[C1]   = (1 - 3*t2)*inv;
            t[C2]   = t4*(5 - t2)*inv;
            t[C3]   = (1 - 5*t2)*inv;
            t[C4]   = 4*t4*inv;
        }
        else
        {
            setForm(t, Bessel);
            t[C0]   = dl;
            t[C1]   = x;
            t[C2]   = (11 + x*(6 - x))*0.0625;
            t[C3]   = (1 - x)*(3 + x)*0.0625;
            t[C4]   = (1 + x)*(1 + x*(x - 10))*0.0625;
        }
        // The Taylor series, J = sum_n zs s^(n-1) p_n and
        // F/r = -sum_n zs^3 (n-1) s^(n-3) p_n
        double pn[slaterTaylorMax + 1];
        slaterTaylor(x, 4*zi*zj/(zs*zs), pn);
        for (int n = 1; n <= slaterTaylorMax; n++)
        {
            t[EN + n - 1]                   = zs*pn[n];
            t[EN + slaterTaylorMax + n - 1] = -zs*zs*zs*(n - 1)*pn[n];
        }
    }

    /*! \copydoc LJ12_6::prepare
     * Each particle may have a second charge with its own width and row,
     * see ActAtom::chargeVS, such that there are up to four terms. Terms
     * without charge are left out, except the first.
     */
    template <typename E>
    static bool prepare(const E &b, const std::vector<ActAtom> &atoms, double epsilonr, double *p)
    {
        auto &gindices = b.atomIndices();
        const auto &atomi = atoms[gindices[0]];
        const auto &atomj = atoms[gindices[1]];
        const double qi[2] = { atomi.charge(), atomi.chargeVS() };
        const double qj[2] = { atomj.charge(), atomj.chargeVS() };
        // A charge of row 0 is a point charge, as in Coulomb_SS
        const double wi[2] = { atomi.row() > 0 ? atomi.zeta() : 0.0, atomi.rowVS() > 0 ? atomi.zetaVS() : 0.0 };
        const double wj[2] = { atomj.row() > 0 ? atomj.zeta() : 0.0, atomj.rowVS() > 0 ? atomj.zetaVS() : 0.0 };
        std::fill(p, p + nparam, 0.0);
        for(int a = 0; a < 2; a++)
        {
            for(int c = 0; c < 2; c++)
            {
                double *t  = p + nterm*(2*a + c);
                double  qq = ONE_4PI_EPS0*qi[a]*qj[c]/epsilonr;
                if (a + c > 0 && qq == 0)
                {
                    setForm(t, None);
                }
                else
                {
                    prepareTerm(qq, wi[a], wj[c], t);
                }
            }
        }
        return true;
    }

    /*! \brief The number of variants of compute, see pairVariants
     * Variant 0 is any pair, the others a pair with a single term of the
     * form variant - 1, the common case without second charges.
     */
    static constexpr int nvariant = 5;

    /*! \brief The variant for an interaction
     * \param[in] p The parameters, see prepare
     * \return the variant
     */
    static int variant(const double *p)
    {
        for (int k = 1; k < 4; k++)
        {
            if (form(p + nterm*k) != None)
            {
                return 0;
            }
        }
        return 1 + form(p);
    }

    /*! \brief The Coulomb integral and the scalar force over r of one term, per unit charge product
     * \tparam F    The form of the term
     * \param[in]  t    The term, see prepare
     * \param[in]  r    The distance, zero for particles on top of each other
     * \param[in]  rinv The inverse distance, zero for particles on top of each other
     * \param[out] fr   The scalar force divided by r
     * \return the integral
     */
    template <int F, typename S>
    static S term(const double *t, S r, S rinv, S *fr)
    {
        using C = Constants<S>;
        if constexpr (F == Point)
        {
            *fr = rinv*rinv*rinv;
            return rinv;
        }
        else if constexpr (F == SlaterPoint)
        {
            const double z2 = t[C0];
            S y = z2*r;
            S ey(0.0);
            S t3 = tau3(y, &ey);
            *fr  = (z2*z2*z2)*t3;
            return z2*(y*y*t3 + 0.5*ey*(y + 1.0));
        }
        else
        {
            const double zi = t[ZI];
            const double zj = t[ZJ];
            S s = t[ZS]*r;
            // The Taylor series
            S es(t[EN + C::seriesTerms - 1]);
            for (int n = C::seriesTerms - 1; n >= 1; n--)
            {
                es = simd::fma(es, s, t[EN + n - 1]);
            }
            const double *g = t + EN + slaterTaylorMax;
            S fs(g[C::seriesTerms - 1]);
            for (int n = C::seriesTerms - 1; n >= 3; n--)
            {
                fs = simd::fma(fs, s, g[n - 1]);
            }
            S a = zi*r;
            S b = zj*r;
            S jr(0.0);
            S frr(0.0);
            if constexpr (F == Direct)
            {
                S ya = 2.0*a;
                S yb = 2.0*b;
                S ea(0.0);
                S eb(0.0);
                S t3a = ya*ya*ya*tau3(ya, &ea);
                S t3b = yb*yb*yb*tau3(yb, &eb);
                S t2a = t3a + 2.0*a*a*ea;
                S t2b = t3b + 2.0*b*b*eb;
                jr  = t[C0]*t2a + t[C1]*t2b + t[C2]*a*ea + t[C3]*b*eb;
                frr = t[C0]*t3a + t[C1]*t3b - t[C4]*a*a*(eb - ea);
            }
            else
            {
                static constexpr auto bessel1 = besselSeries<C::besselTerms>(1);
                static constexpr auto bessel2 = besselSeries<C::besselTerms>(2);
                const double dl = t[C0];
                const double x  = t[C1];
                const double ca = t[C2];
                const double kk = t[C3];
                const double ll = t[C4];
                S d  = dl*s;
                S d2 = d*d;
                // exp(-s) k_n(d), from the series for small d
                S es1 = simd::exp(-s);
                S k1s = es1*horner(d2, bessel1);
                S k2s = es1*horner(d2, bessel2);
                S k0s = 3.0*k1s + d2*k2s;
                // and from the exponentials of both charges otherwise
                S ea  = simd::exp(-2.0*a);
                S eb  = simd::exp(-2.0*b);
                S dc  = simd::max(d, S(C::besselMax));
                S dc2 = dc*dc;
                S k0c = 0.5*(eb - ea)/dc;
                S k1c = (0.5*(eb + ea) - k0c)/dc2;
                S k2c = (k0c - 3.0*k1c)/dc2;
                const auto small = d < C::besselMax;
                S k0  = simd::select(small, k0s, k0c);
                S k1  = simd::select(small, k1s, k1c);
                S k2  = simd::select(small, k2s, k2c);
                S a0  = 1.0 + s*(ca + s*kk);
                S a1  = s*s*(x*(1.0 + s*ca) + s*ll);
                S b0  = (1.0 + s)*a0 - s*(ca + 2.0*s*kk);
                S b1  = (1.0 + s)*a1 - d2*a0 - s*s*(x*(2.0 + 3.0*s*ca) + 3.0*s*ll);
                S b2  = -d2*a1;
                jr  = 1.0 - (k0*a0 + k1*a1);
                frr = 1.0 - (k0*b0 + k1*b1 + k2*b2);
            }
            const auto series = s < C::seriesMax;
            *fr = simd::select(series, fs, frr*rinv*rinv*rinv);
            return simd::select(series, es, jr*rinv);
        }
    }

    /*! \brief The Coulomb integral of one term, see term
     * \param[in] t    The term
     * \param[in] r    The distance
     * \param[in] rinv The inverse distance, zero for particles on top of each other
     * \return the integral, zero for a term without charge
     */
    template <typename S>
    static S integral(const double *t, S r, S rinv)
    {
        S fr(0.0);
        switch (form(t))
        {
        case Point:       return term<Point>(t, r, rinv, &fr);
        case SlaterPoint: return term<SlaterPoint>(t, r, rinv, &fr);
        case Direct:      return term<Direct>(t, r, rinv, &fr);
        case Bessel:      return term<Bessel>(t, r, rinv, &fr);
        default:          return S(0.0);
        }
    }

    //! \return the inverse distance, zero for particles on top of each other
    template <typename S>
    static S inverseDistance(S rsq)
    {
        return simd::select(!(rsq > 0.0), 0.0, simd::invsqrt(rsq));
    }

    //! Add one term of form F to the energy and the scalar force over r
    template <int F, typename S>
    static void addTerm(const double *t, S r, S rinv, S *e, S *fscal)
    {
        S fr(0.0);
        S j  = term<F>(t, r, rinv, &fr);
        e[0] += t[QQ]*j;
        *fscal = simd::fma(S(t[QQ]), fr, *fscal);
    }

    /*! \copydoc LJ12_6::compute
     * \tparam V The variant, see nvariant
     */
    template <int V, typename S>
    static void compute(const double *p, S rsq, S *e, S *fscal)
    {
        // Particles on top of each other only have an energy if one of
        // the charges has a width
        S rinv = inverseDistance(rsq);
        S r    = rsq*rinv;
        *fscal = 0.0;
        if constexpr (V > 0)
        {
            addTerm<V - 1>(p, r, rinv, e, fscal);
            return;
        }
        for (int k = 0; k < 4; k++)
        {
            const double *t = p + nterm*k;
            switch (form(t))
            {
            case Point:       addTerm<Point>(t, r, rinv, e, fscal); break;
            case SlaterPoint: addTerm<SlaterPoint>(t, r, rinv, e, fscal); break;
            case Direct:      addTerm<Direct>(t, r, rinv, e, fscal); break;
            case Bessel:      addTerm<Bessel>(t, r, rinv, e, fscal); break;
            default:          break;
            }
        }
    }
};

/*! \brief Whether the charges of all particles are 1s Slater charges or point charges
 * As gpuChargeRows: CoulombSlater computes charges of the rows 0 and 1
 * only, the others are computed by coulombSlaterOne in forces_simd.cpp.
 * \param[in] atoms The particles
 * \return whether all charges are of row 0 or 1
 */
static bool slaterFirstRow(const std::vector<ActAtom> &atoms)
{
    return std::all_of(atoms.begin(), atoms.end(),
                       [](const ActAtom &a) { return a.row() <= 1 && a.rowVS() <= 1; });
}

//! Polarization, a harmonic spring between shell and core
struct Polarization
{
    //! \copydoc LJ12_6::prepare
    template <typename E>
    static bool prepare(const E &b, const std::vector<ActAtom> &atoms, double, double *p)
    {
        auto &params = b.params();
        auto  alpha  = params[polALPHA];
        if (alpha == 0)
        {
            return false;
        }
        // Force constant from the shell charge
        auto q = atoms[b.atomIndices()[1]].charge();
        p[0]   = ONE_4PI_EPS0*q*q/alpha;
        p[1]   = params[polRHYPER];
        p[2]   = params[polFCHYPER];
        return true;
    }
    //! \copydoc LJ12_6::compute
    template <typename S>
    static void compute(const double *p, S rsq, S *e, S *fscal)
    {
        auto ksh = p[0];
        auto fch = p[2];
        // A shell on top of its core has no energy
        const auto overlap = !(rsq > 0.0);
        e[0]  += simd::select(overlap, 0.0, 0.5*ksh*rsq);
        *fscal = -ksh;
        if (fch > 0)
        {
            // Hyperpolarization beyond rhyper
            S dr   = simd::sqrt(rsq);
            S ddr  = simd::max(dr - p[1], 0.0);
            S ddr2 = ddr*ddr;
            e[0]   += simd::select(overlap, 0.0, fch*ddr2*ddr2);
            *fscal -= simd::select(overlap, 0.0, 4.0*fch*ddr2*ddr/dr);
        }
    }
};

//! Harmonic bond
struct HarmonicBond
{
    //! \copydoc LJ12_6::prepare
    template <typename E>
    static bool prepare(const E &b, const std::vector<ActAtom> &, double, double *p)
    {
        p[0] = b.params()[bondLENGTH];
        p[1] = b.params()[bondKB];
        p[2] = b.params()[bondENERGY];
        return true;
    }
    //! \copydoc LJ12_6::compute
    template <typename S>
    static void compute(const double *p, S rsq, S *e, S *fscal)
    {
        S rinv = simd::invsqrt(rsq);
        S dr   = rsq*rinv - p[0];
        e[0]  += 0.5*p[1]*dr*dr + p[2];
        *fscal = -p[1]*dr*rinv;
    }
};

//! Cubic bond
struct CubicBond
{
    //! \copydoc LJ12_6::prepare
    template <typename E>
    static bool prepare(const E &b, const std::vector<ActAtom> &, double, double *p)
    {
        auto &params = b.params();
        p[0] = params[cubicLENGTH];
        p[1] = params[cubicRMAX];
        p[2] = params[cubicKB];
        p[3] = params[cubicDE];
        // Do not allow the potential to go to -infinity
        auto rhi = (2*p[1] + p[0])/3;
        p[4] = rhi*rhi;
        return true;
    }
    //! \copydoc LJ12_6::compute
    template <typename S>
    static void compute(const double *p, S rsq, S *e, S *fscal)
    {
        auto       b0   = p[0];
        auto       rmax = p[1];
        auto       kb   = p[2];
        S r2   = simd::min(rsq, p[4]);
        S rinv = simd::invsqrt(r2);
        S r    = r2*rinv;
        e[0]  += kb*(r - b0)*(r - b0)*(rmax - r) - p[3];
        *fscal = rinv*kb*(b0 + 2*rmax - 3.0*r)*(b0 - r);
    }
};

//! Quartic bond, a polynomial of the fourth order in the deviation from the bond length
struct QuarticBond
{
    //! \copydoc LJ12_6::prepare
    template <typename E>
    static bool prepare(const E &b, const std::vector<ActAtom> &, double, double *p)
    {
        auto &params = b.params();
        p[0] = params[qbLENGTH];
        p[1] = params[qbC0];
        p[2] = params[qbC1];
        p[3] = params[qbC2];
        p[4] = params[qbC3];
        p[5] = params[qbC4];
        return true;
    }
    //! \copydoc LJ12_6::compute
    template <typename S>
    static void compute(const double *p, S rsq, S *e, S *fscal)
    {
        S rinv = simd::invsqrt(rsq);
        S dr   = rsq*rinv - p[0];
        e[0]  += p[1] + dr*(p[2] + dr*(p[3] + dr*(p[4] + dr*p[5])));
        *fscal = -(p[2] + dr*(2*p[3] + dr*(3*p[4] + dr*(4*p[5]))))*rinv;
    }
};

//! Morse bond
struct MorseBond
{
    //! \copydoc LJ12_6::prepare
    template <typename E>
    static bool prepare(const E &b, const std::vector<ActAtom> &, double, double *p)
    {
        auto &params = b.params();
        p[0] = params[morseLENGTH];
        p[1] = params[morseBETA];
        p[2] = params[morseDE];
        p[3] = params[morseD0];
        return true;
    }
    //! \copydoc LJ12_6::compute
    template <typename S>
    static void compute(const double *p, S rsq, S *e, S *fscal)
    {
        auto       beta    = p[1];
        auto       De      = p[2];
        S dr      = simd::sqrt(rsq);
        S expterm = simd::exp(-beta*(dr - p[0]));
        S one_exp = 1.0 - expterm;
        e[0]  += De*(one_exp*one_exp - 1.0) + p[3];
        *fscal = 2*De*beta*expterm*(expterm - 1.0)/dr;
    }
};

//! Hua bond
struct HuaBond
{
    //! \copydoc LJ12_6::prepare
    template <typename E>
    static bool prepare(const E &b, const std::vector<ActAtom> &, double, double *p)
    {
        auto &params = b.params();
        p[0] = params[huaLENGTH];
        p[1] = params[huaB];
        p[2] = params[huaDE];
        p[3] = params[huaC];
        return true;
    }
    //! \copydoc LJ12_6::compute
    template <typename S>
    static void compute(const double *p, S rsq, S *e, S *fscal)
    {
        auto       hb      = p[1];
        auto       De      = p[2];
        auto       c       = p[3];
        S dr      = simd::sqrt(rsq);
        S expterm = simd::exp(-hb*(dr - p[0]));
        S exp2    = (1.0 - expterm)/(1.0 - c*expterm);
        S denom   = c*expterm - 1.0;
        e[0]  += De*(exp2*exp2 - 1.0);
        *fscal = 2*De*hb*expterm*(expterm - 1.0)*(c - 1)/(dr*denom*denom*denom);
    }
};

/*! \brief The number of variants of the compute function of a pair kernel
 * A kernel can have variants of compute for different kinds of
 * interactions, such that the loop over conformations does not test the
 * parameters, see Coulomb. It then has a constant nvariant, a function
 * variant giving the variant for the parameters and compute is a template
 * on the variant.
 * \tparam Kernel The potential
 * \return the number of variants, 1 if there are none
 */
template <typename Kernel>
static constexpr int pairVariants()
{
    if constexpr (requires { Kernel::nvariant; })
    {
        return Kernel::nvariant;
    }
    else
    {
        return 1;
    }
}

/*! \brief The number of prepared parameters of a pair kernel
 * A kernel that needs more than maxPairParams has a constant nparam.
 * \tparam Kernel The potential
 * \return the number of parameters
 */
template <typename Kernel>
static constexpr int pairParams()
{
    if constexpr (requires { Kernel::nparam; })
    {
        return Kernel::nparam;
    }
    else
    {
        return maxPairParams;
    }
}

/*! \brief Compute one pair interaction for conformations c to c + width - 1, the width of the SIMD type
 * \tparam       Kernel   The potential
 * \tparam       Forces   Whether to compute forces
 * \tparam       V        The variant of the kernel, see pairVariants
 * \param[in]    pp       The interaction
 * \param[in]    stride   Distance between the rows of the arrays
 * \param[in]    c        The first conformation
 * \param[in]    x        Coordinates
 * \param[inout] f        Forces, not used if Forces is false
 * \param[inout] energies Energies
 */
template <typename Kernel, bool Forces, int V, typename T, typename P>
static inline void computePair(const P          &pp,
                               size_t            stride,
                               size_t            c,
                               const Coordinate *x,
                               T                *f,
                               double           *energies)
{
    using S = simd::Simd<T>;
    S dx[DIM];
    S rsq = 0.0;
    for (int m = 0; m < DIM; m++)
    {
        dx[m] = loadDifference<T>(x + pp.i + m*stride + c, x + pp.j + m*stride + c);
        rsq   = simd::fma(dx[m], dx[m], rsq);
    }
    // In double precision the energies are added to directly, in single
    // precision they are summed in double precision, see addEnergy
    constexpr bool  inPlace = std::is_same_v<T, double>;
    S e[explicitSimdEnergyTerms];
    for (int k = 0; k < explicitSimdEnergyTerms; k++)
    {
        if constexpr (inPlace)
        {
            e[k] = simd::load(energies + k*stride + c);
        }
        else
        {
            e[k] = 0.0;
        }
    }
    S fscal;
    if constexpr (pairVariants<Kernel>() > 1)
    {
        Kernel::template compute<V>(pp.p, rsq, e, &fscal);
    }
    else
    {
        Kernel::compute(pp.p, rsq, e, &fscal);
    }
    for (int k = 0; k < explicitSimdEnergyTerms; k++)
    {
        if constexpr (inPlace)
        {
            simd::store(energies + k*stride + c, e[k]);
        }
        else
        {
            addEnergy(energies + k*stride + c, e[k]);
        }
    }
    if constexpr (Forces)
    {
        for (int m = 0; m < DIM; m++)
        {
            T      *fi = f + pp.i + m*stride + c;
            T      *fj = f + pp.j + m*stride + c;
            simd::store(fi, simd::fma(fscal, dx[m], simd::load(fi)));
            simd::store(fj, simd::load(fj) - fscal*dx[m]);
        }
    }
}

#ifdef ACT_PAIR_UNROLL
//! The unroll factor of the pair loops, from the CMake option ACT_PAIR_UNROLL
constexpr size_t pairUnroll = ACT_PAIR_UNROLL;
#else
//! The unroll factor of the pair loops, the default of the SIMD type
constexpr size_t pairUnroll = simd::pairUnrollDefault;
#endif
static_assert(pairUnroll >= 1 && pairUnroll <= 16, "The unroll factor of the pair loops should be 1 to 16");

/*! \brief Compute one pair interaction for all conformations
 * The loop over conformations is unrolled pairUnroll times, such that the
 * instructions of that many SIMD vectors of conformations are available to
 * the execution units at once and the loop overhead is shared. Each
 * conformation is computed as without unrolling. The remaining SIMD
 * vectors, fewer than pairUnroll, are computed one at a time.
 * \tparam V The variant of the kernel, see pairVariants
 * The other parameters are those of computePair.
 */
template <typename Kernel, bool Forces, int V, typename T, typename P>
static void computePairConformations(const P          &pp,
                                     size_t            stride,
                                     size_t            nslot,
                                     const Coordinate *x,
                                     T                *f,
                                     double           *energies)
{
    constexpr size_t width = simd::SimdTraits<T>::width;
    size_t           c     = 0;
    for (; c + pairUnroll*width <= nslot; c += pairUnroll*width)
    {
        // The vectors in increasing order
        [&]<size_t... u>(std::index_sequence<u...>)
        {
            (computePair<Kernel, Forces, V>(pp, stride, c + u*width, x, f, energies), ...);
        }(std::make_index_sequence<pairUnroll>{});
    }
    for (; c < nslot; c += width)
    {
        computePair<Kernel, Forces, V>(pp, stride, c, x, f, energies);
    }
}

/*! \brief Compute one pair interaction with the variant of its kernel
 * \tparam V The first variant to test, see pairVariants
 * The other parameters are those of computePair.
 */
template <typename Kernel, bool Forces, int V = 0, typename T, typename P>
static void dispatchPairVariant(const P          &pp,
                                size_t            stride,
                                size_t            nslot,
                                const Coordinate *x,
                                T                *f,
                                double           *energies)
{
    if constexpr (V + 1 < pairVariants<Kernel>())
    {
        if (pp.variant != V)
        {
            dispatchPairVariant<Kernel, Forces, V + 1>(pp, stride, nslot, x, f, energies);
            return;
        }
    }
    computePairConformations<Kernel, Forces, V>(pp, stride, nslot, x, f, energies);
}

/*! \brief Compute a pair potential for all conformations
 * \tparam       Kernel   The potential
 * \param[in]    entries  The interactions
 * \param[in]    atoms    The atoms
 * \param[in]    epsilonr Relative dielectric constant
 * \param[in]    stride   Distance between the rows of the arrays
 * \param[in]    nslot    Number of slots to compute, a multiple of the SIMD width, at most stride
 * Without forces the compiler removes their computation from the kernel,
 * since the force is not used.
 * \tparam       Forces   Whether to compute forces
 * \param[in]    x        Coordinates
 * \param[inout] f        Forces, not used if Forces is false
 * \param[inout] energies Energies
 */
template <typename Kernel, bool Forces, typename Range, typename T>
void computePairs(const Range                &entries,
                  const std::vector<ActAtom> &atoms,
                  double                      epsilonr,
                  size_t                      stride,
                  size_t                      nslot,
                  const Coordinate           *x,
                  T                          *f,
                  double                     *energies)
{
    // Kept between calls, such that the memory is used again
    using P = PairParamsN<pairParams<Kernel>()>;
    static thread_local std::vector<P> pairs;
    pairs.clear();
    for (const auto &b : entries)
    {
        const auto          &entry = *b.operator->();
        P                    pp;
        pp.i = DIM*entry.atomIndices()[0]*stride;
        pp.j = DIM*entry.atomIndices()[1]*stride;
        if (Kernel::prepare(entry, atoms, epsilonr, pp.p))
        {
            if constexpr (pairVariants<Kernel>() > 1)
            {
                pp.variant = Kernel::variant(pp.p);
            }
            else
            {
                pp.variant = 0;
            }
            pairs.push_back(pp);
        }
    }
    // The interactions in the same order as without variants, such that
    // the forces and energies are summed in the same order
    for (const auto &pp : pairs)
    {
        dispatchPairVariant<Kernel, Forces>(pp, stride, nslot, x, f, energies);
    }
}

//! The angle potentials of computeAngles
enum class AngleKind
{
    //! Harmonic in the angle
    Harmonic,
    //! A polynomial of the fourth order in the deviation of the angle
    Quartic,
    //! Harmonic in the angle and in the distance of the outer atoms
    UreyBradley
};

//! A harmonic, quartic or Urey-Bradley angle with prepared parameters
struct AngleParams
{
    //! Offsets of the coordinates of the three atoms
    size_t i, j, k;
    //! The reference angle
    double theta0;
    //! The force constant of a harmonic or Urey-Bradley angle
    double kt;
    //! The coefficients of a quartic angle, that of the constant term first
    double c[5];
    //! The reference distance and the force constant of the outer atoms of a Urey-Bradley angle
    double r13, kub;
};

/*! \brief Compute harmonic, quartic or Urey-Bradley angles for all conformations
 * As angles_simd in GROMACS, the cosine of the angle is computed from the
 * vectors and the angle with a SIMD arc cosine. The formulas are those of
 * angleOne, quarticAngleOne and ureyBradleyOne in forces_simd.cpp.
 * \tparam       Forces   Whether to compute forces
 * \tparam       Kind     The potential
 * \param[in]    entries  The interactions
 * \param[in]    stride   Distance between the rows of the arrays
 * \param[in]    nslot    Number of slots to compute, a multiple of the SIMD width, at most stride
 * \param[in]    x        Coordinates
 * \param[inout] f        Forces, not used if Forces is false
 * \param[inout] energies Energies
 */
template <bool Forces, AngleKind Kind, typename T>
void computeAngles(TopologyEntryRange         entries,
                   size_t                     stride,
                   size_t                     nslot,
                   const Coordinate          *x,
                   T                         *f,
                   double                    *energies)
{
    using S = simd::Simd<T>;
    // Kept between calls, such that the memory is used again
    static thread_local std::vector<AngleParams> angles;
    angles.clear();
    for (const auto &b : entries)
    {
        const TopologyEntry &entry   = *b.operator->();
        auto                &indices = entry.atomIndices();
        auto                &params  = entry.params();
        if constexpr (Kind == AngleKind::Quartic)
        {
            angles.push_back({ DIM*indices[0]*stride, DIM*indices[1]*stride, DIM*indices[2]*stride,
                               params[qaANGLE], 0.0,
                               { params[qaC0], params[qaC1], params[qaC2], params[qaC3], params[qaC4] }, 0.0, 0.0 });
        }
        else if constexpr (Kind == AngleKind::UreyBradley)
        {
            angles.push_back({ DIM*indices[0]*stride, DIM*indices[1]*stride, DIM*indices[2]*stride,
                               params[ubANGLE], params[ubKT], { 0.0, 0.0, 0.0, 0.0, 0.0 },
                               params[ubR13], params[ubKUB] });
        }
        else
        {
            angles.push_back({ DIM*indices[0]*stride, DIM*indices[1]*stride, DIM*indices[2]*stride,
                               params[angleANGLE], params[angleKT], { 0.0, 0.0, 0.0, 0.0, 0.0 }, 0.0, 0.0 });
        }
    }
    for (const auto &a : angles)
    {
        [[maybe_unused]] double halfk   = 0.5*a.kt;
        [[maybe_unused]] double halfkub = 0.5*a.kub;
        for (size_t c = 0; c < nslot; c += simd::SimdTraits<T>::width)
        {
            S rij[DIM], rkj[DIM];
            S ip = 0.0, ipa = 0.0, ipb = 0.0;
            for (int m = 0; m < DIM; m++)
            {
                rij[m] = loadDifference<T>(x + a.i + m*stride + c, x + a.j + m*stride + c);
                rkj[m] = loadDifference<T>(x + a.k + m*stride + c, x + a.j + m*stride + c);
                ip     = simd::fma(rij[m], rkj[m], ip);
                ipa    = simd::fma(rij[m], rij[m], ipa);
                ipb    = simd::fma(rkj[m], rkj[m], ipb);
            }
            // As cos_angle, limited to [-1, 1]
            const S ipab  = ipa*ipb;
            S costh = simd::select(ipab > 0.0, ip*simd::invsqrt(ipab), 1.0);
            costh            = simd::min(simd::max(costh, -1.0), 1.0);
            const S dth   = simd::acos(costh) - a.theta0;
            if constexpr (Kind == AngleKind::Quartic)
            {
                addEnergy(energies + c, a.c[0] + dth*(a.c[1] + dth*(a.c[2] + dth*(a.c[3] + dth*a.c[4]))));
            }
            else
            {
                fmaEnergy(energies + c, S(halfk), dth*dth);
            }
            if constexpr (Kind == AngleKind::UreyBradley)
            {
                // The distance of the outer atoms, from their coordinates
                // as in ureyBradleyOne, a harmonic bond
                S rik[DIM] = { S(0.0), S(0.0), S(0.0) };
                S rik2     = 0.0;
                for (int m = 0; m < DIM; m++)
                {
                    rik[m] = loadDifference<T>(x + a.i + m*stride + c, x + a.k + m*stride + c);
                    rik2   = simd::fma(rik[m], rik[m], rik2);
                }
                const auto overlap = !(rik2 > 0.0);
                const S    rikinv  = simd::select(overlap, 0.0, simd::invsqrt(rik2));
                const S    dr      = rik2*rikinv - a.r13;
                fmaEnergy(energies + c, S(halfkub), dr*dr);
                if constexpr (Forces)
                {
                    // The scalar force divided by the distance, none for
                    // atoms on top of each other
                    const S fub = -a.kub*dr*rikinv;
                    for (int m = 0; m < DIM; m++)
                    {
                        T *fi = f + a.i + m*stride + c;
                        T *fk = f + a.k + m*stride + c;
                        simd::store(fi, simd::fma(fub, rik[m], simd::load(fi)));
                        simd::store(fk, simd::load(fk) - fub*rik[m]);
                    }
                }
            }
            if constexpr (Forces)
            {
                // Minus the derivative of the energy to the angle
                S fangle;
                if constexpr (Kind == AngleKind::Quartic)
                {
                    fangle = -(a.c[1] + dth*(2*a.c[2] + dth*(3*a.c[3] + dth*(4*a.c[4]))));
                }
                else
                {
                    fangle = -a.kt*dth;
                }
                // There is no force for angles of 0 and 180 degrees
                const S costh2 = costh*costh;
                const S st     = simd::select(costh2 < 1.0,
                                                       fangle*simd::invsqrt(1.0 - costh2), 0.0);
                const S sth    = st*costh;
                const S nrij_1 = simd::invsqrt(ipa);
                const S nrkj_1 = simd::invsqrt(ipb);
                const S cik    = st*nrij_1*nrkj_1;
                const S cii    = sth*nrij_1*nrij_1;
                const S ckk    = sth*nrkj_1*nrkj_1;
                for (int m = 0; m < DIM; m++)
                {
                    const S    f_im = -(cik*rkj[m] - cii*rij[m]);
                    const S    f_km = -(cik*rij[m] - ckk*rkj[m]);
                    const S    f_jm = -f_im - f_km;
                    T         *fi   = f + a.i + m*stride + c;
                    T         *fj   = f + a.j + m*stride + c;
                    T         *fk   = f + a.k + m*stride + c;
                    simd::store(fi, simd::load(fi) + f_im);
                    simd::store(fj, simd::load(fj) + f_jm);
                    simd::store(fk, simd::load(fk) + f_km);
                }
            }
        }
    }
}

//! A dihedral with prepared parameters
struct DihedralParams
{
    //! Offsets of the coordinates of the four atoms
    size_t i, j, k, l;
    //! Number of parameters
    size_t nparam;
    //! The parameters
    double c[fdihNR];
};

/*! \brief Prepare the dihedrals, with at most fdihNR parameters
 * \return the dihedrals, kept until the next call such that the memory is used again
 */
static const std::vector<DihedralParams> &prepareDihedrals(TopologyEntryRange         entries,
                                                           size_t                     stride)
{
    static thread_local std::vector<DihedralParams> dihedrals;
    dihedrals.clear();
    for (const auto &b : entries)
    {
        const TopologyEntry &entry   = *b.operator->();
        auto                &indices = entry.atomIndices();
        auto                &params  = entry.params();
        DihedralParams       dp      = { DIM*indices[0]*stride, DIM*indices[1]*stride,
                                         DIM*indices[2]*stride, DIM*indices[3]*stride,
                                         std::min(params.size(), static_cast<size_t>(fdihNR)), {} };
        for (size_t p = 0; p < dp.nparam; p++)
        {
            dp.c[p] = params[p];
        }
        dihedrals.push_back(dp);
    }
    return dihedrals;
}

//! The vectors of a dihedral, as in dih_angle in forces_simd.cpp
template <typename S>
struct DihedralVectors
{
    //! Vectors between the atoms
    S r_ij[DIM], r_kj[DIM], r_kl[DIM];
    //! Normals of the planes, m = r_ij x r_kj and n = r_kj x r_kl
    S m[DIM], n[DIM];
    //! Squared lengths of m, n and r_kj
    S iprm, iprn, nrkj2;
    //! Inner products m.n and r_ij.n
    S mn, ipr;
};

//! Compute the vectors of dihedral d for conformations c to c + width - 1, the width of the SIMD type
template <typename T>
static inline void dihedralVectors(const DihedralParams          &d,
                                   size_t                         stride,
                                   size_t                         c,
                                   const Coordinate              *x,
                                   DihedralVectors<simd::Simd<T>> *v)
{
    using S = simd::Simd<T>;
    for (int m = 0; m < DIM; m++)
    {
        v->r_ij[m] = loadDifference<T>(x + d.i + m*stride + c, x + d.j + m*stride + c);
        v->r_kj[m] = loadDifference<T>(x + d.k + m*stride + c, x + d.j + m*stride + c);
        v->r_kl[m] = loadDifference<T>(x + d.k + m*stride + c, x + d.l + m*stride + c);
    }
    const auto cprod = [](const S *a, const S *b, S *axb)
    {
        axb[XX] = a[YY]*b[ZZ] - a[ZZ]*b[YY];
        axb[YY] = a[ZZ]*b[XX] - a[XX]*b[ZZ];
        axb[ZZ] = a[XX]*b[YY] - a[YY]*b[XX];
    };
    cprod(v->r_ij, v->r_kj, v->m);
    cprod(v->r_kj, v->r_kl, v->n);
    v->iprm  = 0.0;
    v->iprn  = 0.0;
    v->nrkj2 = 0.0;
    v->mn    = 0.0;
    v->ipr   = 0.0;
    for (int m = 0; m < DIM; m++)
    {
        v->iprm  = simd::fma(v->m[m], v->m[m], v->iprm);
        v->iprn  = simd::fma(v->n[m], v->n[m], v->iprn);
        v->nrkj2 = simd::fma(v->r_kj[m], v->r_kj[m], v->nrkj2);
        v->mn    = simd::fma(v->m[m], v->n[m], v->mn);
        v->ipr   = simd::fma(v->r_ij[m], v->n[m], v->ipr);
    }
}

/*! \brief Add the forces of a dihedral, as do_dih_fup_noshiftf in forces_simd.cpp
 * \param[in]    d      The dihedral
 * \param[in]    stride Number of conformations
 * \param[in]    c      The first conformation
 * \param[in]    v      The vectors of the dihedral
 * \param[in]    nrkj   Length of r_kj
 * \param[in]    s      1/(|m| |n|), finite
 * \param[in]    ddphi  Derivative of the energy with respect to the angle
 * \param[inout] f      The forces
 */
/*! \brief The relative precision for the planes of dihedrals
 * For doubles as in the scalar code, which uses the precision of real.
 * \tparam T The floating point type of the kernel
 */
template <typename T>
static constexpr double dihedralEpsilon()
{
    return std::is_same_v<T, double> ? GMX_REAL_EPS : GMX_FLOAT_EPS;
}

template <typename T, typename S = simd::Simd<T>>
static inline void dihedralForces(const DihedralParams     &d,
                                  size_t                    stride,
                                  size_t                    c,
                                  const DihedralVectors<S> &v,
                                  S                         nrkj,
                                  S                         s,
                                  S                         ddphi,
                                  T                        *f)
{
    // There is no force if one of the planes is not defined
    S    toler  = v.nrkj2*dihedralEpsilon<T>();
    const auto ok     = v.iprm > toler && v.iprn > toler;
    S dd     = simd::select(ok, ddphi, 0.0)*nrkj;
    // 1/iprm and 1/iprn from s, such that there is no division
    S s2     = s*s;
    S a      = -dd*(s2*v.iprn);
    S b      = dd*(s2*v.iprm);
    S nrkj_2 = 1.0/simd::select(ok, v.nrkj2, 1.0);
    S p      = 0.0, q = 0.0;
    for (int m = 0; m < DIM; m++)
    {
        p = simd::fma(v.r_ij[m], v.r_kj[m], p);
        q = simd::fma(v.r_kl[m], v.r_kj[m], q);
    }
    p *= nrkj_2;
    q *= nrkj_2;
    for (int m = 0; m < DIM; m++)
    {
        S f_i  = a*v.m[m];
        S f_l  = b*v.n[m];
        S svec = p*f_i - q*f_l;
        T         *fi   = f + d.i + m*stride + c;
        T         *fj   = f + d.j + m*stride + c;
        T         *fk   = f + d.k + m*stride + c;
        T         *fl   = f + d.l + m*stride + c;
        simd::store(fi, simd::load(fi) + f_i);
        simd::store(fj, simd::load(fj) - (f_i - svec));
        simd::store(fk, simd::load(fk) - (f_l + svec));
        simd::store(fl, simd::load(fl) + f_l);
    }
}

/*! \brief 1/(|m| |n|) of a dihedral, 1 if one of the planes is not defined
 * \param[in] v The vectors of the dihedral
 */
template <typename S>
static inline S invNormProduct(const DihedralVectors<S> &v)
{
    S mn2 = v.iprm*v.iprn;
    return simd::invsqrt(simd::select(mn2 > 0.0, mn2, 1.0));
}

/*! \brief Compute Fourier dihedrals for all conformations
 * The energy is a polynomial in cos(phi), with phi = pi + psi and psi the
 * angle between the planes. Rather than computing psi with atan2 and then
 * its cosine and sine, as fourDihOne in forces_simd.cpp does, these are
 * computed from the vectors: cos(psi) = m.n/(|m| |n|) and, since
 * m x n = r_kj (r_ij.n), sin(psi) = |r_kj| (r_ij.n)/(|m| |n|). If one of
 * the planes is not defined psi is zero, as with atan2(0, 0).
 * \tparam       Forces   Whether to compute forces
 * \param[in]    entries  The interactions
 * \param[in]    stride   Distance between the rows of the arrays
 * \param[in]    nslot    Number of slots to compute, a multiple of the SIMD width, at most stride
 * \param[in]    x        Coordinates
 * \param[inout] f        Forces, not used if Forces is false
 * \param[inout] energies Energies
 */
template <bool Forces, typename T>
void computeFourierDihedrals(TopologyEntryRange         entries,
                             size_t                     stride,
                             size_t                     nslot,
                             const Coordinate          *x,
                             T                         *f,
                             double                    *energies)
{
    using S = simd::Simd<T>;
    for (const auto &d : prepareDihedrals(entries, stride))
    {
        for (size_t c = 0; c < nslot; c += simd::SimdTraits<T>::width)
        {
            DihedralVectors<S> v;
            dihedralVectors<T>(d, stride, c, x, &v);
            const S s       = invNormProduct(v);
            const S defined = v.iprm*v.iprn;
            const S cos_phi = -simd::select(defined > 0.0, v.mn*s, 1.0);
            // As in fourDihOne, energy sum_j c_j cos^j(phi) and its derivative
            S cosfac  = 1.0;
            S ener    = d.c[0];
            S dvdphi  = 0.0;
            for (size_t j = 1; j < d.nparam; j++)
            {
                dvdphi  = simd::fma(static_cast<double>(j)*d.c[j], cosfac, dvdphi);
                cosfac *= cos_phi;
                ener    = simd::fma(d.c[j], cosfac, ener);
            }
            addEnergy(energies + c, ener);
            if constexpr (Forces)
            {
                // -sin(phi) = sin(psi)
                const S nrkj = simd::sqrt(v.nrkj2);
                dvdphi *= nrkj*v.ipr*s;
                dihedralForces(d, stride, c, v, nrkj, s, dvdphi, f);
            }
        }
    }
}

/*! \brief The largest multiplicity of a proper dihedral of computeProperDihedrals
 * The cosine and sine of n phi are computed with a recurrence of n steps.
 */
constexpr int properMaxMultiplicity = 12;

/*! \brief Whether computeProperDihedrals can compute these proper dihedrals
 * \param[in] entries The interactions
 * \return whether all multiplicities are integers from 0 to properMaxMultiplicity
 */
static bool properMultiplicities(TopologyEntryRange entries)
{
    return std::all_of(entries.begin(), entries.end(), [](const auto &b)
                       {
                           const double mult = b->params()[pdihMULT];
                           return mult >= 0 && mult <= properMaxMultiplicity && mult == std::round(mult);
                       });
}

/*! \brief Compute proper dihedrals for all conformations
 * The energy is kphi (1 + cos(n phi - phi0)), as properOne in
 * forces_simd.cpp. The cosine and sine of phi are computed from the
 * vectors, as for the Fourier dihedrals, cos(phi) = m.n/(|m| |n|) and
 * sin(phi) = |r_kj| (r_ij.n)/(|m| |n|), with the sign of the angle of
 * dih_angle, and those of n phi from these with the recurrence of
 * cos((k + 1) phi) + i sin((k + 1) phi) = (cos(k phi) + i sin(k phi))
 * (cos(phi) + i sin(phi)). If one of the planes is not defined phi is
 * zero, as with atan2(0, 0). The multiplicities have to be integers, see
 * properMultiplicities.
 * \tparam       Forces   Whether to compute forces
 * \param[in]    entries  The interactions
 * \param[in]    stride   Distance between the rows of the arrays
 * \param[in]    nslot    Number of slots to compute, a multiple of the SIMD width, at most stride
 * \param[in]    x        Coordinates
 * \param[inout] f        Forces, not used if Forces is false
 * \param[inout] energies Energies
 */
template <bool Forces, typename T>
void computeProperDihedrals(TopologyEntryRange         entries,
                            size_t                     stride,
                            size_t                     nslot,
                            const Coordinate          *x,
                            T                         *f,
                            double                    *energies)
{
    using S = simd::Simd<T>;
    for (const auto &d : prepareDihedrals(entries, stride))
    {
        const double phi0 = d.c[pdihANGLE];
        const double kphi = d.c[pdihKP];
        const int    mult = static_cast<int>(d.c[pdihMULT]);
        const double cos0 = std::cos(phi0);
        const double sin0 = std::sin(phi0);
        for (size_t c = 0; c < nslot; c += simd::SimdTraits<T>::width)
        {
            DihedralVectors<S> v;
            dihedralVectors<T>(d, stride, c, x, &v);
            const S    s       = invNormProduct(v);
            const S    nrkj    = simd::sqrt(v.nrkj2);
            const auto defined = v.iprm*v.iprn > 0.0;
            const S    cphi    = simd::select(defined, v.mn*s, 1.0);
            const S    sphi    = simd::select(defined, nrkj*v.ipr*s, 0.0);
            // cos(n phi) and sin(n phi)
            S cn = 1.0;
            S sn = 0.0;
            for (int k = 0; k < mult; k++)
            {
                const S cnext = cn*cphi - sn*sphi;
                sn = sn*cphi + cn*sphi;
                cn = cnext;
            }
            // cos(n phi - phi0) and sin(n phi - phi0)
            const S cd = cn*cos0 + sn*sin0;
            const S sd = sn*cos0 - cn*sin0;
            addEnergy(energies + c, kphi*(1.0 + cd));
            if constexpr (Forces)
            {
                dihedralForces(d, stride, c, v, nrkj, s, (-kphi*mult)*sd, f);
            }
        }
    }
}

/*! \brief Compute harmonic improper dihedrals for all conformations
 * The angle is computed with a SIMD arc tangent, as in GROMACS. With
 * m x n = r_kj (r_ij.n), atan2(|r_kj| (r_ij.n), m.n) is the angle with
 * the sign of r_ij.n that dih_angle in forces_simd.cpp computes.
 * \tparam       Forces   Whether to compute forces
 * \param[in]    entries  The interactions
 * \param[in]    stride   Distance between the rows of the arrays
 * \param[in]    nslot    Number of slots to compute, a multiple of the SIMD width, at most stride
 * \param[in]    x        Coordinates
 * \param[inout] f        Forces, not used if Forces is false
 * \param[inout] energies Energies
 */
template <bool Forces, typename T>
void computeImproperDihedrals(TopologyEntryRange         entries,
                              size_t                     stride,
                              size_t                     nslot,
                              const Coordinate          *x,
                              T                         *f,
                              double                    *energies)
{
    using S = simd::Simd<T>;
    for (const auto &d : prepareDihedrals(entries, stride))
    {
        double kA    = d.c[idihKPHI];
        double halfk = 0.5*kA;
        for (size_t c = 0; c < nslot; c += simd::SimdTraits<T>::width)
        {
            DihedralVectors<S> v;
            dihedralVectors<T>(d, stride, c, x, &v);
            const S nrkj = simd::sqrt(v.nrkj2);
            const S phi  = simd::atan2(nrkj*v.ipr, v.mn);
            fmaEnergy(energies + c, halfk*phi, phi);
            if constexpr (Forces)
            {
                dihedralForces(d, stride, c, v, nrkj, invNormProduct(v), kA*phi, f);
            }
        }
    }
}

/*! \brief Compute one potential for all conformations, see computeExplicitSimd
 * \tparam T The floating point type of the coordinates and forces, the energies are double
 */
template <typename Range, typename T>
bool computeExplicitSimdT(Potential                   mypot,
                          const Range                &entries,
                          const std::vector<ActAtom> &atoms,
                          double                      epsilonr,
                          size_t                      stride,
                          size_t                      nslot,
                          const Coordinate           *x,
                          T                          *f,
                          double                     *energies,
                          bool                        forces)
{
    const auto pairs = [&](auto kernel)
    {
        if (forces)
        {
            computePairs<decltype(kernel), true>(entries, atoms, epsilonr, stride, nslot, x, f, energies);
        }
        else
        {
            computePairs<decltype(kernel), false>(entries, atoms, epsilonr, stride, nslot, x, f, energies);
        }
        return true;
    };
    switch (mypot)
    {
    case Potential::LJ12_6:               return pairs(LJ12_6{});
    case Potential::LJ12_6_4:             return pairs(LJ12_6_4{});
    case Potential::LJ8_6:                return pairs(LJ8_6{});
    case Potential::LJ14_7:               return pairs(LJ14_7{});
    case Potential::BORN_MAYER:           return pairs(BornMayer{});
    case Potential::SLATER_ISA:           return pairs(SlaterISA{});
    case Potential::MACDANIEL_SCHMIDT:    return pairs(DoubleExponential{});
    case Potential::WANG_BUCKINGHAM:      return pairs(WangBuckingham{});
    case Potential::BUCKINGHAM:           return pairs(Buckingham{});
    case Potential::GENERALIZED_BUCKINGHAM: return pairs(GeneralizedBuckingham{});
    case Potential::TANG_TOENNIES:        return pairs(TangToennies{});
    case Potential::TT2b:                 return pairs(TT2b{});
    case Potential::SLATER_ISA_TT:        return pairs(SlaterISATT{});
    case Potential::COULOMB_POINT:
    case Potential::COULOMB_GAUSSIAN:     return pairs(Coulomb{});
    case Potential::COULOMB_SLATER:
        if (!slaterFirstRow(atoms))
        {
            return false;
        }
        return pairs(CoulombSlater{});
    default:
        break;
    }
    // Bonded interactions, which are TopologyEntry objects
    if constexpr (!std::is_same_v<std::remove_cvref_t<Range>, PairRange>)
    {
        switch (mypot)
        {
        case Potential::POLARIZATION:         return pairs(Polarization{});
        case Potential::HARMONIC_BONDS:       return pairs(HarmonicBond{});
        case Potential::CUBIC_BONDS:          return pairs(CubicBond{});
        case Potential::MORSE_BONDS:          return pairs(MorseBond{});
        case Potential::HUA_BONDS:            return pairs(HuaBond{});
        case Potential::QUARTIC_BONDS:        return pairs(QuarticBond{});
        case Potential::HARMONIC_ANGLES:
            if (forces)
            {
                computeAngles<true, AngleKind::Harmonic>(entries, stride, nslot, x, f, energies);
            }
            else
            {
                computeAngles<false, AngleKind::Harmonic>(entries, stride, nslot, x, f, energies);
            }
            return true;
        case Potential::QUARTIC_ANGLES:
            if (forces)
            {
                computeAngles<true, AngleKind::Quartic>(entries, stride, nslot, x, f, energies);
            }
            else
            {
                computeAngles<false, AngleKind::Quartic>(entries, stride, nslot, x, f, energies);
            }
            return true;
        case Potential::UREY_BRADLEY_ANGLES:
            if (forces)
            {
                computeAngles<true, AngleKind::UreyBradley>(entries, stride, nslot, x, f, energies);
            }
            else
            {
                computeAngles<false, AngleKind::UreyBradley>(entries, stride, nslot, x, f, energies);
            }
            return true;
        case Potential::PROPER_DIHEDRALS:
            // Multiplicities that are not integers are left to properOne
            if (!properMultiplicities(entries))
            {
                return false;
            }
            if (forces)
            {
                computeProperDihedrals<true>(entries, stride, nslot, x, f, energies);
            }
            else
            {
                computeProperDihedrals<false>(entries, stride, nslot, x, f, energies);
            }
            return true;
        case Potential::FOURIER_DIHEDRALS:
            if (forces)
            {
                computeFourierDihedrals<true>(entries, stride, nslot, x, f, energies);
            }
            else
            {
                computeFourierDihedrals<false>(entries, stride, nslot, x, f, energies);
            }
            return true;
        case Potential::HARMONIC_DIHEDRALS:
            if (forces)
            {
                computeImproperDihedrals<true>(entries, stride, nslot, x, f, energies);
            }
            else
            {
                computeImproperDihedrals<false>(entries, stride, nslot, x, f, energies);
            }
            return true;
        default:
            break;
        }
    }
    return false;
}


/*! \brief The Coulomb integrals of Slater charges of the first row and point charges, see coulombKernelsExplicitSimdT
 * \return false if there are charges of other rows
 */
template <typename Range, typename T>
static bool slaterKernels(const Range                &entries,
                          const std::vector<ActAtom> &atoms,
                          size_t                      stride,
                          size_t                      nslot,
                          const Coordinate           *x,
                          const unsigned char        *terms,
                          T                          *kernel)
{
    using S = simd::Simd<T>;
    if (!slaterFirstRow(atoms))
    {
        return false;
    }
    std::vector<double> t(4*CoulombSlater::nterm);
    size_t              e = 0;
    for (const auto &b : entries)
    {
        const auto   &entry = *b.operator->();
        const auto   &ind   = entry.atomIndices();
        const auto   &atomi = atoms[ind[0]];
        const auto   &atomj = atoms[ind[1]];
        // As CoulombSlater::prepare, with charges of one
        const double  wi[2] = { atomi.row() > 0 ? atomi.zeta() : 0.0, atomi.rowVS() > 0 ? atomi.zetaVS() : 0.0 };
        const double  wj[2] = { atomj.row() > 0 ? atomj.zeta() : 0.0, atomj.rowVS() > 0 ? atomj.zetaVS() : 0.0 };
        for (int k = 0; k < 4; k++)
        {
            CoulombSlater::prepareTerm(1.0, wi[k/2], wj[k%2], t.data() + k*CoulombSlater::nterm);
        }
        const Coordinate *xi = x + DIM*ind[0]*stride;
        const Coordinate *xj = x + DIM*ind[1]*stride;
        for (size_t c = 0; c < nslot; c += simd::SimdTraits<T>::width)
        {
            S rsq = 0.0;
            for (int m = 0; m < DIM; m++)
            {
                const S dx = loadDifference<T>(xi + m*stride + c, xj + m*stride + c);
                rsq = simd::fma(dx, dx, rsq);
            }
            const S rinv = CoulombSlater::inverseDistance(rsq);
            const S r    = rsq*rinv;
            for (int k = 0; k < 4; k++)
            {
                if (terms[e] & (1 << k))
                {
                    simd::store(kernel + (4*e + k)*stride + c,
                                CoulombSlater::integral(t.data() + k*CoulombSlater::nterm, r, rinv));
                }
            }
        }
        e++;
    }
    return true;
}

/*! \brief The Coulomb energies for charges of one, see coulombKernelsExplicitSimd
 * \tparam T The floating point type of the coordinates and the energies
 */
template <typename Range, typename T>
bool coulombKernelsExplicitSimdT(Potential                   mypot,
                                 const Range                &entries,
                                 const std::vector<ActAtom> &atoms,
                                 size_t                      stride,
                                 size_t                      nslot,
                                 const Coordinate           *x,
                                 const unsigned char        *terms,
                                 T                          *kernel)
{
    using S = simd::Simd<T>;
    if (Potential::COULOMB_SLATER == mypot)
    {
        return slaterKernels(entries, atoms, stride, nslot, x, terms, kernel);
    }
    if (!(Potential::COULOMB_POINT == mypot || Potential::COULOMB_GAUSSIAN == mypot))
    {
        return false;
    }
    size_t e = 0;
    for (const auto &b : entries)
    {
        const auto          &entry  = *b.operator->();
        const auto          &ind    = entry.atomIndices();
        const double zi[2] = { atoms[ind[0]].zeta(), atoms[ind[0]].zetaVS() };
        const double zj[2] = { atoms[ind[1]].zeta(), atoms[ind[1]].zetaVS() };
        // The widths of the terms in the order of Coulomb::prepare
        double zeta[4];
        for(int a = 0; a < 2; a++)
        {
            for(int c = 0; c < 2; c++)
            {
                zeta[2*a + c] = Coulomb::combinedWidth(zi[a], zj[c]);
            }
        }
        const Coordinate *xi = x + DIM*ind[0]*stride;
        const Coordinate *xj = x + DIM*ind[1]*stride;
        for (size_t c = 0; c < nslot; c += simd::SimdTraits<T>::width)
        {
            S rsq = 0.0;
            for (int m = 0; m < DIM; m++)
            {
                const S dx = loadDifference<T>(xi + m*stride + c, xj + m*stride + c);
                rsq = simd::fma(dx, dx, rsq);
            }
            for (int k = 0; k < 4; k++)
            {
                if (!(terms[e] & (1 << k)))
                {
                    continue;
                }
                // A charge product of one, the energy is the kernel
                const double p[2] = { 1.0, zeta[k] };
                S            ek   = 0.0;
                S            fscal;
                if (zeta[k] == 0)
                {
                    Coulomb::compute<1>(p, rsq, &ek, &fscal);
                }
                else
                {
                    Coulomb::compute<2>(p, rsq, &ek, &fscal);
                }
                simd::store(kernel + (4*e + k)*stride + c, ek);
            }
        }
        e++;
    }
    return true;}

} // namespace

template <>
size_t explicitSimdWidth<double>()
{
    return simd::SimdTraits<double>::width;
}

template <>
size_t explicitSimdWidth<float>()
{
    return simd::SimdTraits<float>::width;
}

size_t explicitSimdPairUnroll()
{
    return pairUnroll;
}

ExplicitSimd explicitSimdType()
{
#if ACT_SIMD_AVX_512
    return ExplicitSimd::Avx512;
#elif ACT_SIMD_AVX2
    return ExplicitSimd::Avx2;
#else
    return ExplicitSimd::ArmNeon;
#endif
}

bool computeExplicitSimd(Potential                   mypot,
                         TopologyEntryRange          entries,
                         const std::vector<ActAtom> &atoms,
                         double                      epsilonr,
                         size_t                      stride,
                         size_t                      nslot,
                         const Coordinate           *x,
                         double                     *f,
                         double                     *energies,
                         bool                        forces)
{
    return computeExplicitSimdT(mypot, entries, atoms, epsilonr, stride, nslot, x, f, energies, forces);
}

bool computeExplicitSimd(Potential                   mypot,
                         TopologyEntryRange          entries,
                         const std::vector<ActAtom> &atoms,
                         double                      epsilonr,
                         size_t                      stride,
                         size_t                      nslot,
                         const Coordinate           *x,
                         float                      *f,
                         double                     *energies,
                         bool                        forces)
{
    return computeExplicitSimdT(mypot, entries, atoms, epsilonr, stride, nslot, x, f, energies, forces);
}

bool coulombKernelsExplicitSimd(Potential                   mypot,
                                TopologyEntryRange          entries,
                                const std::vector<ActAtom> &atoms,
                                size_t                      stride,
                                size_t                      nslot,
                                const Coordinate           *x,
                                const unsigned char        *terms,
                                double                     *kernel)
{
    return coulombKernelsExplicitSimdT(mypot, entries, atoms, stride, nslot, x, terms, kernel);
}

bool coulombKernelsExplicitSimd(Potential                   mypot,
                                TopologyEntryRange          entries,
                                const std::vector<ActAtom> &atoms,
                                size_t                      stride,
                                size_t                      nslot,
                                const Coordinate           *x,
                                const unsigned char        *terms,
                                float                      *kernel)
{
    return coulombKernelsExplicitSimdT(mypot, entries, atoms, stride, nslot, x, terms, kernel);
}

bool computeExplicitSimd(Potential                   mypot,
                         const PairRange            &entries,
                         const std::vector<ActAtom> &atoms,
                         double                      epsilonr,
                         size_t                      stride,
                         size_t                      nslot,
                         const Coordinate           *x,
                         double                     *f,
                         double                     *energies,
                         bool                        forces)
{
    return computeExplicitSimdT(mypot, entries, atoms, epsilonr, stride, nslot, x, f, energies, forces);
}

bool computeExplicitSimd(Potential                   mypot,
                         const PairRange            &entries,
                         const std::vector<ActAtom> &atoms,
                         double                      epsilonr,
                         size_t                      stride,
                         size_t                      nslot,
                         const Coordinate           *x,
                         float                      *f,
                         double                     *energies,
                         bool                        forces)
{
    return computeExplicitSimdT(mypot, entries, atoms, epsilonr, stride, nslot, x, f, energies, forces);
}

bool coulombKernelsExplicitSimd(Potential                   mypot,
                                const PairRange            &entries,
                                const std::vector<ActAtom> &atoms,
                                size_t                      stride,
                                size_t                      nslot,
                                const Coordinate           *x,
                                const unsigned char        *terms,
                                double                     *kernel)
{
    return coulombKernelsExplicitSimdT(mypot, entries, atoms, stride, nslot, x, terms, kernel);
}

bool coulombKernelsExplicitSimd(Potential                   mypot,
                                const PairRange            &entries,
                                const std::vector<ActAtom> &atoms,
                                size_t                      stride,
                                size_t                      nslot,
                                const Coordinate           *x,
                                const unsigned char        *terms,
                                float                      *kernel)
{
    return coulombKernelsExplicitSimdT(mypot, entries, atoms, stride, nslot, x, terms, kernel);
}

bool addB2TermsExplicitSimd(size_t        nT,
                            const double *beta,
                            double        energy,
                            bool          overlap,
                            double        weight,
                            const double  wx[8],
                            double       *s,
                            size_t        stride,
                            bool          derivatives)
{
    using simd::SimdBool;
    using simd::SimdDouble;
    SimdDouble e(energy);
    SimdDouble w(weight);
    SimdDouble zero(0.0);
    SimdDouble one(1.0);
    SimdDouble ybMax(overlap ? -HUGE_VAL : 700.0);
    SimdDouble wxs[8];
    for(int k = 0; k < 8; k++)
    {
        wxs[k] = SimdDouble(wx[k]);
    }
    for(size_t t = 0; t < nT; t += simd::simdWidth)
    {
        SimdDouble b     = simd::load(beta + t);
        SimdBool   valid = b > zero;
        SimdDouble yb    = e*b;
        SimdDouble g     = simd::select(valid && yb < ybMax, simd::exp(-yb), zero);
        double    *st    = s + t;
        simd::store(st, simd::load(st) + simd::select(valid, w*(g - one), zero));
        // With g zero the terms are zero, since the wx are finite
        for(int k = 0; k < 8; k++)
        {
            double *sk = st + (k + 1)*stride;
            simd::store(sk, simd::fma(g, wxs[k], simd::load(sk)));
        }
        double *sn = st + 9*stride;
        simd::store(sn, simd::load(sn) + simd::select(valid, w, zero));
        if (derivatives)
        {
            // The energy times g and its square times g, zero with g zero
            SimdDouble ug  = simd::select(g > zero, e*g, zero);
            SimdDouble u2g = simd::select(g > zero, e*ug, zero);
            double    *s1  = st + 10*stride;
            double    *s2  = st + 19*stride;
            simd::store(s1, simd::fma(ug, w, simd::load(s1)));
            simd::store(s2, simd::fma(u2g, w, simd::load(s2)));
            for(int k = 0; k < 8; k++)
            {
                double *s1k = s1 + (k + 1)*stride;
                double *s2k = s2 + (k + 1)*stride;
                simd::store(s1k, simd::fma(ug, wxs[k], simd::load(s1k)));
                simd::store(s2k, simd::fma(u2g, wxs[k], simd::load(s2k)));
            }
        }
    }
    return true;
}

} // namespace alexandria

#else

namespace alexandria
{

template <>
size_t explicitSimdWidth<double>()
{
    return 1;
}

template <>
size_t explicitSimdWidth<float>()
{
    return 1;
}

size_t explicitSimdPairUnroll()
{
    return 1;
}

ExplicitSimd explicitSimdType()
{
    return ExplicitSimd::None;
}

bool computeExplicitSimd(Potential, TopologyEntryRange, const std::vector<ActAtom> &,
                         double, size_t, size_t, const Coordinate *, double *, double *, bool)
{
    return false;
}

bool computeExplicitSimd(Potential, TopologyEntryRange, const std::vector<ActAtom> &,
                         double, size_t, size_t, const Coordinate *, float *, double *, bool)
{
    return false;
}

bool addB2TermsExplicitSimd(size_t, const double *, double, bool, double, const double[8],
                            double *, size_t, bool)
{
    return false;
}

bool coulombKernelsExplicitSimd(Potential, TopologyEntryRange, const std::vector<ActAtom> &, size_t, size_t,
                                const Coordinate *, const unsigned char *, double *)
{
    return false;
}

bool coulombKernelsExplicitSimd(Potential, TopologyEntryRange, const std::vector<ActAtom> &, size_t, size_t,
                                const Coordinate *, const unsigned char *, float *)
{
    return false;
}

bool computeExplicitSimd(Potential, const PairRange &, const std::vector<ActAtom> &,
                         double, size_t, size_t, const Coordinate *, double *, double *, bool)
{
    return false;
}

bool computeExplicitSimd(Potential, const PairRange &, const std::vector<ActAtom> &,
                         double, size_t, size_t, const Coordinate *, float *, double *, bool)
{
    return false;
}

bool coulombKernelsExplicitSimd(Potential, const PairRange &, const std::vector<ActAtom> &, size_t, size_t,
                                const Coordinate *, const unsigned char *, double *)
{
    return false;
}

bool coulombKernelsExplicitSimd(Potential, const PairRange &, const std::vector<ActAtom> &, size_t, size_t,
                                const Coordinate *, const unsigned char *, float *)
{
    return false;
}

} // namespace alexandria

#endif
