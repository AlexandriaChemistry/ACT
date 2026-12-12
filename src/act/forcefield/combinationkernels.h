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
/*! \internal \file
 * \brief
 * The combination rules as functions for the processor and the GPU.
 *
 * The formulas of the combination rules exist only here. The processor
 * uses them through combinationrules.h, with the functions of the standard
 * library (StdMath), and GPU code can instantiate them with those of SYCL.
 * Therefore these functions do not throw and use no strings or containers:
 * the functions of combinationrules.h check the input and report errors.
 * The expressions are those that ACT used before, in the same order, such
 * that results do not change.
 *
 * \author David van der Spoel <david.vanderspoel@icm.uu.se>
 * \ingroup group_forcefield
 */
#ifndef ACT_FORCEFIELD_COMBINATIONKERNELS_H
#define ACT_FORCEFIELD_COMBINATIONKERNELS_H

#include <cmath>

namespace alexandria
{

//! The combination rules, see the manual for their equations
enum class CombRule {
    Geometric, Arithmetic, Volumetric, InverseSquare,
    HogervorstEpsilon, HogervorstSigma, Yang,
    WaldmanSigma, WaldmanEpsilon, HalgrenEpsilon,
    QiSigma, QiEpsilon, MasonGamma, Kronecker,
    GeneralizedMean
};

namespace combination
{

//! The mathematical functions of the standard library, for the processor
struct StdMath
{
    //! \return the square root of x
    static double sqrt(double x) { return std::sqrt(x); }
    //! \return x to the power y
    static double pow(double x, double y) { return std::pow(x, y); }
    //! \return the absolute value of x
    static double abs(double x) { return std::abs(x); }
    //! \return the exponential function of x
    static double exp(double x) { return std::exp(x); }
    //! \return the natural logarithm of x
    static double log(double x) { return std::log(x); }
    //! \return the natural logarithm of 1 + x, precise for a small x
    static double log1p(double x) { return std::log1p(x); }
    //! \return the hyperbolic sine of x
    static double sinh(double x) { return std::sinh(x); }
};

/*! \brief Combine two values with a rule that only needs these values
 * \tparam M     The mathematical functions, such as StdMath
 * \tparam T     The type of the values
 * \param[in]  rule The combination rule
 * \param[in]  x1   First value
 * \param[in]  x2   Second value
 * \param[out] ok   Whether the rule is one of these
 * \return The combined value, zero if not ok
 */
template <class M, typename T>
inline T two(CombRule rule, T x1, T x2, bool *ok)
{
    *ok = true;
    switch (rule)
    {
    case CombRule::Geometric:
        return M::sqrt(x1*x2);
    case CombRule::Arithmetic:
        return 0.5 * (x1 + x2);
    case CombRule::HogervorstEpsilon:
        // Zero, not 0/0, if both are zero
        if (x1 + x2 == 0)
        {
            return 0;
        }
        return (2.0 * x1 * x2)/( x1 + x2 );
    case CombRule::Yang:
        if (x1*x2 == 0)
        {
            return 0;
        }
        return ( x1 * x2 ) * ( x1 + x2 ) / (x1*x1 + x2*x2);
    case CombRule::WaldmanSigma:
        return M::pow(0.5*(M::pow(x1, 6) + M::pow(x2, 6)), (1.0/6.0));
    case CombRule::Volumetric:
        // Kriz2024a Eqn. 20
        return M::pow(0.5*(x1*x1*x1 + x2*x2*x2), (1.0/3.0));
    case CombRule::InverseSquare:
        // Kriz2024a Eqn. 21
        if (x1 == 0 || x2 == 0)
        {
            return 0;
        }
        else
        {
            T denom = 1/(x1*x1) + 1/(x2*x2);
            return M::sqrt(2/denom);
        }
    case CombRule::QiSigma:
        if (x1 == 0 && x2 == 0)
        {
            return 0;
        }
        // Qi2016a Eqn. 2
        return (x1*x1*x1+x2*x2*x2)/(x1*x1+x2*x2);
    case CombRule::HalgrenEpsilon:
    {
        // Halgren1992a, Eqn. 14, zero if both are zero
        T s = M::sqrt(x1) + M::sqrt(x2);
        if (s == 0)
        {
            return 0;
        }
        return 4*x1*x2/(s*s);
    }
    default:
        *ok = false;
        return 0;
    }
}

/*! \brief The sigma of Hogervorst1971a, for gamma1 and gamma2 larger than 6, which the caller checks
 * \tparam M The mathematical functions
 * \tparam T The type of the values
 * \return The combined sigma
 */
template <class M, typename T>
inline T hogervorstSigma(T e1, T e2, T g1, T g2, T s1, T s2)
{
    T    tempi = M::abs(e1 * g1 * (M::pow(s1, 6)) /(g1 - 6 ));
    T    tempj = M::abs(e2 * g2 * (M::pow(s2, 6)) /(g2 - 6  ));
    bool ok;
    T    gam12 = two<M>(CombRule::Arithmetic, g1, g2, &ok);
    T    eps12 = two<M>(CombRule::HogervorstEpsilon, e1, e2, &ok);
    if (0 == eps12)
    {
        return 0;
    }
    return M::pow((M::sqrt( tempi * tempj ) )* M::abs(gam12 - 6) / (gam12 * eps12), 1.0/6.0);
}

/*! \brief The epsilon of Waldman and Hagler, which Qi et al. use too (Qi2016a Eqn. 3)
 * \tparam M The mathematical functions
 * \tparam T The type of the values
 * \return The combined epsilon
 */
template <class M, typename T>
inline T waldmanEpsilon(T e1, T e2, T s1, T s2)
{
    T s13 = s1*s1*s1;
    T s23 = s2*s2*s2;
    if (s13 == 0 && s23 == 0)
    {
        return 0;
    }
    return M::sqrt( e1 * e2 ) * ( 2 * s13 * s23 / (s13*s13 + s23*s23));
}

/*! \brief The generalized mean, see https://en.wikipedia.org/wiki/Generalized_mean
 *
 * M_p = ((x1^p + x2^p)/2)^(1/p), which for p to zero becomes the geometric
 * mean. The formula as it stands loses precision for a small exponent,
 * the relative error being the machine precision divided by p, and gives
 * one for p = 0. Therefore it is computed in a form without the power 1/p:
 * with g = sqrt(x1 x2) and u = log(x2/x1)/2 the sum of the powers is
 * 2 g^p cosh(p u), such that
 *
 * M_p = g exp(log(cosh(p u))/p)
 *
 * which is the same function, precise for any exponent and without
 * overflow for a large one. The exponent of the exponential goes as
 * p u^2/2 for a small p, so M_p passes through the geometric mean at p = 0
 * without a step.
 *
 * If a value is zero the result is the limit of the formula: the other
 * value times 2^(-1/p) for p > 0, and zero otherwise, as for the harmonic
 * mean (p = -1). The values must not be negative; a negative value is
 * treated as zero.
 * \tparam M The mathematical functions
 * \tparam T The type of the values
 * \param[in] x1       First value, not negative
 * \param[in] x2       Second value, not negative
 * \param[in] exponent The exponent p
 * \return The combined value
 */
template <class M, typename T>
inline T generalizedMean(T x1, T x2, T exponent)
{
    const T ln2 = 0.693147180559945309417;
    if (!(x1 > 0 && x2 > 0))
    {
        const T xmax = x1 > x2 ? x1 : x2;
        if (exponent > 0 && xmax > 0)
        {
            return xmax*M::exp(-ln2/exponent);
        }
        return 0;
    }
    const T geometric = M::sqrt(x1*x2);
    if (exponent == 0)
    {
        return geometric;
    }
    // log(cosh(z)) of z = |p u|, which is an even function of z
    const T z = M::abs(exponent*0.5*M::log(x2/x1));
    T       logCosh;
    if (z < 1)
    {
        // cosh(z) - 1 = 2 sinh^2(z/2), without loss of precision for a small z
        const T sh = M::sinh(0.5*z);
        logCosh    = M::log1p(2*sh*sh);
    }
    else
    {
        // No overflow for a large z
        logCosh = z + M::log1p(M::exp(-2*z)) - ln2;
    }
    return geometric*M::exp(logCosh/exponent);
}

/*! \brief The gamma of Mason1955a
 * \tparam M The mathematical functions
 * \tparam T The type of the values
 * \return The combined gamma, zero if a sigma is zero
 */
template <class M, typename T>
inline T masonGamma(T g1, T g2, T s1, T s2)
{
    if (s1 == 0 || s2 == 0)
    {
        return 0;
    }
    T sigmaIJ = M::sqrt(s1*s2);
    return sigmaIJ * (0.5*((g1/s1)+(g2/s2)));
}

//! How the parameters of a potential are combined into those of a pair, see pairParameters
struct PairCombination
{
    /*! Whether the potential only has rules of two values, such as
     * BUCKINGHAM, then there are no positions of sigma, epsilon and gamma
     */
    bool simple  = true;
    //! The position of the distance, sigma or rmin, -1 if there is none
    int  dist    = -1;
    //! The position of epsilon, -1 if there is none
    int  epsilon = -1;
    //! The position of gamma, -1 if there is none
    int  gamma   = -1;
};

//! The result of pairParameters
enum class PairStatus
{
    //! The parameters were combined
    Ok,
    //! A rule cannot be used for these parameters, see combineTwo
    UnknownRule,
    //! A rule needs sigma and epsilon, which the potential does not have
    NeedsSigma,
    //! HogervorstSigma needs both gammas larger than 6
    GammaTooSmall
};

/*! \brief Combine the parameters of two particle types into those of the pair
 * As the rules of evalCombinationRule in combinationrules.cpp, which uses
 * this, with the parameters of each particle type in the same order.
 * \tparam M The mathematical functions
 * \param[in]  pc          How the potential combines its parameters
 * \param[in]  n           The number of parameters
 * \param[in]  rules       The combination rule of each parameter
 * \param[in]  exponents   The exponent of each parameter, for GeneralizedMean
 * \param[in]  vi          The parameters of the first particle type
 * \param[in]  vj          The parameters of the second particle type
 * \param[in]  includePair For Kronecker, whether the pair interacts
 * \param[out] out         The parameters of the pair
 * \param[out] bad         If not Ok, the parameter that could not be combined
 * \return Whether the parameters could be combined
 */
template <class M>
inline PairStatus pairParameters(const PairCombination &pc,
                                 int                    n,
                                 const CombRule        *rules,
                                 const double          *exponents,
                                 const double          *vi,
                                 const double          *vj,
                                 bool                   includePair,
                                 double                *out,
                                 int                   *bad)
{
    for (int k = 0; k < n; k++)
    {
        *bad = k;
        bool ok = true;
        if (pc.simple)
        {
            switch (rules[k])
            {
            case CombRule::Kronecker:
                out[k] = includePair ? two<M>(CombRule::Arithmetic, vi[k], vj[k], &ok) : 0;
                break;
            case CombRule::GeneralizedMean:
                out[k] = generalizedMean<M>(vi[k], vj[k], exponents[k]);
                break;
            case CombRule::HogervorstSigma:
            case CombRule::WaldmanEpsilon:
            case CombRule::QiEpsilon:
            case CombRule::MasonGamma:
                return PairStatus::NeedsSigma;
            default:
                out[k] = two<M>(rules[k], vi[k], vj[k], &ok);
                break;
            }
        }
        else
        {
            double ieps = vi[pc.epsilon];
            double jeps = vj[pc.epsilon];
            double igam = pc.gamma >= 0 ? vi[pc.gamma] : 0;
            double jgam = pc.gamma >= 0 ? vj[pc.gamma] : 0;
            double isig = vi[pc.dist];
            double jsig = vj[pc.dist];
            switch (rules[k])
            {
            case CombRule::GeneralizedMean:
                out[k] = generalizedMean<M>(vi[k], vj[k], exponents[k]);
                break;
            case CombRule::HogervorstSigma:
                if (igam <= 6 || jgam <= 6)
                {
                    return PairStatus::GammaTooSmall;
                }
                out[k] = hogervorstSigma<M>(ieps, jeps, igam, jgam, isig, jsig);
                break;
            case CombRule::WaldmanEpsilon:
            case CombRule::QiEpsilon:
                // Qi et al. use the epsilon of Waldman and Hagler, Eqn. 3 of Qi2016a
                out[k] = waldmanEpsilon<M>(ieps, jeps, isig, jsig);
                break;
            case CombRule::MasonGamma:
                out[k] = masonGamma<M>(igam, jgam, isig, jsig);
                break;
            default:
                out[k] = two<M>(rules[k], vi[k], vj[k], &ok);
                break;
            }
        }
        if (!ok)
        {
            return PairStatus::UnknownRule;
        }
    }
    return PairStatus::Ok;
}

} // namespace combination

} // namespace alexandria

#endif
