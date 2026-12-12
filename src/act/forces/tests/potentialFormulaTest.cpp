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
 * Tests of the energies of the potentials against their formulas, at
 * characteristic points and through relations between the potentials.
 * The other tests compare the forces to the energies and the routines to
 * each other, and keep the energies as reference data.
 *
 * \ingroup group_forces_tests
 */
#include "actpre.h"

#include <cmath>
#include <functional>
#include <gtest/gtest.h>
#include <string>
#include <utility>
#include <vector>

#include "../forces_simd.h"
#include "act/basics/act_particle.h"
#include "act/basics/interactiontype.h"
#include "act/forcefield/potential.h"
#include "act/forces/conformationdata.h"
#include "act/forces/simd_information.h"
#include "act/molprop/topologyentry.h"
#include "act/topology/actatom.h"
#include "gromacs/math/functions.h"
#include "gromacs/math/vectypes.h"
#include "gromacs/utility/stringutil.h"
#include "testutils/testasserts.h"

namespace alexandria
{

namespace
{

//! Energy and force of two atoms
struct PairValue
{
    //! The distance between the atoms in nm
    double r;
    //! The potential energy in kJ/mol
    double energy;
    //! Minus the derivative of the energy to the distance in kJ/mol nm
    double force;
};

//! The routines: one conformation at a time, loops for the compiler to vectorize and explicit SIMD
const int numberOfRoutines = 3;

//! \return the name of a routine
const char *routineName(int routine)
{
    const char *names[numberOfRoutines] = { "one conformation at a time", "vectorized by the compiler",
                                            "explicit SIMD" };
    return names[routine];
}

/*! \brief Energy and force of a potential between two atoms
 * \param[in] mypot     The potential
 * \param[in] params    Its parameters
 * \param[in] distances The distances between the atoms in nm, each one is a conformation
 * \param[in] routine   The routine, explicit SIMD is only used if it is available
 * \return for each distance the energy and the force along the line between the atoms
 */
std::vector<PairValue> pairValues(Potential                  mypot,
                                  const std::vector<double> &params,
                                  const std::vector<double> &distances,
                                  int                        routine)
{
    std::vector<ActAtom> atoms;
    for (int i = 0; i < 2; i++)
    {
        atoms.emplace_back("A", "C", "c", ActParticle::Atom, 6, 12.0, 0.0, 1);
    }
    TopologyEntryVector entries;
    TopologyEntry       te;
    te.addAtom(0);
    te.addAtom(1);
    te.setParams(params);
    entries.emplace_back(std::move(te));
    // The first atom in the origin, the second in a direction that is not an axis
    const double           unit[DIM] = { 0.6, 0.0, 0.8 };
    ConformationData       coords;
    std::vector<PairValue> values(distances.size());
    coords.confs.resize(distances.size());
    for (size_t c = 0; c < distances.size(); c++)
    {
        std::vector<gmx::RVec> x(2, { 0, 0, 0 });
        double                 r2 = 0;
        for (int m = 0; m < DIM; m++)
        {
            x[1][m] = unit[m]*distances[c];
            // In single precision the distance is not exactly the one asked for
            r2     += gmx::square(static_cast<double>(x[1][m]));
        }
        values[c].r = std::sqrt(r2);
        coords.setX(c, x);
    }
    bool explicitSimd = setUseExplicitSimd(2 == routine);
    computePotential(nullptr, mypot, entries, atoms, &coords, 1, routine > 0);
    setUseExplicitSimd(explicitSimd);
    for (size_t c = 0; c < distances.size(); c++)
    {
        values[c].energy = coords.energies.energies(c).at(InteractionType::EPOT);
        values[c].force  = 0;
        const auto f     = coords.f(c).toRVec();
        for (int m = 0; m < DIM; m++)
        {
            values[c].force += unit[m]*f[1][m];
            // Newton's third law
            EXPECT_NEAR(-f[0][m], f[1][m], 1e-5*(1 + std::abs(f[1][m])));
        }
    }
    return values;
}

/*! \brief Compare the energy of a potential with a formula for all routines
 * \param[in] mypot     The potential
 * \param[in] params    Its parameters
 * \param[in] distances The distances between the atoms in nm
 * \param[in] formula   The energy in kJ/mol as a function of the distance
 * \param[in] scale     An energy in kJ/mol, the tolerance is relative to
 *                      this and to the energy
 */
void checkFormula(Potential                            mypot,
                  const std::vector<double>           &params,
                  const std::vector<double>           &distances,
                  const std::function<double(double)> &formula,
                  double                               scale = 0)
{
    const double toler = gmx::test::precisionTolerance(1e-12, 3e-5);
    for (int routine = 0; routine < numberOfRoutines; routine++)
    {
        const auto values = pairValues(mypot, params, distances, routine);
        for (const auto &v : values)
        {
            const double expected = formula(v.r);
            EXPECT_NEAR(expected, v.energy, toler*(scale + std::abs(expected)))
                << potentialToString(mypot) << " at " << v.r << " nm, " << routineName(routine);
        }
    }
}

/*! \brief Check that two potentials give the same energies and forces for all routines
 * \param[in] pot1      The first potential
 * \param[in] params1   Its parameters
 * \param[in] pot2      The second potential
 * \param[in] params2   Its parameters
 * \param[in] distances The distances between the atoms in nm
 * \param[in] factor    The first is this factor times the second
 */
void checkSame(Potential                  pot1,
               const std::vector<double> &params1,
               Potential                  pot2,
               const std::vector<double> &params2,
               const std::vector<double> &distances,
               double                     factor = 1)
{
    const double toler = gmx::test::precisionTolerance(1e-12, 3e-5);
    for (int routine = 0; routine < numberOfRoutines; routine++)
    {
        const auto v1 = pairValues(pot1, params1, distances, routine);
        const auto v2 = pairValues(pot2, params2, distances, routine);
        for (size_t c = 0; c < distances.size(); c++)
        {
            EXPECT_NE(0, v1[c].energy);
            EXPECT_NEAR(factor*v2[c].energy, v1[c].energy, toler*std::abs(v1[c].energy))
                << potentialToString(pot1) << " and " << potentialToString(pot2) << " at "
                << v1[c].r << " nm, " << routineName(routine);
            EXPECT_NEAR(factor*v2[c].force, v1[c].force, toler*std::abs(v1[c].force))
                << potentialToString(pot1) << " and " << potentialToString(pot2) << " at "
                << v1[c].r << " nm, " << routineName(routine);
        }
    }
}

//! Distances for comparing formulas, from repulsive to the tail
const std::vector<double> manyDistances = { 0.18, 0.25, 0.3, 0.33, 0.4, 0.55, 0.9, 1.7 };

/* Test: The van der Waals potentials with a well depth epsilon have the
 * energy -epsilon at their minimum, where the force is zero. The minimum
 * is at 2^(1/6) sigma for Lennard-Jones 12-6 and at sigma or rmin for the
 * others. The energy is higher on both sides and vanishes far away, for
 * the generalized Buckingham potential as r^-delta.
 * The buffered 14-7 potential is -epsilon at sigma for all gamma and
 * delta, but that is the minimum only if the two are equal: the
 * derivative there is 7 epsilon/sigma (1/(1+delta) - 1/(1+gamma)).
 */
TEST(PotentialFormulaTest, VanDerWaalsMinimum)
{
    struct Well
    {
        Potential           mypot;
        std::vector<double> params;
        //! The distance of the minimum and the largest energy at 60 times that distance
        double              rmin, far;
    };
    const double sigma = 0.31, epsilon = 0.7;
    const std::vector<Well> wells = {
        { Potential::LJ12_6,                 { sigma, epsilon },           std::pow(2.0, 1.0/6.0)*sigma, 1e-6 },
        { Potential::LJ8_6,                  { sigma, epsilon },           sigma, 1e-6 },
        { Potential::LJ14_7,                 { sigma, epsilon, 0.1, 0.1 }, sigma, 1e-6 },
        { Potential::WANG_BUCKINGHAM,        { sigma, epsilon, 11 },       sigma, 1e-6 },
        { Potential::GENERALIZED_BUCKINGHAM, { sigma, epsilon, 12, 8 },    sigma, 1e-6 },
        { Potential::GENERALIZED_BUCKINGHAM, { sigma, epsilon, 14, 0.39 }, sigma, 1/(1 + std::pow(60, 0.39)) }
    };
    const double toler  = gmx::test::precisionTolerance(1e-12, 3e-5);
    // The force is the curvature, some hundred epsilon/rmin^2, times the error in the distance
    const double ftoler = gmx::test::precisionTolerance(1e-10, 1e-4);
    for (const auto &w : wells)
    {
        for (int routine = 0; routine < numberOfRoutines; routine++)
        {
            SCOPED_TRACE(gmx::formatString("%s delta %g, %s", potentialToString(w.mypot).c_str(),
                                           w.params.back(), routineName(routine)));
            const auto v = pairValues(w.mypot, w.params,
                                      { w.rmin, 0.98*w.rmin, 1.02*w.rmin, 0.5*w.rmin, 60*w.rmin }, routine);
            EXPECT_NEAR(-epsilon, v[0].energy, toler*epsilon);
            EXPECT_NEAR(0, v[0].force, ftoler*epsilon/w.rmin);
            // Higher on both sides, pushing back to the minimum
            EXPECT_GT(v[1].energy, v[0].energy);
            EXPECT_GT(v[2].energy, v[0].energy);
            EXPECT_GT(v[1].force, 0);
            EXPECT_LT(v[2].force, 0);
            // Repulsive at half the distance
            EXPECT_GT(v[3].energy, epsilon);
            EXPECT_GT(v[3].force, 0);
            // Attractive and almost nothing far away
            EXPECT_LT(v[4].energy, 0);
            EXPECT_GT(v[4].energy, -1.01*w.far*epsilon);
        }
    }
    // Lennard-Jones 12-6 is zero at sigma
    checkFormula(Potential::LJ12_6, { sigma, epsilon }, { sigma }, [](double) { return 0.0; }, epsilon);
    // The buffered 14-7 potential with the parameters of Halgren
    const double gamma = 0.12, delta = 0.07;
    for (int routine = 0; routine < numberOfRoutines; routine++)
    {
        SCOPED_TRACE(routineName(routine));
        const auto v = pairValues(Potential::LJ14_7, { sigma, epsilon, gamma, delta }, { sigma }, routine);
        EXPECT_NEAR(-epsilon, v[0].energy, toler*epsilon);
        const double force = -7*epsilon/sigma*(1/(1 + delta) - 1/(1 + gamma));
        EXPECT_NEAR(force, v[0].force, ftoler*epsilon/sigma);
    }
}

/* Test: The Lennard-Jones potentials against their formulas:
 * 4 epsilon ((sigma/r)^12 - (sigma/r)^6), the same minus gamma/r^4,
 * epsilon (3 (sigma/r)^8 - 4 (sigma/r)^6) and the buffered 14-7
 * potential of Halgren.
 */
TEST(PotentialFormulaTest, LennardJones)
{
    const double sigma = 0.31, epsilon = 0.7, gamma = 0.12, delta = 0.07, c4 = 0.0003;
    auto lj126 = [&](double r)
    {
        const double s6 = std::pow(sigma/r, 6);
        return 4*epsilon*(s6*s6 - s6);
    };
    checkFormula(Potential::LJ12_6, { sigma, epsilon }, manyDistances, lj126);
    checkFormula(Potential::LJ12_6_4, { sigma, epsilon, c4 }, manyDistances,
                 [&](double r) { return lj126(r) - c4/std::pow(r, 4); });
    checkSame(Potential::LJ12_6_4, { sigma, epsilon, 0 }, Potential::LJ12_6, { sigma, epsilon }, manyDistances);
    checkFormula(Potential::LJ8_6, { sigma, epsilon }, manyDistances,
                 [&](double r) { return epsilon*(3*std::pow(sigma/r, 8) - 4*std::pow(sigma/r, 6)); });
    checkFormula(Potential::LJ14_7, { sigma, epsilon, gamma, delta }, manyDistances,
                 [&](double r)
                 {
                     const double rho = r/sigma;
                     return epsilon*std::pow((1 + delta)/(rho + delta), 7)*((1 + gamma)/(std::pow(rho, 7) + gamma) - 2);
                 });
}

/* Test: The potentials with an exponential against their formulas.
 * Born-Mayer here is the attractive -A exp(-b r) of the charge transfer and
 * induction corrections, MacDaniel-Schmidt is the same with A1 - A2 for A.
 * Slater-ISA is A (1 + br + (br)^2/3) exp(-b r) and Buckingham
 * A exp(-b r) - C6/r^6.
 */
TEST(PotentialFormulaTest, Exponential)
{
    const double A = 20000, b = 30, c6 = 0.002;
    checkFormula(Potential::BORN_MAYER, { A, b, 0 }, manyDistances,
                 [&](double r) { return -A*std::exp(-b*r); });
    checkSame(Potential::MACDANIEL_SCHMIDT, { 3*A, 2*A, b }, Potential::BORN_MAYER, { A, b, 0 }, manyDistances);
    // More repulsion than attraction changes the sign
    checkSame(Potential::MACDANIEL_SCHMIDT, { 2*A, 3*A, b }, Potential::BORN_MAYER, { A, b, 0 }, manyDistances, -1);
    checkFormula(Potential::SLATER_ISA, { A, b, 0 }, manyDistances,
                 [&](double r) { return A*(1 + b*r + gmx::square(b*r)/3)*std::exp(-b*r); });
    checkFormula(Potential::BUCKINGHAM, { A, b, c6 }, manyDistances,
                 [&](double r) { return A*std::exp(-b*r) - c6/std::pow(r, 6); });
}

/* Test: Wang-Buckingham and generalized Buckingham against the formulas
 * of Wang et al., J. Chem. Theory Comput. 9 (2013) 452 and Werhahn et al.,
 * Chem. Phys. Lett. 619 (2015) 133, Eqn. 6.
 */
TEST(PotentialFormulaTest, ModifiedBuckingham)
{
    const double sigma = 0.31, epsilon = 0.7, gamma = 11;
    checkFormula(Potential::WANG_BUCKINGHAM, { sigma, epsilon, gamma }, manyDistances,
                 [&](double r)
                 {
                     const double s6 = std::pow(sigma, 6);
                     return 2*epsilon/(1 - 3/(gamma + 3))*(s6/(s6 + std::pow(r, 6)))*
                         (3/(gamma + 3)*std::exp(gamma*(1 - r/sigma)) - 1);
                 });
    for (double delta : { 8.0, 0.39 })
    {
        checkFormula(Potential::GENERALIZED_BUCKINGHAM, { sigma, epsilon, gamma, delta }, manyDistances,
                     [&](double r)
                     {
                         const double rho = r/sigma;
                         const double six = 2*gamma*(1 + std::pow(rho, 6));
                         return epsilon*((6 + delta)*std::exp(gamma*(1 - rho))/six -
                                         (6 + delta + 2*gamma)/six - 1/(1 + std::pow(rho, delta)));
                     });
    }
}

/*! \brief The damping function of Tang and Toennies
 * f_n(x) = 1 - exp(-x) sum_k=0^n x^k/k!, which for small x is computed
 * as exp(-x) sum_k>n x^k/k!, since the first form then loses all digits.
 * \param[in] n The power of the distance of the dispersion term
 * \param[in] x The exponent times the distance
 * \return the damping
 */
long double tangToenniesDamping(int n, long double x)
{
    long double term = 1, sum = 0;
    if (x > 3)
    {
        for (int k = 0; k <= n; k++)
        {
            sum  += term;
            term *= x/(k + 1);
        }
        return 1 - std::exp(-x)*sum;
    }
    for (int k = 0; k < n; k++)
    {
        term *= x/(k + 1);
    }
    // term is x^n/n!
    for (int k = n + 1; k < n + 60; k++)
    {
        term *= x/k;
        sum  += term;
    }
    return std::exp(-x)*sum;
}

/* Test: Tang-Toennies, A exp(-b r) - sum_n f_n(b r) C_n/r^n for n = 6, 8
 * and 10, from distances where the dispersion is damped away completely
 * to distances where it is not damped. With an exponent of its own for the
 * dispersion, and with the Slater-ISA repulsion.
 */
TEST(PotentialFormulaTest, TangToennies)
{
    const double A = 20000, b = 30, bdisp = 22, c6 = 0.002, c8 = 0.0002, c10 = 0.00002;
    // The exponent times the distance is between 0.02 and 60. In single
    // precision r^-10 is no longer a number below 1.5e-4 nm.
    const std::vector<double> distances = { 0.001, 0.003, 0.02, 0.08, 0.11, 0.2, 0.3, 0.45, 0.8, 2.0 };
    auto dispersion = [&](double bd, double r)
    {
        long double e = 0;
        const double cn[3] = { c6, c8, c10 };
        for (int m = 0; m < 3; m++)
        {
            const int n = 6 + 2*m;
            e -= tangToenniesDamping(n, bd*r)*cn[m]/std::pow(static_cast<long double>(r), n);
        }
        return static_cast<double>(e);
    };
    checkFormula(Potential::TANG_TOENNIES, { A, b, c6, c8, c10 }, distances,
                 [&](double r) { return A*std::exp(-b*r) + dispersion(b, r); });
    checkFormula(Potential::TT2b, { A, b, bdisp, c6, c8, c10 }, distances,
                 [&](double r) { return A*std::exp(-b*r) + dispersion(bdisp, r); });
    checkFormula(Potential::SLATER_ISA_TT, { A, b, bdisp, c6, c8, c10 }, distances,
                 [&](double r) { return A*(1 + b*r + gmx::square(b*r)/3)*std::exp(-b*r) + dispersion(bdisp, r); });
    // The same exponent twice is the potential with one exponent
    checkSame(Potential::TT2b, { A, b, b, c6, c8, c10 }, Potential::TANG_TOENNIES, { A, b, c6, c8, c10 }, distances);
    // Far away the dispersion is not damped
    checkFormula(Potential::TANG_TOENNIES, { A, b, c6, c8, c10 }, { 2.0, 3.0 },
                 [&](double r) { return -c6/std::pow(r, 6) - c8/std::pow(r, 8) - c10/std::pow(r, 10); });
    // Close by nothing remains of it: f_6 C6/r^6 goes to C6 b^7 r/7!
    const auto close = pairValues(Potential::TT2b, { 0, b, bdisp, c6, 0, 0 }, { 1e-3 }, 0);
    EXPECT_NEAR(-c6*std::pow(bdisp, 7)*close[0].r/5040, close[0].energy,
                0.03*c6*std::pow(bdisp, 7)*close[0].r/5040);
}

/* Test: The bond potentials. Harmonic: k (r - r0)^2/2 plus an energy.
 * Morse: De ((1 - exp(-beta (r - r0)))^2 - 1) + D0, which is D0 - De at
 * the bond length, D0 far away, and has the curvature 2 De beta^2. Hua:
 * De (((1 - x)/(1 - c x))^2 - 1) with x = exp(-b (r - r0)), which is
 * Morse for c = 0.
 */
TEST(PotentialFormulaTest, Bonds)
{
    const double              r0 = 0.11, kb = 250000, e0 = -340, De = 430, D0 = 25, beta = 19, c = 0.35;
    const std::vector<double> distances = { 0.07, 0.09, 0.105, r0, 0.115, 0.13, 0.2, 0.4 };
    checkFormula(Potential::HARMONIC_BONDS, { kb, r0, e0 }, distances,
                 [&](double r) { return 0.5*kb*gmx::square(r - r0) + e0; });
    checkFormula(Potential::MORSE_BONDS, { beta, De, D0, r0 }, distances,
                 [&](double r) { return De*(gmx::square(1 - std::exp(-beta*(r - r0))) - 1) + D0; }, De);
    checkFormula(Potential::HUA_BONDS, { De, beta, r0, c }, distances,
                 [&](double r)
                 {
                     const double x = std::exp(-beta*(r - r0));
                     return De*(gmx::square((1 - x)/(1 - c*x)) - 1);
                 }, De);
    checkSame(Potential::HUA_BONDS, { De, beta, r0, 0 }, Potential::MORSE_BONDS, { beta, De, 0, r0 },
              { 0.07, 0.09, 0.105, 0.115, 0.13, 0.2, 0.4 });
    const double toler  = gmx::test::precisionTolerance(1e-10, 1e-4);
    const double h      = 1e-4;
    for (int routine = 0; routine < numberOfRoutines; routine++)
    {
        SCOPED_TRACE(routineName(routine));
        const auto morse = pairValues(Potential::MORSE_BONDS, { beta, De, D0, r0 }, { r0, 5.0, r0 - h, r0 + h }, routine);
        EXPECT_NEAR(D0 - De, morse[0].energy, toler*De);
        EXPECT_NEAR(0, morse[0].force, toler*De*beta);
        EXPECT_NEAR(D0, morse[1].energy, toler*De);
        // The force constant from the forces at both sides of the minimum
        EXPECT_NEAR(2*De*beta*beta, (morse[2].force - morse[3].force)/(morse[3].r - morse[2].r),
                    gmx::test::precisionTolerance(1e-4, 1e-2)*2*De*beta*beta);
        const auto hua   = pairValues(Potential::HUA_BONDS, { De, beta, r0, c }, { r0, 5.0 }, routine);
        EXPECT_NEAR(-De, hua[0].energy, toler*De);
        EXPECT_NEAR(0, hua[0].force, toler*De*beta);
        EXPECT_NEAR(0, hua[1].energy, toler*De);
        const auto harm  = pairValues(Potential::HARMONIC_BONDS, { kb, r0, e0 }, { r0, r0 + 0.01 }, routine);
        EXPECT_NEAR(e0, harm[0].energy, toler*std::abs(e0));
        EXPECT_NEAR(-kb*(harm[1].r - r0), harm[1].force, gmx::test::precisionTolerance(1e-10, 1e-5)*kb*0.01);
    }
}

} // namespace

} // namespace alexandria
