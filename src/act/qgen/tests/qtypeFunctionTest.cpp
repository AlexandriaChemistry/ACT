/*
 * This source file is part of the Alexandria Chemistry Toolkit.
 *
 * Copyright (C) 2025-2026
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
 * Tests charge property type enumeration conversions, polarizability
 * tensor computations, and multipole error handling in QtypeProps.
 * \author David van der Spoel <david.vanderspoel@icm.uu.se>
 */

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <gtest/gtest.h>
#include <vector>

#include "act/basics/act_particle.h"
#include "act/basics/msg_handler.h"
#include "act/molprop/molpropobservable.h"
#include "act/molprop/multipole_names.h"
#include "act/qgen/qtype.h"
#include "act/topology/actatom.h"
#include "gromacs/math/vectypes.h"
#include "gromacs/utility/exceptions.h"
#include "gromacs/utility/real.h"
#include "testutils/testasserts.h"


namespace alexandria
{

namespace
{

// ============================================================
// Tests for qPropertyType free functions
// ============================================================

TEST(QPropertyTypeTest, NameForACM)
{
    EXPECT_EQ("ACM", qPropertyTypeName(qPropertyType::ACM));
}

TEST(QPropertyTypeTest, NameForESP)
{
    EXPECT_EQ("ESP", qPropertyTypeName(qPropertyType::ESP));
}

TEST(QPropertyTypeTest, NameForElec)
{
    EXPECT_EQ("Electronic", qPropertyTypeName(qPropertyType::Elec));
}

TEST(QPropertyTypeTest, StringToQtypeACM)
{
    MsgHandler msghandler;
    EXPECT_EQ(qPropertyType::ACM, stringToQtype(&msghandler, "ACM"));
}

TEST(QPropertyTypeTest, StringToQtypeESP)
{
    MsgHandler msghandler;
    EXPECT_EQ(qPropertyType::ESP, stringToQtype(&msghandler, "ESP"));
}

TEST(QPropertyTypeTest, StringToQtypeElectronic)
{
    MsgHandler msghandler;
    EXPECT_EQ(qPropertyType::Elec, stringToQtype(&msghandler, "Electronic"));
}

TEST(QPropertyTypeTest, StringToQtypeInvalidThrows)
{
    MsgHandler msghandler;
    EXPECT_THROW(stringToQtype(&msghandler, "InvalidType"), gmx::InvalidInputError);
}

TEST(QPropertyTypeTest, StringToQtypeEmptyThrows)
{
    MsgHandler msghandler;
    EXPECT_THROW(stringToQtype(&msghandler, ""), gmx::InvalidInputError);
}

TEST(QPropertyTypeTest, QPropertyTypesMapComplete)
{
    auto &types = qPropertyTypes();
    EXPECT_EQ(3u, types.size());
    EXPECT_TRUE(types.find(qPropertyType::ACM)  != types.end());
    EXPECT_TRUE(types.find(qPropertyType::ESP)  != types.end());
    EXPECT_TRUE(types.find(qPropertyType::Elec) != types.end());
}

TEST(QPropertyTypeTest, RoundTripConversion)
{
    MsgHandler msghandler;
    for (const auto &entry : qPropertyTypes())
    {
        EXPECT_EQ(entry.first, stringToQtype(&msghandler, entry.second));
        EXPECT_EQ(entry.second, qPropertyTypeName(entry.first));
    }
}

// ============================================================
// Tests for QtypeProps - empty constructor and basic operations
// ============================================================

TEST(QtypePropsTest, EmptyConstructorDefaults)
{
    const QtypeProps qp;
    EXPECT_EQ(qPropertyType::ACM, qp.qtype());
    EXPECT_TRUE(qp.charge().empty());
    EXPECT_TRUE(qp.x().empty());
    EXPECT_FALSE(qp.hasPolarizability());
    EXPECT_DOUBLE_EQ(0.0, qp.isotropicPolarizability());
    EXPECT_DOUBLE_EQ(0.0, qp.anisotropicPolarizability());
}

TEST(QtypePropsTest, SetQtype)
{
    QtypeProps qp;
    qp.setQtype(qPropertyType::ESP);
    EXPECT_EQ(qPropertyType::ESP, qp.qtype());
    qp.setQtype(qPropertyType::Elec);
    EXPECT_EQ(qPropertyType::Elec, qp.qtype());
}

TEST(QtypePropsTest, HasMultipoleReturnsFalseBeforeInit)
{
    const QtypeProps qp;
    EXPECT_FALSE(qp.hasMultipole(MolPropObservable::DIPOLE));
    EXPECT_FALSE(qp.hasMultipole(MolPropObservable::QUADRUPOLE));
    EXPECT_FALSE(qp.hasMultipole(MolPropObservable::OCTUPOLE));
    EXPECT_FALSE(qp.hasMultipole(MolPropObservable::HEXADECAPOLE));
}

TEST(QtypePropsTest, HasMultipoleReturnsTrueAfterInit)
{
    QtypeProps qp;
    qp.initializeMoments();
    EXPECT_TRUE(qp.hasMultipole(MolPropObservable::DIPOLE));
    EXPECT_TRUE(qp.hasMultipole(MolPropObservable::QUADRUPOLE));
    EXPECT_TRUE(qp.hasMultipole(MolPropObservable::OCTUPOLE));
    EXPECT_TRUE(qp.hasMultipole(MolPropObservable::HEXADECAPOLE));
}

TEST(QtypePropsTest, GetMultipoleThrowsWhenNotPresent)
{
    MsgHandler msghandler;
    const QtypeProps qp;
    EXPECT_THROW(qp.getMultipole(&msghandler, MolPropObservable::DIPOLE), gmx::InvalidInputError);
}

TEST(QtypePropsTest, DipoleThrowsWhenNotPresent)
{
    MsgHandler msghandler;
    const QtypeProps qp;
    EXPECT_THROW(qp.dipole(&msghandler), gmx::InvalidInputError);
}

TEST(QtypePropsTest, SetMultipole)
{
    MsgHandler msghandler;
    QtypeProps qp;
    const std::vector<double> dipValues = { 1.0, 2.0, 3.0 };
    qp.setMultipole(&msghandler, MolPropObservable::DIPOLE, dipValues);
    EXPECT_TRUE(qp.hasMultipole(MolPropObservable::DIPOLE));
    auto retrieved = qp.getMultipole(&msghandler, MolPropObservable::DIPOLE);
    EXPECT_EQ(3u, retrieved.size());
    EXPECT_DOUBLE_EQ(1.0, retrieved[0]);
    EXPECT_DOUBLE_EQ(2.0, retrieved[1]);
    EXPECT_DOUBLE_EQ(3.0, retrieved[2]);
}

TEST(QtypePropsTest, SetMultipoleTwiceThrows)
{
    MsgHandler msghandler;
    QtypeProps qp;
    const std::vector<double> dipValues = { 1.0, 2.0, 3.0 };
    qp.setMultipole(&msghandler, MolPropObservable::DIPOLE, dipValues);
    EXPECT_THROW(qp.setMultipole(&msghandler, MolPropObservable::DIPOLE, dipValues), gmx::InvalidInputError);
}

TEST(QtypePropsTest, DipoleComputation)
{
    MsgHandler msghandler;
    QtypeProps qp;
    const std::vector<double> dipValues = { 3.0, 4.0, 0.0 };
    qp.setMultipole(&msghandler, MolPropObservable::DIPOLE, dipValues);
    EXPECT_DOUBLE_EQ(5.0, qp.dipole(&msghandler));
}

/*! \brief Quadrupole of point charges by hand
 * \param[in] q The charges
 * \param[in] x The coordinates relative to the center of charge
 * \return 1/2 sum q (3 r r - r^2 I) in the order xx, xy, xz, yy, yz, zz
 */
static std::vector<double> buckinghamQuadrupole(const std::vector<double>    &q,
                                                const std::vector<gmx::RVec> &x)
{
    std::vector<double> theta;
    for (int m = 0; m < DIM; m++)
    {
        for (int n = m; n < DIM; n++)
        {
            double sum = 0;
            for (size_t i = 0; i < q.size(); i++)
            {
                const double r2 = x[i][XX]*x[i][XX] + x[i][YY]*x[i][YY] + x[i][ZZ]*x[i][ZZ];
                sum += 0.5*q[i]*(3*x[i][m]*x[i][n] - (m == n ? r2 : 0));
            }
            theta.push_back(sum);
        }
    }
    return theta;
}

// Test: calcMoments gives the traceless quadrupole in the definition of
// Buckingham, Theta = 1/2 sum q (3 r r - r^2 I), relative to the center of
// the nuclear charge. This is 3/2 times the "Traceless Quadrupole moment"
// that Gaussian prints, sum q r r minus a third of its trace, and the
// reference quadrupoles in a molprop file have to follow this definition.
TEST(QtypePropsTest, QuadrupoleIsBuckingham)
{
    MsgHandler msghandler;
    // A linear molecule as carbon dioxide along z, by hand
    // Theta_zz = 1/2 * 2 * (-q)(3 d^2 - d^2) = -2 q d^2 and
    // Theta_xx = Theta_yy = 1/2 * 2 * (-q)(-d^2) = q d^2.
    {
        const double                 d = 0.116, qO = 0.35;
        const std::vector<ActAtom>   atoms = {
            { "O", "O", "o", ActParticle::Atom, 8, 15.999, -qO, 2 },
            { "C", "C", "c", ActParticle::Atom, 6, 12.011, 2*qO, 2 },
            { "O", "O", "o", ActParticle::Atom, 8, 15.999, -qO, 2 }
        };
        const std::vector<gmx::RVec> x = { gmx::RVec(0, 0, -d), gmx::RVec(0, 0, 0), gmx::RVec(0, 0, d) };
        QtypeProps                   qp(qPropertyType::ACM, atoms, x);
        qp.initializeMoments();
        qp.setQandX(&msghandler, { -qO, 2*qO, -qO }, x);
        qp.calcMoments();
        const auto theta = qp.getMultipole(&msghandler, MolPropObservable::QUADRUPOLE);
        ASSERT_EQ(6u, theta.size());
        const double tol = 1e-6*qO*d*d;
        EXPECT_NEAR(qO*d*d, theta[multipoleIndex({ XX, XX })], tol);
        EXPECT_NEAR(qO*d*d, theta[multipoleIndex({ YY, YY })], tol);
        EXPECT_NEAR(-2*qO*d*d, theta[multipoleIndex({ ZZ, ZZ })], tol);
        EXPECT_NEAR(0, theta[multipoleIndex({ XX, YY })], tol);
        EXPECT_NEAR(0, theta[multipoleIndex({ XX, ZZ })], tol);
        EXPECT_NEAR(0, theta[multipoleIndex({ YY, ZZ })], tol);
        // The form without the factor 3/2 would give -4/3 q d^2
        EXPECT_GT(std::abs(theta[multipoleIndex({ ZZ, ZZ })] + 4*qO*d*d/3), 0.6*qO*d*d);
    }
    // Charges without symmetry, relative to the center of the nuclear charge
    {
        const std::vector<int>       atomicNumber = { 8, 1, 6, 17 };
        const std::vector<double>    q = { -0.4, 0.3, 0.25, -0.15 };
        const std::vector<gmx::RVec> x = {
            { 0.01, 0.02, -0.03 }, { 0.09, -0.04, 0.02 }, { -0.07, 0.11, 0.05 }, { 0.03, -0.12, 0.14 }
        };
        std::vector<ActAtom> atoms;
        gmx::RVec            center = { 0, 0, 0 };
        int                  total  = 0;
        for (size_t i = 0; i < q.size(); i++)
        {
            atoms.emplace_back("X", "X", "x", ActParticle::Atom, atomicNumber[i], 1.0, q[i], 2);
            for (int m = 0; m < DIM; m++)
            {
                center[m] += atomicNumber[i]*x[i][m];
            }
            total += atomicNumber[i];
        }
        std::vector<gmx::RVec> relative;
        for (const auto &xi : x)
        {
            relative.emplace_back(xi[XX] - center[XX]/total, xi[YY] - center[YY]/total, xi[ZZ] - center[ZZ]/total);
        }
        QtypeProps qp(qPropertyType::ACM, atoms, x);
        qp.initializeMoments();
        qp.setQandX(&msghandler, q, x);
        qp.calcMoments();
        const auto theta    = qp.getMultipole(&msghandler, MolPropObservable::QUADRUPOLE);
        const auto expected = buckinghamQuadrupole(q, relative);
        ASSERT_EQ(expected.size(), theta.size());
        // The order of the components is that of the loops, check one
        EXPECT_EQ(4, multipoleIndex({ YY, ZZ }));
        for (size_t k = 0; k < expected.size(); k++)
        {
            EXPECT_NEAR(expected[k], theta[k], 1e-7) << "component " << k;
        }
        // Traceless
        EXPECT_NEAR(0, theta[multipoleIndex({ XX, XX })] + theta[multipoleIndex({ YY, YY })] + theta[multipoleIndex({ ZZ, ZZ })], 1e-7);
    }
}

/*! \brief The moments of point charges
 * \param[in] atomicNumber The atomic numbers, for the center of the nuclear charge
 * \param[in] q            The charges
 * \param[in] x            The coordinates
 * \param[in] mpo          The moment
 * \return its components
 */
static std::vector<double> momentsOf(const std::vector<int>       &atomicNumber,
                                     const std::vector<double>    &q,
                                     const std::vector<gmx::RVec> &x,
                                     MolPropObservable             mpo)
{
    MsgHandler           msghandler;
    std::vector<ActAtom> atoms;
    for (size_t i = 0; i < q.size(); i++)
    {
        atoms.emplace_back("X", "X", "x", ActParticle::Atom, atomicNumber[i], 1.0, q[i], 2);
    }
    QtypeProps qp(qPropertyType::ACM, atoms, x);
    qp.initializeMoments();
    qp.setQandX(&msghandler, q, x);
    qp.calcMoments();
    return qp.getMultipole(&msghandler, mpo);
}

// Test: the dipole of two opposite charges is the charge times their
// distance, pointing from the negative to the positive one, wherever the
// charges are. The moments of the linear -q, +2q, -q, which has no dipole
// and no octupole: the fourth moment is sum q z^4 = -2 q d^4.
TEST(QtypePropsTest, MomentsOfKnownCharges)
{
    const double qq = 0.4, d = 0.13;
    // A unit vector
    const double u[DIM] = { 2.0/7.0, -3.0/7.0, 6.0/7.0 };
    for (const auto &shift : { gmx::RVec(0, 0, 0), gmx::RVec(0.3, -1.2, 2.5) })
    {
        const std::vector<gmx::RVec> x = {
            { shift[XX], shift[YY], shift[ZZ] },
            { static_cast<real>(shift[XX] + d*u[XX]), static_cast<real>(shift[YY] + d*u[YY]),
              static_cast<real>(shift[ZZ] + d*u[ZZ]) }
        };
        const auto mu = momentsOf({ 17, 1 }, { -qq, qq }, x, MolPropObservable::DIPOLE);
        ASSERT_EQ(3u, mu.size());
        for (int m = 0; m < DIM; m++)
        {
            EXPECT_NEAR(qq*d*u[m], mu[m], gmx::test::precisionTolerance(1e-12, 1e-6)*qq*d);
        }
    }
    const std::vector<gmx::RVec> line = { gmx::RVec(0, 0, -d), gmx::RVec(0, 0, 0), gmx::RVec(0, 0, d) };
    const std::vector<int>       co2  = { 8, 6, 8 };
    const std::vector<double>    q    = { -qq, 2*qq, -qq };
    for (const double c : momentsOf(co2, q, line, MolPropObservable::DIPOLE))
    {
        EXPECT_NEAR(0, c, 1e-12);
    }
    for (const double c : momentsOf(co2, q, line, MolPropObservable::OCTUPOLE))
    {
        EXPECT_NEAR(0, c, 1e-12);
    }
    const auto fourth = momentsOf(co2, q, line, MolPropObservable::HEXADECAPOLE);
    ASSERT_EQ(15u, fourth.size());
    for (size_t k = 0; k < fourth.size(); k++)
    {
        // The last component is zzzz
        EXPECT_NEAR(k + 1 == fourth.size() ? -2*qq*d*d*d*d : 0, fourth[k],
                    gmx::test::precisionTolerance(1e-12, 1e-6)*qq*d*d*d*d);
    }
}

// Test: the moments are relative to the center of the nuclear charge, so
// they do not change when the molecule is moved, also when it has a net
// charge. When it is turned by 90 degrees around z, x becomes y and y
// becomes -x in every component.
TEST(QtypePropsTest, MomentsTranslationAndRotation)
{
    const std::vector<int>       atomicNumber = { 8, 1, 6, 17 };
    const std::vector<double>    q = { -0.4, 0.3, 0.45, -0.15 };
    const std::vector<gmx::RVec> x = {
        { 0.01, 0.02, -0.03 }, { 0.09, -0.04, 0.02 }, { -0.07, 0.11, 0.05 }, { 0.03, -0.12, 0.14 }
    };
    std::vector<gmx::RVec> moved, turned;
    for (const auto &xi : x)
    {
        moved.emplace_back(xi[XX] + 0.5, xi[YY] - 0.25, xi[ZZ] + 1.0);
        turned.emplace_back(-xi[YY], xi[XX], xi[ZZ]);
    }
    // The components are in the order of loops with m <= n <= o <= p
    std::vector<std::vector<int>> index[4];
    for (int m = 0; m < DIM; m++)
    {
        index[0].push_back({ m });
        for (int n = m; n < DIM; n++)
        {
            index[1].push_back({ m, n });
            for (int o = n; o < DIM; o++)
            {
                index[2].push_back({ m, n, o });
                for (int p = o; p < DIM; p++)
                {
                    index[3].push_back({ m, n, o, p });
                }
            }
        }
    }
    const MolPropObservable mpos[4] = { MolPropObservable::DIPOLE, MolPropObservable::QUADRUPOLE,
                                        MolPropObservable::OCTUPOLE, MolPropObservable::HEXADECAPOLE };
    const double            length  = 0.1;
    double                  scale   = 1;
    for (int order = 0; order < 4; order++)
    {
        SCOPED_TRACE(mpo_name(mpos[order]));
        scale *= length;
        const double toler = gmx::test::precisionTolerance(1e-12, 2e-5)*scale;
        const auto   here  = momentsOf(atomicNumber, q, x, mpos[order]);
        const auto   there = momentsOf(atomicNumber, q, moved, mpos[order]);
        const auto   rot   = momentsOf(atomicNumber, q, turned, mpos[order]);
        ASSERT_EQ(index[order].size(), here.size());
        ASSERT_EQ(here.size(), there.size());
        ASSERT_EQ(here.size(), rot.size());
        double largest = 0;
        for (size_t k = 0; k < here.size(); k++)
        {
            EXPECT_NEAR(here[k], there[k], toler) << "component " << k;
            largest = std::max(largest, std::abs(here[k]));
            // The component of the turned molecule with x for y and -y for x
            auto   from = index[order][k];
            double sign = 1;
            for (auto &m : from)
            {
                if (XX == m)
                {
                    m    = YY;
                    sign = -sign;
                }
                else if (YY == m)
                {
                    m = XX;
                }
            }
            // The turned x is minus the original y, the turned y is the original x
            std::sort(from.begin(), from.end());
            const auto found = std::find(index[order].begin(), index[order].end(), from);
            ASSERT_TRUE(found != index[order].end());
            EXPECT_NEAR(sign*here[found - index[order].begin()], rot[k], toler) << "component " << k;
        }
        // The moments are not zero
        EXPECT_GT(largest, 0.01*scale);
    }
}

// ============================================================
// Tests for QtypeProps - polarizability methods
// ============================================================

TEST(QtypePropsTest, SetPolarizabilityTensor)
{
    QtypeProps qp;
    EXPECT_FALSE(qp.hasPolarizability());

    tensor alpha = { { 0 } };
    alpha[XX][XX] = 10.0;
    alpha[YY][YY] = 20.0;
    alpha[ZZ][ZZ] = 30.0;
    alpha[XX][YY] = 0.0;
    alpha[XX][ZZ] = 0.0;
    alpha[YY][ZZ] = 0.0;

    qp.setPolarizabilityTensor(alpha);
    EXPECT_TRUE(qp.hasPolarizability());
}

TEST(QtypePropsTest, IsotropicPolarizability)
{
    QtypeProps qp;
    tensor alpha = { { 0 } };
    alpha[XX][XX] = 10.0;
    alpha[YY][YY] = 20.0;
    alpha[ZZ][ZZ] = 30.0;
    qp.setPolarizabilityTensor(alpha);
    // Isotropic = (xx + yy + zz) / 3 = (10 + 20 + 30) / 3 = 20
    EXPECT_DOUBLE_EQ(20.0, qp.isotropicPolarizability());
}

TEST(QtypePropsTest, IsotropicPolarizabilityUniform)
{
    QtypeProps qp;
    tensor alpha = { { 0 } };
    alpha[XX][XX] = 5.0;
    alpha[YY][YY] = 5.0;
    alpha[ZZ][ZZ] = 5.0;
    qp.setPolarizabilityTensor(alpha);
    EXPECT_DOUBLE_EQ(5.0, qp.isotropicPolarizability());
    // Anisotropy should be zero for uniform tensor
    EXPECT_NEAR(0.0, qp.anisotropicPolarizability(), 1e-10);
}

TEST(QtypePropsTest, AnisotropicPolarizability)
{
    QtypeProps qp;
    tensor alpha = { { 0 } };
    alpha[XX][XX] = 10.0;
    alpha[YY][YY] = 20.0;
    alpha[ZZ][ZZ] = 30.0;
    qp.setPolarizabilityTensor(alpha);

    // anisotropy = sqrt(0.5) * sqrt((xx-yy)^2 + (xx-zz)^2 + (zz-yy)^2 + 6*(xy^2+xz^2+zy^2))
    // = sqrt(0.5) * sqrt(100 + 400 + 100 + 0) = sqrt(0.5) * sqrt(600)
    double expected = std::sqrt(0.5) * std::sqrt(600.0);
    EXPECT_NEAR(expected, qp.anisotropicPolarizability(), 1e-10);
}

TEST(QtypePropsTest, PolarizabilityTensorRoundTrip)
{
    QtypeProps qp;
    tensor alpha = { { 0 } };
    alpha[XX][XX] = 1.0;
    alpha[YY][YY] = 2.0;
    alpha[ZZ][ZZ] = 3.0;
    alpha[XX][YY] = 0.5;
    alpha[YY][XX] = 0.5;
    alpha[XX][ZZ] = 0.1;
    alpha[ZZ][XX] = 0.1;
    alpha[YY][ZZ] = 0.2;
    alpha[ZZ][YY] = 0.2;

    qp.setPolarizabilityTensor(alpha);
    const tensor &retrieved = qp.polarizabilityTensor();
    for (int i = 0; i < DIM; i++)
    {
        for (int j = 0; j < DIM; j++)
        {
            EXPECT_DOUBLE_EQ(alpha[i][j], retrieved[i][j]);
        }
    }
}

TEST(QtypePropsTest, AnisotropicPolarizabilityWithOffDiagonal)
{
    QtypeProps qp;
    tensor alpha = { { 0 } };
    alpha[XX][XX] = 10.0;
    alpha[YY][YY] = 10.0;
    alpha[ZZ][ZZ] = 10.0;
    alpha[XX][YY] = 1.0;
    alpha[XX][ZZ] = 2.0;
    alpha[ZZ][YY] = 3.0;

    qp.setPolarizabilityTensor(alpha);
    // Diagonal terms equal -> only off-diagonal contribution:
    // anisotropy = sqrt(0.5) * sqrt(0 + 0 + 0 + 6*(1 + 4 + 9))
    //            = sqrt(0.5) * sqrt(84)
    double expected = std::sqrt(0.5) * std::sqrt(84.0);
    EXPECT_NEAR(expected, qp.anisotropicPolarizability(), 1e-10);
}

// ============================================================
// Tests for QtypeProps - setCenterOfCharge
// ============================================================

TEST(QtypePropsTest, SetCenterOfCharge)
{
    QtypeProps qp;
    const rvec coc = { 1.0, 2.0, 3.0 };
    // Should not throw
    qp.setCenterOfCharge(coc);
}

// ============================================================
// Tests for QtypeProps - setQ and setX
// ============================================================

TEST(QtypePropsTest, SetQVector)
{
    QtypeProps qp;
    const std::vector<double> q = { 0.5, -0.25, -0.25 };
    qp.setQ(q);
    auto charges = qp.charge();
    EXPECT_EQ(3u, charges.size());
    EXPECT_DOUBLE_EQ(0.5,   charges[0]);
    EXPECT_DOUBLE_EQ(-0.25, charges[1]);
    EXPECT_DOUBLE_EQ(-0.25, charges[2]);
}

TEST(QtypePropsTest, SetQandXVectorRequiresAtomNumbers)
{
    // setQandX(msghandler, q, x) calls computeCoC() which requires atomNumber_
    // to be set. Calling it on a fresh QtypeProps without atomNumber_
    // raises an error because atomNumber_.size() != x_.size().
    MsgHandler msghandler;
    QtypeProps qp;
    const std::vector<double> q = { 1.0, -0.5, -0.5 };
    const std::vector<gmx::RVec> x = {
        { 0.0, 0.0, 0.0 },
        { 1.0, 0.0, 0.0 },
        { 0.0, 1.0, 0.0 }
    };
    EXPECT_THROW(qp.setQandX(&msghandler, q, x), gmx::InvalidInputError);
}

// ============================================================
// Tests for QtypeProps - moments with simple data
// ============================================================

TEST(QtypePropsTest, InitializeMomentsCreatesAll)
{
    MsgHandler msghandler;
    QtypeProps qp;
    qp.initializeMoments();
    // Check that all 4 multipole types are initialized
    for (const auto &mpo : mpoMultiPoles)
    {
        EXPECT_TRUE(qp.hasMultipole(mpo));
        const auto values = qp.getMultipole(&msghandler, mpo);
        // All values should be zero after initialization
        for (const auto &v : values)
        {
            EXPECT_DOUBLE_EQ(0.0, v);
        }
    }
}

}

}
