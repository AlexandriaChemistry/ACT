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
/*! \internal \file
 * \brief
 * Implements test of Coulomb routines
 *
 * \author David van der Spoel <david.vanderspoel@icm.uu.se>
 * \ingroup group_forces_tests
 */
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <gtest/gtest.h>
#include <tuple>
#include <vector>

#include "act/basics/chargemodel.h"
#include "act/coulombintegrals/gaussian_integrals.h"
#include "act/coulombintegrals/slater_integrals.h"
#include "config.h"
#include "gromacs/utility/stringutil.h"
#include "testutils/cmdlinetest.h"
#include "testutils/refdata.h"
#include "testutils/testasserts.h"

namespace gmx
{

namespace
{
//! \brief Check that force is the negative derivative of the potential
void check_force(const std::vector<double> &potential,
                 const std::vector<double> &force,
                 double                     dx)
{
    // Check whether force is derivative of potential
    double toler = 0.15;
    // but only if the real force is large enough which is not always
    // the case for Slaters close to a distance of zero.
    double minforce = 0.2;
    for(size_t i = 1; i < force.size()-1; i++)
    {
        double deriv = -(potential[i+1]-potential[i-1])/(2*dx);
        double relerror = std::abs(deriv-force[i])/(std::abs(deriv)+std::abs(force[i]));
        if (force[i] > minforce)
        {
            if (relerror >= toler)
            {
                printf("Analytical force[%lu] %g Numerical force %g relerror %g\n"
                       "V %.8f %.8f %.8f F %.8f %.8f %.8f\n",
                       i, force[i], deriv, relerror,
                       potential[i-1], potential[i], potential[i+1],
                       force[i-1], force[i], force[i+1]);
            }
            EXPECT_TRUE(relerror < toler);
        }
    }
}

/*! \brief Utility to do the real testing
 *
 * \param[in] cd    Charge distribution type
 * \param[in] irow  Row number for atom i
 * \param[in] jrow  Row number for atom j
 * \param[in] izeta Distribution width atom i (may be 0)
 * \param[in] jzeta Distribution width atom j (may be 0)
 * \param[in] checker The checker data structure
 */
void testCoulomb(alexandria::ChargeDistributionType           cd,
                 int                              irow,
                 int                              jrow,
                 double                           izeta,
                 double                           jzeta,
                 gmx::test::TestReferenceChecker *checker)
{
    int np = 51;
    std::vector<double> coulomb(np);
    std::vector<double> force(np);
    std::vector<double> ncoulomb(np);
    std::vector<double> nforce(np);
    double dx = 0.002;

    for(int i = 0; i <= np-1; i++)
    {
        double r = dx*i;
        
        switch (cd)
        {
        case alexandria::ChargeDistributionType::Gaussian:
            if (izeta > 0 || jzeta > 0 || i > 0)
            {
                coulomb[i] = Coulomb_GG(r,  izeta, jzeta);
            }
            if (izeta > 0 || jzeta > 0 || i > 1)
            {
                force[i]   = -DCoulomb_GG(r,  izeta, jzeta);
            }
            if (izeta > 0 || i > 0)
            {
                ncoulomb[i] = Nuclear_GG(r, izeta);
            }
            if (izeta > 0 || i > 1)
            {
                nforce[i]   = -DNuclear_GG(r, izeta);
            }
            break;
        case alexandria::ChargeDistributionType::Slater:
            if (izeta > 0 || jzeta > 0 || i > 0)
            {
                coulomb[i] = Coulomb_SS(r,  irow, jrow, izeta, jzeta);
            }
            if (izeta > 0 || jzeta > 0 || i > 1)
            {
                force[i]   = -DCoulomb_SS(r,  irow, jrow, izeta, jzeta);
            }
            if (izeta > 0 || i > 0)
            {
                ncoulomb[i] = Nuclear_SS(r, irow, izeta);
            }
            if (izeta > 0 || i > 1)
            {
                nforce[i]   = -DNuclear_SS(r, irow, izeta);
            }
            break;
        case alexandria::ChargeDistributionType::Point:
            break;
        }
    }
    auto name = alexandria::chargeDistributionTypeName(cd).c_str();
    char buf[256];
    if (cd == alexandria::ChargeDistributionType::Slater)
    {
        checker->checkInt64(irow, "irow");
        checker->checkInt64(jrow, "jrow");
    }
    checker->checkDouble(izeta, "izeta");
    checker->checkDouble(jzeta, "jzeta");
    snprintf(buf, sizeof(buf), "Potential-%s", name);
    checker->checkSequence(coulomb.begin(), coulomb.end(), buf);
    snprintf(buf, sizeof(buf), "Force-%s", name);
    checker->checkSequence(force.begin(), force.end(), buf);
    snprintf(buf, sizeof(buf), "NuclearPotential-%s", name);
    checker->checkSequence(ncoulomb.begin(), ncoulomb.end(), buf);
    snprintf(buf, sizeof(buf), "NuclearForce-%s", name);
    checker->checkSequence(nforce.begin(), nforce.end(), buf);
    check_force(coulomb, force, dx);
    check_force(ncoulomb, nforce, dx);
}

class SlaterTest : public ::testing::TestWithParam<std::tuple<std::tuple<int, int>, std::tuple<double, double> > >
{
    protected:
        int                        irow_;
        int                        jrow_;
        double                     xi_;
        double                     xj_;
        test::TestReferenceData    refData_;
        test::TestReferenceChecker checker_;
        
        SlaterTest () : checker_(refData_.rootChecker())
        {
            double toler     = 2e-2;
            const auto tolerance = gmx::test::relativeToleranceAsFloatingPoint(1.0, toler);
            checker_.setDefaultTolerance(tolerance);
            irow_ = std::get<0>(std::get<0>(GetParam()));
            jrow_ = std::get<1>(std::get<0>(GetParam()));
            xi_   = std::get<0>(std::get<1>(GetParam()));
            xj_   = std::get<1>(std::get<1>(GetParam()));
        }
        void runTest()
        {
            testCoulomb(alexandria::ChargeDistributionType::Slater, irow_, jrow_, xi_, xj_, &checker_);
        }
};

class GaussianTest : public ::testing::TestWithParam<std::tuple<double, double> >
{
    protected:
        double                     xi_;
        double                     xj_;
        test::TestReferenceData    refData_;
        test::TestReferenceChecker checker_;
        
        GaussianTest () : checker_(refData_.rootChecker())
        {
            double toler     = 1e-5;
            const auto tolerance = gmx::test::relativeToleranceAsFloatingPoint(1.0, toler);
            checker_.setDefaultTolerance(tolerance);
            xi_   = std::get<0>(GetParam());
            xj_   = std::get<1>(GetParam());
        }
        void runTest()
        {
            testCoulomb(alexandria::ChargeDistributionType::Gaussian, 0, 0, xi_, xj_, &checker_);
        }

};

TEST (SlaterNN, rzero)
{
    double toler = 1e-8;
    const std::vector<double> zeta = { 1, 2, 3, 4, 5 };
    for (const auto z : zeta)
    {
        for (int i : { 1, 2, 3 } )
        {
            double nn = Nuclear_SS(0, i, z);
            double analytical = z/i;
            EXPECT_TRUE(std::abs(nn - analytical) < toler);
        }
    }
}

TEST (SlaterSS, rzero_xizero)
{
    double toler = 1e-8;
    const std::vector<double> zeta = { 1, 2, 3, 4, 5 };
    for (const auto z : zeta)
    {
        for (int i : { 1, 2, 3 } )
        {
            double nn = Coulomb_SS(0, i, i, 0, z);
            double analytical = z/i;
            EXPECT_TRUE(std::abs(nn - analytical) < toler);
        }
    }
}

TEST (SlaterSS, rnonzero_xixjzero)
{
    double toler = 1e-8;
    for (int r = 1; r <= 10; r++)
    {
        double nn = Coulomb_SS(0.1*r, 1, 1, 0, 0);
        double analytical = 10.0/r;
        printf("nn %g analytical %g\n", nn, analytical);
        EXPECT_TRUE(std::abs(nn - analytical) < toler);
    }
}

TEST (SlaterNN, rnonzero)
{
    double toler = 1e-5;
    typedef struct {
        int    n;
        double r, z, math;
    } nrzmath;
    // Analytical results from Mathematica
    const std::vector<nrzmath> nrzm = 
        { { 1, 0.1, 5, 4.48181 },
          { 1, 0.2, 5, 3.64665 },
          { 1, 0.1, 3, 2.86545 },
          { 1, 0.2, 3, 2.59045 },
          { 2, 0.1, 5, 2.48913 },
          { 2, 0.2, 5, 2.40607 },
          { 2, 0.1, 3, 1.49891 },
          { 2, 0.2, 3, 1.48808 }
        };
    for (const auto rz : nrzm)
    {
        double nn = Nuclear_SS(rz.r, rz.n, rz.z);
        EXPECT_TRUE(std::abs(nn - rz.math) < toler);
    }
}

TEST_P (GaussianTest, All)
{
    runTest();
}

TEST_P (SlaterTest, All)
{
    runTest();
}

//! Rows for Slater tests
const std::vector<std::tuple<int, int> > make_rows()
{
#if !HAVE_LIBCLN
    return {
        { 1, 1 }
    };
#else
    return {
        { 1, 1 }, { 1, 2 }, { 2, 2 },
        { 1, 3 }, { 2, 3 }, { 3, 3 }
    };
#endif
};

//! Instantiate the combination of Slater row-row interactions to test
static const std::vector<std::tuple<int, int> > c_rows = make_rows();

//! xi and xj for tests
const std::vector<std::tuple<double, double> > make_xi()
{
    return {
        {  5.6,   5.7  },
        {  5.7,   5.71 },
        {  5.91,  5.9  },
        { 15.8,  16.0  },
        {  6.1,   6.6  },
        { 22.3,  22.4  },
        { 34.6,  34.5  },
        {  0.0,   5.0  },
        {  0.0,   0.0  }
    };
};

//! Instantiate the combination of Slater widths to test
static auto c_xi = make_xi();

INSTANTIATE_TEST_CASE_P(Xi, SlaterTest, ::testing::Combine(::testing::ValuesIn(c_rows), ::testing::ValuesIn(c_xi)));

INSTANTIATE_TEST_CASE_P(Xi, GaussianTest, ::testing::ValuesIn(c_xi));

//! integer xi and xj for tests
const std::vector<std::tuple<double, double> > make_xiInteger()
{
    return {
        {  3.0,  4.0 },
        { 17.0, 18.0 },
        { 25.0, 26.0 },
        { 29.0, 28.0 },
        { 30.0, 29.0 },
        { 31.0, 33.0 },
        { 37.0, 38.0 }
    };
};

//! Instantiate xi and xj pair values
static auto c_xiInteger = make_xiInteger();

INSTANTIATE_TEST_CASE_P(IntegerXi, SlaterTest, ::testing::Combine(::testing::ValuesIn(c_rows), ::testing::ValuesIn(c_xiInteger)));

//! integer xi and xj for tests
const std::vector<std::tuple<double, double> > make_xiIdentical()
{
    return {
        {  3.0,  3.0 },
        { 17.0, 17.0 },
        { 26.1, 26.1 },
        {  9.4,  9.4 },
        { 10.0, 10.0 }
    };
};

//! Generate vector of tuples with identical Xi values
static auto c_xiIdentical = make_xiIdentical();

INSTANTIATE_TEST_CASE_P(IdenticalXi, SlaterTest, ::testing::Combine(::testing::ValuesIn(c_rows), ::testing::ValuesIn(c_xiIdentical)));

/*! \brief Checks of the Slater integrals for all rows without reference data
 * The derivatives are compared with finite differences of the integrals,
 * the integrals have to be symmetric in the two charges and become those
 * of point charges at large distances. Without the CLN library the rows
 * beyond the first are computed in double precision, and tested only for
 * widths for which that is precise, see HigherRowsDouble.
 *
 * For close widths, the formulas for different widths lose their
 * precision, since they divide by powers of the difference of the
 * widths. For the first row this is avoided in double precision, see
 * NearlyEqualWidths, and with the CLN library for all rows.
 */
class SlaterPhysicsTest : public ::testing::TestWithParam<std::tuple<std::tuple<int, int>, std::tuple<double, double> > >
{
};

TEST_P (SlaterPhysicsTest, All)
{
    int    irow = std::get<0>(std::get<0>(GetParam()));
    int    jrow = std::get<1>(std::get<0>(GetParam()));
    double xi   = std::get<0>(std::get<1>(GetParam()));
    double xj   = std::get<1>(std::get<1>(GetParam()));
    SCOPED_TRACE(gmx::formatString("rows %d %d, xi %g xj %g", irow, jrow, xi, xj));
    // The integrals are accurate to about 1e-10, which a smaller step
    // would amplify in the finite differences. These are of fourth order,
    // since the error of second order would be up to 3e-5 for the third
    // row with large widths at short distances.
    double h       = 1e-4;
    const auto numeric = [h](auto f, double r)
    {
        return (8*(f(r+h) - f(r-h)) - (f(r+2*h) - f(r-2*h)))/(12*h);
    };
    // Distances in nm, from overlapping to separated charges
    for (double r : { 0.02, 0.05, 0.08, 0.1, 0.15, 0.2, 0.3, 0.5 })
    {
        double e    = Coulomb_SS(r, irow, jrow, xi, xj);
        double de   = DCoulomb_SS(r, irow, jrow, xi, xj);
        double dnum = numeric([&](double s) { return Coulomb_SS(s, irow, jrow, xi, xj); }, r);
        EXPECT_NEAR(dnum, de, 1e-5*std::max(1.0, std::abs(de))) << "derivative at r = " << r;
        // The integrals are accurate to about 1e-9 close to the widths
        // from which they are computed as for equal widths, see Slater_1S_1S
        EXPECT_NEAR(e, Coulomb_SS(r, jrow, irow, xj, xi), 2e-9*std::max(1.0, std::abs(e)))
            << "symmetry at r = " << r;
        EXPECT_TRUE(std::isfinite(e) && std::isfinite(de)) << "r = " << r;
        // Between a Slater and a point charge
        double n    = Nuclear_SS(r, irow, xi);
        double dn   = DNuclear_SS(r, irow, xi);
        double nnum = numeric([&](double s) { return Nuclear_SS(s, irow, xi); }, r);
        EXPECT_NEAR(nnum, dn, 1e-5*std::max(1.0, std::abs(dn))) << "nuclear derivative at r = " << r;
        // The overlap can only reduce the interaction of two positive charges
        EXPECT_LE(e, 1/r*(1 + 1e-10)) << "r = " << r;
        EXPECT_LE(n, 1/r*(1 + 1e-10)) << "nuclear, r = " << r;
    }
    // Far apart the charges interact as point charges
    double rfar = 40/std::min(xi, xj);
    EXPECT_NEAR(1/rfar, Coulomb_SS(rfar, irow, jrow, xi, xj), 1e-8/rfar) << "r = " << rfar;
    EXPECT_NEAR(1/rfar, Nuclear_SS(rfar, irow, xi), 1e-8/rfar) << "nuclear, r = " << rfar;
}

/*! \brief The Slater integrals with point charges, at zero distance and beyond the rows available
 * A width of zero is a point charge, then the integral is that of a
 * Slater with a point charge, or 1/r for two point charges, and the
 * derivative is that of the integral, as for the Slater charges. At zero
 * distance the integral of a Slater with a point charge is xi/row, the
 * limit of the nuclear attraction integral. Rows beyond the highest that
 * is computed are treated as the highest.
 */
TEST (SlaterIntegrals, SpecialCases)
{
#if HAVE_LIBCLN
    const int maxRow = 3;
#else
    const int maxRow = SLATER_MAX;
#endif
    for (int irow = 1; irow <= maxRow; irow++)
    {
        for (int jrow = 1; jrow <= maxRow; jrow++)
        {
            SCOPED_TRACE(gmx::formatString("rows %d %d", irow, jrow));
            for (double r : { 0.05, 0.2, 1.0 })
            {
                double xj = 12.0;
                EXPECT_DOUBLE_EQ(Nuclear_SS(r, jrow, xj), Coulomb_SS(r, irow, jrow, 0, xj)) << "r = " << r;
                EXPECT_DOUBLE_EQ(Nuclear_SS(r, irow, xj), Coulomb_SS(r, irow, jrow, xj, 0)) << "r = " << r;
                EXPECT_DOUBLE_EQ(DNuclear_SS(r, jrow, xj), DCoulomb_SS(r, irow, jrow, 0, xj)) << "r = " << r;
                EXPECT_DOUBLE_EQ(DNuclear_SS(r, irow, xj), DCoulomb_SS(r, irow, jrow, xj, 0)) << "r = " << r;
                EXPECT_DOUBLE_EQ(1/r, Coulomb_SS(r, irow, jrow, 0, 0)) << "r = " << r;
                EXPECT_DOUBLE_EQ(-1/(r*r), DCoulomb_SS(r, irow, jrow, 0, 0)) << "r = " << r;
                EXPECT_DOUBLE_EQ(1/r, Nuclear_SS(r, irow, 0)) << "r = " << r;
                EXPECT_DOUBLE_EQ(-1/(r*r), DNuclear_SS(r, irow, 0)) << "r = " << r;
            }
            // At zero distance there is no force
            EXPECT_DOUBLE_EQ(0, Coulomb_SS(0, irow, jrow, 0, 0));
            EXPECT_DOUBLE_EQ(0, DCoulomb_SS(0, irow, jrow, 0, 0));
            EXPECT_DOUBLE_EQ(0, DCoulomb_SS(0, irow, jrow, 0, 12.0));
            EXPECT_DOUBLE_EQ(0, DNuclear_SS(0, irow, 12.0));
        }
        // The limit of the nuclear attraction at zero distance, where the
        // terms of the formula nearly cancel
        double xi = 12.0;
        EXPECT_DOUBLE_EQ(xi/irow, Coulomb_SS(0, irow, irow, 0, xi));
        EXPECT_DOUBLE_EQ(xi/irow, Coulomb_SS(0, irow, irow, xi, 0));
        EXPECT_NEAR(xi/irow, Nuclear_SS(1e-6, irow, xi), 1e-4*xi/irow);
    }
#if !HAVE_LIBCLN
    // Beyond the highest row as the highest row
    EXPECT_DOUBLE_EQ(Coulomb_SS(0.1, SLATER_MAX, 1, 8.0, 9.0), Coulomb_SS(0.1, SLATER_MAX+1, 1, 8.0, 9.0));
    EXPECT_DOUBLE_EQ(DCoulomb_SS(0.1, 1, SLATER_MAX, 8.0, 9.0), DCoulomb_SS(0.1, 1, SLATER_MAX+2, 8.0, 9.0));
    EXPECT_DOUBLE_EQ(DNuclear_SS(0.1, SLATER_MAX, 8.0), DNuclear_SS(0.1, SLATER_MAX+1, 8.0));
    EXPECT_DOUBLE_EQ(Nuclear_SS(0.1, SLATER_MAX, 8.0), Nuclear_SS(0.1, SLATER_MAX+1, 8.0));
    EXPECT_DOUBLE_EQ(Nuclear_SS(0.1, SLATER_MAX, 8.0), Nuclear_SS(0.1, SLATER_MAX+5, 8.0));
    EXPECT_DOUBLE_EQ(8.0/SLATER_MAX, Nuclear_SS(0, SLATER_MAX+1, 8.0));
#endif
    // Without a row the charge is a point charge whatever the width, as
    // in Coulomb_SS, also at zero distance
    for (int row : { 0, -1 })
    {
        EXPECT_DOUBLE_EQ(1/0.1, Nuclear_SS(0.1, row, 8.0));
        EXPECT_DOUBLE_EQ(Coulomb_SS(0.1, row, 0, 8.0, 0), Nuclear_SS(0.1, row, 8.0));
        EXPECT_DOUBLE_EQ(-1/(0.1*0.1), DNuclear_SS(0.1, row, 8.0));
        EXPECT_DOUBLE_EQ(0, Nuclear_SS(0, row, 8.0));
        EXPECT_DOUBLE_EQ(Coulomb_SS(0, row, 0, 8.0, 0), Nuclear_SS(0, row, 8.0));
    }
}

/*! \brief The Slater integrals are continuous when the widths become equal
 * Other formulas are used for equal widths. In double precision the error
 * of the formulas for different widths grows without bound when the widths
 * become equal, for the first row from a relative difference of about 1e-3,
 * for the second and third row, which are only used with the CLN library,
 * from 0.3% and 3%. For the first row, close widths are therefore computed
 * from the formula for equal widths and a term of second order in their
 * difference, see Slater_1S_1S. With CLN the precision is arbitrary.
 */
TEST (SlaterIntegrals, NearlyEqualWidths)
{
#if HAVE_LIBCLN
    const int maxRow = 3;
#else
    const int maxRow = 1;
#endif
    for (int irow = 1; irow <= maxRow; irow++)
    {
        for (int jrow = 1; jrow <= maxRow; jrow++)
        {
            for (double xi : { 6.0, 20.0 })
            {
                for (double d : { 3e-2, 1e-2, 1e-3, 1e-6 })
                {
                    for (double r : { 0.05, 0.1, 0.3 })
                    {
                        // Symmetric in the two widths, such that the
                        // difference is of order d squared
                        double eq   = Coulomb_SS(r, irow, jrow, xi, xi);
                        double near = Coulomb_SS(r, irow, jrow, xi*(1 - d/2), xi*(1 + d/2));
                        EXPECT_NEAR(eq, near, 10*d*d*std::abs(eq))
                            << "rows " << irow << " " << jrow << " xi " << xi << " d " << d << " r " << r;
                        double deq   = DCoulomb_SS(r, irow, jrow, xi, xi);
                        double dnear = DCoulomb_SS(r, irow, jrow, xi*(1 - d/2), xi*(1 + d/2));
                        EXPECT_NEAR(deq, dnear, 10*d*d*std::max(1.0, std::abs(deq)))
                            << "derivative, rows " << irow << " " << jrow << " xi " << xi << " d " << d << " r " << r;
                    }
                }
            }
        }
    }
}

//! The rows to test, all combinations with the CLN library, otherwise the first row
static const std::vector<std::tuple<int, int> > c_allRows = {
    { 1, 1 },
#if HAVE_LIBCLN
    { 1, 2 }, { 2, 2 }, { 1, 3 }, { 2, 3 }, { 3, 3 }, { 2, 1 }, { 3, 1 }, { 3, 2 }
#endif
};

//! Widths in 1/nm of the charges, from nearly the same to a factor of five apart
static const std::vector<std::tuple<double, double> > c_physicsXi = {
    { 9.0, 18.0 }, { 6.0, 15.0 }, { 30.0, 12.0 }, { 5.0, 25.0 },
    { 5.6, 5.7 }, { 15.8, 16.0 }, { 22.3, 22.4 }, { 34.6, 34.5 }, { 10.0, 10.000001 }
};

INSTANTIATE_TEST_CASE_P(Rows, SlaterPhysicsTest, ::testing::Combine(::testing::ValuesIn(c_allRows), ::testing::ValuesIn(c_physicsXi)));

#if !HAVE_LIBCLN
//! The rows beyond the first, which are computed in double precision without the CLN library
static const std::vector<std::tuple<int, int> > c_higherRows = {
    { 1, 2 }, { 2, 2 }, { 1, 3 }, { 2, 3 }, { 3, 3 }, { 2, 1 }, { 3, 1 }, { 3, 2 }
};

/*! Widths in 1/nm for the rows beyond the first in double precision
 * The formulas for different widths lose their precision when the widths
 * are within a few percent of each other, see NearlyEqualWidths, so only
 * widths that differ more, or are the same, are tested.
 */
static const std::vector<std::tuple<double, double> > c_higherRowsXi = {
    { 9.0, 18.0 }, { 6.0, 15.0 }, { 30.0, 12.0 }, { 5.0, 25.0 }, { 10.0, 10.0 }, { 22.3, 22.3 }
};

INSTANTIATE_TEST_CASE_P(HigherRowsDouble, SlaterPhysicsTest, ::testing::Combine(::testing::ValuesIn(c_higherRows), ::testing::ValuesIn(c_higherRowsXi)));
#endif

} // namespace

} // namespace gmx

