/*
 * This source file is part of the Alexandria program.
 *
 * Copyright (C) 2022,2023,2026
 *
 * Developers:
 *             Mohammad Mehdi Ghahremanpour,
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

#include "actpre.h"

#include <algorithm>
#include <cmath>
#include <functional>
#include <gtest/gtest.h>
#include <map>
#include <string>
#include <utility>
#include <vector>

#include "act/basics/identifier.h"
#include "act/basics/interactiontype.h"
#include "act/basics/msg_handler.h"
#include "act/basics/mutability.h"
#include "act/forcefield/combinationkernels.h"
#include "act/forcefield/combinationrules.h"
#include "act/forcefield/combruleutil.h"
#include "act/forcefield/forcefield.h"
#include "act/forcefield/forcefield_parameter.h"
#include "act/forcefield/forcefield_parameterlist.h"
#include "act/forcefield/forcefield_xml.h"
#include "act/forcefield/generate_dependent.h"
#include "act/forcefield/potential.h"
#include "gromacs/commandline/pargs.h"
#include "gromacs/utility/exceptions.h"
#include "gromacs/utility/stringutil.h"
#include "testutils/cmdlinetest.h"
#include "testutils/refdata.h"
#include "testutils/testasserts.h"
#include "testutils/testfilemanager.h"

namespace alexandria
{

namespace
{

class CombinationRuleTest : public gmx::test::CommandLineTestBase
{
protected:
    void testLow(CombRule crule, double x1, double x2)
    {
        gmx::test::TestReferenceChecker checker_(this->rootChecker());
        const auto tolerance = gmx::test::relativeToleranceAsFloatingPoint(1.0, GMX_DOUBLE ? 1e-10 : 5e-2);
        checker_.setDefaultTolerance(tolerance);
        auto value = combineTwo(crule, x1, x2);
        checker_.checkReal(x1, "x1");
        checker_.checkReal(x2, "x2");
        checker_.checkReal(value, combinationRuleName(crule).c_str());
    }
    
    void testWE(double s1, double s2, double e1, double e2)
    {
        gmx::test::TestReferenceChecker checker_(this->rootChecker());
        const auto tolerance = gmx::test::relativeToleranceAsFloatingPoint(1.0, GMX_DOUBLE ? 1e-10 : 5e-2);
        checker_.setDefaultTolerance(tolerance);
        auto value = combineWaldmanEpsilon(e1, e2, s1, s2);
        checker_.checkReal(e1, "epsilon1");
        checker_.checkReal(e2, "epsilon2");
        checker_.checkReal(s1, "sigma1");
        checker_.checkReal(s2, "sigma2");
        checker_.checkReal(value, combinationRuleName(CombRule::WaldmanEpsilon).c_str());
    }
    
    void testHS(double e1, double e2, double g1, double g2, double s1, double s2)
    {
        gmx::test::TestReferenceChecker checker_(this->rootChecker());
        const auto tolerance = gmx::test::relativeToleranceAsFloatingPoint(1.0, GMX_DOUBLE ? 1e-10 : 5e-2);
        checker_.setDefaultTolerance(tolerance);
        auto value = combineHogervorstSigma(e1, e2, g1, g2, s1, s2);
        checker_.checkReal(e1, "epsilon1");
        checker_.checkReal(e2, "epsilon2");
        checker_.checkReal(g1, "gamma1");
        checker_.checkReal(g2, "gamma2");
        checker_.checkReal(s1, "sigma1");
        checker_.checkReal(s2, "sigma2");
        checker_.checkReal(value, combinationRuleName(CombRule::HogervorstSigma).c_str());
    }

    void testGM(double x1, double x2, double exponent)
    {
        gmx::test::TestReferenceChecker checker_(this->rootChecker());
        const auto tolerance = gmx::test::relativeToleranceAsFloatingPoint(1.0, GMX_DOUBLE ? 1e-10 : 5e-2);
        checker_.setDefaultTolerance(tolerance);
        auto value = combineGeneralizedMean(x1, x2, exponent);
        checker_.checkReal(x1, "x1");
        checker_.checkReal(x2, "x2");
        checker_.checkReal(exponent, "exponent");
        checker_.checkReal(value, combinationRuleName(CombRule::GeneralizedMean).c_str());
    }
};

TEST_F (CombinationRuleTest, Geometric_1_2)
{
    testLow(CombRule::Geometric, 1.0, 2.0);
}

TEST_F (CombinationRuleTest, Geometric_0_2)
{
    testLow(CombRule::Geometric, 0.0, 2.0);
}

TEST_F (CombinationRuleTest, Arithmetic_1_2)
{
    testLow(CombRule::Arithmetic, 1.0, 2.0);
}

TEST_F (CombinationRuleTest, Arithmetic_0_2)
{
    testLow(CombRule::Arithmetic, 0.0, 2.0);
}

TEST_F (CombinationRuleTest, Volumetric_1_2)
{
    testLow(CombRule::Volumetric, 1.0, 2.0);
}

TEST_F (CombinationRuleTest, Volumetric_0_2)
{
    testLow(CombRule::Volumetric, 0.0, 2.0);
}

TEST_F (CombinationRuleTest, InverseSquare_1_2)
{
    testLow(CombRule::InverseSquare, 1.0, 2.0);
}

TEST_F (CombinationRuleTest, InverseSquare_0_2)
{
    testLow(CombRule::InverseSquare, 0.0, 2.0);
}

TEST_F (CombinationRuleTest, Yang_1_2)
{
    testLow(CombRule::Yang, 1.0, 2.0);
}

TEST_F (CombinationRuleTest, Yang_0_2)
{
    testLow(CombRule::Yang, 0.0, 2.0);
}

TEST_F (CombinationRuleTest, HogervorstEpsilon_1_2)
{
    testLow(CombRule::HogervorstEpsilon, 1.0, 2.0);
}

TEST_F (CombinationRuleTest, HogervorstEpsilon_0_2)
{
    testLow(CombRule::HogervorstEpsilon, 0.0, 2.0);
}

TEST_F (CombinationRuleTest, WaldmanSigma_1_2)
{
    testLow(CombRule::WaldmanSigma, 1.0, 2.0);
}

TEST_F (CombinationRuleTest, WaldmanSigma_0_2)
{
    testLow(CombRule::WaldmanSigma, 0.0, 2.0);
}

TEST_F (CombinationRuleTest, QiSigma_1_2)
{
    testLow(CombRule::QiSigma, 1.0, 2.0);
}

TEST_F (CombinationRuleTest, QiSigma_0_2)
{
    testLow(CombRule::QiSigma, 0.0, 2.0);
}

TEST_F (CombinationRuleTest, HalgrenEpsilon_1_2)
{
    testLow(CombRule::HalgrenEpsilon, 1.0, 2.0);
}

TEST_F (CombinationRuleTest, HalgrenEpsilon_0_2)
{
    testLow(CombRule::HalgrenEpsilon, 0.0, 2.0);
}

TEST_F (CombinationRuleTest, WaldmanEpsilon_1_2_3_4)
{
    testWE(1,2,3,4);
}

TEST_F (CombinationRuleTest, WaldmanEpsilon_1_2_3_0)
{
    testWE(1,2,3,0);
}

TEST_F (CombinationRuleTest, WaldmanEpsilon_1_0_3_4)
{
    testWE(1,0,3,4);
}

TEST_F (CombinationRuleTest, HogervorstSigma_1_2_15_16_3_4)
{
    testHS(1,2,15,16,3,4);
}

TEST_F (CombinationRuleTest, HogervorstSigma_1_2_15_16_3_0)
{
    testHS(1,2,15,16,3,0);
}

TEST_F (CombinationRuleTest, HogervorstSigma_1_0_15_16_3_4)
{
    testHS(1,0,15,16,3,4);
}

TEST_F (CombinationRuleTest, GeneralizedMean_1_2_1)
{
    testGM(1.0, 2.0, 1.0);
}

TEST_F (CombinationRuleTest, GeneralizedMean_1_4_0)
{
    testGM(1.0, 4.0, 0.0);
}

TEST_F (CombinationRuleTest, GeneralizedMean_1_4_small)
{
    testGM(1.0, 4.0, 1e-5);
}

TEST_F (CombinationRuleTest, GeneralizedMean_1_4_very_small)
{
    testGM(1.0, 4.0, -1e-7);
}

TEST_F (CombinationRuleTest, GeneralizedMean_1_4_2)
{
    testGM(1.0, 4.0, 2.0);
}

TEST_F (CombinationRuleTest, GeneralizedMean_3_4_2)
{
    testGM(3.0, 4.0, 2.0);
}

TEST_F (CombinationRuleTest, GeneralizedMean_3_4__2)
{
    testGM(3.0, 4.0, -2.0);
}

TEST_F (CombinationRuleTest, GeneralizedMean_0_4_2)
{
    testGM(0.0, 4.0, 2.0);
}

TEST_F (CombinationRuleTest, GeneralizedMean_0_4_Small)
{
    testGM(0.0, 4.0, 0.01);
}

TEST_F (CombinationRuleTest, GeneralizedMean_0_4_QuiteSmall)
{
    testGM(0.0, 4.0, 0.11);
}

TEST_F (CombinationRuleTest, GeneralizedMean_1_4_VerySmall)
{
    testGM(1.0, 4.0, 0.01);
}

TEST_F (CombinationRuleTest, GeneralizedMean_1_4_QuiteSmall)
{
    testGM(1.0, 4.0, 0.11);
}

//! A value of the generalized mean computed with 60 digits
struct GeneralizedMeanReference
{
    //! First value
    double x1;
    //! Second value
    double x2;
    //! The exponent
    double exponent;
    //! The mean
    double mean;
};

//! Generalized means of pairs of values for small, common and large exponents
const GeneralizedMeanReference c_generalizedMeans[] = {
    { 1, 4, -1000, 1.00069338746258074e+00 },
    { 1, 4, -50, 1.01395947979002909e+00 },
    { 1, 4, -2, 1.37198868114007078e+00 },
    { 1, 4, -1, 1.60000000000000009e+00 },
    { 1, 4, -0.11, 1.94789212939265322e+00 },
    { 1, 4, -0.1, 1.95256470454159770e+00 },
    { 1, 4, -0.09, 1.95725073753918855e+00 },
    { 1, 4, -0.01, 1.99520127449971207e+00 },
    { 1, 4, -1e-5, 1.99999519547563165e+00 },
    { 1, 4, -1e-9, 1.99999999951954699e+00 },
    { 1, 4, -1e-15, 1.99999999999999956e+00 },
    { 1, 4, 0, 2.00000000000000000e+00 },
    { 1, 4, 1e-15, 2.00000000000000044e+00 },
    { 1, 4, 1e-9, 2.00000000048045301e+00 },
    { 1, 4, 1e-5, 2.00000480453591001e+00 },
    { 1, 4, 0.01, 2.00481026707592802e+00 },
    { 1, 4, 0.09, 2.04368296983201958e+00 },
    { 1, 4, 0.1, 2.04858768095937549e+00 },
    { 1, 4, 0.11, 2.05350180312458441e+00 },
    { 1, 4, 1, 2.50000000000000000e+00 },
    { 1, 4, 2, 2.91547594742265037e+00 },
    { 1, 4, 6, 3.56373986085965733e+00 },
    { 1, 4, 50, 3.94493081797343681e+00 },
    { 1, 4, 1000, 3.99722837196181002e+00 },
    { 0.25, 0.4, -1000, 2.50173346865645185e-01 },
    { 0.25, 0.4, -50, 2.53489869947191804e-01 },
    { 0.25, 0.4, -2, 2.99812675598344569e-01 },
    { 0.25, 0.4, -1, 3.07692307692307709e-01 },
    { 0.25, 0.4, -0.11, 3.15268812775877483e-01 },
    { 0.25, 0.4, -0.1, 3.15355853219039639e-01 },
    { 0.25, 0.4, -0.09, 3.15442922500577871e-01 },
    { 0.25, 0.4, -0.01, 3.16140458411438841e-01 },
    { 0.25, 0.4, -1e-5, 3.16227678697109604e-01 },
    { 0.25, 0.4, -1e-9, 3.16227766008105982e-01 },
    { 0.25, 0.4, -1e-15, 3.16227766016837941e-01 },
    { 0.25, 0.4, 0, 3.16227766016837941e-01 },
    { 0.25, 0.4, 1e-15, 3.16227766016837941e-01 },
    { 0.25, 0.4, 1e-9, 3.16227766025569901e-01 },
    { 0.25, 0.4, 1e-5, 3.16227853336590370e-01 },
    { 0.25, 0.4, 0.01, 3.16315097733728456e-01 },
    { 0.25, 0.4, 0.09, 3.17014562277322332e-01 },
    { 0.25, 0.4, 0.1, 3.17102089525961861e-01 },
    { 0.25, 0.4, 0.11, 3.17189636106154693e-01 },
    { 0.25, 0.4, 1, 3.25000000000000011e-01 },
    { 0.25, 0.4, 2, 3.33541601603158322e-01 },
    { 0.25, 0.4, 6, 3.59814754196133346e-01 },
    { 0.25, 0.4, 50, 3.94493081797834655e-01 },
    { 0.25, 0.4, 1000, 3.99722837196181013e-01 },
    { 0.001, 10, -1000, 1.00069338746258066e-03 },
    { 0.001, 10, -50, 1.01395947979002914e-03 },
    { 0.001, 10, -2, 1.41421355530202734e-03 },
    { 0.001, 10, -1, 1.99980001999800015e-03 },
    { 0.001, 10, -0.11, 3.26377818269695252e-02 },
    { 0.001, 10, -0.1, 3.58835437045881903e-02 },
    { 0.001, 10, -0.09, 3.95261222209409915e-02 },
    { 0.001, 10, -0.01, 8.99424195460784143e-02 },
    { 0.001, 10, -1e-5, 9.99893967659653965e-02 },
    { 0.001, 10, -1e-9, 9.99999989396203881e-02 },
    { 0.001, 10, -1e-15, 9.99999999999989370e-02 },
    { 0.001, 10, 0, 1.00000000000000006e-01 },
    { 0.001, 10, 1e-15, 1.00000000000001060e-01 },
    { 0.001, 10, 1e-9, 1.00000001060379623e-01 },
    { 0.001, 10, 1e-5, 1.00010604358439559e-01 },
    { 0.001, 10, 0.01, 1.11182243600606037e-01 },
    { 0.001, 10, 0.09, 2.52997244305994351e-01 },
    { 0.001, 10, 0.1, 2.78679276559894717e-01 },
    { 0.001, 10, 0.11, 3.06393371124771552e-01 },
    { 0.001, 10, 1, 5.00049999999999972e+00 },
    { 0.001, 10, 2, 7.07106784722081461e+00 },
    { 0.001, 10, 6, 8.90898718140339341e+00 },
    { 0.001, 10, 50, 9.86232704493359158e+00 },
    { 0.001, 10, 1000, 9.99307092990452439e+00 },
    { 3, 3, -1000, 3.00000000000000000e+00 },
    { 3, 3, -50, 3.00000000000000000e+00 },
    { 3, 3, -2, 3.00000000000000000e+00 },
    { 3, 3, -1, 3.00000000000000000e+00 },
    { 3, 3, -0.11, 3.00000000000000000e+00 },
    { 3, 3, -0.1, 3.00000000000000000e+00 },
    { 3, 3, -0.09, 3.00000000000000000e+00 },
    { 3, 3, -0.01, 3.00000000000000000e+00 },
    { 3, 3, -1e-5, 3.00000000000000000e+00 },
    { 3, 3, -1e-9, 3.00000000000000000e+00 },
    { 3, 3, -1e-15, 3.00000000000000000e+00 },
    { 3, 3, 0, 3.00000000000000000e+00 },
    { 3, 3, 1e-15, 3.00000000000000000e+00 },
    { 3, 3, 1e-9, 3.00000000000000000e+00 },
    { 3, 3, 1e-5, 3.00000000000000000e+00 },
    { 3, 3, 0.01, 3.00000000000000000e+00 },
    { 3, 3, 0.09, 3.00000000000000000e+00 },
    { 3, 3, 0.1, 3.00000000000000000e+00 },
    { 3, 3, 0.11, 3.00000000000000000e+00 },
    { 3, 3, 1, 3.00000000000000000e+00 },
    { 3, 3, 2, 3.00000000000000000e+00 },
    { 3, 3, 6, 3.00000000000000000e+00 },
    { 3, 3, 50, 3.00000000000000000e+00 },
    { 3, 3, 1000, 3.00000000000000000e+00 },
};

// Test: The generalized mean has the precision of the machine for any
// exponent, also for a small one, where the formula with the power 1/p has
// a relative error of the machine precision divided by the exponent, and
// for a large one, where the powers of the values overflow. It does not
// depend on the order of the values.
TEST(GeneralizedMeanTest, PreciseForAnyExponent)
{
    for (const auto &ref : c_generalizedMeans)
    {
        SCOPED_TRACE(gmx::formatString("x1 %g x2 %g exponent %g", ref.x1, ref.x2, ref.exponent));
        const double tolerance = 5e-15*ref.mean;
        EXPECT_NEAR(ref.mean, combineGeneralizedMean(ref.x1, ref.x2, ref.exponent), tolerance);
        EXPECT_NEAR(ref.mean, combineGeneralizedMean(ref.x2, ref.x1, ref.exponent), tolerance);
    }
}

// Test: The generalized mean passes through the geometric mean at an
// exponent of zero without a step, with the slope g u^2/2 of the formula,
// u = log(x2/x1)/2, and it has no step elsewhere either. It used to be the
// geometric mean for all exponents between -0.1 and 0.1, with a step of 2.4%
// at both ends for the values 1 and 4 (defect D16 of the test review of
// 2026-12-11).
TEST(GeneralizedMeanTest, SmoothThroughZero)
{
    const double x1 = 1, x2 = 4;
    const double g  = std::sqrt(x1*x2);
    const double u  = 0.5*std::log(x2/x1);
    EXPECT_EQ(g, combineGeneralizedMean(x1, x2, 0));
    for (double h : { 1e-3, 1e-6, 1e-9 })
    {
        const double slope = (combineGeneralizedMean(x1, x2, h) - combineGeneralizedMean(x1, x2, -h))/(2*h);
        EXPECT_NEAR(0.5*g*u*u, slope, 1e-3) << "h " << h;
    }
    // No step: neighbouring exponents give neighbouring values, and the
    // mean grows with the exponent everywhere
    const double dp       = 1e-4;
    double       previous = combineGeneralizedMean(x1, x2, -0.5);
    for (int i = 1; i <= 10000; i++)
    {
        const double p     = -0.5 + i*dp;
        const double value = combineGeneralizedMean(x1, x2, p);
        EXPECT_GT(value, previous) << "exponent " << p;
        EXPECT_LT(value - previous, 2*dp*g*u*u) << "exponent " << p;
        previous = value;
    }
}

// Test: The generalized mean is the well-known rule for the exponents of
// the table in the manual
TEST(GeneralizedMeanTest, WellKnownRules)
{
    const std::vector<std::pair<double, CombRule>> rules = {
        { -2, CombRule::InverseSquare }, { -1, CombRule::HogervorstEpsilon },
        { -0.5, CombRule::HalgrenEpsilon }, { 0, CombRule::Geometric },
        { 1, CombRule::Arithmetic }, { 3, CombRule::Volumetric }, { 6, CombRule::WaldmanSigma }
    };
    for (const auto &rule : rules)
    {
        for (const auto &x : std::vector<std::pair<double, double>>{ { 1, 4 }, { 0.25, 0.4 }, { 3, 3 }, { 0.001, 10 } })
        {
            const double expected = combineTwo(rule.second, x.first, x.second);
            EXPECT_NEAR(expected, combineGeneralizedMean(x.first, x.second, rule.first), 1e-14*expected)
                << combinationRuleName(rule.second) << " " << x.first << " " << x.second;
        }
    }
}

// Test: The generalized mean lies between the smaller and the larger value,
// which it reaches for a large negative and positive exponent, without
// overflow of the powers
TEST(GeneralizedMeanTest, BetweenTheValues)
{
    const double x1 = 0.001, x2 = 10;
    for (double p : { -1e6, -1e3, -30.0, -1.0, -1e-3, 0.0, 1e-3, 1.0, 30.0, 1e3, 1e6 })
    {
        const double value = combineGeneralizedMean(x1, x2, p);
        EXPECT_TRUE(std::isfinite(value)) << "exponent " << p;
        EXPECT_GE(value, x1) << "exponent " << p;
        EXPECT_LE(value, x2) << "exponent " << p;
    }
    EXPECT_NEAR(x1, combineGeneralizedMean(x1, x2, -1e6), 1e-5*x1);
    EXPECT_NEAR(x2, combineGeneralizedMean(x1, x2, 1e6), 1e-5*x2);
}

// Test: With a value of zero the generalized mean is the limit of the
// formula: the other value times 2^(-1/p) for a positive exponent and zero
// otherwise, as the rules InverseSquare and HogervorstEpsilon have it. A
// value of zero used to be left out of the sum for a negative exponent too,
// which gave 5.66 for the values 0 and 4 with the exponent -2. The mean is
// continuous in the values and in the exponent there.
TEST(GeneralizedMeanTest, ValueOfZero)
{
    for (double p : { 1e-3, 0.05, 0.11, 1.0, 2.0, 30.0 })
    {
        // The error of the exponent 1/p times log(2) counts for a small p
        const double expected = 4*std::pow(2.0, -1/p);
        EXPECT_NEAR(expected, combineGeneralizedMean(0, 4, p), 1e-12*expected) << "exponent " << p;
        EXPECT_NEAR(expected, combineGeneralizedMean(4, 0, p), 1e-12*expected) << "exponent " << p;
        // A value that goes to zero, which converges slowly for a small exponent
        if (p >= 0.05)
        {
            EXPECT_NEAR(expected, combineGeneralizedMean(1e-300, 4, p), 1e-6*expected) << "exponent " << p;
        }
        EXPECT_EQ(0, combineGeneralizedMean(0, 0, p));
    }
    for (double p : { 0.0, -1e-3, -0.05, -1.0, -2.0, -30.0 })
    {
        EXPECT_EQ(0, combineGeneralizedMean(0, 4, p)) << "exponent " << p;
        EXPECT_EQ(0, combineGeneralizedMean(4, 0, p)) << "exponent " << p;
        EXPECT_EQ(0, combineGeneralizedMean(0, 0, p)) << "exponent " << p;
        EXPECT_LT(combineGeneralizedMean(1e-300, 4, p), 1e-100) << "exponent " << p;
    }
    EXPECT_EQ(combineTwo(CombRule::InverseSquare, 0, 4), combineGeneralizedMean(0, 4, -2));
    EXPECT_EQ(combineTwo(CombRule::HogervorstEpsilon, 0, 4), combineGeneralizedMean(0, 4, -1));
    EXPECT_EQ(combineTwo(CombRule::Geometric, 0, 4), combineGeneralizedMean(0, 4, 0));
    // The exponent that goes to zero from above
    EXPECT_LT(combineGeneralizedMean(0, 4, 1e-6), 1e-300);
}

// Test: No combination rule gives a value that is not finite when the values
// are zero, as HogervorstEpsilon (0/0) did for two zero epsilons, which made
// the sigma of HogervorstSigma not a number as well (issue #1521). Two zero
// values give zero, also for the rules that need sigma, epsilon or gamma.
TEST(CombinationRuleZeroTest, FiniteForZero)
{
    for (auto rule : { CombRule::Geometric, CombRule::Arithmetic, CombRule::Volumetric,
                       CombRule::InverseSquare, CombRule::HogervorstEpsilon, CombRule::Yang,
                       CombRule::WaldmanSigma, CombRule::HalgrenEpsilon, CombRule::QiSigma })
    {
        for (const auto &x : std::vector<std::pair<double, double>>{ { 0, 0 }, { 0, 2 }, { 2, 0 } })
        {
            const double value = combineTwo(rule, x.first, x.second);
            EXPECT_TRUE(std::isfinite(value)) << combinationRuleName(rule) << " " << x.first << " " << x.second;
            if (x.first == 0 && x.second == 0)
            {
                EXPECT_EQ(0, value) << combinationRuleName(rule);
            }
        }
    }
    // Zero epsilons
    EXPECT_EQ(0, combineHogervorstSigma(0, 0, 15, 16, 3, 4));
    EXPECT_EQ(0, combineWaldmanEpsilon(0, 0, 3, 4));
    EXPECT_EQ(0, combineWaldmanEpsilon(1, 2, 0, 0));
    EXPECT_EQ(0, combineGeneralizedMean(0, 0, 2));
    // Zero sigmas
    EXPECT_EQ(0, (combination::masonGamma<combination::StdMath, double>(15, 16, 0, 4)));
    EXPECT_EQ(0, (combination::masonGamma<combination::StdMath, double>(15, 16, 0, 0)));
    EXPECT_TRUE(std::isfinite(combination::masonGamma<combination::StdMath, double>(15, 16, 3, 4)));
}

// Test: HalgrenEpsilon is Eqn. cr_harmonic_mean of the manual,
// 4 x1 x2/(sqrt(x1) + sqrt(x2))^2, which lies between the geometric mean and
// HogervorstEpsilon, and gives x for two values x. A macro without
// parentheses made the denominator sqrt(x1) + sqrt(x2)*sqrt(x1) + sqrt(x2).
TEST(CombinationRuleFormulaTest, HalgrenEpsilon)
{
    for (const auto &x : std::vector<std::pair<double, double>>{ { 1, 2 }, { 0.3, 0.9 }, { 5, 5 } })
    {
        double x1 = x.first, x2 = x.second;
        double s  = std::sqrt(x1) + std::sqrt(x2);
        double h  = combineTwo(CombRule::HalgrenEpsilon, x1, x2);
        EXPECT_NEAR(4*x1*x2/(s*s), h, 1e-14*h);
        EXPECT_LE(h, combineTwo(CombRule::Geometric, x1, x2)*(1 + 1e-14));
        EXPECT_GE(h, combineTwo(CombRule::HogervorstEpsilon, x1, x2)*(1 - 1e-14));
    }
    EXPECT_NEAR(5, combineTwo(CombRule::HalgrenEpsilon, 5.0, 5.0), 1e-14);
}

//! Pairs of values with ratios from one to a million
const std::vector<std::pair<double, double>> c_valuePairs = {
    { 1, 1 }, { 1, 2 }, { 0.3, 0.31 }, { 0.25, 0.4 }, { 3, 7 }, { 0.012, 2.5 },
    { 1e-3, 10 }, { 1e-3, 1e3 }, { 5, 5.000001 }, { 123.4, 0.5678 }
};

/* Test: The rules that combine two values against their formulas in the
 * manual, written out here, and what any mean has to do: two equal values
 * give that value, the order of the values does not matter, the result
 * lies between the values, and values that are both scaled give the
 * scaled result. The power means, all but Yang and QiSigma, grow with
 * each of the values.
 */
TEST(CombinationRuleFormulaTest, TwoValueRules)
{
    struct Rule
    {
        CombRule                              rule;
        bool                                  powerMean;
        std::function<double(double, double)> formula;
    };
    const std::vector<Rule> rules = {
        { CombRule::Geometric, true, [](double a, double b) { return std::sqrt(a*b); } },
        { CombRule::Arithmetic, true, [](double a, double b) { return (a + b)/2; } },
        { CombRule::Volumetric, true, [](double a, double b) { return std::cbrt((a*a*a + b*b*b)/2); } },
        { CombRule::InverseSquare, true, [](double a, double b) { return 1/std::sqrt((1/(a*a) + 1/(b*b))/2); } },
        { CombRule::HogervorstEpsilon, true, [](double a, double b) { return 2/(1/a + 1/b); } },
        { CombRule::HalgrenEpsilon, true, [](double a, double b) { return std::pow((1/std::sqrt(a) + 1/std::sqrt(b))/2, -2); } },
        { CombRule::WaldmanSigma, true, [](double a, double b) { return std::pow((std::pow(a, 6) + std::pow(b, 6))/2, 1.0/6); } },
        { CombRule::Yang, false, [](double a, double b) { return (1/a + 1/b)/(1/(a*a) + 1/(b*b)); } },
        { CombRule::QiSigma, false, [](double a, double b) { return (a*a*a + b*b*b)/(a*a + b*b); } }
    };
    for (const auto &r : rules)
    {
        for (const auto &x : c_valuePairs)
        {
            SCOPED_TRACE(gmx::formatString("%s %g %g", combinationRuleName(r.rule).c_str(), x.first, x.second));
            const double x1 = x.first, x2 = x.second;
            const double value = combineTwo(r.rule, x1, x2);
            const double toler = 1e-13*value;
            EXPECT_NEAR(r.formula(x1, x2), value, toler);
            EXPECT_DOUBLE_EQ(value, combineTwo(r.rule, x2, x1));
            EXPECT_GE(value, std::min(x1, x2) - toler);
            EXPECT_LE(value, std::max(x1, x2) + toler);
            EXPECT_NEAR(x1, combineTwo(r.rule, x1, x1), 1e-13*x1);
            EXPECT_NEAR(x2, combineTwo(r.rule, x2, x2), 1e-13*x2);
            for (double scale : { 1e-3, 2.5, 4e4 })
            {
                EXPECT_NEAR(scale*value, combineTwo(r.rule, scale*x1, scale*x2), scale*toler);
            }
            if (r.powerMean)
            {
                // The smaller of two very different values does not change
                // the means with a large exponent within the precision
                EXPECT_GE(combineTwo(r.rule, 1.01*x1, x2), value);
                EXPECT_GE(combineTwo(r.rule, x1, 1.01*x2), value);
                if (std::max(x1, x2) < 100*std::min(x1, x2))
                {
                    EXPECT_GT(combineTwo(r.rule, 1.01*x1, x2), value);
                    EXPECT_GT(combineTwo(r.rule, x1, 1.01*x2), value);
                }
            }
        }
    }
    // These rules need other parameters and cannot combine two values
    for (auto rule : { CombRule::HogervorstSigma, CombRule::WaldmanEpsilon, CombRule::QiEpsilon,
                       CombRule::MasonGamma, CombRule::Kronecker, CombRule::GeneralizedMean })
    {
        EXPECT_THROW(combineTwo(rule, 1.0, 2.0), gmx::InternalError) << combinationRuleName(rule);
    }
}

/* Test: The order of the rules. The power means grow with their exponent,
 * -2 for InverseSquare, -1 for HogervorstEpsilon, -1/2 for HalgrenEpsilon,
 * 0 for Geometric, 1 for Arithmetic, 3 for Volumetric and 6 for
 * WaldmanSigma. Yang is below all of them and QiSigma is above the
 * arithmetic mean. They are all the same for equal values only.
 */
TEST(CombinationRuleFormulaTest, OrderOfTheRules)
{
    const std::vector<CombRule> order = {
        CombRule::Yang, CombRule::InverseSquare, CombRule::HogervorstEpsilon, CombRule::HalgrenEpsilon,
        CombRule::Geometric, CombRule::Arithmetic, CombRule::Volumetric, CombRule::WaldmanSigma
    };
    for (const auto &x : c_valuePairs)
    {
        SCOPED_TRACE(gmx::formatString("%g %g", x.first, x.second));
        // A difference of the values of a relative size d changes the means by d^2
        const double d       = (x.second - x.first)/(x.second + x.first);
        bool         differ  = d*d > 1e-10;
        double       previous = std::min(x.first, x.second);
        for (auto rule : order)
        {
            const double value = combineTwo(rule, x.first, x.second);
            if (differ)
            {
                EXPECT_GT(value, previous) << combinationRuleName(rule);
            }
            else
            {
                const double mean = 0.5*(x.first + x.second);
                EXPECT_NEAR(mean, value, 1e-9*mean) << combinationRuleName(rule);
            }
            previous = value;
        }
        const double qi = combineTwo(CombRule::QiSigma, x.first, x.second);
        if (differ)
        {
            EXPECT_LT(previous, std::max(x.first, x.second));
            EXPECT_GT(qi, combineTwo(CombRule::Arithmetic, x.first, x.second));
            EXPECT_LT(qi, std::max(x.first, x.second));
        }
    }
}

//! Sigma, epsilon and gamma of two particle types
struct VdwPair
{
    //! The sigmas
    double s1, s2;
    //! The epsilons
    double e1, e2;
    //! The gammas
    double g1, g2;
};

//! Like and unlike particle types
const std::vector<VdwPair> c_vdwPairs = {
    { 0.3, 0.3, 0.5, 0.5, 14, 14 },
    { 0.3, 0.4, 0.5, 0.5, 14, 14 },
    { 0.3, 0.3, 0.2, 0.9, 14, 14 },
    { 0.3, 0.3, 0.5, 0.5, 12, 17 },
    { 0.25, 0.41, 0.1, 1.3, 11.5, 16 },
    { 0.1, 0.5, 0.01, 2, 7, 20 }
};

/* Test: The rules of Waldman and Hagler, sigma from the sixth powers and
 * epsilon = sqrt(e1 e2) 2 s1^3 s2^3/(s1^6 + s2^6), are those for which
 * the dispersion coefficient epsilon sigma^6 of the pair is the geometric
 * mean of those of the particles. The epsilon is the geometric mean for
 * equal sigmas and smaller otherwise. QiEpsilon is the same function.
 */
TEST(CombinationRuleFormulaTest, WaldmanHagler)
{
    for (const auto &p : c_vdwPairs)
    {
        SCOPED_TRACE(gmx::formatString("sigma %g %g epsilon %g %g", p.s1, p.s2, p.e1, p.e2));
        const double sigma   = combineTwo(CombRule::WaldmanSigma, p.s1, p.s2);
        const double epsilon = combineWaldmanEpsilon(p.e1, p.e2, p.s1, p.s2);
        const double c6      = std::sqrt(p.e1*std::pow(p.s1, 6)*p.e2*std::pow(p.s2, 6));
        EXPECT_NEAR(c6, epsilon*std::pow(sigma, 6), 1e-13*c6);
        EXPECT_DOUBLE_EQ(epsilon, combineWaldmanEpsilon(p.e2, p.e1, p.s2, p.s1));
        const double geometric = std::sqrt(p.e1*p.e2);
        if (p.s1 == p.s2)
        {
            EXPECT_NEAR(geometric, epsilon, 1e-14*geometric);
        }
        else
        {
            EXPECT_LT(epsilon, geometric);
        }
        // The same particle twice
        EXPECT_NEAR(p.e1, combineWaldmanEpsilon(p.e1, p.e1, p.s1, p.s1), 1e-14*p.e1);
        // Scaling both sigmas does not change epsilon
        EXPECT_NEAR(epsilon, combineWaldmanEpsilon(p.e1, p.e2, 10*p.s1, 10*p.s2), 1e-13*epsilon);
    }
}

/* Test: The rules of Hogervorst for the Buckingham potential, with the
 * harmonic mean for epsilon and the arithmetic mean for gamma. The
 * dispersion coefficient of that potential is
 * epsilon gamma sigma^6/(gamma - 6), and the sigma of the pair is the one
 * for which this is the geometric mean of those of the particles.
 */
TEST(CombinationRuleFormulaTest, Hogervorst)
{
    const auto c6 = [](double e, double g, double s) { return e*g*std::pow(s, 6)/(g - 6); };
    for (const auto &p : c_vdwPairs)
    {
        SCOPED_TRACE(gmx::formatString("sigma %g %g epsilon %g %g gamma %g %g", p.s1, p.s2, p.e1, p.e2, p.g1, p.g2));
        const double epsilon = combineTwo(CombRule::HogervorstEpsilon, p.e1, p.e2);
        const double gamma   = combineTwo(CombRule::Arithmetic, p.g1, p.g2);
        const double sigma   = combineHogervorstSigma(p.e1, p.e2, p.g1, p.g2, p.s1, p.s2);
        const double expect  = std::sqrt(c6(p.e1, p.g1, p.s1)*c6(p.e2, p.g2, p.s2));
        EXPECT_NEAR(expect, c6(epsilon, gamma, sigma), 1e-13*expect);
        EXPECT_NEAR(sigma, combineHogervorstSigma(p.e2, p.e1, p.g2, p.g1, p.s2, p.s1), 1e-14*sigma);
        // The same particle twice
        EXPECT_NEAR(p.s1, combineHogervorstSigma(p.e1, p.e1, p.g1, p.g1, p.s1, p.s1), 1e-14*p.s1);
        // Sigma is a length
        EXPECT_NEAR(10*sigma, combineHogervorstSigma(p.e1, p.e2, p.g1, p.g2, 10*p.s1, 10*p.s2), 1e-13*sigma);
        // The scale of the energy does not matter
        EXPECT_NEAR(sigma, combineHogervorstSigma(7*p.e1, 7*p.e2, p.g1, p.g2, p.s1, p.s2), 1e-13*sigma);
    }
}

/* Test: The gamma of Mason, sqrt(s1 s2) (g1/s1 + g2/s2)/2: with the
 * geometric mean for sigma, the exponent gamma/sigma of the repulsion of
 * the pair is the average of those of the particles.
 */
TEST(CombinationRuleFormulaTest, MasonGamma)
{
    for (const auto &p : c_vdwPairs)
    {
        SCOPED_TRACE(gmx::formatString("sigma %g %g gamma %g %g", p.s1, p.s2, p.g1, p.g2));
        const double gamma = combination::masonGamma<combination::StdMath, double>(p.g1, p.g2, p.s1, p.s2);
        const double sigma = combineTwo(CombRule::Geometric, p.s1, p.s2);
        EXPECT_NEAR(0.5*(p.g1/p.s1 + p.g2/p.s2), gamma/sigma, 1e-13*gamma/sigma);
        EXPECT_DOUBLE_EQ(gamma, (combination::masonGamma<combination::StdMath, double>(p.g2, p.g1, p.s2, p.s1)));
        EXPECT_NEAR(p.g1, (combination::masonGamma<combination::StdMath, double>(p.g1, p.g1, p.s1, p.s1)), 1e-14*p.g1);
    }
}

/*! \brief Combine the van der Waals parameters of the hydrogen fluoride force field with a rule for epsilon
 * \param[in]  rule    The combination rule of epsilon
 * \param[out] mixed   The epsilon of the pair f and hf
 * \param[out] same    The epsilon of the pair f and f
 */
void combineEpsilon(const std::string &rule, double *mixed, double *same)
{
    ForceField pd;
    readForceField(gmx::test::TestFileManager::getInputFilePath("forcefields/HF-LJ14-7.xml"), &pd);
    auto *vdw = pd.findForces(InteractionType::VDW);
    ASSERT_EQ(Potential::LJ14_7, vdw->potential());
    // Different sigma and epsilon for the two particle types
    const std::map<std::string, std::pair<double, double>> sigmaEpsilon = {
        { "f", { 0.32, 0.6 } }, { "hf", { 0.21, 0.15 } }
    };
    for (const auto &se : sigmaEpsilon)
    {
        auto *params = vdw->findParameters(Identifier(se.first));
        ASSERT_TRUE(params != nullptr) << se.first;
        params->find("sigma")->second.forceSetValue(se.second.first);
        params->find("epsilon")->second.forceSetValue(se.second.second);
    }
    vdw->addCombinationRule("epsilon", rule);
    MsgHandler msghandler;
    generateDependentParameter(&msghandler, &pd, true);
    EXPECT_TRUE(msghandler.ok());
    auto *pairFHf = vdw->findParameters(Identifier({ "f", "hf" }, { 1 }, CanSwap::Yes));
    auto *pairFF  = vdw->findParameters(Identifier({ "f", "f" }, { 1 }, CanSwap::Yes));
    ASSERT_TRUE(pairFHf != nullptr && pairFF != nullptr);
    *mixed = pairFHf->find("epsilon")->second.value();
    *same  = pairFF->find("epsilon")->second.value();
}

// Test: QiEpsilon, the epsilon of Qi et al. (Eqn. cr_whepsilon of the
// manual), from the sigma and epsilon of both particle types, as
// WaldmanEpsilon, when the pairs of a force field are made
TEST(CombinationRuleForceFieldTest, QiEpsilon)
{
    double s1 = 0.32, e1 = 0.6, s2 = 0.21, e2 = 0.15;
    double s13 = s1*s1*s1, s23 = s2*s2*s2;
    double expected = std::sqrt(e1*e2)*2*s13*s23/(s13*s13 + s23*s23);
    double mixed = 0, same = 0;
    combineEpsilon("QiEpsilon", &mixed, &same);
    EXPECT_NEAR(expected, mixed, 1e-12*expected);
    // The same particle types keep their epsilon
    EXPECT_NEAR(e1, same, 1e-12*e1);
    double waldman = 0, waldmanSame = 0;
    combineEpsilon("WaldmanEpsilon", &waldman, &waldmanSame);
    EXPECT_EQ(waldman, mixed);
    // Clearly not the geometric mean
    EXPECT_GT(std::abs(mixed - std::sqrt(e1*e2)), 0.01*mixed);
}

// Test: A potential without sigma and epsilon cannot use QiEpsilon
TEST(CombinationRuleForceFieldTest, QiEpsilonNeedsSigma)
{
    ForceField pd;
    readForceField(gmx::test::TestFileManager::getInputFilePath("forcefields/HF-LJ14-7.xml"), &pd);
    ForceFieldParameterList buckingham("BUCKINGHAM", CanSwap::Yes);
    for (const std::string type : { "f", "hf" })
    {
        buckingham.addParameter(Identifier(type), "Abh",
                                ForceFieldParameter("kJ/mol", 5e4, 0, 1, 1e4, 1e5, Mutability::Bounded, true, true));
        buckingham.addParameter(Identifier(type), "bbh",
                                ForceFieldParameter("1/nm", 35, 0, 1, 30, 45, Mutability::Bounded, true, true));
        buckingham.addParameter(Identifier(type), "c6bh",
                                ForceFieldParameter("kJ/mol nm6", 2e-3, 0, 1, 1e-3, 4e-3, Mutability::Bounded, true, true));
    }
    buckingham.addCombinationRule("Abh", "QiEpsilon");
    buckingham.addCombinationRule("bbh", "Arithmetic");
    buckingham.addCombinationRule("c6bh", "Geometric");
    (*pd.forces())[InteractionType::VDW] = buckingham;
    MsgHandler msghandler;
    EXPECT_THROW(generateDependentParameter(&msghandler, &pd, true), gmx::InvalidInputError);
}

// Test: The parameters of SLATER_ISA, which has the parameters of
// BORN_MAYER, are combined each on their own, as those of BORN_MAYER.
// pairCombination had no case for SLATER_ISA, so that combining them
// was a fatal error (issue #1688).
TEST(CombinationRuleForceFieldTest, SlaterIsa)
{
    ForceField pd;
    readForceField(gmx::test::TestFileManager::getInputFilePath("forcefields/HF-LJ14-7.xml"), &pd);
    ForceFieldParameterList slater("SLATER_ISA", CanSwap::Yes);
    const std::map<std::string, std::pair<double, double>> ab = {
        { "f", { 4e4, 36 } }, { "hf", { 1e4, 42 } }
    };
    for (const auto &p : ab)
    {
        slater.addParameter(Identifier(p.first), "aexp",
                            ForceFieldParameter("kJ/mol", p.second.first, 0, 1, 1e3, 1e5, Mutability::Bounded, true, true));
        slater.addParameter(Identifier(p.first), "bexp",
                            ForceFieldParameter("1/nm", p.second.second, 0, 1, 30, 45, Mutability::Bounded, true, true));
    }
    slater.addCombinationRule("aexp", "Geometric");
    slater.addCombinationRule("bexp", "Arithmetic");
    (*pd.forces())[InteractionType::VDW] = slater;
    MsgHandler msghandler;
    generateDependentParameter(&msghandler, &pd, true);
    EXPECT_TRUE(msghandler.ok());
    auto *vdw     = pd.findForces(InteractionType::VDW);
    auto *pairFHf = vdw->findParameters(Identifier({ "f", "hf" }, { 1 }, CanSwap::Yes));
    ASSERT_TRUE(pairFHf != nullptr);
    EXPECT_NEAR(2e4, pairFHf->find("aexp")->second.value(), 1e-8);
    EXPECT_NEAR(39, pairFHf->find("bexp")->second.value(), 1e-12);
}

TEST(CombRuleUtilTest, Extract)
{
    ForceField pd;
    readForceField(gmx::test::TestFileManager::getInputFilePath("forcefields/ACM-g1.xml"), &pd);
    const auto count = [&pd](const char *rules)
          {
              CombRuleUtil         crule;
              std::vector<t_pargs> pa;
              crule.addPargs(&pa);
              *pa[0].u.c = rules;
              return crule.extract(&pd);
          };
    // Sigma is Geometric in ACM-g
    EXPECT_EQ(0, count("VANDERWAALS:sigma:Geometric"));
    EXPECT_EQ(1, count("VANDERWAALS:sigma:Arithmetic"));
    EXPECT_EQ(CombRule::Arithmetic, pd.findForcesConst(InteractionType::VDW).combinationRuleConst("sigma").rule());
    EXPECT_EQ(0, count("VANDERWAALS:sigma:Arithmetic"));
    EXPECT_EQ(2, count("VANDERWAALS:epsilon:Arithmetic VANDERWAALS:gamma:Arithmetic"));
}

// The expressions of the combination rules for OpenMM, see
// https://github.com/AlexandriaChemistry/ACT/issues/1710. That they give
// the numbers of the rules is tested with OpenMM itself, by the tests of
// the OpenMM interface in ACT-utilities.

//! The names of a potential with sigma, epsilon and gamma
static const CombinationNames allNames = { "sigma", "epsilon", "gamma", "vsite" };

// Test: The rules of two values, with the values of the two particles
TEST(CombinationRuleExpression, TwoValues)
{
    EXPECT_EQ("sigma=sqrt(sigma1*sigma2)",
              combinationRuleExpression(CombRule::Geometric, "sigma", 0, {}));
    EXPECT_EQ("bexp=0.5*(bexp1+bexp2)",
              combinationRuleExpression(CombRule::Arithmetic, "bexp", 0, {}));
    EXPECT_EQ("sigma=(0.5*(sigma1^3+sigma2^3))^(1/3)",
              combinationRuleExpression(CombRule::Volumetric, "sigma", 0, {}));
    EXPECT_EQ("sigma=(0.5*(sigma1^6+sigma2^6))^(1/6)",
              combinationRuleExpression(CombRule::WaldmanSigma, "sigma", 0, {}));
}

// Test: The rules that divide give zero, without a division by zero,
// where the rule of ACT gives zero
TEST(CombinationRuleExpression, ZeroParameters)
{
    EXPECT_EQ("epsilon=select(epsilon1+epsilon2,2*epsilon1*epsilon2/(epsilon1+epsilon2),0)",
              combinationRuleExpression(CombRule::HogervorstEpsilon, "epsilon", 0, {}));
    EXPECT_EQ("sigma=select(sigma1*sigma2,sqrt(2/(sigma1^(-2)+sigma2^(-2))),0)",
              combinationRuleExpression(CombRule::InverseSquare, "sigma", 0, {}));
    EXPECT_EQ("sigma=select(sigma1^2+sigma2^2,(sigma1^3+sigma2^3)/(sigma1^2+sigma2^2),0)",
              combinationRuleExpression(CombRule::QiSigma, "sigma", 0, {}));
    EXPECT_EQ("epsilon=select(epsilon1+epsilon2,4*epsilon1*epsilon2/(sqrt(epsilon1)+sqrt(epsilon2))^2,0)",
              combinationRuleExpression(CombRule::HalgrenEpsilon, "epsilon", 0, {}));
    EXPECT_EQ("x=select(x1*x2,x1*x2*(x1+x2)/(x1^2+x2^2),0)",
              combinationRuleExpression(CombRule::Yang, "x", 0, {}));
}

// Test: The expression of the generalized mean for OpenMM: the geometric
// mean for an exponent of zero, a series without the power 1/p for a small
// exponent, and the formula itself otherwise, which is zero for a negative
// exponent if a value is zero, as in ACT
TEST(CombinationRuleExpression, GeneralizedMean)
{
    EXPECT_EQ("sigma=sqrt(sigma1*sigma2)",
              combinationRuleExpression(CombRule::GeneralizedMean, "sigma", 0, {}));
    EXPECT_EQ("sigma=select(sigma1*sigma2,sqrt(sigma1*sigma2)*exp((0.005)*sigma_u^2*(0.5-sigma_z^2*(1/12-sigma_z^2/45))),0);"
              "sigma_z=(0.005)*sigma_u;sigma_u=0.5*log(sigma2/sigma1)",
              combinationRuleExpression(CombRule::GeneralizedMean, "sigma", 0.005, {}));
    EXPECT_EQ("sigma=(0.5*(sigma1^(0.05)+sigma2^(0.05)))^(20)",
              combinationRuleExpression(CombRule::GeneralizedMean, "sigma", 0.05, {}));
    EXPECT_EQ("sigma=(0.5*(sigma1^(2)+sigma2^(2)))^(0.5)",
              combinationRuleExpression(CombRule::GeneralizedMean, "sigma", 2, {}));
    EXPECT_EQ("epsilon=select(epsilon1*epsilon2,(0.5*(epsilon1^(-1)+epsilon2^(-1)))^(-1),0)",
              combinationRuleExpression(CombRule::GeneralizedMean, "epsilon", -1, {}));
}

// Test: The rules that need other parameters than their own
TEST(CombinationRuleExpression, OtherParameters)
{
    EXPECT_EQ("epsilon=select(sigma1^6+sigma2^6,sqrt(epsilon1*epsilon2)*2*sigma1^3*sigma2^3/(sigma1^6+sigma2^6),0)",
              combinationRuleExpression(CombRule::WaldmanEpsilon, "epsilon", 0, allNames));
    EXPECT_EQ(combinationRuleExpression(CombRule::WaldmanEpsilon, "epsilon", 0, allNames),
              combinationRuleExpression(CombRule::QiEpsilon, "epsilon", 0, allNames));
    EXPECT_EQ("gamma=select(sigma1*sigma2,sqrt(sigma1*sigma2)*0.5*(gamma1/sigma1+gamma2/sigma2),0)",
              combinationRuleExpression(CombRule::MasonGamma, "gamma", 0, allNames));
    // The sigma of Hogervorst has the epsilon of Hogervorst and the
    // arithmetic mean of gamma in it, whatever their own rules. With rmin
    // as the distance parameter.
    const CombinationNames rmin = { "rmin", "epsilon", "gamma", "" };
    EXPECT_EQ("rmin=select(rmin_eps,(sqrt(abs(epsilon1*gamma1*rmin1^6/(gamma1-6))*abs(epsilon2*gamma2*rmin2^6/(gamma2-6)))"
              "*abs(rmin_gam-6)/(rmin_gam*rmin_eps))^(1/6),0);"
              "rmin_eps=select(epsilon1+epsilon2,2*epsilon1*epsilon2/(epsilon1+epsilon2),0);"
              "rmin_gam=0.5*(gamma1+gamma2)",
              combinationRuleExpression(CombRule::HogervorstSigma, "rmin", 0, rmin));
    // Only between an atom (0) and a virtual site (1)
    EXPECT_EQ("aexp=select(vsite1+vsite2-1,0,0.5*(aexp1+aexp2))",
              combinationRuleExpression(CombRule::Kronecker, "aexp", 0, allNames));
    // Without the names they need
    for (const auto rule : { CombRule::WaldmanEpsilon, CombRule::QiEpsilon, CombRule::MasonGamma,
                             CombRule::HogervorstSigma, CombRule::Kronecker })
    {
        EXPECT_THROW(combinationRuleExpression(rule, "x", 0, {}), gmx::InvalidInputError)
            << combinationRuleName(rule);
    }
}

// Test: Each rule has an expression that defines the parameter from those
// of the two particles
TEST(CombinationRuleExpression, AllRules)
{
    for (const auto rule : { CombRule::Geometric, CombRule::Arithmetic, CombRule::Volumetric,
                             CombRule::InverseSquare, CombRule::HogervorstEpsilon, CombRule::HogervorstSigma,
                             CombRule::Yang, CombRule::WaldmanSigma, CombRule::WaldmanEpsilon,
                             CombRule::HalgrenEpsilon, CombRule::QiSigma, CombRule::QiEpsilon,
                             CombRule::MasonGamma, CombRule::Kronecker, CombRule::GeneralizedMean })
    {
        // The parameter that the rule is for
        std::string name("sigma");
        if (CombRule::MasonGamma == rule)
        {
            name = "gamma";
        }
        else if (combinationRuleName(rule).find("Epsilon") != std::string::npos)
        {
            name = "epsilon";
        }
        const auto expression = combinationRuleExpression(rule, name, 3, allNames);
        EXPECT_EQ(0u, expression.find(name + "=")) << expression;
        EXPECT_NE(std::string::npos, expression.find(name + "1")) << expression;
        EXPECT_NE(std::string::npos, expression.find(name + "2")) << expression;
        // All names between braces were filled in
        EXPECT_EQ(std::string::npos, expression.find('{')) << expression;
    }
}

// Test: The rules of all parameters of a potential, in the order of its
// parameters
TEST(CombinationRuleExpression, Potential)
{
    CombRuleSet rules;
    rules.insert({ "sigma", ParamCombRule(CombRule::Volumetric) });
    rules.insert({ "epsilon", ParamCombRule(CombRule::Geometric) });
    rules.insert({ "gamma", ParamCombRule(CombRule::MasonGamma) });
    rules.insert({ "delta", ParamCombRule(CombRule::Arithmetic) });
    EXPECT_EQ("sigma=(0.5*(sigma1^3+sigma2^3))^(1/3); epsilon=sqrt(epsilon1*epsilon2); "
              "gamma=select(sigma1*sigma2,sqrt(sigma1*sigma2)*0.5*(gamma1/sigma1+gamma2/sigma2),0); "
              "delta=0.5*(delta1+delta2)",
              combinationRuleExpressions(Potential::LJ14_7, rules));
    // A potential without sigma and epsilon cannot have rules that need them
    CombRuleSet buckingham;
    buckingham.insert({ "Abh", ParamCombRule(CombRule::Geometric) });
    buckingham.insert({ "bbh", ParamCombRule(CombRule::Arithmetic) });
    EXPECT_THROW(combinationRuleExpressions(Potential::BUCKINGHAM, buckingham), gmx::InvalidInputError);
    buckingham.insert({ "c6bh", ParamCombRule(CombRule::WaldmanEpsilon) });
    EXPECT_THROW(combinationRuleExpressions(Potential::BUCKINGHAM, buckingham), gmx::InvalidInputError);
    buckingham.insert_or_assign("c6bh", ParamCombRule(CombRule::Geometric));
    EXPECT_EQ("Abh=sqrt(Abh1*Abh2); bbh=0.5*(bbh1+bbh2); c6bh=sqrt(c6bh1*c6bh2)",
              combinationRuleExpressions(Potential::BUCKINGHAM, buckingham));
    // The kind of particle is no parameter with a rule
    CombRuleSet bornMayer;
    bornMayer.insert({ "aexp", ParamCombRule(CombRule::Kronecker) });
    bornMayer.insert({ "bexp", ParamCombRule(CombRule::Arithmetic) });
    EXPECT_EQ("aexp=select(vsite1+vsite2-1,0,0.5*(aexp1+aexp2)); bexp=0.5*(bexp1+bexp2)",
              combinationRuleExpressions(Potential::BORN_MAYER, bornMayer, "vsite"));
}

} // namespace

} // namespace alexandria
