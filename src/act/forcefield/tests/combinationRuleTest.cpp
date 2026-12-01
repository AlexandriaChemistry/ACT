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

#include <cmath>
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

// Test: The number of combination rules from the command line that change
// those of the force field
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

// Test: The generalized mean is the geometric mean for a small exponent,
// as in ACT, and leaves out values of zero otherwise
TEST(CombinationRuleExpression, GeneralizedMean)
{
    EXPECT_EQ("sigma=sqrt(sigma1*sigma2)",
              combinationRuleExpression(CombRule::GeneralizedMean, "sigma", 0.05, {}));
    EXPECT_EQ("sigma=select(sigma_sum,(0.5*sigma_sum)^(0.5),0);"
              "sigma_sum=select(sigma1,sigma1^(2),0)+select(sigma2,sigma2^(2),0)",
              combinationRuleExpression(CombRule::GeneralizedMean, "sigma", 2, {}));
    EXPECT_EQ("epsilon=select(epsilon_sum,(0.5*epsilon_sum)^(-1),0);"
              "epsilon_sum=select(epsilon1,epsilon1^(-1),0)+select(epsilon2,epsilon2^(-1),0)",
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
