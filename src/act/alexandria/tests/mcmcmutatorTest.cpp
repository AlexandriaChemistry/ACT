/*
 * This file is part of the Alexandria Chemistry Toolkit.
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

/*! \file
 * \brief
 * Tests for MCMCMutator class.
 *
 * \author Mohammad Mehdi Ghahremanpour <mohammad.ghahremanpour@icm.uu.se>
 * \author David van der Spoel <david.vanderspoel@icm.uu.se>
 * \author Julian Ramon Marrades Furquet <julian@marrad.es>
 * \author Oskar Tegby <oskar.tegby@it.uu.se>
 * \ingroup module_alexandria
 */

#include "actpre.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <gtest/gtest.h>
#include <memory>
#include <string>
#include <utility>
#include <vector>

#include "act/alexandria/confighandler.h"
#include "act/alexandria/mcmcmutator.h"
#include "act/alexandria/molgen.h"
#include "act/alexandria/staticindividualinfo.h"
#include "act/basics/chargemodel.h"
#include "act/basics/dataset.h"
#include "act/basics/identifier.h"
#include "act/basics/interactiontype.h"
#include "act/basics/mutability.h"
#include "act/forcefield/forcefield.h"
#include "act/forcefield/forcefield_xml.h"
#include "act/ga/genome.h"
#include "act/gpu/gpu.h"
#include "act/qgen/qgen_resp.h"
#include "act/testutils/ga_test_helper.h"
#include "gromacs/utility/stringutil.h"
#include "testutils/cmdlinetest.h"
#include "testutils/refdata.h"
#include "testutils/testasserts.h"
#include "testutils/testfilemanager.h"

namespace alexandria
{

// Test class that follows the project's testing patterns
class MCMCMutatorTest :  public gmx::test::CommandLineTestBase
{
protected:
    gmx::test::TestReferenceChecker *checker_;
    gmx_output_env_t     *oenv_;
    // Methods
    void SetUp() override
    {
        // Setup code for tests if needed
        checker_ = new gmx::test::TestReferenceChecker(this->rootChecker());
        const auto tolerance = gmx::test::relativeToleranceAsFloatingPoint(1.0, 5e-2);
        checker_->setDefaultTolerance(tolerance);
    }

    void TearDown() override
    {
        // Cleanup code for tests if needed
    }

    void doMutate(ga::Genome                     &before,
                  int                             maxiter,
                  const std::vector<std::string> &fitstrings,
                  std::vector<alexandria::eRMS>  &eRms)
    {
        int                       maxgenerations = 10;
        ChargeGenerationAlgorithm alg            = ChargeGenerationAlgorithm::EEM;
        int nmiddlemen = 1;
        // The first seed is checked at the root level, the others in a compound
        for(int seed : { 1993, 1997 })
        {
            gmx::test::TestReferenceChecker checker(*checker_);
            if (seed != 1993)
            {
                checker = checker_->checkCompound("Seed", gmx::formatString("Seed%d", seed).c_str());
            }
            // Start from the same genome for each seed
            ga::Genome         mybefore = before;
            BayesConfigHandler bch;
            auto gth   = new GaTestHelper(nmiddlemen, fitstrings, eRms);
            auto mymut = new MCMCMutator(seed, &bch, gth->fitnessComputer,
                                         gth->sii, false, alg, maxgenerations);
            bch.setMaxIter(maxiter);
            checker.checkInt64(bch.maxIter(), "MaxIter");
            checker.checkReal(mybefore.fitness(iMolSelect::Train), "Fitness-before");
            checker.checkSequence(mybefore.bases().begin(),
                                  mybefore.bases().end(), "Genome-before");
            checker.checkSequence(gth->sii->paramNames().begin(),
                                  gth->sii->paramNames().end(), "Parameters");
            ga::Genome after = mybefore;
            mymut->mutate(gth->msghandler, &mybefore, &after, 0.0);
            checker.checkReal(after.fitness(iMolSelect::Train), "Fitness-after");
            checker.checkSequence(after.bases().begin(),
                                  after.bases().end(), "Genome-after");
            checker.checkInt64(mymut->numberObjectiveFunctionCalls(), "numberObjectiveFunctionCalls");
            checker.checkInt64(gth->forceComputer->numEvaluations(), "numEvaluations ForceComputer");
            checker.checkInt64(gth->forceComputer->numShellIterations(), "numShellIterations ForceComputer");
            checker.checkInt64(gth->forceComputer->numShellConvergenceFailed(), "numShellConvergenceFailed ForceComputer");
            auto allRand = mymut->allRand();
            checker.checkSequence(allRand.begin(), allRand.end(), "Random numbers");
            auto randInd = mymut->randIndices();
            checker.checkSequence(randInd.begin(), randInd.end(), "Random parameter indices");
            delete mymut;
            delete gth;
        }
   }
};

TEST_F(MCMCMutatorTest, MutateCharges10)
{
    // This is the core functionality of the MCMCMutator
    const std::vector<std::string> fitstrings = { "eta", "chi" };
    // Train on the dipole
    std::vector<alexandria::eRMS> eRms = { eRMS::MU };
    // Bases correspond to chi eta chi eta chi eta
    const std::vector<double> bases = {4.5, 12, 3.3, 10, 5, 13 };
    const FitnessMap    fm    = { {iMolSelect::Train, 10.0} };
    ga::Genome before(bases, fm);
    int maxiter = 2;
    doMutate(before, maxiter, fitstrings, eRms);
}

TEST_F(MCMCMutatorTest, MutateChargesESP50)
{
    // This is the core functionality of the MCMCMutator
    const std::vector<std::string> fitstrings = { "eta", "chi" };
    // Train on the electrostatic potential
    std::vector<alexandria::eRMS> eRms = { eRMS::ESP };
    // Bases correspond to chi eta chi eta chi eta
    const std::vector<double> bases = {4.5, 12, 3.3, 10, 5, 13 };
    const FitnessMap    fm    = { {iMolSelect::Train, 10000.0} };
    ga::Genome before(bases, fm);
    int maxiter = 5;
    doMutate(before, maxiter, fitstrings, eRms);
}

TEST_F(MCMCMutatorTest, MutateBonds10)
{
    // This is the core functionality of the MCMCMutator
    const std::vector<std::string> fitstrings = { "kb", "bondlength", "bondenergy" };
    // Train on internal energy
    std::vector<alexandria::eRMS> eRms = { eRMS::EPOT };
    // Bases correspond to bondenergy bondlength kb for each bond
    const std::vector<double> bases = { -250, 130, 3e5,  -200, 100, 3.2e5,  -300, 120, 3e5, -400, 100, 3.7e5 };
    const FitnessMap    fm    = { {iMolSelect::Train, 1e8} };
    ga::Genome before(bases, fm);
    int maxiter = 2;
    doMutate(before, maxiter, fitstrings, eRms);
}

TEST_F(MCMCMutatorTest, MutateBonds100)
{
    // This is the core functionality of the MCMCMutator
    const std::vector<std::string> fitstrings = { "kb", "bondlength", "bondenergy" };
    // Train on internal energy
    std::vector<alexandria::eRMS> eRms = { eRMS::EPOT };
    // Bases correspond to bondenergy bondlength kb for each bond
    const std::vector<double> bases = { -250, 130, 3e5,  -200, 100, 3.2e5,  -300, 120, 3e5, -400, 100, 3.7e5 };
    const FitnessMap    fm    = { {iMolSelect::Train, 1e8} };
    ga::Genome before(bases, fm);
    int maxiter = 10;
    doMutate(before, maxiter, fitstrings, eRms);
}

TEST_F(MCMCMutatorTest, MutateAngles)
{
    const std::vector<std::string> fitstrings = { "kt", "angle" };
    // Train on internal energy
    std::vector<alexandria::eRMS> eRms = { eRMS::EPOT };
    // Bases correspond to angle kt for each angle
    const std::vector<double> bases = { 105, 320, 111, 290, 103, 300, 120, 280, 107, 300, 108, 340 };
    const FitnessMap    fm    = { {iMolSelect::Train, 1e8} };
    ga::Genome before(bases, fm);
    int maxiter = 10;
    doMutate(before, maxiter, fitstrings, eRms);
}

TEST_F(MCMCMutatorTest, MutateDihedrals)
{
    const std::vector<std::string> fitstrings = { "kp", "phi0" };
    // Train on internal energy
    std::vector<alexandria::eRMS> eRms = { eRMS::EPOT };
    // Bases correspond to kp phi0 for each dihedral
    const std::vector<double> bases = { 6.5, 180, 5, 320, 6, 290, 7, 300, 10, 280, 8, 300, 4, 340 };
    const FitnessMap    fm    = { {iMolSelect::Train, 1e8} };
    ga::Genome before(bases, fm);
    int maxiter = 10;
    doMutate(before, maxiter, fitstrings, eRms);
}

TEST_F(MCMCMutatorTest, MutateLennardJones)
{
    // This is the core functionality of the MCMCMutator
    const std::vector<std::string> fitstrings = { "sigma", "epsilon" };
    // Train on internal energy
    std::vector<alexandria::eRMS> eRms = { eRMS::EPOT };
    // Bases correspond to epsilon sigma for each atom type
    const std::vector<double> bases = { 0.5, 0.45, 0.09, 0.4, 0.52, 0.3 };
    const FitnessMap    fm    = { {iMolSelect::Train, 1e8} };
    ga::Genome before(bases, fm);
    int maxiter = 10;
    doMutate(before, maxiter, fitstrings, eRms);
}

// Test: Each parameter is chosen with the same probability. The random
// numbers of a fine grid in [0, 1), away from the edges of the intervals of
// the indices, give each index equally often, and the ends give the first
// and the last index. The last index was chosen 1.5 times as often before.
TEST(MCMCMutatorIndexTest, IndexOfRandomUniform)
{
    for (size_t n : { 1, 2, 3, 7, 60 })
    {
        SCOPED_TRACE(gmx::formatString("%zu parameters", n));
        const size_t        perIndex = 1000;
        std::vector<size_t> count(n, 0);
        for (size_t i = 0; i < n*perIndex; i++)
        {
            double r = (i + 0.5)/(n*perIndex);
            size_t k = MCMCMutator::indexOfRandom(r, n);
            ASSERT_LT(k, n);
            count[k] += 1;
        }
        for (size_t k = 0; k < n; k++)
        {
            EXPECT_EQ(perIndex, count[k]) << "index " << k;
        }
        EXPECT_EQ(0u, MCMCMutator::indexOfRandom(0.0, n));
        EXPECT_EQ(n - 1, MCMCMutator::indexOfRandom(std::nextafter(1.0, 0.0), n));
        // Also if a random number generator gives 1
        EXPECT_EQ(n - 1, MCMCMutator::indexOfRandom(1.0, n));
    }
}

// Test: The random numbers of the MCMC steps only depend on the seed and the
// number of steps, three for each step, not on the objective function, such
// that they can be drawn before the steps are computed, for instance on a GPU
TEST_F(MCMCMutatorTest, RandomNumbersIndependentOfFitness)
{
    const std::vector<std::string> fitstrings = { "eta", "chi" };
    const std::vector<double>      bases      = { 4.5, 12, 3.3, 10, 5, 13 };
    const int                      maxiter    = 3;
    std::vector<std::vector<double>> numbers;
    std::vector<std::vector<int>>    indices;
    std::vector<double>              fitness;
    // The dipole and the electrostatic potential give other values of the
    // objective function, and therefore other steps that are accepted
    for (auto erms : { eRMS::MU, eRMS::ESP })
    {
        const std::vector<alexandria::eRMS> eRms = { erms };
        BayesConfigHandler bch;
        bch.setMaxIter(maxiter);
        auto gth   = new GaTestHelper(1, fitstrings, eRms);
        auto mymut = new MCMCMutator(1993, &bch, gth->fitnessComputer, gth->sii, false,
                                     ChargeGenerationAlgorithm::EEM, 10);
        ga::Genome genome(bases, { { iMolSelect::Train, 10.0 } });
        ga::Genome best = genome;
        mymut->mutate(gth->msghandler, &genome, &best, 0.0);
        size_t nsteps = maxiter*gth->sii->nParam();
        EXPECT_EQ(3*nsteps, mymut->allRand().size());
        EXPECT_EQ(nsteps, mymut->randIndices().size());
        numbers.push_back(mymut->allRand());
        indices.push_back(mymut->randIndices());
        fitness.push_back(best.fitness(iMolSelect::Train));
        delete mymut;
        delete gth;
    }
    EXPECT_NE(fitness[0], fitness[1]);
    EXPECT_EQ(numbers[0], numbers[1]);
    EXPECT_EQ(indices[0], indices[1]);
}

/*! \brief A Monte Carlo chain of one parameter
 * The electronegativity of the oxygen of the alcohols, trained on the
 * dipoles: the other electronegativities are fixed.
 */
class MetropolisTest : public gmx::test::CommandLineTestBase
{
protected:
    //! The training
    std::unique_ptr<GaTestHelper> gth_;

    void SetUp() override
    {
        ForceField pd;
        readForceField(fileManager().getInputFilePath("forcefields/ACS-g3.xml"), &pd);
        auto *eem = pd.findForces(InteractionType::ELECTRONEGATIVITYEQUALIZATION);
        for (const char *fixed : { "c3_z", "h_z" })
        {
            eem->findParameterType(Identifier(fixed), "chi")->setMutability(Mutability::Fixed);
        }
        GaTestFiles files;
        files.forceField = fileManager().getTemporaryFilePath("one-chi.xml");
        writeForceField(files.forceField, &pd, false);
        const std::vector<alexandria::eRMS> eRms = { eRMS::MU };
        gth_ = std::make_unique<GaTestHelper>(1, std::vector<std::string>{ "chi" }, eRms, files);
        ASSERT_EQ(1u, gth_->sii->nParam());
        ASSERT_EQ("o3_z chi", gth_->sii->paramNames()[0]);
    }

    /*! \brief The objective function
     * \param[in] value The value of the parameter
     * \return chi squared of the training set
     */
    double chi2(double value)
    {
        const std::vector<double> bases = { value };
        auto fc = gth_->fitnessComputer;
        fc->distributeTasks(CalcDev::Parameters);
        fc->distributeParameters(gth_->msghandler, &bases, {});
        fc->distributeTasks(CalcDev::Compute);
        return fc->calcDeviation(gth_->msghandler, CalcDev::Compute, iMolSelect::Train);
    }

    /*! \brief Steps of the chain, one at a time
     * \param[in]  temperature The temperature
     * \param[in]  start       The first value of the parameter
     * \param[in]  nsteps      The number of steps
     * \param[out] values      The parameter after each step
     * \param[out] fitness     chi squared after each step
     */
    void chain(double temperature, double start, int nsteps,
               std::vector<double> *values, std::vector<double> *fitness)
    {
        BayesConfigHandler bch;
        bch.setMaxIter(1);
        bch.setTemperature(temperature);
        MCMCMutator mutator(1993, &bch, gth_->fitnessComputer, gth_->sii, false,
                            ChargeGenerationAlgorithm::EEM, 1);
        ga::Genome genome({ start }, { { iMolSelect::Train, 0.0 } });
        ga::Genome best = genome;
        for (int i = 0; i < nsteps; i++)
        {
            mutator.mutate(gth_->msghandler, &genome, &best, 0.0);
            values->push_back(genome.base(0));
            fitness->push_back(genome.fitness(iMolSelect::Train));
        }
    }
};

/* Test: The chain samples exp(-chi2/T'), with T' the temperature times
 * the weight of the parameter, between the bounds of the parameter. The
 * objective function is close to a parabola a (p - p0)^2 with a minimum
 * between the bounds, for which the distribution is a Gaussian around p0
 * with the variance T'/(2a). Here the mean and the variance of the
 * distribution come from the integrals over the objective function on a
 * grid, and the temperature is the one for which the standard deviation
 * is two step sizes. The mean and the variance of the samples agree with
 * these within five times their standard errors from block averages, and
 * so does the number of samples within one standard deviation.
 */
TEST_F(MetropolisTest, SamplesBoltzmannDistribution)
{
    auto         sii   = gth_->sii;
    const double lower = sii->lowerBound()[0], upper = sii->upperBound()[0];
    const double step  = sii->stepSize()[0];
    const double wT    = sii->weightedTemperature()[0];
    ASSERT_GT(step, 0);
    ASSERT_GT(wT, 0);
    const int           ngrid = 1000;
    std::vector<double> grid, chi2Grid;
    double              chi2Min = 0, pMin = 0;
    for (int i = 0; i <= ngrid; i++)
    {
        grid.push_back(lower + i*(upper - lower)/ngrid);
        chi2Grid.push_back(chi2(grid.back()));
        if (i == 0 || chi2Grid.back() < chi2Min)
        {
            chi2Min = chi2Grid.back();
            pMin    = grid.back();
        }
    }
    // The minimum is between the bounds
    ASSERT_GT(pMin, lower + 5*step);
    ASSERT_LT(pMin, upper - 5*step);
    // Mean, standard deviation and the weight within one standard deviation
    const auto moments = [&](double temperature, double *mean, double *sigma, double *within)
    {
        double w0 = 0, w1 = 0, w2 = 0;
        for (int i = 0; i <= ngrid; i++)
        {
            double w = std::exp(-(chi2Grid[i] - chi2Min)/(temperature*wT))*((i == 0 || i == ngrid) ? 0.5 : 1.0);
            w0 += w;
            w1 += w*grid[i];
            w2 += w*grid[i]*grid[i];
        }
        *mean  = w1/w0;
        *sigma = std::sqrt(w2/w0 - gmx::square(w1/w0));
        if (within)
        {
            double win = 0;
            for (int i = 0; i <= ngrid; i++)
            {
                if (std::abs(grid[i] - *mean) < *sigma)
                {
                    win += std::exp(-(chi2Grid[i] - chi2Min)/(temperature*wT))*((i == 0 || i == ngrid) ? 0.5 : 1.0);
                }
            }
            *within = win/w0;
        }
    };
    // The temperature for a standard deviation of two steps
    double tlow = 1e-12, thigh = 1e3, mean = 0, sigma = 0, within = 0;
    for (int i = 0; i < 100; i++)
    {
        double tmid = std::sqrt(tlow*thigh);
        moments(tmid, &mean, &sigma, nullptr);
        (sigma < 2*step ? tlow : thigh) = tmid;
    }
    const double temperature = std::sqrt(tlow*thigh);
    moments(temperature, &mean, &sigma, &within);
    ASSERT_NEAR(2*step, sigma, 1e-3*step);
    // Close to a Gaussian around the minimum, with 68 % within one standard deviation
    EXPECT_NEAR(pMin, mean, 0.5*sigma);
    EXPECT_NEAR(0.683, within, 0.03);

    const int           nblock = 40, perBlock = 1500;
    std::vector<double> values, fitness;
    chain(temperature, mean, nblock*perBlock, &values, &fitness);
    ASSERT_EQ(static_cast<size_t>(nblock*perBlock), values.size());
    std::vector<double> bMean(nblock, 0.0), bVar(nblock, 0.0), bWithin(nblock, 0.0);
    int                 naccept = 0;
    for (int b = 0; b < nblock; b++)
    {
        for (int i = 0; i < perBlock; i++)
        {
            double v    = values[b*perBlock + i];
            EXPECT_GE(v, lower);
            EXPECT_LE(v, upper);
            bMean[b]   += v/perBlock;
            bVar[b]    += gmx::square(v - mean)/perBlock;
            bWithin[b] += (std::abs(v - mean) < sigma ? 1.0 : 0.0)/perBlock;
            if (b + i > 0 && v != values[b*perBlock + i - 1])
            {
                naccept += 1;
            }
        }
    }
    // Average and standard error of the block averages
    const auto blockAverage = [](const std::vector<double> &x, double *error)
    {
        double sum = 0, sum2 = 0;
        for (auto v : x)
        {
            sum  += v;
            sum2 += v*v;
        }
        double n    = x.size();
        double aver = sum/n;
        *error      = std::sqrt((sum2/n - aver*aver)/(n - 1));
        return aver;
    };
    double eMean, eVar, eWithin;
    double sMean   = blockAverage(bMean, &eMean);
    double sVar    = blockAverage(bVar, &eVar);
    double sWithin = blockAverage(bWithin, &eWithin);
    // The errors are small enough for the test to mean something
    EXPECT_LT(eMean, 0.05*sigma);
    EXPECT_LT(eVar, 0.08*sigma*sigma);
    EXPECT_LT(eWithin, 0.02);
    EXPECT_NEAR(mean, sMean, 5*eMean);
    EXPECT_NEAR(sigma*sigma, sVar, 5*eVar);
    EXPECT_NEAR(within, sWithin, 5*eWithin);
    // Steps of up to half a standard deviation are accepted most of the time
    EXPECT_GT(naccept, 0.7*nblock*perBlock);
    EXPECT_LT(naccept, 0.98*nblock*perBlock);
}

/* Test: At a very low temperature the chain only goes downhill: the
 * objective function never rises, and it ends at the minimum.
 */
TEST_F(MetropolisTest, LowTemperatureOnlyDownhill)
{
    auto         sii   = gth_->sii;
    const double lower = sii->lowerBound()[0], upper = sii->upperBound()[0];
    double       chi2Min = chi2(lower);
    for (int i = 1; i <= 1000; i++)
    {
        chi2Min = std::min(chi2Min, chi2(lower + i*(upper - lower)/1000));
    }
    const double        start = lower + 0.2*(upper - lower);
    const double        chi2Start = chi2(start);
    ASSERT_GT(chi2Start, 1.5*chi2Min);
    std::vector<double> values, fitness;
    // A step uphill by dchi2 is accepted with the probability exp(-dchi2/T'),
    // the temperature is far below the precision of the objective function
    chain(1e-20, start, 1000, &values, &fitness);
    double previous = chi2Start;
    int    nlower   = 0;
    for (size_t i = 0; i < fitness.size(); i++)
    {
        // The objective function is computed again at the start of each
        // call, with a difference in the last digits
        EXPECT_LE(fitness[i], previous*(1 + 1e-12)) << "step " << i << " rise " << fitness[i] - previous;
        if (fitness[i] < previous*(1 - 1e-12))
        {
            nlower += 1;
        }
        previous = fitness[i];
    }
    EXPECT_GT(nlower, 20);
    EXPECT_NEAR(chi2Min, fitness.back(), 1e-3*(chi2Start - chi2Min));
    // The objective function of the genome is that of its parameter
    EXPECT_NEAR(chi2(values.back()), fitness.back(), 1e-12);
}

// Test: A step beyond a bound is reflected back into the range, also more
// than once, instead of ending at the bound (issue 1702)
TEST(ReflectIntoBoundsTest, Values)
{
    EXPECT_EQ(0.25, gpu::reflectIntoBounds(0.25, 0, 1));
    EXPECT_EQ(0.0, gpu::reflectIntoBounds(0.0, 0, 1));
    EXPECT_EQ(1.0, gpu::reflectIntoBounds(1.0, 0, 1));
    // Mirrored at the lower and at the upper bound
    EXPECT_EQ(0.25, gpu::reflectIntoBounds(-0.25, 0, 1));
    EXPECT_EQ(0.75, gpu::reflectIntoBounds(1.25, 0, 1));
    EXPECT_EQ(2.5, gpu::reflectIntoBounds(1.5, 2, 4));
    // Beyond the other bound after the first reflection: 4.5 -> 3.5 at 4,
    // -1.5 -> 1.5 at 0 -> 0.5 at 1
    EXPECT_EQ(3.5, gpu::reflectIntoBounds(4.5, 2, 4));
    EXPECT_EQ(0.5, gpu::reflectIntoBounds(-1.5, 0, 1));
    // A huge step ends in the range all the same
    const double far = gpu::reflectIntoBounds(1e6, 0, 1);
    EXPECT_TRUE(far >= 0 && far <= 1) << far;
    // Equal bounds
    EXPECT_EQ(3.0, gpu::reflectIntoBounds(5.0, 3, 3));
}

// Test: The proposal of a step near a bound is symmetric, as the Metropolis
// criterion needs: the steps from a to near b are as many as those from b to
// near a, and none ends at the bound, as they did when they were set to it
TEST(ReflectIntoBoundsTest, SymmetricProposal)
{
    const double lower = 0, upper = 1, step = 0.3;
    const int    ndraw = 200000;
    const double width = 0.01;
    // From a, the fraction of steps that end within width/2 of b
    const auto near = [=](double a, double b)
    {
        int n = 0;
        for (int i = 0; i < ndraw; i++)
        {
            double rnd = (i + 0.5)/ndraw;
            double x   = gpu::reflectIntoBounds(a + (2*rnd - 1)*step, lower, upper);
            n += std::abs(x - b) < 0.5*width ? 1 : 0;
        }
        return static_cast<double>(n)/ndraw;
    };
    for (const auto &ab : std::vector<std::pair<double, double>>{ { 0.02, 0.2 }, { 0.05, 0.1 }, { 0.9, 0.97 }, { 0.1, 0.25 } })
    {
        SCOPED_TRACE(gmx::formatString("a %g b %g", ab.first, ab.second));
        EXPECT_NEAR(near(ab.first, ab.second), near(ab.second, ab.first), 1e-4);
    }
    int atBound = 0;
    for (int i = 0; i < ndraw; i++)
    {
        double rnd = (i + 0.5)/ndraw;
        double x   = gpu::reflectIntoBounds(0.05 + (2*rnd - 1)*step, lower, upper);
        atBound += (x == lower) ? 1 : 0;
    }
    EXPECT_EQ(0, atBound);
}

// Test: Without weighting all parameters have the temperature of the
// simulation
TEST(TemperatureWeightsTest, NoWeighting)
{
    const auto weights = temperatureWeights({ 100, 1, 25 }, false);
    ASSERT_EQ(3U, weights.size());
    for (double w : weights)
    {
        EXPECT_EQ(1.0, w);
    }
    EXPECT_TRUE(temperatureWeights({}, false).empty());
    EXPECT_TRUE(temperatureWeights({}, true).empty());
}

// Test: With weighting (-tweight) the temperature of a parameter goes with
// the square root of its number of copies in the training set. The parameter
// with most copies has the temperature of the simulation, such that a step in
// the wrong direction is accepted less often for a parameter of which there
// are few copies, as the help text of the option says. It used to be the
// other way around.
TEST(TemperatureWeightsTest, FewCopiesLowerTemperature)
{
    const std::vector<int>    ntrain   = { 100, 1, 25, 4, 100 };
    const std::vector<double> expected = { 1, 0.1, 0.5, 0.2, 1 };
    const auto                weights  = temperatureWeights(ntrain, true);
    ASSERT_EQ(ntrain.size(), weights.size());
    for (size_t i = 0; i < ntrain.size(); i++)
    {
        EXPECT_DOUBLE_EQ(expected[i], weights[i]) << "parameter " << i;
    }
    // The Metropolis probability of an uphill step, as in the mutator
    const double beta = 2, deltaChi2 = 0.3;
    const auto   probability = [&](size_t i)
    {
        return std::exp(-(beta/weights[i])*deltaChi2);
    };
    // Unchanged for the parameter with most copies
    EXPECT_DOUBLE_EQ(std::exp(-beta*deltaChi2), probability(0));
    for (size_t i = 0; i < ntrain.size(); i++)
    {
        for (size_t j = 0; j < ntrain.size(); j++)
        {
            if (ntrain[i] < ntrain[j])
            {
                EXPECT_LT(probability(i), probability(j)) << i << " " << j;
            }
        }
    }
    // Only the ratios of the numbers of copies count
    const auto twice = temperatureWeights({ 200, 2, 50, 8, 200 }, true);
    for (size_t i = 0; i < ntrain.size(); i++)
    {
        EXPECT_DOUBLE_EQ(weights[i], twice[i]);
    }
    // Equal numbers of copies: no weighting
    for (double w : temperatureWeights({ 7, 7, 7 }, true))
    {
        EXPECT_EQ(1.0, w);
    }
}

// Test: The weights of the parameters of a training are those of their
// numbers of copies, also when they are computed again, which used to
// append them to the old ones.
TEST(TemperatureWeightsTest, StaticIndividualInfo)
{
    const GaTestHelper gth(1, { "kb" }, { eRMS::EPOT });
    auto              *sii = gth.sii;
    ASSERT_GT(sii->nParam(), 1U);
    for (int round = 0; round < 2; round++)
    {
        sii->computeWeightedTemperature(true);
        const auto &weights = sii->weightedTemperature();
        ASSERT_EQ(sii->nParam(), weights.size());
        const auto expected = temperatureWeights(sii->nTrain(), true);
        double     wmax     = 0;
        for (size_t i = 0; i < weights.size(); i++)
        {
            EXPECT_EQ(expected[i], weights[i]);
            EXPECT_GT(weights[i], 0);
            wmax = std::max(wmax, weights[i]);
        }
        EXPECT_EQ(1.0, wmax);
    }
    sii->computeWeightedTemperature(false);
    ASSERT_EQ(sii->nParam(), sii->weightedTemperature().size());
    for (double w : sii->weightedTemperature())
    {
        EXPECT_EQ(1.0, w);
    }
}

} // namespace alexandria
