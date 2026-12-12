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
 * Tests for the PercentMutator class, the mutation of the genetic algorithm.
 *
 * \ingroup module_alexandria
 */

#include "actpre.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <gtest/gtest.h>
#include <memory>
#include <string>
#include <vector>

#include "act/alexandria/percentmutator.h"
#include "act/alexandria/staticindividualinfo.h"
#include "act/basics/chargemodel.h"
#include "act/basics/dataset.h"
#include "act/ga/genome.h"
#include "act/testutils/ga_test_helper.h"
#include "testutils/cmdlinetest.h"

namespace alexandria
{

namespace
{

//! Seed of the random numbers
const int c_seed = 1993;

/*! \brief The PercentMutator changes each gene with the probability of a
 * mutation by a uniform random number between plus and minus the fraction
 * -percent of the range of the parameter, and puts values outside the
 * bounds on the bound.
 */
class PercentMutatorTest : public gmx::test::CommandLineTestBase
{
protected:
    //! The training, for the bounds of the parameters
    std::unique_ptr<GaTestHelper> gth_;
    //! Lower bounds of the parameters
    std::vector<double>           lower_;
    //! Upper bounds of the parameters
    std::vector<double>           upper_;

    void SetUp() override
    {
        const std::vector<alexandria::eRMS> eRms = { eRMS::MU };
        gth_   = std::make_unique<GaTestHelper>(1, std::vector<std::string>{ "chi", "eta" }, eRms);
        lower_ = gth_->sii->lowerBound();
        upper_ = gth_->sii->upperBound();
        ASSERT_GE(lower_.size(), 4u);
        ASSERT_EQ(lower_.size(), upper_.size());
        for (size_t i = 0; i < lower_.size(); i++)
        {
            ASSERT_LT(lower_[i], upper_[i]) << gth_->sii->paramNames()[i];
        }
    }

    /*! \brief A genome between the bounds
     * \param[in] fraction Where between the lower (0) and the upper (1) bound
     * \return the genome, with a fitness
     */
    ga::Genome genome(double fraction) const
    {
        std::vector<double> bases;
        for (size_t i = 0; i < lower_.size(); i++)
        {
            bases.push_back(lower_[i] + fraction*(upper_[i] - lower_[i]));
        }
        // Exactly on the bounds, whatever the rounding
        if (0 == fraction)
        {
            bases = lower_;
        }
        else if (1 == fraction)
        {
            bases = upper_;
        }
        return ga::Genome(bases, { { iMolSelect::Train, 7.0 } });
    }

    /*! \brief Mutate the same genome many times
     * \param[in] start   The genome to mutate, each time anew
     * \param[in] percent The largest change as a fraction of the range
     * \param[in] prMut   The probability of the mutation of a gene
     * \param[in] ntimes  The number of mutations
     * \param[in] seed    The seed of the random numbers
     * \return the change of each gene in each mutation, divided by the range of the parameter
     */
    std::vector<std::vector<double>> changes(const ga::Genome &start,
                                             double            percent,
                                             double            prMut,
                                             int               ntimes,
                                             int               seed = c_seed)
    {
        PercentMutator                   mutator(gth_->sii, seed, ChargeGenerationAlgorithm::EEM, percent);
        std::vector<std::vector<double>> delta;
        const ga::Genome                 best = genome(0.25);
        for (int n = 0; n < ntimes; n++)
        {
            ga::Genome g    = start;
            ga::Genome keep = best;
            mutator.mutate(gth_->msghandler, &g, &keep, prMut);
            // The best genome is not used, and the fitness is for the caller to compute
            EXPECT_EQ(best.bases(), keep.bases());
            EXPECT_EQ(start.nBase(), g.nBase());
            EXPECT_EQ(start.fitness(iMolSelect::Train), g.fitness(iMolSelect::Train));
            std::vector<double> d;
            for (size_t i = 0; i < g.nBase(); i++)
            {
                EXPECT_GE(g.base(i), lower_[i]);
                EXPECT_LE(g.base(i), upper_[i]);
                d.push_back((g.base(i) - start.base(i))/(upper_[i] - lower_[i]));
            }
            delta.push_back(d);
        }
        EXPECT_FALSE(mutator.foundMinimum());
        return delta;
    }
};

// Test: From the middle of the range all genes change, with the probability
// one, by at most the fraction of the range, uniformly: the mean of the
// change over the fraction is zero and the mean square is one third, both
// within five standard errors, and changes close to the largest one occur.
// This holds for each parameter, whatever its range.
TEST_F(PercentMutatorTest, UniformWithinPercentOfRange)
{
    const int    ntimes = 4000;
    const double sqrtN  = std::sqrt(1.0*ntimes);
    for (double percent : { 0.01, 0.1, 0.4 })
    {
        SCOPED_TRACE(percent);
        const auto delta = changes(genome(0.5), percent, 1.0, ntimes);
        for (size_t i = 0; i < lower_.size(); i++)
        {
            double sum = 0, sum2 = 0, largest = 0, smallest = 0;
            for (const auto &d : delta)
            {
                const double x = d[i]/percent;
                EXPECT_NE(0.0, x);
                sum      += x;
                sum2     += x*x;
                largest   = std::max(largest, x);
                smallest  = std::min(smallest, x);
            }
            // Variance of a uniform number between -1 and 1: 1/3, of its square: 4/45
            EXPECT_NEAR(0.0, sum/ntimes, 5*std::sqrt(1.0/3)/sqrtN) << gth_->sii->paramNames()[i];
            EXPECT_NEAR(1.0/3, sum2/ntimes, 5*std::sqrt(4.0/45)/sqrtN) << gth_->sii->paramNames()[i];
            // The numbers 1e-9 are for the rounding of the difference
            EXPECT_LE(largest, 1 + 1e-9);
            EXPECT_GE(smallest, -1 - 1e-9);
            EXPECT_GT(largest, 0.99);
            EXPECT_LT(smallest, -0.99);
        }
    }
}

// Test: The fraction of the genes that changes is the probability of a
// mutation, within five standard deviations of the binomial distribution,
// none at zero and all at one, and the genes that do not change are
// exactly the old ones.
TEST_F(PercentMutatorTest, ProbabilityOfMutation)
{
    const int ntimes = 2000;
    for (double prMut : { 0.0, 0.05, 0.3, 0.8, 1.0 })
    {
        SCOPED_TRACE(prMut);
        const auto delta    = changes(genome(0.5), 0.1, prMut, ntimes);
        size_t     nchanged = 0;
        size_t     ntotal   = 0;
        // Each parameter on its own as well, the tolerance is wider there
        std::vector<size_t> perParam(lower_.size(), 0);
        for (const auto &d : delta)
        {
            for (size_t i = 0; i < d.size(); i++)
            {
                if (d[i] != 0)
                {
                    nchanged    += 1;
                    perParam[i] += 1;
                }
                ntotal += 1;
            }
        }
        const double sigma = std::sqrt(prMut*(1 - prMut)*ntotal);
        EXPECT_NEAR(prMut*ntotal, 1.0*nchanged, 5*sigma);
        for (size_t i = 0; i < perParam.size(); i++)
        {
            EXPECT_NEAR(prMut*ntimes, 1.0*perParam[i], 5*std::sqrt(prMut*(1 - prMut)*ntimes))
                << gth_->sii->paramNames()[i];
        }
    }
}

// Test: A value outside the bounds is put on the bound, it is not
// reflected. From a bound half of the mutations therefore stay on that
// bound and the other half is uniform over the fraction of the range. With
// a fraction much larger than one nearly all values end on the two bounds,
// half on each from the middle.
TEST_F(PercentMutatorTest, PutOnTheBounds)
{
    const int    ntimes  = 2000;
    const double percent = 0.2;
    const double sigma   = std::sqrt(0.25*ntimes);
    {
        SCOPED_TRACE("from the lower bound");
        const auto delta = changes(genome(0), percent, 1.0, ntimes);
        for (size_t i = 0; i < lower_.size(); i++)
        {
            size_t nbound = 0;
            double sum    = 0;
            for (const auto &d : delta)
            {
                EXPECT_GE(d[i], 0.0);
                EXPECT_LE(d[i], percent*(1 + 1e-9));
                nbound += (0 == d[i]) ? 1 : 0;
                sum    += d[i];
            }
            EXPECT_NEAR(0.5*ntimes, 1.0*nbound, 5*sigma);
            // Half zero, half uniform between zero and percent: mean 1/4, variance 5/48
            EXPECT_NEAR(0.25, sum/(percent*ntimes), 5*std::sqrt(5.0/(48*ntimes)));
        }
    }
    {
        SCOPED_TRACE("from the upper bound");
        const auto delta = changes(genome(1), percent, 1.0, ntimes);
        for (size_t i = 0; i < lower_.size(); i++)
        {
            size_t nbound = 0;
            for (const auto &d : delta)
            {
                EXPECT_LE(d[i], 0.0);
                EXPECT_GE(d[i], -percent*(1 + 1e-9));
                nbound += (0 == d[i]) ? 1 : 0;
            }
            EXPECT_NEAR(0.5*ntimes, 1.0*nbound, 5*sigma);
        }
    }
    {
        SCOPED_TRACE("large fraction");
        const double large = 50;
        const auto   delta = changes(genome(0.5), large, 1.0, ntimes);
        for (size_t i = 0; i < lower_.size(); i++)
        {
            size_t nlower = 0, nupper = 0;
            for (const auto &d : delta)
            {
                nlower += (-0.5 == d[i]) ? 1 : 0;
                nupper += (0.5 == d[i]) ? 1 : 0;
            }
            // The change is within half the range with the probability 1/(2 large)
            const double inside = ntimes/(2*large);
            EXPECT_NEAR(ntimes - inside, 1.0*(nlower + nupper), 5*std::sqrt(inside));
            EXPECT_NEAR(0.5*ntimes, 1.0*nlower, 5*sigma);
        }
    }
}

// Test: The same seed gives the same mutations and another seed other ones.
TEST_F(PercentMutatorTest, Reproducible)
{
    const auto first  = changes(genome(0.5), 0.1, 0.5, 20);
    const auto second = changes(genome(0.5), 0.1, 0.5, 20);
    const auto other  = changes(genome(0.5), 0.1, 0.5, 20, c_seed + 1);
    EXPECT_EQ(first, second);
    EXPECT_NE(first, other);
}

} // namespace

} // namespace alexandria
