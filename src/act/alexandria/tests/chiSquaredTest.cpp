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
 * Tests for the sum of the chi-squared of the fitting targets.
 * \author David van der Spoel <david.vanderspoel@icm.uu.se>
 */

#include "actpre.h"

#include <cmath>
#include <gtest/gtest.h>
#include <limits>

#include "act/alexandria/molgen.h"
#include "act/alexandria/staticindividualinfo.h"
#include "act/basics/dataset.h"
#include "act/basics/msg_handler.h"
#include "act/utility/communicationrecord.h"

namespace alexandria
{

namespace
{

//! Not a number
const double nan_ = std::numeric_limits<double>::quiet_NaN();
//! Infinity
const double inf_ = std::numeric_limits<double>::infinity();

/*! \brief A fitting target with numbers put in by hand
 * \param[in] weight      The weighting factor of the target
 * \param[in] totalWeight The sum of the weights of the data points
 * \param[in] chi2        The sum of the deviations
 * \return the target
 */
FittingTarget makeTarget(double weight, double totalWeight, double chi2)
{
    FittingTarget ft(eRMS::EPOT, iMolSelect::Train);
    ft.setWeight(weight);
    ft.increase(totalWeight, chi2);
    return ft;
}

// The contribution of a target is weight times chi2 divided by the
// total weight of the data points
TEST(ChiSquaredTest, Weighted)
{
    EXPECT_EQ(makeTarget(2, 4, 6).chiSquaredWeighted(), 3.0);
    EXPECT_EQ(makeTarget(0.5, 10, 30).chiSquaredWeighted(), 1.5);
}

// A target that is not used, has no data points or no deviation is zero
TEST(ChiSquaredTest, WeightedZero)
{
    EXPECT_EQ(makeTarget(0, 4, 6).chiSquaredWeighted(), 0.0);
    EXPECT_EQ(makeTarget(2, 0, 0).chiSquaredWeighted(), 0.0);
    EXPECT_EQ(makeTarget(2, 4, 0).chiSquaredWeighted(), 0.0);
    // Also if what was computed for it went wrong
    EXPECT_EQ(makeTarget(0, 4, nan_).chiSquaredWeighted(), 0.0);
    EXPECT_EQ(makeTarget(0, 4, inf_).chiSquaredWeighted(), 0.0);
}

// A target that is used and is not finite must not turn into zero
TEST(ChiSquaredTest, WeightedNotFinite)
{
    EXPECT_TRUE(std::isnan(makeTarget(2, 4, nan_).chiSquaredWeighted()));
    EXPECT_TRUE(std::isnan(makeTarget(2, nan_, 6).chiSquaredWeighted()));
    EXPECT_EQ(makeTarget(2, 4, inf_).chiSquaredWeighted(), inf_);
}

/*! \brief The total chi squared of three targets
 * The energy has weighting factor 1, total weight 4 and chi squared 8,
 * which gives 2. The electrostatic potential has weighting factor 0.5,
 * total weight 10 and the chi squared passed, 1.5 for 30. The force is
 * computed but not used, weighting factor 0.
 * \param[in]  espChi2   The chi squared of the electrostatic potential
 * \param[in]  forceChi2 The chi squared of the force
 * \param[in]  failedIn  Whether the evaluation failed
 * \param[out] failed    Whether the sum reports failure
 * \return the total
 */
double total(double espChi2, double forceChi2, bool failedIn, bool *failed)
{
    MsgHandler           msghandler;
    CommunicationRecord  cr;
    cr.init(cr.size());
    StaticIndividualInfo sii(&cr);
    const auto           ims = iMolSelect::Train;
    sii.target(ims, eRMS::EPOT)->setWeight(1);
    sii.target(ims, eRMS::ESP)->setWeight(0.5);
    sii.resetChiSquared(ims);
    sii.target(ims, eRMS::EPOT)->increase(4, 8);
    sii.target(ims, eRMS::ESP)->increase(10, espChi2);
    sii.target(ims, eRMS::Force2)->increase(5, forceChi2);
    *failed = sii.sumChiSquared(&msghandler, false, ims, failedIn);
    const auto *tot = sii.target(ims, eRMS::TOT);
    EXPECT_EQ(tot->totalWeight(), 1.0);
    // What the training minimizes
    EXPECT_EQ(tot->chiSquaredWeighted(), tot->chiSquared());
    return tot->chiSquared();
}

// The total is the sum of the contributions of the targets
TEST(ChiSquaredTest, Total)
{
    bool failed = true;
    EXPECT_EQ(total(30, 100, false, &failed), 3.5);
    EXPECT_FALSE(failed);
}

// A failed evaluation is infinitely bad
TEST(ChiSquaredTest, TotalFailed)
{
    bool failed = false;
    EXPECT_EQ(total(30, 100, true, &failed), inf_);
    EXPECT_TRUE(failed);
}

// A target that is not a number or infinite makes the evaluation fail,
// rather than be left out of the total
TEST(ChiSquaredTest, TotalNotFinite)
{
    for(const double chi2 : { nan_, inf_ })
    {
        bool failed = false;
        EXPECT_EQ(total(chi2, 100, false, &failed), inf_);
        EXPECT_TRUE(failed);
    }
}

// What is not used has no influence, whatever its value
TEST(ChiSquaredTest, TotalUnusedNotFinite)
{
    for(const double chi2 : { nan_, inf_ })
    {
        bool failed = true;
        EXPECT_EQ(total(30, chi2, false, &failed), 3.5);
        EXPECT_FALSE(failed);
    }
}

} // namespace

} // namespace alexandria
