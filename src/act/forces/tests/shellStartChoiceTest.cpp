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
 * Implements part of the alexandria program.
 * \author David van der Spoel <david.vanderspoel@icm.uu.se>
 */

#include "actpre.h"

#include <algorithm>
#include <cstddef>
#include <gtest/gtest.h>
#include <vector>

#include "act/forces/shellstartchoice.h"

namespace alexandria
{

namespace
{

/*! \brief Make steps
 * \param[in,out] choice The choice
 * \param[in]     nstep  The number of steps
 * \param[in]     pass   Whether a step that starts from the forces on the
 *                       shells needs a pass over all conformations, for the
 *                       number of the step since the start of this call
 * \return the steps that started from the forces on the shells, in order
 */
template<typename Pass>
std::vector<size_t> shellSteps(ShellStartChoice *choice, size_t nstep, const Pass &pass)
{
    std::vector<size_t> steps;
    for (size_t n = 0; n < nstep; n++)
    {
        const bool start = choice->shellStart();
        if (start)
        {
            steps.push_back(n);
        }
        // What a step from the forces on all particles tells does not count
        choice->stepDone(start ? pass(n) : true);
    }
    return steps;
}

// Test: Without a pass over all conformations, every step starts from the
// forces on the shells.
TEST(ShellStartChoiceTest, NoPass)
{
    ShellStartChoice choice;
    const auto       steps = shellSteps(&choice, 100, [](size_t) { return false; });
    EXPECT_EQ(100u, steps.size());
    EXPECT_EQ(100u, choice.steps(true));
    EXPECT_EQ(0u, choice.steps(false));
    EXPECT_EQ(0u, choice.skip());
}

// Test: With a pass in every step that starts from the forces on the
// shells, 1, 2, 4 up to 64 steps start from those on all particles between
// two that do, and no more than 64.
TEST(ShellStartChoiceTest, PassEveryStep)
{
    ShellStartChoice choice;
    const auto       steps = shellSteps(&choice, 400, [](size_t) { return true; });
    const std::vector<size_t> expected = { 0, 2, 5, 10, 19, 36, 69, 134, 199, 264, 329, 394 };
    EXPECT_EQ(expected, steps);
    EXPECT_EQ(ShellStartChoice::maxSkip, choice.skip());
    EXPECT_EQ(expected.size(), choice.steps(true));
    EXPECT_EQ(400 - expected.size(), choice.steps(false));
}

// Test: When the steps no longer need a pass, half as many steps start from
// the forces on all particles after each try, and then none.
TEST(ShellStartChoiceTest, PassesEnd)
{
    ShellStartChoice choice;
    shellSteps(&choice, 134, [](size_t) { return true; });
    EXPECT_EQ(64u, choice.skip());
    EXPECT_TRUE(choice.shellStart());
    const auto steps = shellSteps(&choice, 100, [](size_t) { return false; });
    // After the steps at 0, 33, 50, 59, 64, 67 and 69 there are 32, 16, 8, 4, 2, 1 and 0
    const std::vector<size_t> first = { 0, 33, 50, 59, 64, 67, 69, 70, 71 };
    ASSERT_GE(steps.size(), first.size());
    EXPECT_TRUE(std::equal(first.begin(), first.end(), steps.begin()));
    EXPECT_EQ(7u + 30u, steps.size());
    EXPECT_EQ(0u, choice.skip());
}

// Test: With a pass in one of four tries the steps mostly start from the
// forces on the shells, with a pass in three of four mostly from those on
// all particles.
TEST(ShellStartChoiceTest, SomePasses)
{
    for (size_t npass : { 1u, 3u })
    {
        ShellStartChoice choice;
        size_t           ntry = 0;
        const auto       steps = shellSteps(&choice, 1000, [npass, &ntry](size_t) { return ntry++ % 4 < npass; });
        if (npass == 1)
        {
            EXPECT_GT(steps.size(), 750u);
        }
        else
        {
            EXPECT_LT(steps.size(), 100u);
        }
    }
}

} // namespace

} // namespace alexandria
