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


#include <gtest/gtest.h>
#include <vector>

#include "act/properties/annealing.h"
#include "gromacs/utility/exceptions.h"

namespace alexandria
{

namespace
{

TEST(AnnealingScheduleTest, NoPoints)
{
    const AnnealingSchedule none;
    EXPECT_FALSE(none.active());
    EXPECT_FALSE(AnnealingSchedule::fromStrings("", "", false).active());
    EXPECT_FALSE(AnnealingSchedule::fromStrings("  ", " ", false).active());
}

TEST(AnnealingScheduleTest, LinearBetweenPoints)
{
    const AnnealingSchedule a({ 0, 1, 3 }, { 300, 300, 0 }, false);
    EXPECT_TRUE(a.active());
    EXPECT_DOUBLE_EQ(300, a.temperature(0));
    EXPECT_DOUBLE_EQ(300, a.temperature(0.5));
    EXPECT_DOUBLE_EQ(300, a.temperature(1));
    EXPECT_DOUBLE_EQ(150, a.temperature(2));
    EXPECT_DOUBLE_EQ(75, a.temperature(2.5));
    EXPECT_DOUBLE_EQ(0, a.temperature(3));
    // After the last point the last temperature
    EXPECT_DOUBLE_EQ(0, a.temperature(100));
    EXPECT_DOUBLE_EQ(3, a.endTime());
    EXPECT_DOUBLE_EQ(300, a.maxTemperature());
    EXPECT_DOUBLE_EQ(0, a.finalTemperature());
    // Heating
    const AnnealingSchedule b({ 0, 2 }, { 100, 500 }, false);
    EXPECT_DOUBLE_EQ(200, b.temperature(0.5));
    EXPECT_DOUBLE_EQ(500, b.maxTemperature());
    // One point is a constant temperature
    const AnnealingSchedule c({ 0 }, { 250 }, false);
    EXPECT_DOUBLE_EQ(250, c.temperature(0));
    EXPECT_DOUBLE_EQ(250, c.temperature(7));
}

TEST(AnnealingScheduleTest, Periodic)
{
    const AnnealingSchedule a({ 0, 1, 2 }, { 100, 300, 200 }, true);
    EXPECT_TRUE(a.periodic());
    EXPECT_DOUBLE_EQ(200, a.temperature(0.5));
    EXPECT_DOUBLE_EQ(250, a.temperature(1.5));
    // The next period starts at the first point
    EXPECT_DOUBLE_EQ(100, a.temperature(2));
    EXPECT_DOUBLE_EQ(200, a.temperature(2.5));
    EXPECT_DOUBLE_EQ(250, a.temperature(5.5));
}

TEST(AnnealingScheduleTest, FromStrings)
{
    const auto a = AnnealingSchedule::fromStrings("0 0.5 2", " 300  10 10 ", true);
    EXPECT_EQ(std::vector<double>({ 0, 0.5, 2 }), a.times());
    EXPECT_EQ(std::vector<double>({ 300, 10, 10 }), a.temperatures());
    EXPECT_TRUE(a.periodic());
    EXPECT_THROW(AnnealingSchedule::fromStrings("0 a", "300 0", false), gmx::InvalidInputError);
    EXPECT_THROW(AnnealingSchedule::fromStrings("0 1", "300 0K", false), gmx::InvalidInputError);
}

TEST(AnnealingScheduleTest, WrongPoints)
{
    // Different numbers of times and temperatures
    EXPECT_THROW(AnnealingSchedule({ 0, 1 }, { 300 }, false), gmx::InvalidInputError);
    // Not starting at zero
    EXPECT_THROW(AnnealingSchedule({ 0.5, 1 }, { 300, 0 }, false), gmx::InvalidInputError);
    // Times that do not increase
    EXPECT_THROW(AnnealingSchedule({ 0, 1, 1 }, { 300, 0, 0 }, false), gmx::InvalidInputError);
    EXPECT_THROW(AnnealingSchedule({ 0, 2, 1 }, { 300, 0, 0 }, false), gmx::InvalidInputError);
    // A negative temperature
    EXPECT_THROW(AnnealingSchedule({ 0, 1 }, { 300, -10 }, false), gmx::InvalidInputError);
    // A period needs a length
    EXPECT_THROW(AnnealingSchedule({ 0 }, { 300 }, true), gmx::InvalidInputError);
    EXPECT_THROW(AnnealingSchedule({}, {}, true), gmx::InvalidInputError);
}

} // namespace

} // namespace alexandria
