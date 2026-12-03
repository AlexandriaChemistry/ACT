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


#include <algorithm>
#include <cmath>
#include <exception>
#include <string>
#include <vector>

#include "annealing.h"
#include "gromacs/utility/exceptions.h"
#include "gromacs/utility/stringutil.h"

namespace alexandria
{

AnnealingSchedule::AnnealingSchedule(const std::vector<double> &times,
                                     const std::vector<double> &temperatures,
                                     bool                       periodic) :
    times_(times), temperatures_(temperatures), periodic_(periodic)
{
    if (times_.size() != temperatures_.size())
    {
        GMX_THROW(gmx::InvalidInputError(gmx::formatString("There are %zu times (-anneal_time) but %zu temperatures (-anneal_temp) for the annealing",
                                                           times_.size(), temperatures_.size())));
    }
    if (times_.empty())
    {
        if (periodic_)
        {
            GMX_THROW(gmx::InvalidInputError("A periodic annealing schedule (-anneal_periodic) needs times (-anneal_time) and temperatures (-anneal_temp)"));
        }
        return;
    }
    if (times_[0] != 0)
    {
        GMX_THROW(gmx::InvalidInputError(gmx::formatString("The first time of the annealing (-anneal_time) is %g ps, it should be zero",
                                                           times_[0])));
    }
    for (size_t i = 0; i < times_.size(); i++)
    {
        if (!std::isfinite(times_[i]) || (i > 0 && times_[i] <= times_[i-1]))
        {
            GMX_THROW(gmx::InvalidInputError(gmx::formatString("The times of the annealing (-anneal_time) should increase, but %g ps follows %g ps",
                                                               times_[i], i > 0 ? times_[i-1] : 0.0)));
        }
        if (!std::isfinite(temperatures_[i]) || temperatures_[i] < 0)
        {
            GMX_THROW(gmx::InvalidInputError(gmx::formatString("The temperature %g K of the annealing (-anneal_temp) should be zero or more",
                                                               temperatures_[i])));
        }
    }
    if (periodic_ && times_.size() < 2)
    {
        GMX_THROW(gmx::InvalidInputError("A periodic annealing schedule (-anneal_periodic) needs at least two points"));
    }
}

static std::vector<double> parseList(const std::string &list, const char *option)
{
    std::vector<double> values;
    for (const auto &word : gmx::splitString(list))
    {
        size_t used  = 0;
        double value = 0;
        try
        {
            value = std::stod(word, &used);
        }
        catch (const std::exception &)
        {
            used = 0;
        }
        if (used != word.size())
        {
            GMX_THROW(gmx::InvalidInputError(gmx::formatString("'%s' in %s is not a number", word.c_str(), option)));
        }
        values.push_back(value);
    }
    return values;
}

AnnealingSchedule AnnealingSchedule::fromStrings(const std::string &times,
                                                 const std::string &temperatures,
                                                 bool               periodic)
{
    return AnnealingSchedule(parseList(times, "-anneal_time"),
                             parseList(temperatures, "-anneal_temp"), periodic);
}

double AnnealingSchedule::temperature(double time) const
{
    if (times_.empty())
    {
        return 0;
    }
    double t = std::max(0.0, time);
    if (periodic_)
    {
        t = std::fmod(t, times_.back());
    }
    if (t >= times_.back())
    {
        return temperatures_.back();
    }
    // The first point after the time
    const auto   next = std::upper_bound(times_.begin(), times_.end(), t);
    const size_t i    = next - times_.begin();
    const double f    = (t - times_[i-1])/(times_[i] - times_[i-1]);
    return (1 - f)*temperatures_[i-1] + f*temperatures_[i];
}

double AnnealingSchedule::maxTemperature() const
{
    return temperatures_.empty() ? 0.0 : *std::max_element(temperatures_.begin(), temperatures_.end());
}

} // namespace alexandria
