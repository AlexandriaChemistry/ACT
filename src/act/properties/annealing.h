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


#ifndef ACT_ANNEALING_H
#define ACT_ANNEALING_H

#include <string>
#include <vector>

namespace alexandria
{

/*! \brief The temperature as a function of time in simulated annealing
 *
 * The schedule has points of time and temperature. The temperature
 * changes linearly between the points, and after the last point it stays
 * at the last temperature, or, for a periodic schedule, the schedule starts
 * again with the last point as the first of the next period. The first
 * point is at time zero. Without points there is no annealing.
 */
class AnnealingSchedule
{
public:
    //! A schedule without points, no annealing
    AnnealingSchedule() = default;

    /*! \brief Constructor
     * \param[in] times        The times in ps, starting at zero and increasing
     * \param[in] temperatures The temperatures in K, one for each time, zero or more
     * \param[in] periodic     Whether the schedule repeats itself
     * \throws gmx::InvalidInputError for points that do not make a schedule
     */
    AnnealingSchedule(const std::vector<double> &times,
                      const std::vector<double> &temperatures,
                      bool                       periodic);

    /*! \brief Make a schedule from the lists of the command line
     * \param[in] times        The times in ps, separated by spaces, may be empty
     * \param[in] temperatures The temperatures in K, separated by spaces, may be empty
     * \param[in] periodic     Whether the schedule repeats itself
     * \return the schedule, without points if both lists are empty
     * \throws gmx::InvalidInputError for lists that are not numbers or that
     * do not make a schedule
     */
    static AnnealingSchedule fromStrings(const std::string &times,
                                         const std::string &temperatures,
                                         bool               periodic);

    //! \return whether there is annealing
    bool active() const { return !times_.empty(); }

    //! \return whether the schedule repeats itself
    bool periodic() const { return periodic_; }

    /*! \brief The temperature at a time
     * \param[in] time The time in ps
     * \return the temperature in K
     */
    double temperature(double time) const;

    //! \return the time in ps of the last point, after which the temperature stays the same unless the schedule is periodic
    double endTime() const { return times_.empty() ? 0.0 : times_.back(); }

    //! \return the highest temperature in K of the schedule
    double maxTemperature() const;

    //! \return the temperature in K of the last point
    double finalTemperature() const { return temperatures_.empty() ? 0.0 : temperatures_.back(); }

    //! \return the times of the points in ps
    const std::vector<double> &times() const { return times_; }

    //! \return the temperatures of the points in K
    const std::vector<double> &temperatures() const { return temperatures_; }

private:
    //! The times of the points in ps
    std::vector<double> times_;
    //! The temperatures of the points in K
    std::vector<double> temperatures_;
    //! Whether the schedule repeats itself
    bool                periodic_ = false;
};

} // namespace alexandria

#endif
