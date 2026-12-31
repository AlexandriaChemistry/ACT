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
#ifndef ACT_SHELLSTARTCHOICE_H
#define ACT_SHELLSTARTCHOICE_H

#include <cstddef>

namespace alexandria
{

/*! \brief Chooses how the relaxations in the steps of a Monte Carlo chain on the GPU start
 * The relaxation of a step starts either from the forces on the shells
 * only, with the forces on the atoms computed later for the conformations
 * that stall, or from the forces on all particles, see
 * gpu::RelaxSettings::shellStart. Both give the same result. The first
 * saves the forces on the atoms of all conformations, and is the faster
 * one when few conformations stall: the forces on their atoms are then
 * computed from a list of their particles (BFdb with 32 processes on a
 * GPU: 461 s against 977 s). When many stall, as with the parameters at the
 * start of a training, there are too many for a list and the kernels pass
 * over all conformations with the others masked, see
 * gpu::relaxAtomForcePasses. That costs about as much as the forces on all
 * particles would have, on top of those on the shells and of the
 * iterations that the stalled conformations waited: a set of 321,329
 * conformations of which about one in twenty stalled in each step took
 * 132 s against 104 s. With the choice below these took 473 s and 106 s.
 *
 * How many conformations stall depends on the molecules and on the
 * parameters, and is known after the step only. So the steps start from
 * the forces on the shells until one needs such a pass. Then the next step
 * starts from the forces on all particles, and the one after that from
 * those on the shells again to see whether it still needs the pass. Each
 * time that it does, twice as many steps start from the forces on all
 * particles before the next try, up to maxSkip, and each time that it does
 * not, half as many. With a pass in every step, one step in maxSkip + 1
 * starts from the forces on the shells.
 *
 * The choice follows from what the conformations do, not from the time of
 * the steps: with several processes on a GPU that time depends on what the
 * other processes compute, and a choice by time was wrong for some of 32
 * processes on a GPU, which the others then waited for.
 */
class ShellStartChoice
{
public:
    //! The largest number of steps that start from the forces on all particles before the next try
    static constexpr size_t maxSkip = 64;

    //! \return whether the next step starts from the forces on the shells only
    bool shellStart() const { return left_ == 0; }

    /*! \brief Tell that the step that shellStart was asked for has been made
     * \param[in] pass For a step that started from the forces on the shells,
     *                 whether the forces on the atoms of the conformations
     *                 that stalled took a pass over all conformations
     */
    void stepDone(bool pass);

    //! \return the number of steps that start from the forces on all particles after a step with a pass
    size_t skip() const { return skip_; }

    /*! \brief The number of steps made
     * \param[in] shellStart Those that started from the forces on the shells only, or the others
     */
    size_t steps(bool shellStart) const { return nstep_[shellStart ? 0 : 1]; }

private:
    //! The steps from the forces on all particles after a step with a pass
    size_t skip_     = 0;
    //! Those left before the next step from the forces on the shells
    size_t left_     = 0;
    //! The steps made from the forces on the shells, and from those on all particles
    size_t nstep_[2] = { 0, 0 };
};

} // namespace alexandria

#endif
