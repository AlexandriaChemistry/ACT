/*
 * This source file is part of the Alexandria Chemistry Toolkit.
 *
 * Copyright (C) 2027
 *
 * Developers:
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
 * Looks for the lowest minimum of the energy among conformations of a compound.
 * \author David van der Spoel <david.vanderspoel@icm.uu.se>
 */
#ifndef ACT_PROPERTIES_CONFORMATIONSEARCH_H
#define ACT_PROPERTIES_CONFORMATIONSEARCH_H

#include <cstddef>
#include <random>
#include <vector>

#include "gromacs/math/vectypes.h"

namespace alexandria
{

class ConformationGenerator;
class ForceComputer;
class ForceField;
class JsonTree;
class MsgHandler;
class SimulationConfigHandler;
class Topology;

//! A minimum of the energy that a search found, see lowerMinimum and searchConformations
struct LowerMinimum
{
    //! Whether there is one
    bool                   found = false;
    //! Its potential energy in kJ/mol
    double                 epot  = 0;
    //! The minimized coordinates of all particles in nm
    std::vector<gmx::RVec> x;
};

//! \return how much lower in kJ/mol a minimum has to be than the reference to replace it
double lowerMinimumTolerance();

//! \return how many times the number of conformations of a minimum is minimized at most in the search for a lower minimum
int lowerMinimumRounds();

//! \return the number of minima of which the conformations are minimized without finding a lower one before the search ends
int lowerMinimumStarts();

//! \return how far in kJ/mol above the lowest minimum a minimum may be for the search to make conformations of it
double lowerMinimumWindow();

/*! \brief Minimize a configuration
 *
 * The energy is that of a computation for the minimized structure, as a
 * normal mode analysis does it.
 * \param[in] msghandler For output and warnings
 * \param[in] pd         The force field
 * \param[in] topology   The topology of the compound
 * \param[in] forceComp  The force computer
 * \param[in] simConfig  The settings of the minimizer
 * \param[in] x          The configuration of all particles in nm
 * \param[in] freeze     The atoms that stay where they are, see minimizeStructure
 * \return the minimum, found is false if the minimization failed, see minimumUsable
 */
LowerMinimum minimumOfConfiguration(MsgHandler                    *msghandler,
                                    const ForceField              *pd,
                                    const Topology                *topology,
                                    const ForceComputer           *forceComp,
                                    const SimulationConfigHandler &simConfig,
                                    const std::vector<gmx::RVec>  &x,
                                    const std::vector<int>        &freeze = {});

//! What searchConformations gives
struct ConformationSearch
{
    //! The number of conformations that were minimized
    size_t                    nminimized = 0;
    //! The number of minima of which conformations were made
    int                       nstart     = 0;
    //! The minima below the one that the search started from, the lowest first
    std::vector<LowerMinimum> lower;
};

/*! \brief Look for lower minima among conformations made by rotation around bonds
 *
 * Conformations of the start are minimized one by one. As soon as
 * one is lower the search goes on from that minimum, and it ends when
 * none of the conformations of the lowest minimum is lower, nor any of
 * those of the next minima up to lowerMinimumStarts() in total, which
 * are within lowerMinimumWindow() of the lowest: a minimum from which
 * no single step leads down need not be the lowest. At most
 * lowerMinimumRounds() times the number of conformations are minimized.
 * A minimum that is another isomer than the start, see
 * ConformationGenerator::sameIsomer(), is left out. A structure that
 * the minimizer stops at need not be a minimum, which only a normal
 * mode analysis tells: therefore more than one is returned.
 * \param[in] msghandler For output and warnings
 * \param[in] pd         The force field
 * \param[in] topology   The topology of the compound
 * \param[in] forceComp  The force computer
 * \param[in] simConfig  The settings of the minimizer
 * \param[in] generator  Makes the conformations
 * \param[in] number     The number of conformations of a minimum
 * \param[in] rng        The random number generator
 * \param[in] xstart     The coordinates of the minimum to start from
 * \param[in] epot       Its potential energy in kJ/mol
 * \param[in] freeze     The atoms that stay where they are in the
 *                       minimizations, which the generator should know as well
 * \return the minima that are lower than the start
 */
ConformationSearch searchConformations(MsgHandler                    *msghandler,
                                       const ForceField              *pd,
                                       const Topology                *topology,
                                       const ForceComputer           *forceComp,
                                       const SimulationConfigHandler &simConfig,
                                       const ConformationGenerator   &generator,
                                       int                            number,
                                       std::mt19937                  *rng,
                                       const std::vector<gmx::RVec>  &xstart,
                                       double                         epot,
                                       const std::vector<int>        &freeze = {});

//! Two atoms without a bond or an angle between them that are closest to each other
struct ShortContact
{
    //! The distance in nm, zero if there are no such atoms
    double distance = 0;
    //! The particle of the first atom
    int    ai       = -1;
    //! The particle of the second atom
    int    aj       = -1;
};

//! What searchLowestConformation did and found
struct LowestConformation
{
    //! The number of bonds that were turned
    size_t       nrotation  = 0;
    //! The number of nitrogens that were inverted
    size_t       ninversion = 0;
    //! The number of conformations of a minimum, zero if there was nothing to turn
    int          number     = 0;
    //! The number of conformations that were minimized
    size_t       nminimized = 0;
    //! The number of minima of which conformations were made
    int          nstart     = 0;
    //! Whether a lower minimum was found
    bool         lower      = false;
    //! The potential energy in kJ/mol of the minimum that the search started from
    double       epotStart  = 0;
    //! That of the lowest minimum, the same without a lower minimum
    double       epot       = 0;
    //! The shortest contact in the minimum that the search started from
    ShortContact contactStart;
    //! The shortest contact in the lowest minimum
    ShortContact contact;
    //! The shortest contact between atoms other than hydrogen in the start
    ShortContact heavyStart;
    //! The shortest contact between atoms other than hydrogen in the lowest minimum
    ShortContact heavy;
};

/*! \brief Replace a minimum by the lowest one among its conformations
 *
 * For a program that minimizes, which otherwise gives the minimum next
 * to the structure that it was given. Conformations are made by
 * rotation around the bonds and inversion of the amines, see
 * ConformationGenerator, and searched with searchConformations(). The
 * conformations of rings are not searched, for which simulate -thermo
 * has a simulation at a high temperature. What was done is written to
 * the messages, with the shortest contacts before and after: a force
 * field without enough repulsion has its lowest minimum in a structure
 * that is folded onto itself.
 * \param[in]    msghandler For output and warnings
 * \param[in]    pd         The force field
 * \param[in]    topology   The topology of the compound or complex
 * \param[in]    forceComp  The force computer
 * \param[in]    simConfig  The settings of the minimizer, and the seed of
 *                          the random numbers, zero for a new one each time
 * \param[in]    freeze     The atoms that stay where they are, see minimizeStructure
 * \param[in]    number     The number of conformations of a minimum, -1 for
 *                          ConformationGenerator::defaultNumber()
 * \param[inout] xmin       The minimum, on return the lowest one that was found
 * \return what was done and found
 */
LowestConformation searchLowestConformation(MsgHandler                    *msghandler,
                                            const ForceField              *pd,
                                            const Topology                *topology,
                                            const ForceComputer           *forceComp,
                                            const SimulationConfigHandler &simConfig,
                                            const std::vector<int>        &freeze,
                                            int                            number,
                                            std::vector<gmx::RVec>        *xmin);

/*! \brief Add what a search for the lowest conformation gave to a json tree
 *
 * An object "conformations" with the numbers of the search, the energies
 * of the minimum that it started from and of the lowest one, and the
 * shortest contacts in both, with the particles numbered from zero.
 * \param[inout] jtree  The tree
 * \param[in]    search What the search gave
 */
void addLowestConformation(JsonTree *jtree, const LowestConformation &search);

} // namespace alexandria

#endif
