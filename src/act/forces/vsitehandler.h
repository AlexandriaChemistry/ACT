/*
 * This source file is part of the Alexandria Chemistry Toolkit.
 *
 * Copyright (C) 2023,2024,2026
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
#ifndef ACT_VSITEHANDLER_H
#define ACT_VSITEHANDLER_H
    
#include <cstddef>
#include <vector>

#include "act/basics/coordinate.h"
#include "act/basics/interactiontype.h"
#include "gromacs/math/vectypes.h"

namespace alexandria
{

class Topology;

//! The share of a particle in a virtual site, see vsiteWeights
struct VsiteWeight
{
    //! The virtual site
    int    vsite;
    //! A particle the site is constructed from
    int    particle;
    //! The weight of the particle
    double weight;
};

/*! \brief The weights of the particles that the virtual sites are constructed from
 *
 * The weights of a virtual site add up to one and the sum of the positions
 * of its particles times their weights is the position of the site, see
 * VsiteHandler::constructPositions. A scalar on the site that is spread
 * over the particles with these weights, a charge for instance, keeps its
 * total and its first moment. For the sites that are linear in the positions
 * the weights are those that VsiteHandler::distributeForces spreads the
 * forces with; for VSITE2FD, VSITE3FD and VSITE3FAD they depend on the
 * positions. The out-of-plane part of VSITE3OUT and VSITE3OUTS cannot be
 * carried by the three particles, the weights are those of the in-plane
 * part.
 * \param[in] top The molecular topology with the parameters assigned
 * \param[in] x   The coordinates of the particles, those of the virtual
 *                sites are not used
 * \return the weights of all virtual sites
 * \throws gmx::InternalError for a virtual site without parameters
 */
std::vector<VsiteWeight> vsiteWeights(const Topology               *top,
                                      const std::vector<gmx::RVec> &x);

/*! \brief A weight of vsiteWeights as a function of the parameters of the site
 *
 * For the virtual sites that are linear in the positions of their
 * particles, and the in-plane part of the out-of-plane sites, the weight
 * is constant + sum over m of factor[m] times parameter index[m] of the
 * site, in the order of potentialToParameterName. It does not depend on
 * the positions, such that it can be evaluated elsewhere, on a GPU for
 * instance, when the parameters change.
 */
struct VsiteLinearWeight
{
    //! The virtual site
    int    vsite;
    //! A particle the site is constructed from
    int    particle;
    //! The part of the weight without parameters
    double constant;
    //! The parameters of the site that the weight depends on, -1 for none
    int    index[3];
    //! The factor of each of these parameters
    double factor[3];
};

/*! \brief The weights of vsiteWeights as functions of the parameters, where that is possible
 * \param[in]  itype   The type of virtual site
 * \param[in]  ia      The particles of the site, the site itself last
 * \param[out] weights The weights of this site are added
 * \return false for the types of which the weights depend on the
 *         positions: VSITE2FD, VSITE3FD and VSITE3FAD, and for
 *         interactions that are not virtual sites
 */
bool vsiteLinearWeights(InteractionType                 itype,
                        const std::vector<int>         &ia,
                        std::vector<VsiteLinearWeight> *weights);

/*! \brief Class to construct vsite positions and distribute vsite forces
 *
 * Periodic boundary conditions are not supported.
 */
class VsiteHandler
{
 public:
    /*! Construct vsite positions
     * \param[in]    top         The molecular topology
     * \param[inout] coordinates The atomic coordinates, the virtual site
     *                           positions are set.
     */
    void constructPositions(const Topology         *top,
                            std::vector<gmx::RVec> *coordinates) const;
                 
    /*! \brief Distribute the forces back to atoms
     * \param[in]    top    The molecular topology
     * \param[in]    coords The atomic coordinates.
     * \param[inout] forces The forces on the atoms
     */
    void distributeForces(const Topology               *top,
                          const std::vector<gmx::RVec> &coords,
                          std::vector<gmx::RVec>       *forces) const;

    /*! \brief Construct the virtual sites of many conformations at once
     * The coordinates are in the layout of ConformationArrays, component
     * m of particle a in slot c is at (3*a+m)*stride + c, in units of
     * coordinateUnit, see coordinate.h. The positions are those of
     * constructPositions, rounded to the unit.
     * \param[in]    top    The molecular topology
     * \param[inout] x      The coordinates, the virtual site positions are set
     * \param[in]    stride The stride
     * \param[in]    nslot  The number of slots to construct, at most stride
     * \param[in]    nconf  The number of slots that hold conformations, the
     *                      others are padding, of which the floating point
     *                      operations are not counted
     */
    void constructPositions(const Topology *top,
                            Coordinate     *x,
                            size_t          stride,
                            size_t          nslot,
                            size_t          nconf) const;

    /*! \brief Distribute the forces of many conformations back to atoms
     * The layout is that of constructPositions with many conformations,
     * and the forces are the same as those of distributeForces.
     * \param[in]    top    The molecular topology
     * \param[in]    x      The coordinates
     * \param[inout] f      The forces, those on the virtual sites are set to zero
     * \param[in]    stride The stride
     * \param[in]    nslot  The number of slots to distribute, at most stride
     * \param[in]    nconf  The number of slots that hold conformations, see
     *                      constructPositions
     */
    void distributeForces(const Topology   *top,
                          const Coordinate *x,
                          double           *f,
                          size_t            stride,
                          size_t            nslot,
                          size_t            nconf) const;

    //! \copydoc distributeForces(const Topology *, const Coordinate *, double *, size_t, size_t, size_t) const
    void distributeForces(const Topology   *top,
                          const Coordinate *x,
                          float            *f,
                          size_t          stride,
                          size_t          nslot,
                          size_t          nconf) const;

};

} // namespace alexandria

#endif
