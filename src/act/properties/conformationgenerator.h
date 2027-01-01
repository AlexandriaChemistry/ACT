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
 * Makes conformations of a compound by rotation around its bonds.
 * \author David van der Spoel <david.vanderspoel@icm.uu.se>
 */
#ifndef ACT_PROPERTIES_CONFORMATIONGENERATOR_H
#define ACT_PROPERTIES_CONFORMATIONGENERATOR_H

#include <cstddef>
#include <random>
#include <utility>
#include <vector>

#include "act/properties/rotatablebonds.h"
#include "gromacs/math/vectypes.h"

namespace alexandria
{

class Topology;

/*! \brief Makes conformations of a compound by rotation around its bonds
 *
 * A simulation at room temperature seldom crosses the barrier of a
 * rotation around a bond within the picoseconds that it lasts, and does
 * not find the conformation with the lowest energy of a flexible
 * compound. This class turns one side of the compound around each of the
 * bonds of conformationBonds(), which gives structures to minimize, see
 * searchLowestMinimum(). The bonds, the angles and the rings are those
 * of the structure that it starts from.
 *
 * A nitrogen with three bonds, of an amine, inverts: it moves through
 * the plane of its neighbors. If two of these are not hydrogens that
 * gives a structure that no rotation gives, also in a ring, and the
 * barrier is too high for a short simulation as well. Such a nitrogen is
 * put at the other side of that plane.
 */
class ConformationGenerator
{
public:
    //! A bond with the particles that turn around it
    struct Rotation
    {
        //! Particle at the start of the axis
        int              ai = 0;
        //! Particle at the end of the axis
        int              aj = 0;
        //! The particles that turn: the smaller side of the compound
        std::vector<int> moving;
    };

    /*! \brief Constructor for a compound
     * Shells and virtual sites turn with the atom that they belong to.
     * \param[in] topology The topology of the compound, may be nullptr
     * \param[in] frozen   The atoms that do not move, numbered from zero
     *                     among the atoms only, see the other constructor
     */
    explicit ConformationGenerator(const Topology         *topology,
                                   const std::vector<int> &frozen = {});

    /*! \brief Constructor for atoms only
     *
     * In a complex each compound turns around its own bonds, the other
     * compounds stay where they are. A frozen atom does not move: the
     * other side of a bond turns if the smaller side has a frozen atom,
     * a bond with frozen atoms at both sides, other than its own two
     * atoms, does not turn, and a frozen nitrogen does not invert.
     * \param[in] atomicNumbers The atomic number of each atom
     * \param[in] bonds         The bonds between the atoms
     * \param[in] frozen        The atoms that do not move
     */
    ConformationGenerator(const std::vector<int>          &atomicNumbers,
                          const std::vector<ChemicalBond> &bonds,
                          const std::vector<int>          &frozen = {});

    //! A nitrogen that inverts
    struct Inversion
    {
        //! The three neighbors of the nitrogen: particles
        int              a[3] = { 0, 0, 0 };
        //! The nitrogen with its shells and virtual sites
        std::vector<int> moving;
    };

    //! \return the bonds to rotate around
    const std::vector<Rotation> &rotations() const { return rotations_; }

    //! \return the nitrogens that invert
    const std::vector<Inversion> &inversions() const { return inversions_; }

    //! \return the number of bonds to rotate around and nitrogens that invert together
    size_t nmoves() const { return rotations_.size() + inversions_.size(); }

    /*! \brief The number of conformations of one structure for a search
     *
     * Fifteen for each bond and each nitrogen, with a largest number of
     * 300, and of 360 000 divided by the number of atoms squared, but ten
     * or more: the time of a minimization grows faster with the number
     * of atoms than that of a simulation, to 5 s for a compound of 110
     * atoms, and the search should take a fraction of the time of the
     * simulations that follow.
     * \return the number, zero if there is nothing to turn or invert
     */
    int defaultNumber() const;

    /*! \brief Turn one side of the compound around a bond
     * \param[in]    rotation Index in rotations()
     * \param[in]    angle    The angle in radians
     * \param[inout] x        The coordinates of all particles
     */
    void rotate(size_t rotation, double angle, std::vector<gmx::RVec> *x) const;

    /*! \brief Put a nitrogen at the other side of the plane of its neighbors
     * \param[in]    inversion Index in inversions()
     * \param[inout] x         The coordinates of all particles
     * \return false if the nitrogen is in that plane, within
     *         0.01 nm, and nothing was done
     */
    bool invert(size_t inversion, std::vector<gmx::RVec> *x) const;

    /*! \brief Whether two atoms are on top of each other
     * Atoms with a bond between them, or with a bond to the same atom,
     * are left out.
     * \param[in] x The coordinates of all particles in nm
     * \return true if two atoms are closer than overlapDistance()
     */
    bool overlap(const std::vector<gmx::RVec> &x) const;

    //! \return the distance in nm below which two atoms are on top of each other
    static double overlapDistance() { return 0.12; }

    /*! \brief The shortest distance between two atoms without a bond or an angle
     *
     * Atoms with a bond between them, or with a bond to the same atom,
     * are left out, as in overlap(). A force field without enough
     * repulsion has minima in which such atoms are far too close, which
     * this tells.
     * \param[in]  x     The coordinates of all particles in nm
     * \param[in]  heavy Whether hydrogens are left out: a hydrogen bond
     *                   is short in a sound structure as well
     * \param[out] ai    The particle of the first atom, if not nullptr
     * \param[out] aj    The particle of the second atom, if not nullptr
     * \return the distance in nm, zero if there are no such atoms, and
     *         the particles are not set then
     */
    double shortestContact(const std::vector<gmx::RVec> &x,
                           bool                          heavy,
                           int                          *ai = nullptr,
                           int                          *aj = nullptr) const;

    /*! \brief Whether a structure is the same isomer as another one
     *
     * A rotation around a single bond keeps the isomer, but the
     * minimization of a strained structure, or a simulation at a high
     * temperature, could push an atom through the plane of its
     * neighbors, turn a double bond, or end in a structure that has
     * fallen apart. True if each atom with four bonds has its neighbors
     * in the same order, each double or aromatic bond its neighbors at
     * the same side, and each bond its length within a quarter.
     * \param[in] reference The coordinates of all particles of the isomer
     * \param[in] x         Those of the structure
     * \return true if it is the same isomer
     */
    bool sameIsomer(const std::vector<gmx::RVec> &reference,
                    const std::vector<gmx::RVec> &x) const;

    /*! \brief Make conformations
     *
     * If the number allows it, each bond alone is turned by 60, 120, 180,
     * 240 and 300 degrees and each nitrogen alone is inverted. The other
     * conformations have two to five of the bonds and nitrogens, drawn
     * at random, turned by random angles or inverted: one only if that
     * is all there is, or if the number is too small for each bond and
     * nitrogen alone. Structures in which atoms overlap are left out,
     * the random ones after ten tries, such that fewer than the number
     * may be returned.
     * \param[in] x      The coordinates of all particles
     * \param[in] number The number of conformations
     * \param[in] rng    The random number generator
     * \return the conformations
     */
    std::vector<std::vector<gmx::RVec>> generate(const std::vector<gmx::RVec> &x,
                                                 int                           number,
                                                 std::mt19937                 *rng) const;

private:
    //! A bond with a double or aromatic character and a neighbor at each end
    struct PlanarBond
    {
        //! Neighbor of the first atom, the two atoms, neighbor of the second: particles
        int a[4];
    };
    //! An atom with four bonds
    struct Center
    {
        //! The four neighbors: particles
        int a[4];
    };
    //! The particle of each atom
    std::vector<int>               particles_;
    //! The atomic number of each atom
    std::vector<int>               atomicNumbers_;
    //! The atoms that each atom has a bond to: atom numbers
    std::vector<std::vector<int>>  neighbors_;
    //! The bonds: two particles each
    std::vector<std::pair<int, int>> bonds_;
    //! For each atom whether each other atom is too close in the bond graph for overlap
    std::vector<std::vector<bool>> excluded_;
    //! The bonds to rotate around
    std::vector<Rotation>          rotations_;
    //! The nitrogens that invert
    std::vector<Inversion>         inversions_;
    //! The bonds that do not turn
    std::vector<PlanarBond>        planar_;
    //! The atoms with four bonds
    std::vector<Center>            centers_;

    /*! \brief Fill the tables
     * \param[in] atomicNumbers The atomic number of each atom
     * \param[in] bonds         The bonds between the atoms
     * \param[in] follow        For each atom the other particles that move with it
     * \param[in] frozen        The atoms that do not move
     */
    void init(const std::vector<int>              &atomicNumbers,
              const std::vector<ChemicalBond>     &bonds,
              const std::vector<std::vector<int>> &follow,
              const std::vector<int>              &frozen);
};

} // namespace alexandria

#endif
