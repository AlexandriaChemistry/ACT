/*
 * This source file is part of the Alexandria Chemistry Toolkit.
 *
 * Copyright (C) 2026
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
 * Counts the rotatable bonds of a compound for the conformational entropy.
 * \author David van der Spoel <david.vanderspoel@icm.uu.se>
 */
#ifndef ACT_PROPERTIES_ROTATABLEBONDS_H
#define ACT_PROPERTIES_ROTATABLEBONDS_H

#include <vector>

namespace alexandria
{

class Topology;

//! A chemical bond between two atoms
struct ChemicalBond
{
    //! Index of the first atom
    int    ai    = 0;
    //! Index of the second atom
    int    aj    = 0;
    //! The bond order, 1.5 for an aromatic bond
    double order = 1;
};

/*! \brief Count the bonds whose rotation gives other conformations
 *
 * The normal mode analysis and the simulations for the thermochemistry
 * stay with one conformation of a flexible compound, and the standard
 * entropy lacks what the other conformations contribute. An empirical
 * correction is the gas constant for each rotatable bond, see
 * conformationalEntropy().
 *
 * A bond is counted if all of this holds:
 * - it is a single bond, not an aromatic one,
 * - it is not part of a ring,
 * - both atoms have another atom that is not a hydrogen, such that
 *   methyl, hydroxyl and amine groups and halogens do not count,
 * - neither atom is linear, that is has at most two bonds of which a
 *   triple one or two double ones, as in a nitrile or an alkyne,
 * - it is not the bond between carbon and nitrogen of an amide, where
 *   the carbon has a double bond to oxygen or sulfur,
 * - neither atom is the axis of a symmetric top, which turns into
 *   itself: an atom of which all other neighbors are the same end
 *   groups, such as hydrogens, halogens, oxygens or methyl groups, and of
 *   which there are three or more (trifluoromethyl, tert-butyl,
 *   sulfonate), or two on an atom that has a double or aromatic bond
 *   and is planar (nitro, carboxylate).
 *
 * Without the last two points this is the definition of a rotor in
 * Open Babel.
 *
 * \param[in] atomicNumbers The atomic number of each atom
 * \param[in] bonds         The bonds between the atoms
 * \return The number of rotatable bonds
 */
int numberOfRotatableBonds(const std::vector<int>          &atomicNumbers,
                           const std::vector<ChemicalBond> &bonds);

/*! \brief The bonds to rotate around in a search for conformations
 *
 * These are more than the rotatable bonds that are counted for the
 * entropy, see numberOfRotatableBonds(): the position of the hydrogen of
 * a hydroxyl group or of those of an amine matters for the energy, for
 * instance for a hydrogen bond within the compound, and an amide has a
 * cis and a trans conformation. A bond is in the list if it is a single
 * bond outside a ring between two atoms that both have another atom,
 * neither of which is linear or the axis of a symmetric top such as a
 * methyl group.
 *
 * \param[in] atomicNumbers The atomic number of each atom
 * \param[in] bonds         The bonds between the atoms
 * \return The bonds to rotate around
 */
std::vector<ChemicalBond> conformationBonds(const std::vector<int>          &atomicNumbers,
                                            const std::vector<ChemicalBond> &bonds);

/*! \brief The atoms of a compound and the bonds between them
 * Shells and virtual sites are left out.
 * \param[in]  topology      The topology of the compound, may be nullptr
 * \param[out] atomicNumbers The atomic number of each atom
 * \param[out] particles     The index in the topology of each atom, may be nullptr
 * \return The bonds, with the atoms numbered as in atomicNumbers
 */
std::vector<ChemicalBond> chemicalBonds(const Topology   *topology,
                                        std::vector<int> *atomicNumbers,
                                        std::vector<int> *particles);

/*! \brief Count the rotatable bonds of a compound
 * Shells and virtual sites are left out.
 * \param[in] topology The topology of the compound
 * \return The number of rotatable bonds
 */
int numberOfRotatableBonds(const Topology *topology);

/*! \brief Empirical entropy of the conformations of a flexible compound
 *
 * With three conformations for each rotatable bond of which not all are
 * within reach, ln(3) per bond is approximated by one, which makes the
 * entropy the gas constant times the number of rotatable bonds, Eqn. 3 of
 * Ghahremanpour et al., J. Chem. Phys. 145 (2016) 114305.
 *
 * \param[in] nRotatableBonds The number of rotatable bonds
 * \return The entropy in J/mol K
 */
double conformationalEntropy(int nRotatableBonds);

} // namespace alexandria

#endif
