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
 * Whole bond orders and formal charges from the bonds of a molecule.
 * \author David van der Spoel <david.vanderspoel@icm.uu.se>
 */

#ifndef ACT_IMPORT_BOND_ORDERS_H
#define ACT_IMPORT_BOND_ORDERS_H

#include <cstddef>
#include <vector>

namespace alexandria
{

//! A bond and the whole orders it may have
struct BondOrderRange
{
    //! The first atom
    int ai   = 0;
    //! The second atom
    int aj   = 0;
    //! The smallest order
    int low  = 1;
    //! The largest order
    int high = 1;
};

//! The result of wholeOrders
struct WholeOrders
{
    //! Whether every atom got a valence that its element can have
    bool             ok          = false;
    //! The order of each bond, in the order of the bonds given
    std::vector<int> orders;
    //! The formal charge of each atom
    std::vector<int> charges;
    //! The sum of the formal charges
    int              totalCharge = 0;
    //! Atoms that get no valence of their element with any order of their
    //! bonds, e.g. a carbon that lacks a hydrogen
    std::vector<int> impossible;
};

/*! \brief The charges that an atom without bonds can have, when RDKit gets them wrong
 * RDKit gives an atom the formal charge that fills its octet. That is
 * right for a halide, but for an atom without bonds it is minus six for
 * helium, minus seven for an alkali metal, minus six for an alkaline
 * earth metal and minus five for aluminium. The transition metals from
 * vanadium to zinc are ions as well. Most of them have more than one charge.
 * \param[in] atomicNumber The element
 * \return Zero for helium, one for the alkali metals, two for the alkaline
 *         earth metals, three for aluminium, and the common charges of
 *         vanadium (3, 2, 4, 5), chromium (3, 2, 6), manganese (2, 3, 4, 7),
 *         iron (2, 3), cobalt (2, 3), nickel (2), copper (2, 1) and zinc (2),
 *         the most common one first. Empty for other elements.
 */
const std::vector<int> &loneAtomCharges(int atomicNumber);

/*! \brief The charge of an atom without bonds that RDKit gets wrong
 * \param[in]  atomicNumber The element
 * \param[out] charge       The first charge of loneAtomCharges
 * \return whether it is one of the elements of loneAtomCharges
 */
bool loneAtomCharge(int  atomicNumber,
                    int *charge);

/*! \brief Give metal ions charges that add up to a total
 * Each ion keeps its charge if that is one of loneAtomCharges and the
 * other ions can make up the total, and gets the first charge of
 * loneAtomCharges for which they can otherwise. The ions are done in
 * the order given: of two iron ions with charge two and a total of
 * five, the second one gets charge three.
 * \param[in]    atomicNumbers The elements of the ions
 * \param[in]    total         The sum of their charges
 * \param[inout] charges       The charge of each ion
 * \return whether there are such charges. The charges are not changed otherwise.
 */
bool distributeIonCharges(const std::vector<int> &atomicNumbers,
                          int                     total,
                          std::vector<int>       *charges);

/*! \brief The formal charge of an atom with a valence
 * The usual valences of the main group elements: carbon has four bonds,
 * nitrogen three without and four or two with a charge, oxygen two, one
 * or three, sulfur with three or more neighbours also four or six and
 * phosphorus with four or more five. Arsenic is as phosphorus and
 * selenium as sulfur. A halogen, a noble gas or a metal of loneAtomCharge
 * without bonds is an ion, a metal with the first charge of loneAtomCharges.
 * \param[in]  atomicNumber The element
 * \param[in]  degree       The number of bonds
 * \param[in]  valence      The sum of their orders
 * \param[out] charge       The formal charge
 * \return whether the element can have this valence
 */
bool formalCharge(int  atomicNumber,
                  int  degree,
                  int  valence,
                  int *charge);

/*! \brief Whole bond orders and formal charges for a molecule
 *
 * Each bond gets an order between its smallest and largest one such
 * that every atom has a valence of formalCharge. Among those, the one with
 * the fewest charges, and then the most bonds above their smallest order,
 * is chosen. The bonds that can change form groups that are solved one at a
 * time: an aromatic ring, a carboxylate, a peptide bond. This is fast also
 * for a protein, where RDKit::determineBondOrders, which tries the
 * charges of the whole molecule, does not finish. The total charge is not
 * imposed: the caller compares it.
 * \param[in] atomicNumbers The elements of the atoms
 * \param[in] bonds         The bonds and their possible orders
 * \param[in] maxNodes      The largest number of steps of the search in a group
 * \return the orders and charges, ok false if no valence fits or the
 *         search took too many steps
 */
WholeOrders wholeOrders(const std::vector<int>            &atomicNumbers,
                        const std::vector<BondOrderRange> &bonds,
                        size_t                             maxNodes = 1000000);

} // namespace alexandria

#endif
