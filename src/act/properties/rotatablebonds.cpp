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
#include "actpre.h"

#include <cstddef>
#include <map>
#include <utility>
#include <vector>

#include "act/basics/act_particle.h"
#include "act/basics/interactiontype.h"
#include "act/topology/topology.h"
#include "gromacs/math/units.h"
#include "rotatablebonds.h"

namespace alexandria
{

namespace
{

//! What is needed of the bonds of the compound to tell which ones rotate
class BondGraph
{
private:
    //! A neighbor of an atom and the order of the bond to it
    struct Neighbor
    {
        //! Index of the atom
        int    atom;
        //! Order of the bond
        double order;
    };
    //! The atomic numbers
    const std::vector<int>            &atomicNumbers_;
    //! The neighbors of each atom
    std::vector<std::vector<Neighbor>> neighbors_;

    //! \return whether the bond order is that of a single bond
    static bool single(double order) { return order > 0.75 && order < 1.25; }

    //! \return whether the bond order is that of a double bond
    static bool twofold(double order) { return order > 1.75 && order < 2.5; }

    //! \return whether the bond order is that of a triple bond
    static bool triple(double order) { return order >= 2.5; }

    //! \return whether the atom is a hydrogen
    bool hydrogen(int atom) const { return atomicNumbers_[atom] == 1; }

    //! \return the number of hydrogens on the atom
    int hydrogens(int atom) const
    {
        int n = 0;
        for(const auto &nb : neighbors_[atom])
        {
            n += hydrogen(nb.atom) ? 1 : 0;
        }
        return n;
    }

    //! \return the number of neighbors of the atom that are not hydrogens
    int heavyDegree(int atom) const
    {
        return static_cast<int>(neighbors_[atom].size()) - hydrogens(atom);
    }

    //! \return whether the atom is linear, such as the carbon of a nitrile
    bool linear(int atom) const
    {
        if (neighbors_[atom].size() > 2)
        {
            return false;
        }
        int ndouble = 0;
        for(const auto &nb : neighbors_[atom])
        {
            if (triple(nb.order))
            {
                return true;
            }
            ndouble += twofold(nb.order) ? 1 : 0;
        }
        return ndouble == 2;
    }

    //! \return whether the atom has a double or an aromatic bond
    bool planar(int atom) const
    {
        for(const auto &nb : neighbors_[atom])
        {
            if (nb.order > 1.25 && nb.order < 2.5)
            {
                return true;
            }
        }
        return false;
    }

    //! \return whether there is a path from ai to aj that does not use their bond
    bool inRing(int ai, int aj) const
    {
        std::vector<bool> seen(neighbors_.size(), false);
        std::vector<int>  todo = { ai };
        seen[ai] = true;
        while (!todo.empty())
        {
            const int atom = todo.back();
            todo.pop_back();
            for(const auto &nb : neighbors_[atom])
            {
                if (atom == ai && nb.atom == aj)
                {
                    continue;
                }
                if (nb.atom == aj)
                {
                    return true;
                }
                if (!seen[nb.atom])
                {
                    seen[nb.atom] = true;
                    todo.push_back(nb.atom);
                }
            }
        }
        return false;
    }

    //! \return whether this is the bond of the carbon to the nitrogen of an amide
    bool amide(int ai, int aj) const
    {
        for(const auto &cn : { std::make_pair(ai, aj), std::make_pair(aj, ai) })
        {
            if (atomicNumbers_[cn.first] != 6 || atomicNumbers_[cn.second] != 7)
            {
                continue;
            }
            for(const auto &nb : neighbors_[cn.first])
            {
                const int z = atomicNumbers_[nb.atom];
                if (twofold(nb.order) && (z == 8 || z == 16))
                {
                    return true;
                }
            }
        }
        return false;
    }

    /*! \brief Whether the atom with its other neighbors is a symmetric top
     * \param[in] atom  The atom
     * \param[in] other The atom at the other side of the bond
     * \return whether a rotation around the bond turns the group into itself
     */
    bool symmetricTop(int atom, int other) const
    {
        int nrest   = 0;
        int element = 0;
        int nh      = 0;
        for(const auto &nb : neighbors_[atom])
        {
            if (nb.atom == other)
            {
                continue;
            }
            // An end group: a hydrogen, or an atom with hydrogens only
            if (!hydrogen(nb.atom) && heavyDegree(nb.atom) != 1)
            {
                return false;
            }
            const int myh = hydrogens(nb.atom);
            if (nrest > 0 && (atomicNumbers_[nb.atom] != element || myh != nh))
            {
                return false;
            }
            element = atomicNumbers_[nb.atom];
            nh      = myh;
            nrest  += 1;
        }
        return nrest >= 3 || (nrest == 2 && planar(atom));
    }

public:
    /*! \brief Constructor
     * \param[in] atomicNumbers The atomic number of each atom
     * \param[in] bonds         The bonds
     */
    BondGraph(const std::vector<int>          &atomicNumbers,
              const std::vector<ChemicalBond> &bonds) : atomicNumbers_(atomicNumbers)
    {
        neighbors_.resize(atomicNumbers.size());
        const int natom = static_cast<int>(atomicNumbers.size());
        for(const auto &b : bonds)
        {
            if (b.ai >= 0 && b.ai < natom && b.aj >= 0 && b.aj < natom && b.ai != b.aj)
            {
                neighbors_[b.ai].push_back({ b.aj, b.order });
                neighbors_[b.aj].push_back({ b.ai, b.order });
            }
        }
    }

    /*! \brief Whether rotation around a bond gives another conformation
     * \param[in] bond   The bond
     * \param[in] search Whether this is for a search for conformations,
     *                   see conformationBonds, instead of the count
     * \return true if it does
     */
    bool rotatable(const ChemicalBond &bond, bool search = false) const
    {
        const int natom = static_cast<int>(atomicNumbers_.size());
        if (bond.ai < 0 || bond.ai >= natom || bond.aj < 0 || bond.aj >= natom || bond.ai == bond.aj)
        {
            return false;
        }
        if (!single(bond.order) || hydrogen(bond.ai) || hydrogen(bond.aj))
        {
            return false;
        }
        for(const auto &ab : { std::make_pair(bond.ai, bond.aj), std::make_pair(bond.aj, bond.ai) })
        {
            // In a search the hydrogen of a hydroxyl or an amine counts
            const int degree = search ? static_cast<int>(neighbors_[ab.first].size()) : heavyDegree(ab.first);
            if (degree < 2 || linear(ab.first) || symmetricTop(ab.first, ab.second))
            {
                return false;
            }
        }
        return (search || !amide(bond.ai, bond.aj)) && !inRing(bond.ai, bond.aj);
    }
};

} // namespace

int numberOfRotatableBonds(const std::vector<int>          &atomicNumbers,
                           const std::vector<ChemicalBond> &bonds)
{
    const BondGraph graph(atomicNumbers, bonds);
    int             nrot = 0;
    for(const auto &b : bonds)
    {
        nrot += graph.rotatable(b) ? 1 : 0;
    }
    return nrot;
}

std::vector<ChemicalBond> conformationBonds(const std::vector<int>          &atomicNumbers,
                                            const std::vector<ChemicalBond> &bonds)
{
    const BondGraph           graph(atomicNumbers, bonds);
    std::vector<ChemicalBond> rotate;
    for(const auto &b : bonds)
    {
        if (graph.rotatable(b, true))
        {
            rotate.push_back(b);
        }
    }
    return rotate;
}

std::vector<ChemicalBond> chemicalBonds(const Topology   *topology,
                                        std::vector<int> *atomicNumbers,
                                        std::vector<int> *particles)
{
    std::vector<ChemicalBond> bonds;
    atomicNumbers->clear();
    if (particles)
    {
        particles->clear();
    }
    if (nullptr == topology)
    {
        return bonds;
    }
    // Only the atoms, numbered without the shells and virtual sites
    const auto        &atoms = topology->atoms();
    std::map<int, int> renumber;
    for(size_t i = 0; i < atoms.size(); i++)
    {
        if (atoms[i].pType() == ActParticle::Atom)
        {
            renumber[static_cast<int>(i)] = static_cast<int>(atomicNumbers->size());
            atomicNumbers->push_back(atoms[i].atomicNumber());
            if (particles)
            {
                particles->push_back(static_cast<int>(i));
            }
        }
    }
    if (!topology->hasEntry(InteractionType::BONDS))
    {
        return bonds;
    }
    for(const auto &b : topology->entry(InteractionType::BONDS))
    {
        const auto ai = renumber.find(b->atomIndex(0));
        const auto aj = renumber.find(b->atomIndex(1));
        if (renumber.end() != ai && renumber.end() != aj)
        {
            // Without a bond order it is a single bond
            const double order = b->bondOrders().empty() ? 1.0 : b->bondOrder();
            bonds.push_back({ ai->second, aj->second, order });
        }
    }
    return bonds;
}

int numberOfRotatableBonds(const Topology *topology)
{
    std::vector<int> atomicNumbers;
    const auto       bonds = chemicalBonds(topology, &atomicNumbers, nullptr);
    return numberOfRotatableBonds(atomicNumbers, bonds);
}

double conformationalEntropy(int nRotatableBonds)
{
    return nRotatableBonds > 0 ? RGAS*nRotatableBonds : 0.0;
}

} // namespace alexandria
