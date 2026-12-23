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
#include "actpre.h"

#include <algorithm>
#include <cstdlib>
#include <deque>
#include <map>
#include <set>
#include <vector>

#include "bond_orders.h"

namespace alexandria
{

const std::vector<int> &loneAtomCharges(int atomicNumber)
{
    static const std::vector<int> none;
    static const std::map<int, std::vector<int>> charges = {
        // Helium
        { 2, { 0 } },
        // Alkali metals
        { 3, { 1 } }, { 11, { 1 } }, { 19, { 1 } }, { 37, { 1 } }, { 55, { 1 } }, { 87, { 1 } },
        // Alkaline earth metals
        { 4, { 2 } }, { 12, { 2 } }, { 20, { 2 } }, { 38, { 2 } }, { 56, { 2 } }, { 88, { 2 } },
        // Aluminium
        { 13, { 3 } },
        // Vanadium to zinc, the most common charge first
        { 23, { 3, 2, 4, 5 } }, { 24, { 3, 2, 6 } }, { 25, { 2, 3, 4, 7 } }, { 26, { 2, 3 } },
        { 27, { 2, 3 } }, { 28, { 2 } }, { 29, { 2, 1 } }, { 30, { 2 } }
    };
    const auto ptr = charges.find(atomicNumber);
    return ptr == charges.end() ? none : ptr->second;
}

bool loneAtomCharge(int  atomicNumber,
                    int *charge)
{
    const auto &charges = loneAtomCharges(atomicNumber);
    if (charges.empty())
    {
        return false;
    }
    *charge = charges[0];
    return true;
}

bool distributeIonCharges(const std::vector<int> &atomicNumbers,
                          int                     total,
                          std::vector<int>       *charges)
{
    const size_t nions = atomicNumbers.size();
    if (charges->size() != nions)
    {
        return false;
    }
    // The charges that each ion can have, the one it has first
    std::vector<std::vector<int>> choices;
    for (size_t i = 0; i < nions; i++)
    {
        const auto &possible = loneAtomCharges(atomicNumbers[i]);
        if (possible.empty())
        {
            return false;
        }
        std::vector<int> mine;
        if (std::find(possible.begin(), possible.end(), (*charges)[i]) != possible.end())
        {
            mine.push_back((*charges)[i]);
        }
        for (const int q : possible)
        {
            if (std::find(mine.begin(), mine.end(), q) == mine.end())
            {
                mine.push_back(q);
            }
        }
        choices.push_back(mine);
    }
    // The sums that the ions from i on can have
    std::vector<std::set<int>> sums(nions + 1);
    sums[nions].insert(0);
    for (size_t i = nions; i > 0; i--)
    {
        for (const int q : choices[i-1])
        {
            for (const int sum : sums[i])
            {
                sums[i-1].insert(q + sum);
            }
        }
    }
    if (sums[0].count(total) == 0)
    {
        return false;
    }
    // The first charge of each ion that the ions after it can complete
    int rest = total;
    for (size_t i = 0; i < nions; i++)
    {
        for (const int q : choices[i])
        {
            if (sums[i+1].count(rest - q) > 0)
            {
                (*charges)[i] = q;
                rest         -= q;
                break;
            }
        }
    }
    return true;
}

//! Whether an element is a halogen
static bool isHalogen(int atomicNumber)
{
    return atomicNumber == 9 || atomicNumber == 17 || atomicNumber == 35 || atomicNumber == 53;
}

//! Whether an element is a noble gas
static bool isNobleGas(int atomicNumber)
{
    return atomicNumber == 2 || atomicNumber == 10 || atomicNumber == 18 ||
        atomicNumber == 36 || atomicNumber == 54 || atomicNumber == 86;
}

bool formalCharge(int  atomicNumber,
                  int  degree,
                  int  valence,
                  int *charge)
{
    if (degree == 0 && valence == 0)
    {
        if (loneAtomCharge(atomicNumber, charge))
        {
            return true;
        }
        if (isHalogen(atomicNumber) || isNobleGas(atomicNumber))
        {
            *charge = isHalogen(atomicNumber) ? -1 : 0;
            return true;
        }
        return false;
    }
    // The valences of each element and the charge that goes with them
    switch (atomicNumber)
    {
    case 1:
        *charge = 0;
        return valence == 1;
    case 5:
        *charge = 3 - valence;
        return valence == 3 || valence == 4;
    case 6:
    case 14:
        *charge = 0;
        return valence == 4;
    case 7:
        *charge = valence - 3;
        return valence >= 2 && valence <= 4;
    case 8:
        *charge = valence - 2;
        return valence >= 1 && valence <= 3;
    case 9:
    case 17:
    case 35:
    case 53:
        *charge = 0;
        return valence == 1;
    case 15:
    case 33:
        if (degree >= 4 && valence == 5)
        {
            *charge = 0;
            return true;
        }
        // Phosphonium or arsonium with four single bonds
        *charge = valence - 3;
        return valence == 2 || valence == 3 || (valence == 4 && degree >= 4);
    case 16:
    case 34:
        // Sulfoxides, sulfones and sulfates, and those of selenium
        if ((degree >= 3 && valence == 4) || (degree >= 4 && valence == 6))
        {
            *charge = 0;
            return true;
        }
        *charge = valence - 2;
        return valence >= 1 && valence <= 3;
    default:
        return false;
    }
}

/*! \brief The largest valence an atom can have
 * \param[in] atomicNumber The element
 * \param[in] degree       The number of bonds
 * \return the valence, or -1 if there is none
 */
static int maxValence(int atomicNumber, int degree)
{
    for (int valence = 7; valence >= degree; valence--)
    {
        int charge = 0;
        if (formalCharge(atomicNumber, degree, valence, &charge))
        {
            return valence;
        }
    }
    return -1;
}

namespace
{

//! The search for the orders of one group of bonds that can change
class GroupSearch
{
public:
    /*! \brief Constructor
     * \param[in] atomicNumbers The elements
     * \param[in] degree        The number of bonds of each atom
     * \param[in] base          The valence of each atom with the smallest orders
     * \param[in] range         How much each bond can go up
     * \param[in] bonds         The bonds
     * \param[in] atoms         The atoms of the group
     * \param[in] groupBonds    The bonds of the group, each atom of which has
     *                          its bonds close together in the list
     * \param[in] maxNodes      The largest number of steps
     */
    GroupSearch(const std::vector<int>            &atomicNumbers,
                const std::vector<int>            &degree,
                const std::vector<int>            &base,
                const std::vector<int>            &range,
                const std::vector<BondOrderRange> &bonds,
                const std::vector<int>            &atoms,
                const std::vector<int>            &groupBonds,
                size_t                             maxNodes)
        : z_(atomicNumbers), degree_(degree), base_(base), range_(range), bonds_(bonds),
          groupBonds_(groupBonds), maxNodes_(maxNodes),
          extra_(atomicNumbers.size(), 0), pending_(atomicNumbers.size(), 0),
          left_(atomicNumbers.size(), 0), raise_(groupBonds.size(), 0)
    {
        for (const int b : groupBonds_)
        {
            for (const int a : { bonds_[b].ai, bonds_[b].aj })
            {
                pending_[a] += 1;
                left_[a]    += range_[b];
            }
            rangeLeft_ += range_[b];
        }
        // No more bonds can go up than half of the room of the atoms
        int room = 0;
        for (const int a : atoms)
        {
            room += std::min(left_[a], maxValence(z_[a], degree_[a]) - base_[a]);
        }
        maxRaised_ = std::min(rangeLeft_, room/2);
    }

    /*! \brief Run the search
     * \return whether orders were found
     */
    bool run()
    {
        search(0, 0, 0);
        return found_ && nodes_ <= maxNodes_;
    }

    //! \return how much each bond of the group goes up
    const std::vector<int> &best() const { return best_; }

private:
    //! Whether an atom can still get a valence of its element
    bool possible(int a) const
    {
        const int low = base_[a] + extra_[a];
        for (int valence = low; valence <= low + left_[a]; valence++)
        {
            int charge = 0;
            if (formalCharge(z_[a], degree_[a], valence, &charge))
            {
                return true;
            }
        }
        return false;
    }

    //! Whether the search can stop: nothing can be better than what it has
    bool done() const
    {
        return nodes_ > maxNodes_ || (found_ && bestCost_ == 0 && bestRaised_ == maxRaised_);
    }

    /*! \brief Give the bonds from number k on their orders
     * \param[in] k      The bond in the group
     * \param[in] cost   The number of charges of the atoms that are done
     * \param[in] raised How much the bonds before k went up
     */
    void search(size_t k, int cost, int raised)
    {
        nodes_ += 1;
        if (done())
        {
            return;
        }
        if (found_ && (cost > bestCost_ ||
                       (cost == bestCost_ && raised + rangeLeft_ <= bestRaised_)))
        {
            return;
        }
        if (k == groupBonds_.size())
        {
            found_      = true;
            best_       = raise_;
            bestCost_   = cost;
            bestRaised_ = raised;
            return;
        }
        const int b  = groupBonds_[k];
        const int ai = bonds_[b].ai;
        const int aj = bonds_[b].aj;
        rangeLeft_  -= range_[b];
        for (int up = range_[b]; up >= 0 && !done(); up--)
        {
            raise_[k]   = up;
            extra_[ai] += up;
            extra_[aj] += up;
            int addCost = 0;
            bool ok     = true;
            for (const int a : { ai, aj })
            {
                pending_[a] -= 1;
                left_[a]    -= range_[b];
                if (pending_[a] == 0)
                {
                    int charge = 0;
                    ok = ok && formalCharge(z_[a], degree_[a], base_[a] + extra_[a], &charge);
                    addCost += std::abs(charge);
                }
                else
                {
                    ok = ok && possible(a);
                }
            }
            if (ok)
            {
                search(k + 1, cost + addCost, raised + up);
            }
            for (const int a : { ai, aj })
            {
                pending_[a] += 1;
                left_[a]    += range_[b];
            }
            extra_[ai] -= up;
            extra_[aj] -= up;
        }
        raise_[k]   = 0;
        rangeLeft_ += range_[b];
    }

    //! The elements
    const std::vector<int>            &z_;
    //! The number of bonds of each atom
    const std::vector<int>            &degree_;
    //! The valence with the smallest orders
    const std::vector<int>            &base_;
    //! How much each bond can go up
    const std::vector<int>            &range_;
    //! The bonds
    const std::vector<BondOrderRange> &bonds_;
    //! The bonds of the group
    const std::vector<int>            &groupBonds_;
    //! The largest number of steps
    size_t                             maxNodes_;
    //! How much the valence of each atom went up
    std::vector<int>                   extra_;
    //! The number of bonds of each atom that have no order yet
    std::vector<int>                   pending_;
    //! How much the valence of each atom can still go up
    std::vector<int>                   left_;
    //! How much each bond of the group went up
    std::vector<int>                   raise_;
    //! The best so far
    std::vector<int>                   best_;
    //! Whether there is one
    bool                               found_      = false;
    //! Its number of charges
    int                                bestCost_   = 0;
    //! How much its bonds went up
    int                                bestRaised_ = 0;
    //! How much the bonds without order can go up
    int                                rangeLeft_  = 0;
    //! How much the bonds can go up at most
    int                                maxRaised_  = 0;
    //! The number of steps
    size_t                             nodes_      = 0;
};

} // namespace

WholeOrders wholeOrders(const std::vector<int>            &atomicNumbers,
                        const std::vector<BondOrderRange> &bonds,
                        size_t                             maxNodes)
{
    WholeOrders result;
    const int   natoms = static_cast<int>(atomicNumbers.size());
    std::vector<int> degree(natoms, 0), base(natoms, 0);
    for (const auto &bond : bonds)
    {
        if (bond.ai < 0 || bond.ai >= natoms || bond.aj < 0 || bond.aj >= natoms ||
            bond.ai == bond.aj || bond.low < 0 || bond.high < bond.low)
        {
            return result;
        }
        degree[bond.ai] += 1;
        degree[bond.aj] += 1;
        base[bond.ai]   += bond.low;
        base[bond.aj]   += bond.low;
        result.orders.push_back(bond.low);
    }
    // How much each atom and each bond can go up
    std::vector<int> room(natoms, 0);
    for (int a = 0; a < natoms; a++)
    {
        room[a] = std::max(0, maxValence(atomicNumbers[a], degree[a]) - base[a]);
    }
    std::vector<int>              range(bonds.size(), 0);
    std::vector<int>              reach(natoms, 0);
    std::vector<std::vector<int>> variable(natoms);
    for (size_t b = 0; b < bonds.size(); b++)
    {
        range[b] = std::min({ bonds[b].high - bonds[b].low, room[bonds[b].ai], room[bonds[b].aj] });
        if (range[b] > 0)
        {
            variable[bonds[b].ai].push_back(b);
            variable[bonds[b].aj].push_back(b);
            reach[bonds[b].ai] += range[b];
            reach[bonds[b].aj] += range[b];
        }
    }
    // Atoms that no order of their bonds helps
    for (int a = 0; a < natoms; a++)
    {
        bool possible = false;
        for (int valence = base[a]; valence <= base[a] + reach[a] && !possible; valence++)
        {
            int charge = 0;
            possible = formalCharge(atomicNumbers[a], degree[a], valence, &charge);
        }
        if (!possible)
        {
            result.impossible.push_back(a);
        }
    }
    if (!result.impossible.empty())
    {
        return result;
    }
    // The groups of bonds that can go up, found breadth first such that the
    // bonds of an atom come close together and it is soon done
    std::vector<bool> seenAtom(natoms, false), seenBond(bonds.size(), false);
    for (int start = 0; start < natoms; start++)
    {
        if (seenAtom[start] || variable[start].empty())
        {
            continue;
        }
        std::vector<int> atoms, groupBonds;
        std::deque<int>  queue = { start };
        seenAtom[start] = true;
        while (!queue.empty())
        {
            const int a = queue.front();
            queue.pop_front();
            atoms.push_back(a);
            for (const int b : variable[a])
            {
                if (!seenBond[b])
                {
                    seenBond[b] = true;
                    groupBonds.push_back(b);
                }
                const int other = bonds[b].ai == a ? bonds[b].aj : bonds[b].ai;
                if (!seenAtom[other])
                {
                    seenAtom[other] = true;
                    queue.push_back(other);
                }
            }
        }
        GroupSearch group(atomicNumbers, degree, base, range, bonds, atoms, groupBonds, maxNodes);
        if (!group.run())
        {
            return result;
        }
        for (size_t k = 0; k < groupBonds.size(); k++)
        {
            result.orders[groupBonds[k]] += group.best()[k];
        }
    }
    // The charges of all atoms
    std::vector<int> valence(natoms, 0);
    for (size_t b = 0; b < bonds.size(); b++)
    {
        valence[bonds[b].ai] += result.orders[b];
        valence[bonds[b].aj] += result.orders[b];
    }
    for (int a = 0; a < natoms; a++)
    {
        int charge = 0;
        if (!formalCharge(atomicNumbers[a], degree[a], valence[a], &charge))
        {
            return result;
        }
        result.charges.push_back(charge);
        result.totalCharge += charge;
    }
    result.ok = true;
    return result;
}

} // namespace alexandria
