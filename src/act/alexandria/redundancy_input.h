/*
 * This source file is part of the Alexandria program.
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
 * The description of a training set that the analysis of parameter
 * redundancy needs, made from the compounds and their topologies.
 * \author David van der Spoel <david.vanderspoel@icm.uu.se>
 */

#ifndef ACT_REDUNDANCY_INPUT_H
#define ACT_REDUNDANCY_INPUT_H

#include <set>
#include <string>
#include <vector>

#include "act/forcefield/parameter_redundancy.h"

namespace alexandria
{

class ACTMol;
class ForceField;

/*! \brief Collect the fragments and the energy constants of compounds
 * Fragments and compounds that are the same as one that was added before
 * are added once, since they give the same rows.
 */
class RedundancyCollector
{
public:
    /*! \brief Add a compound
     * \param[in] pd             The force field
     * \param[in] mol            The compound, with its topology
     * \param[in] absoluteEnergy Whether its absolute energy is trained
     */
    void add(const ForceField &pd, const ACTMol &mol, bool absoluteEnergy);

    //! \return the different fragments
    const std::vector<RedundancyFragment> &fragments() const { return fragments_; }

    //! \return the different compounds
    const std::vector<RedundancyCompound> &compounds() const { return compounds_; }

    //! \return the number of compounds that were added
    size_t ncompounds() const { return ncompounds_; }

    //! \return the number of compounds whose absolute energy is trained
    size_t nabsolute() const { return nabsolute_; }

private:
    //! The fragments
    std::vector<RedundancyFragment> fragments_;
    //! The compounds
    std::vector<RedundancyCompound> compounds_;
    //! Descriptions of the fragments that are there
    std::set<std::string>           fragmentKeys_;
    //! Descriptions of the compounds that are there
    std::set<std::string>           compoundKeys_;
    //! The number of compounds that were added
    size_t                          ncompounds_ = 0;
    //! The number of those whose absolute energy is trained
    size_t                          nabsolute_  = 0;
};

/*! \brief The fragments of a compound as the ACM algorithms see them
 * The atoms are those whose charge is generated, see QgenAcm. The bonds
 * with their bond charge corrections are there for SQE only. A bond
 * without a correction in the force field is left out.
 * \param[in] pd  The force field
 * \param[in] mol The compound
 * \return one for each fragment
 */
std::vector<RedundancyFragment> redundancyFragments(const ForceField &pd, const ACTMol &mol);

/*! \brief The energy constants of a compound
 * \param[in] pd             The force field
 * \param[in] mol            The compound
 * \param[in] absoluteEnergy Whether its absolute energy is trained
 * \return the sum of the coefficients of each constant
 */
RedundancyCompound redundancyCompound(const ForceField &pd, const ACTMol &mol, bool absoluteEnergy);

} // namespace alexandria

#endif
