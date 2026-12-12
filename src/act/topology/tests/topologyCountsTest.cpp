/*
 * This source file is part of the Alexandria Chemistry Toolkit.
 *
 * Copyright (C) 2024-2026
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
 * Tests of the numbers of angles and dihedrals of known compounds.
 * \author David van der Spoel <david.vanderspoel@icm.uu.se>
 */

#include "actpre.h"

#include <algorithm>
#include <cstddef>
#include <gtest/gtest.h>
#include <set>
#include <string>
#include <vector>

#include "act/basics/interactiontype.h"
#include "act/basics/msg_handler.h"
#include "act/forcefield/forcefield.h"
#include "act/import/import.h"
#include "act/molprop/molprop.h"
#include "act/testutils/forcefield_utils.h"
#include "act/topology/actmol.h"
#include "act/topology/topology.h"
#include "testutils/testfilemanager.h"

namespace alexandria
{

namespace
{

//! The numbers of interactions of a compound, counted by hand
struct TopologyCounts
{
    //! The structure in the molecules
    std::string fileName;
    //! The numbers of bonds, angles, linear angles, proper and improper dihedrals
    size_t      bonds, angles, linear, propers, impropers;
};

/*! \brief The number of interactions of a type in a topology
 * \param[in] top   The topology
 * \param[in] itype The interaction
 * \return the number, zero when there is none
 */
size_t countOf(const Topology *top, InteractionType itype)
{
    return top->hasEntry(itype) ? top->entry(itype).size() : 0;
}

/*! \brief Compare the interactions of a compound with the numbers counted by hand
 * No interaction may have the same atom twice, and none may be there twice.
 * \param[in] model The force field
 * \param[in] tc    The compound and its numbers
 */
void checkCounts(const std::string &model, const TopologyCounts &tc)
{
    SCOPED_TRACE(tc.fileName + " with " + model);
    ForceField *pd = getForceField(model);
    MsgHandler  msghandler;
    msghandler.setPrintLevel(ACTStatus::Warning);
    std::vector<MolProp> molprops;
    double qtot = 0;
    importFile(&msghandler, pd, gmx::test::TestFileManager::getInputFilePath("molecules/" + tc.fileName),
               &molprops, "minimum", JobType::OPT, false, &qtot, true);
    ASSERT_TRUE(msghandler.ok());
    ASSERT_FALSE(molprops.empty());
    ACTMol mol;
    mol.Merge(&molprops[0]);
    mol.GenerateTopology(&msghandler, pd, missingParameters::Generate);
    ASSERT_TRUE(msghandler.ok());
    const auto *top = mol.topology();
    EXPECT_EQ(tc.bonds,     countOf(top, InteractionType::BONDS));
    EXPECT_EQ(tc.angles,    countOf(top, InteractionType::ANGLES));
    EXPECT_EQ(tc.linear,    countOf(top, InteractionType::LINEAR_ANGLES));
    EXPECT_EQ(tc.propers,   countOf(top, InteractionType::PROPER_DIHEDRALS));
    EXPECT_EQ(tc.impropers, countOf(top, InteractionType::IMPROPER_DIHEDRALS));
    for (const auto itype : { InteractionType::BONDS, InteractionType::ANGLES,
                              InteractionType::LINEAR_ANGLES, InteractionType::PROPER_DIHEDRALS,
                              InteractionType::IMPROPER_DIHEDRALS })
    {
        if (!top->hasEntry(itype))
        {
            continue;
        }
        std::set<std::vector<int>> all;
        for (const auto &entry : top->entry(itype))
        {
            auto                indices = entry->atomIndices();
            const std::set<int> different(indices.begin(), indices.end());
            EXPECT_EQ(indices.size(), different.size()) << interactionTypeToString(itype)
                                                        << " with the same atom twice";
            // The central atom of an improper dihedral is the first one, the
            // other interactions are the same when read backwards.
            if (InteractionType::IMPROPER_DIHEDRALS == itype)
            {
                std::sort(indices.begin() + 1, indices.end());
            }
            else if (indices.back() < indices.front())
            {
                std::reverse(indices.begin(), indices.end());
            }
            all.insert(indices);
        }
        EXPECT_EQ(top->entry(itype).size(), all.size()) << interactionTypeToString(itype)
                                                        << " there twice";
    }
}

/* Test: The numbers of angles and dihedrals of compounds for which they
 * can be counted by hand. An atom with n neighbors has n(n-1)/2 angles.
 * A bond between atoms with n and m neighbors has (n-1)(m-1) proper
 * dihedrals, minus one for each three-membered ring it is part of, and
 * none if one of the two angles is linear. There is an improper dihedral
 * for each sp2 carbon or nitrogen with three neighbors in one plane.
 */
TEST(TopologyCountsTest, KnownCompounds)
{
    const std::vector<TopologyCounts> compounds = {
        // One angle and nothing else
        { "water.sdf",           2,  1, 0,  0, 0 },
        // Linear, no other interactions
        { "carbon-dioxide.sdf",  2,  0, 1,  0, 0 },
        // Two methyl groups with six angles each and three angles of the
        // carbonyl carbon. Six dihedrals for each carbon-carbon bond.
        { "acetone.sdf",         9, 15, 0, 12, 1 },
        // A methyl group and the linear C-C-N, around which is no dihedral
        { "acetonitrile.sdf",    5,  6, 1,  0, 0 },
        // C4H10O: six angles for each carbon and one for the oxygen,
        // nine dihedrals for each carbon-carbon bond and three for C-O
        { "1-butanol.pdb",      14, 25, 0, 30, 0 },
        // H2C=CH-C#CH: three angles for each sp2 carbon, both angles of the
        // triple bond are linear. Dihedrals around the double bond only.
        { "1-buten-3-yne.sdf",   7,  6, 2,  4, 2 },
        // HC=CH with a CH2 that closes the ring: 3 + 3 + 6 angles. The
        // double bond has 2 x 2 dihedrals, the two single bonds 2 x 3 each,
        // and each of the three loses the one that goes around the ring.
        { "cyclopropene.sdf",    7, 12, 0, 13, 2 },
        // C5H5N: three angles for each carbon and one for the nitrogen.
        // Four dihedrals for each of the four C-C bonds and two for each of
        // the two C-N bonds. The nitrogen has two neighbors, no improper.
        { "pyridine.sdf",       11, 16, 0, 20, 5 },
        // C4H4N2O2: all six ring atoms have three neighbors in the plane
        { "uracil.sdf",         12, 18, 0, 24, 6 }
    };
    for (const auto &tc : compounds)
    {
        checkCounts("ACS-g-dih", tc);
    }
}

} // namespace

} // namespace alexandria
