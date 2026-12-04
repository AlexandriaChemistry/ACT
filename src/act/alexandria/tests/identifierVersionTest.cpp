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
 * Tests of the versions of the parameters of each identifier, with which
 * only the topologies of molecules that have a changed parameter are filled
 * again in training.
 */

#include "actpre.h"

#include <gtest/gtest.h>
#include <set>
#include <string>
#include <vector>

#include "act/alexandria/staticindividualinfo.h"
#include "act/basics/interactiontype.h"
#include "act/basics/msg_handler.h"
#include "act/testutils/ga_test_helper.h"
#include "testutils/cmdlinetest.h"

namespace alexandria
{

namespace
{

class IdentifierVersionTest : public gmx::test::CommandLineTestBase
{
};

// Test: Changing the parameter of one bond type changes the version of its
// identifier and of the interaction type, not that of another bond type
TEST_F(IdentifierVersionTest, OneBondType)
{
    EXPECT_TRUE(StaticIndividualInfo::identifiedParameters(InteractionType::BONDS));
    EXPECT_TRUE(StaticIndividualInfo::identifiedParameters(InteractionType::PROPER_DIHEDRALS));
    EXPECT_FALSE(StaticIndividualInfo::identifiedParameters(InteractionType::VDW));
    EXPECT_FALSE(StaticIndividualInfo::identifiedParameters(InteractionType::POLARIZATION));

    const GaTestHelper gth(1, { "kb" }, { eRMS::EPOT });
    auto        *sii = gth.sii;
    const auto  &oi  = sii->optIndex();
    // Two different bond types
    std::vector<size_t> bonds;
    std::set<std::string> ids;
    for (size_t n = 0; n < oi.size() && bonds.size() < 2; n++)
    {
        if (oi[n].iType() == InteractionType::BONDS && ids.insert(oi[n].id().id()).second)
        {
            bonds.push_back(n);
        }
    }
    ASSERT_EQ(2u, bonds.size());
    const int i0 = sii->identifierIndex(InteractionType::BONDS, oi[bonds[0]].id());
    const int i1 = sii->identifierIndex(InteractionType::BONDS, oi[bonds[1]].id());
    ASSERT_GE(i0, 0);
    ASSERT_GE(i1, 0);
    EXPECT_NE(i0, i1);
    // Not trained
    EXPECT_EQ(-1, sii->identifierIndex(InteractionType::ANGLES, oi[bonds[0]].id()));

    MsgHandler msghandler;
    auto values = sii->defaultParam();
    ASSERT_EQ(oi.size(), values.size());
    const size_t type0 = sii->parameterVersion(InteractionType::BONDS);
    const size_t v0    = sii->identifierVersion(i0);
    const size_t v1    = sii->identifierVersion(i1);
    values[bonds[0]] *= 1.01;
    sii->updateForceField(&msghandler, { static_cast<int>(bonds[0]) }, values);
    EXPECT_LT(type0, sii->parameterVersion(InteractionType::BONDS));
    EXPECT_LT(v0, sii->identifierVersion(i0));
    EXPECT_EQ(v1, sii->identifierVersion(i1));
    EXPECT_EQ(sii->parameterVersion(InteractionType::BONDS), sii->identifierVersion(i0));
    // All parameters changed
    sii->updateForceField(&msghandler, {}, values);
    EXPECT_EQ(sii->parameterVersion(InteractionType::BONDS), sii->identifierVersion(i1));
}

} // namespace

} // namespace alexandria
