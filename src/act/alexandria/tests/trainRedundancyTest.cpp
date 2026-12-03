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
 * Tests of the redundancy of trained parameters in training (MolGen).
 */

#include "actpre.h"

#include <algorithm>
#include <gtest/gtest.h>
#include <string>
#include <vector>

#include "act/alexandria/molgen.h"
#include "act/alexandria/staticindividualinfo.h"
#include "act/forcefield/parameter_redundancy.h"
#include "act/testutils/ga_test_helper.h"
#include "testutils/cmdlinetest.h"

namespace alexandria
{

namespace
{

class TrainRedundancyTest : public gmx::test::CommandLineTestBase
{
};

//! \return the number of trained parameters whose name contains a text
size_t countTrained(const StaticIndividualInfo &sii, const std::string &name)
{
    return std::count_if(sii.paramNames().begin(), sii.paramNames().end(),
                         [&name](const std::string &p) { return p.find(name) != std::string::npos; });
}

// Test: Without a trained absolute energy the bond energies are not
// determined by anything and are left out of training, the force
// constants are trained
TEST_F(TrainRedundancyTest, BondEnergiesWithoutEpot)
{
    const GaTestHelper gth(1, { "kb", "bondenergy" }, { eRMS::MU });
    const auto &report = gth.molgen->redundancyReport();
    EXPECT_FALSE(report.undetermined.empty());
    for (const auto &k : report.undetermined)
    {
        EXPECT_EQ("bondenergy", k.name);
        EXPECT_TRUE(gth.molgen->redundant(k.itype, k.id, k.name));
    }
    EXPECT_EQ(0u, countTrained(*gth.sii, "bondenergy"));
    EXPECT_LT(0u, countTrained(*gth.sii, "kb"));
}

// Test: With the absolute energy trained, the bond energies are trained.
// With fewer compounds than bond types some are redundant, which is only
// reported by default.
TEST_F(TrainRedundancyTest, BondEnergiesWithEpot)
{
    const GaTestHelper gth(1, { "kb", "bondenergy" }, { eRMS::EPOT });
    const auto &report = gth.molgen->redundancyReport();
    EXPECT_TRUE(report.undetermined.empty());
    const auto nconst = report.nparameters.find(RedundancyKind::EnergyConstant);
    ASSERT_NE(report.nparameters.end(), nconst);
    EXPECT_EQ(nconst->second, countTrained(*gth.sii, "bondenergy"));
    for (const auto &d : report.directions)
    {
        EXPECT_EQ(RedundancyKind::EnergyConstant, d.kind);
        EXPECT_FALSE(gth.molgen->redundant(d.fixed.itype, d.fixed.id, d.fixed.name));
    }
}

} // namespace

} // namespace alexandria
