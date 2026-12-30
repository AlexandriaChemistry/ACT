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
 * Tests for the MolSelect and IMolSelect classes.
 * \author David van der Spoel <david.vanderspoel@icm.uu.se>
 */

#include "actpre.h"

#include <fstream>
#include <gtest/gtest.h>
#include <string>
#include <vector>

#include "act/alexandria/molselect.h"
#include "act/basics/dataset.h"
#include "testutils/testfilemanager.h"


namespace alexandria
{

namespace
{

// ---- IMolSelect tests ----

TEST(MolSelectTest, IMolSelectConstructorAndGetters)
{
    const IMolSelect ims("water", iMolSelect::Train, 5);
    EXPECT_EQ(ims.iupac(), "water");
    EXPECT_EQ(ims.status(), iMolSelect::Train);
    EXPECT_EQ(ims.index(), 5);
}

TEST(MolSelectTest, IMolSelectIsNotDimer)
{
    const IMolSelect ims("ethanol", iMolSelect::Test, 0);
    EXPECT_FALSE(ims.isDimer());
}

TEST(MolSelectTest, IMolSelectIsDimer)
{
    // Dimers use '#' separator in IUPAC name
    const IMolSelect ims("water#methanol", iMolSelect::Train, 1);
    EXPECT_TRUE(ims.isDimer());
}

// ---- MolSelect tests ----

TEST(MolSelectTest, MolSelectEmpty)
{
    const MolSelect ms;
    EXPECT_EQ(ms.nMol(), 0u);
    EXPECT_EQ(ms.countDimers(), 0u);
}

TEST(MolSelectTest, MolSelectAddAndRetrieve)
{
    MolSelect ms;
    ms.addOne("water", 0, iMolSelect::Train);
    ms.addOne("ethanol", 1, iMolSelect::Test);
    ms.addOne("methane", 2, iMolSelect::Ignore);

    EXPECT_EQ(ms.nMol(), 3u);
}

TEST(MolSelectTest, MolSelectStatusLookup)
{
    MolSelect ms;
    ms.addOne("water", 0, iMolSelect::Train);
    ms.addOne("ethanol", 1, iMolSelect::Test);

    iMolSelect status;
    EXPECT_TRUE(ms.status("water", &status));
    EXPECT_EQ(status, iMolSelect::Train);

    EXPECT_TRUE(ms.status("ethanol", &status));
    EXPECT_EQ(status, iMolSelect::Test);

    EXPECT_FALSE(ms.status("unknown", &status));
}

TEST(MolSelectTest, MolSelectIndexLookup)
{
    MolSelect ms;
    ms.addOne("water", 42, iMolSelect::Train);
    ms.addOne("methane", 7, iMolSelect::Test);

    int index;
    EXPECT_TRUE(ms.index("water", &index));
    EXPECT_EQ(index, 42);

    EXPECT_TRUE(ms.index("methane", &index));
    EXPECT_EQ(index, 7);

    EXPECT_FALSE(ms.index("unknown_mol", &index));
}

TEST(MolSelectTest, MolSelectCount)
{
    MolSelect ms;
    ms.addOne("water", 0, iMolSelect::Train);
    ms.addOne("ethanol", 1, iMolSelect::Train);
    ms.addOne("methane", 2, iMolSelect::Test);
    ms.addOne("benzene", 3, iMolSelect::Ignore);

    EXPECT_EQ(ms.count(iMolSelect::Train), 2);
    EXPECT_EQ(ms.count(iMolSelect::Test), 1);
    EXPECT_EQ(ms.count(iMolSelect::Ignore), 1);
}

TEST(MolSelectTest, MolSelectCountDimers)
{
    MolSelect ms;
    ms.addOne("water", 0, iMolSelect::Train);
    ms.addOne("water#methanol", 1, iMolSelect::Train);
    ms.addOne("ethanol#acetone", 2, iMolSelect::Test);
    ms.addOne("methane", 3, iMolSelect::Test);

    EXPECT_EQ(ms.countDimers(), 2u);
}

TEST(MolSelectTest, MolSelectDimerReverseLookup)
{
    MolSelect ms;
    ms.addOne("water#methanol", 0, iMolSelect::Train);

    // findIupac should find the dimer with reversed order too
    iMolSelect status;
    EXPECT_TRUE(ms.status("water#methanol", &status));
    EXPECT_EQ(status, iMolSelect::Train);

    // Try reversed order
    EXPECT_TRUE(ms.status("methanol#water", &status));
    EXPECT_EQ(status, iMolSelect::Train);
}

TEST(MolSelectTest, MolSelectImolSelectVector)
{
    MolSelect ms;
    ms.addOne("water", 0, iMolSelect::Train);
    ms.addOne("ethanol", 1, iMolSelect::Test);

    const auto &vec = ms.imolSelect();
    ASSERT_EQ(vec.size(), 2u);
    EXPECT_EQ(vec[0].iupac(), "water");
    EXPECT_EQ(vec[1].iupac(), "ethanol");
}

// ---- Weights, the optional third field of a line of a selection file (issue 1569) ----

/*! \brief Read a selection
 * \param[in] fileManager For the temporary file
 * \param[in] text        The content of the selection file
 * \return the selection
 */
static MolSelect readSelection(gmx::test::TestFileManager *fileManager, const std::string &text)
{
    const auto selFile = fileManager->getTemporaryFilePath("selection.dat");
    {
        std::ofstream sel(selFile);
        sel << text;
    }
    MolSelect ms;
    ms.read(selFile.c_str());
    return ms;
}

TEST(MolSelectTest, WeightIsOneByDefault)
{
    const IMolSelect ims("water", iMolSelect::Train, 5);
    EXPECT_EQ(1.0, ims.weight());
    MolSelect ms;
    ms.addOne("water", 0, iMolSelect::Train);
    ms.addOne("ethanol", 1, iMolSelect::Test, 2.5);
    double weight = 0;
    EXPECT_TRUE(ms.weight("water", &weight));
    EXPECT_EQ(1.0, weight);
    EXPECT_TRUE(ms.weight("ethanol", &weight));
    EXPECT_EQ(2.5, weight);
    EXPECT_FALSE(ms.weight("methane", &weight));
    EXPECT_EQ(0, ms.countWeighted(iMolSelect::Train));
    EXPECT_EQ(1, ms.countWeighted(iMolSelect::Test));
}

TEST(MolSelectTest, ReadWithoutWeights)
{
    gmx::test::TestFileManager fileManager;
    const auto ms = readSelection(&fileManager, "water#ethanol|Test\nwater#water|Train\nethanol|Ignore\n");
    ASSERT_EQ(3U, ms.nMol());
    EXPECT_EQ(1, ms.count(iMolSelect::Train));
    EXPECT_EQ(1, ms.count(iMolSelect::Test));
    EXPECT_EQ(1, ms.count(iMolSelect::Ignore));
    for (const auto &ims : ms.imolSelect())
    {
        EXPECT_EQ(1.0, ims.weight()) << ims.iupac();
    }
    EXPECT_EQ(0, ms.countWeighted(iMolSelect::Train));
}

TEST(MolSelectTest, ReadWeights)
{
    gmx::test::TestFileManager fileManager;
    // Also numbers with an exponent and with white space around them
    const auto ms = readSelection(&fileManager,
                                  "water_lg#water_lg|Train|50\n"
                                  "water#ethanol|Train\n"
                                  "ethanol#ethanol|Test| 2.5e-1 \n"
                                  "methanol|Train|1\n"
                                  "methane|Train|1.0\n");
    ASSERT_EQ(5U, ms.nMol());
    const auto &sel = ms.imolSelect();
    EXPECT_EQ(50.0, sel[0].weight());
    EXPECT_EQ(1.0, sel[1].weight());
    EXPECT_EQ(0.25, sel[2].weight());
    EXPECT_EQ(1.0, sel[3].weight());
    EXPECT_EQ(1.0, sel[4].weight());
    for (size_t i = 0; i < sel.size(); i++)
    {
        EXPECT_EQ(static_cast<int>(i), sel[i].index());
        EXPECT_EQ(i == 2 ? iMolSelect::Test : iMolSelect::Train, sel[i].status());
    }
    EXPECT_EQ(1, ms.countWeighted(iMolSelect::Train));
    EXPECT_EQ(1, ms.countWeighted(iMolSelect::Test));
    // The monomers of a dimer in the other order
    double weight = 0;
    EXPECT_TRUE(ms.weight("ethanol#water", &weight));
    EXPECT_EQ(1.0, weight);
    EXPECT_TRUE(ms.weight("water_lg#water_lg", &weight));
    EXPECT_EQ(50.0, weight);
}

// A compound with weight zero is not used, a message says so
TEST(MolSelectTest, ReadZeroWeightIsIgnored)
{
    gmx::test::TestFileManager fileManager;
    const auto ms = readSelection(&fileManager, "water|Train|0\nethanol|Test|0.0\nmethanol|Train|2\nmethane|Ignore|0\n");
    ASSERT_EQ(4U, ms.nMol());
    EXPECT_EQ(1, ms.count(iMolSelect::Train));
    EXPECT_EQ(0, ms.count(iMolSelect::Test));
    EXPECT_EQ(3, ms.count(iMolSelect::Ignore));
    iMolSelect status;
    EXPECT_TRUE(ms.status("water", &status));
    EXPECT_EQ(iMolSelect::Ignore, status);
    EXPECT_TRUE(ms.status("methanol", &status));
    EXPECT_EQ(iMolSelect::Train, status);
}

// A compound with a weight that is not a number, not finite or negative
// is ignored, with a warning
TEST(MolSelectTest, ReadWrongWeightIsIgnored)
{
    gmx::test::TestFileManager fileManager;
    for (const std::string weight : { "-1", "-0.5", "abc", "2x", "1,5", "nan", "inf", " ", "1 2", "0x10" })
    {
        SCOPED_TRACE("'" + weight + "'");
        testing::internal::CaptureStderr();
        const auto ms       = readSelection(&fileManager, "water|Train\nethanol|Train|" + weight + "\nmethanol|Test|" + weight +
                                            "\nmethane|Train|2\n");
        const auto messages = testing::internal::GetCapturedStderr();
        ASSERT_EQ(4U, ms.nMol());
        EXPECT_EQ(2, ms.count(iMolSelect::Train));
        EXPECT_EQ(0, ms.count(iMolSelect::Test));
        EXPECT_EQ(2, ms.count(iMolSelect::Ignore));
        EXPECT_EQ(1, ms.countWeighted(iMolSelect::Train));
        iMolSelect status;
        EXPECT_TRUE(ms.status("ethanol", &status));
        EXPECT_EQ(iMolSelect::Ignore, status);
        EXPECT_TRUE(ms.status("methanol", &status));
        EXPECT_EQ(iMolSelect::Ignore, status);
        EXPECT_TRUE(ms.status("methane", &status));
        EXPECT_EQ(iMolSelect::Train, status);
        // Which compounds, and why
        EXPECT_EQ(std::vector<std::string>({ "ethanol", "methanol" }), ms.wrongWeights());
        EXPECT_NE(std::string::npos, messages.find("Warning: the weight '" + weight + "' of ethanol")) << messages;
        EXPECT_NE(std::string::npos, messages.find("ignored instead of used for Train")) << messages;
        EXPECT_NE(std::string::npos, messages.find("ignored instead of used for Test")) << messages;
    }
    // Nothing of the kind with weights that can be used
    EXPECT_TRUE(readSelection(&fileManager, "water|Train|0\nethanol|Train|2\n").wrongWeights().empty());
    // More fields than three is not a line of a selection, as before
    const auto ms = readSelection(&fileManager, "water|Train\nethanol|Train|2|3\n");
    EXPECT_EQ(1U, ms.nMol());
}

} // namespace

} // namespace alexandria
