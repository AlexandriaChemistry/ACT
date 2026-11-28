/*
 * This source file is part of the Alexandria program.
 *
 * Copyright (C) 2024,2025-2026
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
 * Implements part of the alexandria program.
 * \author David van der Spoel <david.vanderspoel@icm.uu.se>
 */
#include <cstdlib>
#include <gtest/gtest.h>
#include <map>
#include <string>
#include <vector>

#include "../atomization_energy.h"
#include "act/basics/libraryfile.h"
#include "gromacs/utility/stringutil.h"
#include "gromacs/utility/textreader.h"
#include "testutils/cmdlinetest.h"
#include "testutils/refdata.h"
#include "testutils/testasserts.h"
#include "testutils/testfilemanager.h"

namespace
{

//! Class to test a rotation algorithm
class AtomizationEnergyTest : public gmx::test::CommandLineTestBase
{
protected:
    //! Checking data structure
    gmx::test::TestReferenceChecker checker_;
    //! The atomization energy
    alexandria::AtomizationEnergy   atomenergy_;
    
    //! Init set tolerance
    AtomizationEnergyTest () : checker_(this->rootChecker())
    {
        const auto tolerance = gmx::test::relativeToleranceAsFloatingPoint(1.0, GMX_DOUBLE ? 1e-10 : 5e-2);
        checker_.setDefaultTolerance(tolerance);
        atomenergy_.read();
    }
    /*! \brief test the atomization energies
     * RMSD after rotating.
     * \param[in] elem   Element
     * \param[in] T      temperature
     * \param[in] charge Electric charge
     */
    void test(const std::string &elem, double T, int charge = 0)
    {
        std::map<std::string, std::vector<std::string>> props = 
            {
                { "exp", { "H(0)-H(T)", "S0(T)", "DHf(T)" } },
                { "B3LYP/aug-cc-pvtz", { "E0" } },
                { "G4", { "G4(0K)" } },
                { "W1U", { "W1U(0K)" } }
            };
        std::string unit, ref;
        for (const auto &source : props)
        {
            auto schk = checker_.checkCompound("source", source.first.c_str());
            for (const auto &prop : source.second)
            {
                auto pchk = schk.checkCompound("property", prop.c_str());
                double temp = T;
                if ("exp" != source.first)
                {
                    temp = 0;
                }
                auto term = atomenergy_.term(elem, charge, source.first, prop, temp, &unit, &ref);
                if (term != 0)
                {
                    pchk.checkString(elem, "element");
                    pchk.checkInt64(charge, "charge");
                    pchk.checkDouble(T, "temperature");
                    pchk.checkDouble(term, "value");
                    pchk.checkString(unit, "unit");
                    pchk.checkString(ref, "reference");
                }
            }
        }
    }
};

//! \return the data lines of a file, split into fields
static std::vector<std::vector<std::string>> readFields(const std::string &filenm)
{
    std::vector<std::vector<std::string>> fields;
    gmx::TextReader tr(filenm);
    std::string     line;
    while (tr.readLine(&line))
    {
        if (line.find("#") == std::string::npos)
        {
            fields.push_back(gmx::splitDelimitedString(line, '|'));
        }
    }
    return fields;
}

TEST(AtomizationEnergyDump, SameAsLibrary)
{
    gmx::test::TestFileManager    fileManager;
    alexandria::AtomizationEnergy atomenergy;
    atomenergy.read();
    const auto dumpName = fileManager.getTemporaryFilePath("dump.csv");
    atomenergy.dump(dumpName);
    auto dumped = readFields(dumpName);
    std::vector<std::vector<std::string>> library;
    for (const auto &fn : { "atomization-energies.csv", "atomization-energies-dft.csv" })
    {
        auto fields = readFields(alexandria::findLibrary(fn, false));
        library.insert(library.end(), fields.begin(), fields.end());
    }
    ASSERT_EQ(library.size(), dumped.size());
    // The fields that are not reformatted are written as they were read
    for (size_t i = 0; i < library.size(); i++)
    {
        for (int f : { 0, 1, 2, 3, 6, 7, 8 })
        {
            EXPECT_EQ(library[i][f], dumped[i][f]) << "line " << i << " field " << f;
        }
    }
}

TEST_F (AtomizationEnergyTest, OxygenRT)
{
    test("O", 298.15);
}

TEST_F (AtomizationEnergyTest, OxyideRT)
{
    test("O", 298.15, -2);
}

TEST_F (AtomizationEnergyTest, Oxygen500)
{
    test("O", 500);
}

TEST_F (AtomizationEnergyTest, NitrogenRT)
{
    test("N", 298.15);
}

TEST_F (AtomizationEnergyTest, Nitrogen700)
{
    test("N", 700);
}

TEST(AtomizationEnergyInterpolation, BetweenTemperatures)
{
    alexandria::AtomizationEnergy atomenergy;
    atomenergy.read();
    std::string unit, ref;
    // Carbon has 0.682 kJ/mol at 250 K and 1.051 at 298.15 K
    const double T      = 270;
    const double lambda = (T - 250)/(298.15 - 250);
    EXPECT_NEAR((1-lambda)*0.682 + lambda*1.051,
                atomenergy.term("C", 0, "exp", "H(0)-H(T)", T, &unit, &ref), 1e-12);
    EXPECT_EQ("kJ/mol", unit);
    // and 4.394 and 5.74 J/mol K for the entropy
    EXPECT_NEAR((1-lambda)*4.394 + lambda*5.74,
                atomenergy.term("C", 0, "exp", "S0(T)", T, &unit, nullptr), 1e-12);
    EXPECT_EQ("J/mol K", unit);
    // Halfway between 300 and 350 K
    EXPECT_NEAR(0.5*(1.067 + 1.538),
                atomenergy.term("C", 0, "exp", "H(0)-H(T)", 325, nullptr, nullptr), 1e-12);
    // A temperature in the table is not changed
    EXPECT_DOUBLE_EQ(1.051, atomenergy.term("C", 0, "exp", "H(0)-H(T)", 298.15, nullptr, nullptr));
    // Every temperature within the table has a value, which lies
    // between those of the neighbouring temperatures in the table
    const std::vector<double> table = { 0, 100, 200, 250, 298.15, 300, 350, 400, 450, 500,
                                        600, 700, 800, 900, 1000 };
    for (size_t i = 0; i + 1 < table.size(); i++)
    {
        const double first = atomenergy.term("O", 0, "exp", "DHf(T)", table[i], nullptr, nullptr);
        const double last  = atomenergy.term("O", 0, "exp", "DHf(T)", table[i+1], nullptr, nullptr);
        const double temp  = 0.3*table[i] + 0.7*table[i+1];
        const double value = atomenergy.term("O", 0, "exp", "DHf(T)", temp, nullptr, nullptr);
        EXPECT_NE(0, value) << "T = " << temp;
        EXPECT_NEAR(0.3*first + 0.7*last, value, 1e-10) << "T = " << temp;
    }
}

TEST(AtomizationEnergyInterpolation, OutsideTable)
{
    alexandria::AtomizationEnergy atomenergy;
    atomenergy.read();
    // No negative temperatures, nothing beyond the end of the table
    EXPECT_EQ(0, atomenergy.term("C", 0, "exp", "H(0)-H(T)", -10, nullptr, nullptr));
    EXPECT_EQ(0, atomenergy.term("C", 0, "exp", "H(0)-H(T)", 1e6, nullptr, nullptr));
    // Quantum chemistry is given at 0 K only
    EXPECT_NE(0, atomenergy.term("C", 0, "G4", "G4(0K)", 0, nullptr, nullptr));
    EXPECT_EQ(0, atomenergy.term("C", 0, "G4", "G4(0K)", 298.15, nullptr, nullptr));
    // An unknown element
    EXPECT_EQ(0, atomenergy.term("Xx", 0, "exp", "H(0)-H(T)", 300, nullptr, nullptr));
}

}
