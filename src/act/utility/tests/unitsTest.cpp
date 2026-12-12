/*
 * This source file is part of the Alexandria program.
 *
 * Copyright (C) 2020,2026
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
#include <gtest/gtest.h>
#include <string>
#include <vector>

#include "../units.h"
#include "gromacs/utility/exceptions.h"
#include "testutils/cmdlinetest.h"
#include "testutils/refdata.h"
#include "testutils/testasserts.h"

namespace alexandria
{

namespace
{

class UnitsTest : public gmx::test::CommandLineTestBase
{
    protected:
    gmx::test::TestReferenceChecker checker_;
    std::vector<std::string> units_ = { "Angstrom",  "nm", "pm", "Bohr",      
        "kcal/mol", "kJ/mol", "J/mol K", "cal/mol K", "Hartree",   
        "Hartree/e", "Angstrom3", "Coulomb", "Debye", "Electron", "Buckingham",
        "1/nm", "degree", "kJ/mol/rad2", "kJ/mol/nm2" };
    UnitsTest () : checker_(this->rootChecker())
    {
        const auto tolerance = gmx::test::relativeToleranceAsFloatingPoint(1.0, GMX_DOUBLE ? 1e-10 : 5e-2);
        checker_.setDefaultTolerance(tolerance);
    }
    
    // Static initiation, only run once every test.
    static void SetUpTestCase()
    {
    }
    
    static void TearDownTestCase()
    {
    }
    
    void toTest(double value)
    {
        for (const auto &unit : units_)
        {
            double x = convertToGromacs(value, unit);
            checker_.checkDouble(x, unit.c_str());
        }
    }
    void fromTest(double value)
    {
        for (const auto &unit : units_)
        {
            double y = convertFromGromacs(value, unit);
            checker_.checkDouble(y, unit.c_str());
        }
    }
};

TEST_F(UnitsTest, ToGromacs) 
{
    toTest(3.0);
}

TEST_F(UnitsTest, FromGromacs) 
{
    fromTest(1.23e-5);
}

TEST(UnitsTestSimple, NewtonPerMeter)
{
    // 1 N/m = 1 J/m2 per molecule = 6.02214076e23 * 1e-3 kJ/mol / 1e18 nm2
    EXPECT_EQ("kJ/mol/nm2", gromacsUnit("N/m"));
    EXPECT_NEAR(602.214076, convertToGromacs(1.0, "N/m"), 1e-9);
    // A typical C-H bond force constant
    EXPECT_NEAR(301107.038, convertToGromacs(500.0, "N/m"), 1e-6);
    EXPECT_NEAR(500.0, convertFromGromacs(301107.038, "N/m"), 1e-9);
    // Round trip
    EXPECT_NEAR(1234.5, convertFromGromacs(convertToGromacs(1234.5, "N/m"), "N/m"), 1e-9);
}

TEST(UnitsTestSimple, Joule)
{
    EXPECT_EQ("kJ/mol", gromacsUnit("J/mol"));
    EXPECT_NEAR(4.184, convertToGromacs(4184.0, "J/mol"), 1e-12);
    EXPECT_NEAR(4184.0, convertFromGromacs(4.184, "J/mol"), 1e-9);
    // Joule per molecule
    for (const std::string unit : { "J", "Joule" })
    {
        EXPECT_EQ("kJ/mol", gromacsUnit(unit));
        EXPECT_NEAR(602.214076, convertToGromacs(1e-18, unit), 1e-9);
        EXPECT_NEAR(1e-18, convertFromGromacs(602.214076, unit), 1e-30);
    }
    // One electron volt is 1.602176634e-19 J
    EXPECT_NEAR(convertToGromacs(1.0, "eV"), convertToGromacs(1.602176634e-19, "J"), 1e-9);
}

TEST(UnitsTestSimple, MultipoleUnits)
{
    // A Debye is charge times length, hence a Debye times the n-th power
    // of the Angstrom is e times the (n+1)-th power of nm. One Debye is
    // 0.0208194 e nm and one Angstrom is 0.1 nm.
    const double debye = convertToGromacs(1.0, "D");
    EXPECT_NEAR(0.0208194, debye, 1e-7);
    EXPECT_EQ("e nm", gromacsUnit("D"));
    EXPECT_EQ("e nm", gromacsUnit("Debye"));
    EXPECT_EQ("e nm2", gromacsUnit("B"));
    EXPECT_EQ("e nm2", gromacsUnit("Buckingham"));
    const std::vector<std::vector<std::string>> units = {
        { "D.Angstrom", "D*Angstrom", "B", "Buckingham" },
        { "D.Angstrom2", "D*Angstrom2", "DAngstrom2" },
        { "D.Angstrom3", "D*Angstrom3", "DAngstrom3" }
    };
    double factor = debye;
    for (size_t n = 0; n < units.size(); n++)
    {
        factor *= 0.1;
        const std::string internal = "e nm" + std::to_string(n + 2);
        for (const auto &unit : units[n])
        {
            EXPECT_EQ(internal, gromacsUnit(unit)) << unit;
            EXPECT_NEAR(factor, convertToGromacs(1.0, unit), 1e-12*factor) << unit;
        }
        // The internal unit is known as well, with factor one
        EXPECT_EQ(internal, gromacsUnit(internal));
        EXPECT_EQ(1.0, convertToGromacs(1.0, internal));
    }
}

TEST(UnitsTestSimple, InfraredIntensity)
{
    // Intensities are kept in km/mol, a nm is 1e-12 km
    EXPECT_EQ("km/mol", gromacsUnit("km/mol"));
    EXPECT_EQ("km/mol", gromacsUnit("nm/mol"));
    EXPECT_EQ(42.0, convertToGromacs(42.0, "km/mol"));
    EXPECT_NEAR(42.0, convertToGromacs(42e12, "nm/mol"), 1e-10);
    EXPECT_NEAR(42e12, convertFromGromacs(42.0, "nm/mol"), 1e2);
}

TEST(UnitsTestSimple, WrongUnitThrows)
{
    EXPECT_THROW((void) gromacsUnit("Baz"), gmx::InternalError);
    EXPECT_THROW((void) convertToGromacs(1.0, "Foo"), gmx::InternalError);
    EXPECT_THROW((void) convertFromGromacs(2.2, "Bar"), gmx::InternalError);
}
}

} // namespace
