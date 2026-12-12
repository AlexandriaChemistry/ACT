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
#include <algorithm>
#include <cmath>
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
        // The conversion is in double precision in all builds
        const auto tolerance = gmx::test::relativeToleranceAsFloatingPoint(1.0, 1e-10);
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

//! A unit with what it is in the internal units
struct UnitValue
{
    //! The name of the unit
    std::string unit;
    //! The internal unit
    std::string internal;
    //! What one of the unit is in the internal unit
    double      factor;
};

/*! \brief All units with their values from the CODATA 2018 constants
 *
 * The Avogadro constant, the elementary charge and the speed of light are
 * exact, the Bohr radius and the Hartree energy are the recommended values.
 */
std::vector<UnitValue> unitValues()
{
    // 1/mol
    const double avogadro = 6.02214076e23;
    // C
    const double echarge  = 1.602176634e-19;
    // m/s
    const double light    = 299792458.0;
    // nm
    const double bohr     = 0.0529177210903;
    // kJ/mol, from 4.3597447222071e-18 J
    const double hartree  = 4.3597447222071e-18*avogadro/1000;
    // e nm: a Debye is 1e-21/c C m
    const double debye    = 1e-21/(light*echarge)*1e9;
    // kJ/mol
    const double eV       = echarge*avogadro/1000;
    const double calorie  = 4.184;
    return {
        { "", "", 1 },
        { "1/nm", "1/nm", 1 },
        { "A^3", "nm3", 1e-3 },
        { "Angstrom", "nm", 0.1 },
        { "Angstrom3", "nm3", 1e-3 },
        { "B", "e nm2", 0.1*debye },
        { "Bohr", "nm", bohr },
        { "Bohr3", "nm3", bohr*bohr*bohr },
        { "Buckingham", "e nm2", 0.1*debye },
        { "Coulomb", "e", 1/echarge },
        { "D", "e nm", debye },
        { "D*Angstrom", "e nm2", 0.1*debye },
        { "D*Angstrom2", "e nm3", 0.01*debye },
        { "D*Angstrom3", "e nm4", 0.001*debye },
        { "D.Angstrom", "e nm2", 0.1*debye },
        { "D.Angstrom2", "e nm3", 0.01*debye },
        { "D.Angstrom3", "e nm4", 0.001*debye },
        { "DAngstrom2", "e nm3", 0.01*debye },
        { "DAngstrom3", "e nm4", 0.001*debye },
        { "Da", "Da", 1 },
        { "Debye", "e nm", debye },
        { "Electron", "e", 1 },
        { "Hartree", "kJ/mol", hartree },
        { "Hartree/Bohr", "kJ/mol nm", hartree/bohr },
        { "Hartree/e", "kJ/mol e", hartree },
        // Joule per molecule
        { "J", "kJ/mol", avogadro/1000 },
        { "J/mol", "kJ/mol", 1e-3 },
        { "J/mol K", "J/mol K", 1 },
        { "Joule", "kJ/mol", avogadro/1000 },
        // J/m2 per molecule
        { "N/m", "kJ/mol/nm2", avogadro*1e-21 },
        { "THz", "THz", 1 },
        { "cal/mol K", "J/mol K", calorie },
        // The frequency of light with this wave number: c in cm/s, in 1e12 Hz
        { "cm^-1", "THz", light*100*1e-12 },
        // Radians, without name
        { "degree", "", std::acos(-1.0)/180 },
        { "e", "e", 1 },
        { "e nm", "e nm", 1 },
        { "e nm2", "e nm2", 1 },
        { "e nm3", "e nm3", 1 },
        { "e nm4", "e nm4", 1 },
        { "eV", "kJ/mol", eV },
        { "eV/e", "kJ/mol e", eV },
        { "fs", "ps", 1e-3 },
        { "kJ/(mol e) nm6", "kJ/(mol e) nm6", 1 },
        { "kJ/mol", "kJ/mol", 1 },
        { "kJ/mol e", "kJ/mol e", 1 },
        { "kJ/mol nm", "kJ/mol nm", 1 },
        { "kJ/mol nm10", "kJ/mol nm10", 1 },
        { "kJ/mol nm2", "kJ/mol nm2", 1 },
        { "kJ/mol nm3", "kJ/mol nm3", 1 },
        { "kJ/mol nm4", "kJ/mol nm4", 1 },
        { "kJ/mol nm6", "kJ/mol nm6", 1 },
        { "kJ/mol nm8", "kJ/mol nm8", 1 },
        { "kJ/mol/nm", "kJ/mol/nm", 1 },
        { "kJ/mol/nm2", "kJ/mol/nm2", 1 },
        { "kJ/mol/nm3", "kJ/mol/nm3", 1 },
        { "kJ/mol/nm4", "kJ/mol/nm4", 1 },
        { "kJ/mol/rad", "kJ/mol/rad", 1 },
        { "kJ/mol/rad2", "kJ/mol/rad2", 1 },
        { "kJ/mol/rad3", "kJ/mol/rad3", 1 },
        { "kJ/mol/rad4", "kJ/mol/rad4", 1 },
        { "kcal/mol", "kJ/mol", calorie },
        { "km/mol", "km/mol", 1 },
        { "nm", "nm", 1 },
        { "nm/mol", "km/mol", 1e-12 },
        { "nm2", "nm2", 1 },
        { "nm3", "nm3", 1 },
        { "pm", "nm", 1e-3 },
        { "ps", "ps", 1 }
    };
}

// Test: Each unit that the conversion knows is in the table of this test,
// and the other way around, such that a new unit needs a value here.
TEST(UnitsTestSimple, AllUnitsHaveAValueInTheTest)
{
    std::vector<std::string> expected;
    for (const auto &uv : unitValues())
    {
        expected.push_back(uv.unit);
    }
    std::sort(expected.begin(), expected.end());
    EXPECT_EQ(expected, unitNames());
}

// Test: The conversion factors against the CODATA 2018 constants. The
// constants of ACT are those of 2018 and 2010, which differ by less than
// 1e-9 for the ones used here. The functions compute in double precision
// in all builds.
TEST(UnitsTestSimple, AgainstCodata)
{
    for (const auto &uv : unitValues())
    {
        SCOPED_TRACE(uv.unit);
        EXPECT_EQ(uv.internal, gromacsUnit(uv.unit));
        const double factor = convertToGromacs(1.0, uv.unit);
        if (1 == uv.factor)
        {
            EXPECT_EQ(1.0, factor);
        }
        else
        {
            EXPECT_NEAR(uv.factor, factor, 1e-9*uv.factor);
        }
        EXPECT_NEAR(1/uv.factor, convertFromGromacs(1.0, uv.unit), 1e-9/uv.factor);
    }
}

// Test: A value converted to the internal unit and back is the same, for
// small and large values of both signs, and the conversion is linear.
TEST(UnitsTestSimple, RoundTrip)
{
    for (const auto &unit : unitNames())
    {
        SCOPED_TRACE(unit);
        const double factor = convertToGromacs(1.0, unit);
        EXPECT_GT(factor, 0);
        EXPECT_EQ(0.0, convertToGromacs(0.0, unit));
        EXPECT_EQ(0.0, convertFromGromacs(0.0, unit));
        for (double value : { 1.0, -1.0, 3.7e-9, -0.0625, 1234.5678, 6.02e23 })
        {
            const double internal = convertToGromacs(value, unit);
            EXPECT_NEAR(value*factor, internal, 1e-15*std::abs(value*factor));
            EXPECT_NEAR(value, convertFromGromacs(internal, unit), 4e-16*std::abs(value));
            EXPECT_NEAR(value, convertToGromacs(convertFromGromacs(value, unit), unit), 4e-16*std::abs(value));
        }
    }
}

// Test: An internal unit is a unit itself, with the factor one, such that
// a value that is in the internal unit already can be converted as well.
TEST(UnitsTestSimple, InternalUnitsAreUnits)
{
    for (const auto &unit : unitNames())
    {
        SCOPED_TRACE(unit);
        const auto internal = gromacsUnit(unit);
        EXPECT_EQ(internal, gromacsUnit(internal));
        EXPECT_EQ(1.0, convertToGromacs(1.0, internal));
        EXPECT_EQ(1.0, convertFromGromacs(1.0, internal));
    }
}

TEST(UnitsTestSimple, WrongUnitThrows)
{
    EXPECT_THROW((void) gromacsUnit("Baz"), gmx::InternalError);
    EXPECT_THROW((void) convertToGromacs(1.0, "Foo"), gmx::InternalError);
    EXPECT_THROW((void) convertFromGromacs(2.2, "Bar"), gmx::InternalError);
}
}

} // namespace
