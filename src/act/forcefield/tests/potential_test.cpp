/*
 * This source file is part of the Alexandria program.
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
 * Implements part of the alexandria program.
 * \author David van der Spoel <david.vanderspoel@icm.uu.se>
 */
#include <cmath>
#include <gtest/gtest.h>
#include <regex>
#include <set>
#include <string>

#include "act/forcefield/potential.h"


namespace alexandria
{

namespace
{

TEST(PotentialToString, LJ8_6)
{
    EXPECT_TRUE(potentialToString(Potential::LJ8_6) == "LJ8_6");
}

TEST(PotentialToString, LJ12_6)
{
    EXPECT_TRUE(potentialToString(Potential::LJ12_6) == "LJ12_6");
}

// Test: The energy constant of a potential is one of its parameters, and
// the potentials without one say so
TEST(PotentialEnergyConstant, IsParameter)
{
    size_t nconst = 0;
    for (const auto &pp : potprops)
    {
        std::string name;
        int         sign = 0;
        if (potentialEnergyConstant(pp.first, &name, &sign))
        {
            nconst += 1;
            EXPECT_TRUE(sign == 1 || sign == -1);
            bool found = false;
            for (const auto &param : pp.second.param)
            {
                found = found || name == param;
            }
            EXPECT_TRUE(found) << pp.second.name << " " << name;
        }
    }
    EXPECT_EQ(6u, nconst);
    std::string name;
    int         sign = 0;
    EXPECT_FALSE(potentialEnergyConstant(Potential::HUA_BONDS, &name, &sign));
}

// Test: The energy expressions for OpenMM only use the parameters of
// their potential, the variables and functions of OpenMM, and the names
// that they define themselves. A name that OpenMM does not know stops it,
// see https://github.com/AlexandriaChemistry/ACT/issues/1710
TEST(PotentialEnergyExpression, KnownNames)
{
    // The distance, the angle, the particles of a bond of more than two
    // particles and the functions that are used
    const std::set<std::string> openMM = {
        "r", "theta", "p1", "p2", "p3", "distance", "angle",
        "exp", "sqrt", "step", "select", "min", "max", "erf",
        // The charges and their widths, and the global parameters for
        // long range electrostatics
        "charge1", "charge2", "zeta1", "zeta2", "act_ewald_alpha", "act_rf_shift"
    };
    const std::regex name("[A-Za-z_][A-Za-z_0-9]*");
    for (const auto &pp : potprops)
    {
        const std::string expression = pp.second.energy + ";" + pp.second.prefactor;
        std::set<std::string> known(openMM);
        for (const auto &param : pp.second.param)
        {
            // A parameter, or that of one of the two particles of a pair
            known.insert(param);
            known.insert(std::string(param) + "1");
            known.insert(std::string(param) + "2");
        }
        // The names that the expression defines, name=...;
        const std::regex definition("(^|;)\\s*([A-Za-z_][A-Za-z_0-9]*)\\s*=");
        for (auto def = std::sregex_iterator(expression.begin(), expression.end(), definition);
             def != std::sregex_iterator(); ++def)
        {
            known.insert((*def)[2].str());
        }
        for (auto found = std::sregex_iterator(expression.begin(), expression.end(), name);
             found != std::sregex_iterator(); ++found)
        {
            // Not the exponent of a number such as 1e6
            const auto pos = found->position();
            if (pos > 0 && (std::isdigit(expression[pos-1]) || expression[pos-1] == '.'))
            {
                continue;
            }
            EXPECT_TRUE(known.count(found->str()) > 0)
                << "Unknown name '" << found->str() << "' in the energy expression of "
                << pp.second.name << ": " << expression;
        }
    }
}

// Test: The damping of the Tang-Toennies dispersion has a bounded
// argument, such that the expression stays finite at large distances, also
// in single precision, where OpenMM evaluates it for the long range
// correction, see https://github.com/AlexandriaChemistry/ACT/issues/1733
TEST(PotentialEnergyExpression, BoundedDamping)
{
    for (const auto &p : { std::make_pair(Potential::TT2b, "br1=min(bDisptt2b*r,100);"),
                           std::make_pair(Potential::SLATER_ISA_TT, "br1=min(bDisp*r,100);") })
    {
        const auto &definitions = potentialToPreFactor(p.first);
        EXPECT_NE(std::string::npos, definitions.find(p.second)) << definitions;
        EXPECT_EQ(std::string::npos, definitions.find("br1=(")) << definitions;
    }
}

// Test: The cubic bond is constant beyond its maximum
TEST(PotentialEnergyExpression, CubicBonds)
{
    EXPECT_EQ("(kb*(rc-bondlength)^2*(rmax-rc)-De);rc=min(r,(2*rmax+bondlength)/3)",
              potentialToEnergy(Potential::CUBIC_BONDS));
}

}

} // namespace
