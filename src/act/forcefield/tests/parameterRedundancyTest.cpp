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
 * Tests of the analysis of parameter redundancy.
 */

#include "actpre.h"

#include <gtest/gtest.h>
#include <map>
#include <set>
#include <string>
#include <vector>

#include "act/basics/identifier.h"
#include "act/basics/interactiontype.h"
#include "act/basics/mutability.h"
#include "act/forcefield/forcefield.h"
#include "act/forcefield/forcefield_parameter.h"
#include "act/forcefield/forcefield_parameterlist.h"
#include "act/forcefield/parameter_redundancy.h"

namespace alexandria
{

namespace
{

const auto eem = InteractionType::ELECTRONEGATIVITYEQUALIZATION;
const auto bcc = InteractionType::BONDCORRECTIONS;

//! \return a parameter that can be trained, or a fixed one
ForceFieldParameter param(const std::string &unit, double value, bool mutableParam = true)
{
    return ForceFieldParameter(unit, value, 0, 1, -1000, 1000,
                               mutableParam ? Mutability::Bounded : Mutability::Fixed,
                               false, false);
}

//! \return a bond identifier
Identifier bondId(const std::string &a, const std::string &b)
{
    return Identifier({ a, b }, { 1.0 }, CanSwap::Yes);
}

//! \return a dihedral identifier
Identifier dihedralId(const std::string &a, const std::string &b,
                      const std::string &c, const std::string &d)
{
    return Identifier({ a, b, c, d }, { 1.0, 1.0, 1.0 }, CanSwap::Yes);
}

//! \return a bond charge correction identifier
Identifier bccId(const std::string &a, const std::string &b)
{
    return Identifier({ a, b }, { 1.0 }, CanSwap::No);
}

/*! \brief A force field with ACM parameters for the given types
 * Every pair of types in bccs gets a bond charge correction.
 */
ForceField acmForceField(const std::vector<std::string> &types,
                         const std::vector<std::pair<std::string, std::string>> &bccs)
{
    ForceField pd;
    pd.addForces(eem, ForceFieldParameterList("", CanSwap::Yes));
    pd.addForces(bcc, ForceFieldParameterList("", CanSwap::No));
    double v = 1;
    for (const auto &t : types)
    {
        pd.findForces(eem)->addParameter(Identifier(t), "chi", param("eV", 5 + v));
        pd.findForces(eem)->addParameter(Identifier(t), "eta", param("eV/e", 10 + v));
        v += 1;
    }
    for (const auto &b : bccs)
    {
        pd.findForces(bcc)->addParameter(bccId(b.first, b.second), "delta_chi", param("eV", 0.1*v));
        pd.findForces(bcc)->addParameter(bccId(b.first, b.second), "delta_eta", param("eV/e", 0.5*v));
        v += 1;
    }
    return pd;
}

//! \return a parameter value
double value(const ForceField &pd, const ParameterKey &key)
{
    return pd.findForcesConst(key.itype).findParameterTypeConst(key.id, key.name).value();
}

//! \return chi + sum of +-delta_chi of each atom of each fragment
std::vector<std::vector<double>> chiCorr(const ForceField                      &pd,
                                         const std::vector<RedundancyFragment> &frags)
{
    std::vector<std::vector<double>> result;
    for (const auto &f : frags)
    {
        std::vector<double> c;
        for (const auto &a : f.acm)
        {
            c.push_back(value(pd, { eem, a, "chi" }));
        }
        for (const auto &b : f.bonds)
        {
            double dchi = value(pd, { bcc, b.bcc, "delta_chi" });
            c[b.ai] += b.sign*dchi;
            c[b.aj] -= b.sign*dchi;
        }
        result.push_back(c);
    }
    return result;
}

//! \brief Check that the charges do not change: chiCorr changes by a constant per fragment
void expectSameCharges(const std::vector<std::vector<double>> &before,
                       const std::vector<std::vector<double>> &after)
{
    ASSERT_EQ(before.size(), after.size());
    for (size_t f = 0; f < before.size(); f++)
    {
        double shift = after[f][0] - before[f][0];
        for (size_t i = 0; i < before[f].size(); i++)
        {
            EXPECT_NEAR(shift, after[f][i] - before[f][i], 1e-10);
        }
    }
}

//! \return the entries of the SQE matrix that hold eta and delta_eta, see QgenAcm::solveSQE
std::vector<double> sqeEntries(const ForceField                      &pd,
                               const std::vector<RedundancyFragment> &frags,
                               bool                                   rhs)
{
    std::vector<double> entries;
    for (const auto &f : frags)
    {
        std::vector<double> eta;
        for (const auto &a : f.acm)
        {
            eta.push_back(value(pd, { eem, a, "eta" }));
        }
        const auto J = [&eta](size_t i, size_t k) { return i == k ? eta[i] : 0.0; };
        for (size_t b = 0; b < f.bonds.size(); b++)
        {
            const auto &bi = f.bonds[b];
            for (size_t c = 0; c < f.bonds.size(); c++)
            {
                const auto &bk = f.bonds[c];
                double entry   = J(bi.ai, bk.ai) - J(bi.ai, bk.aj) - J(bi.aj, bk.ai) + J(bi.aj, bk.aj);
                if (b == c)
                {
                    entry += value(pd, { bcc, bi.bcc, "delta_eta" });
                }
                entries.push_back(entry);
            }
            if (rhs)
            {
                double q0 = static_cast<double>(f.charge)/f.acm.size();
                entries.push_back(q0*(eta[bi.aj] - eta[bi.ai]));
            }
        }
    }
    return entries;
}

//! \return a water molecule, O first
RedundancyFragment water()
{
    RedundancyFragment w;
    w.acm   = { Identifier("ow_z"), Identifier("hw_z"), Identifier("hw_z") };
    w.bonds = { { 1, 0, bccId("hw_z", "ow_z"), 1 }, { 2, 0, bccId("hw_z", "ow_z"), 1 } };
    return w;
}

//! \return a methanol molecule: C, O, three H on C, H on O
RedundancyFragment methanol(int charge = 0)
{
    RedundancyFragment m;
    m.charge = charge;
    m.acm    = { Identifier("c3_z"), Identifier("o3_z"), Identifier("hc_z"),
                 Identifier("hc_z"), Identifier("hc_z"), Identifier("ho_z") };
    m.bonds  = { { 0, 1, bccId("c3_z", "o3_z"), 1 },
                 { 0, 2, bccId("c3_z", "hc_z"), 1 },
                 { 0, 3, bccId("c3_z", "hc_z"), 1 },
                 // Atoms in the other order than the identifier
                 { 4, 0, bccId("c3_z", "hc_z"), -1 },
                 { 5, 1, bccId("ho_z", "o3_z"), 1 } };
    return m;
}

//! \return the methanol force field
ForceField methanolForceField()
{
    return acmForceField({ "c3_z", "o3_z", "hc_z", "ho_z" },
                         { { "c3_z", "o3_z" }, { "c3_z", "hc_z" }, { "ho_z", "o3_z" } });
}

//! \return the directions of one kind
std::vector<NullDirection> ofKind(const RedundancyReport &report, RedundancyKind kind)
{
    std::vector<NullDirection> dirs;
    for (const auto &d : report.directions)
    {
        if (d.kind == kind)
        {
            dirs.push_back(d);
        }
    }
    return dirs;
}

// Test: Constants that occur only in compounds whose absolute energy is not
// trained are undetermined, a dihedral constant that is a combination of
// the others is redundant, bond energies are kept rather than c0, and moving
// along the direction leaves the energies the same.
TEST(ParameterRedundancy, EnergyConstants)
{
    ForceField pd;
    pd.addForces(InteractionType::BONDS, ForceFieldParameterList("HARMONIC_BONDS", CanSwap::Yes));
    pd.addForces(InteractionType::PROPER_DIHEDRALS, ForceFieldParameterList("FOURIER_DIHEDRALS", CanSwap::Yes));
    auto bonds = pd.findForces(InteractionType::BONDS);
    bonds->addParameter(bondId("c", "h"), "bondenergy", param("kJ/mol", -400));
    bonds->addParameter(bondId("c", "c"), "bondenergy", param("kJ/mol", -350));
    bonds->addParameter(bondId("c", "o"), "bondenergy", param("kJ/mol", -360));
    bonds->addParameter(bondId("c", "n"), "bondenergy", param("kJ/mol", -300, false));
    auto dihs = pd.findForces(InteractionType::PROPER_DIHEDRALS);
    dihs->addParameter(dihedralId("h", "c", "c", "h"), "c0", param("kJ/mol", 1));
    dihs->addParameter(dihedralId("h", "c", "c", "c"), "c0", param("kJ/mol", 2));

    std::map<std::string, ParameterKey> k;
    int sign = 0;
    ASSERT_TRUE(energyConstantKey(pd, InteractionType::BONDS, bondId("c", "h"), &k["ch"], &sign));
    EXPECT_EQ("bondenergy", k["ch"].name);
    EXPECT_EQ(1, sign);
    ASSERT_TRUE(energyConstantKey(pd, InteractionType::BONDS, bondId("c", "c"), &k["cc"], &sign));
    ASSERT_TRUE(energyConstantKey(pd, InteractionType::BONDS, bondId("c", "o"), &k["co"], &sign));
    ASSERT_TRUE(energyConstantKey(pd, InteractionType::BONDS, bondId("c", "n"), &k["cn"], &sign));
    ASSERT_TRUE(energyConstantKey(pd, InteractionType::PROPER_DIHEDRALS, dihedralId("h", "c", "c", "h"), &k["hcch"], &sign));
    EXPECT_EQ("c0", k["hcch"].name);
    ASSERT_TRUE(energyConstantKey(pd, InteractionType::PROPER_DIHEDRALS, dihedralId("h", "c", "c", "c"), &k["hccc"], &sign));

    std::vector<RedundancyCompound> comps(4);
    comps[0].constants = { { k["ch"], 4 }, { k["cn"], 1 } };
    comps[1].constants = { { k["ch"], 6 }, { k["cc"], 1 }, { k["hcch"], 9 } };
    comps[2].constants = { { k["ch"], 8 }, { k["cc"], 2 }, { k["hcch"], 12 }, { k["hccc"], 6 } };
    comps[3].constants = { { k["ch"], 2 }, { k["co"], 1 } };
    for (size_t c = 0; c < 3; c++)
    {
        comps[c].absoluteEnergy = true;
    }
    auto report = analyseRedundancy(pd, {}, comps, RedundancyOptions());
    EXPECT_EQ(5u, report.nparameters[RedundancyKind::EnergyConstant]);
    ASSERT_EQ(1u, report.undetermined.size());
    EXPECT_EQ(k["co"], report.undetermined[0]);
    auto dirs = ofKind(report, RedundancyKind::EnergyConstant);
    ASSERT_EQ(1u, dirs.size());
    // One of the c0 is a combination of the other and the bond energy of
    // C-C, since hccc = 9 cc - hcch over the compounds, whichever of the
    // two comes last in the order of the identifiers. The bond energies
    // are kept.
    const auto &fixedKey = dirs[0].fixed;
    EXPECT_EQ("c0", fixedKey.name);
    const auto &otherDih = fixedKey == k["hccc"] ? k["hcch"] : k["hccc"];
    std::map<ParameterKey, double> expected;
    if (fixedKey == k["hccc"])
    {
        expected = { { k["cc"], 9 }, { k["hcch"], -1 } };
    }
    else
    {
        expected = { { k["cc"], 9 }, { k["hccc"], -1 } };
    }
    ASSERT_EQ(expected.size(), dirs[0].others.size());
    for (const auto &o : dirs[0].others)
    {
        EXPECT_NEAR(expected[o.first], o.second, 1e-10) << parameterKeyToString(o.first);
    }
    EXPECT_NE(fixedKey, otherDih);

    const auto energies = [&pd, &comps]()
    {
        std::vector<double> e;
        for (size_t c = 0; c < 3; c++)
        {
            double sum = 0;
            for (const auto &kk : comps[c].constants)
            {
                sum += kk.second*value(pd, kk.first);
            }
            e.push_back(sum);
        }
        return e;
    };
    auto before = energies();
    ASSERT_TRUE(moveAlongNullDirection(&pd, dirs[0], 0));
    EXPECT_EQ(0, value(pd, fixedKey));
    auto after = energies();
    for (size_t c = 0; c < before.size(); c++)
    {
        EXPECT_NEAR(before[c], after[c], 1e-9);
    }
    // Outside the bounds nothing changes
    EXPECT_FALSE(moveAlongNullDirection(&pd, dirs[0], 2000));
    EXPECT_EQ(0, value(pd, fixedKey));

    // Only the parameters that are trained count
    RedundancyOptions bondsOnly;
    bondsOnly.fit = { "bondenergy" };
    auto bondReport = analyseRedundancy(pd, {}, comps, bondsOnly);
    EXPECT_EQ(3u, bondReport.nparameters[RedundancyKind::EnergyConstant]);
    EXPECT_TRUE(ofKind(bondReport, RedundancyKind::EnergyConstant).empty());

    EXPECT_EQ(2u, fixRedundantParameters(&pd, report));
    EXPECT_FALSE(pd.findForcesConst(InteractionType::BONDS).findParameterTypeConst(bondId("c", "o"), "bondenergy").isMutable());
    EXPECT_FALSE(pd.findForcesConst(InteractionType::PROPER_DIHEDRALS).findParameterTypeConst(fixedKey.id, "c0").isMutable());
    EXPECT_TRUE(pd.findForcesConst(InteractionType::PROPER_DIHEDRALS).findParameterTypeConst(otherDih.id, "c0").isMutable());
    EXPECT_TRUE(pd.findForcesConst(InteractionType::BONDS).findParameterTypeConst(bondId("c", "h"), "bondenergy").isMutable());
    EXPECT_FALSE(redundancyReportToString(report).empty());
}

// Test: Interaction energies only, no constant is determined
TEST(ParameterRedundancy, NoAbsoluteEnergies)
{
    ForceField pd;
    pd.addForces(InteractionType::BONDS, ForceFieldParameterList("MORSE_BONDS", CanSwap::Yes));
    pd.findForces(InteractionType::BONDS)->addParameter(bondId("o", "h"), "D0", param("kJ/mol", -10));
    ParameterKey key;
    int sign = 0;
    ASSERT_TRUE(energyConstantKey(pd, InteractionType::BONDS, bondId("o", "h"), &key, &sign));
    EXPECT_EQ("D0", key.name);
    std::vector<RedundancyCompound> comps(1);
    comps[0].constants = { { key, 2 } };
    auto report = analyseRedundancy(pd, {}, comps, RedundancyOptions());
    ASSERT_EQ(1u, report.undetermined.size());
    EXPECT_EQ(key, report.undetermined[0]);
    EXPECT_TRUE(report.directions.empty());
}

// Test: The charges of water depend on one combination of chi(ow),
// chi(hw) and delta_chi(hw~ow), so two of them are redundant, the chi
TEST(ParameterRedundancy, ElectronegativityWater)
{
    auto pd     = acmForceField({ "ow_z", "hw_z" }, { { "hw_z", "ow_z" } });
    const std::vector<RedundancyFragment> frags = { water() };
    RedundancyOptions chiOnly;
    chiOnly.fit = { "chi", "delta_chi" };
    auto report = analyseRedundancy(pd, frags, {}, chiOnly);
    EXPECT_EQ(3u, report.nparameters[RedundancyKind::Electronegativity]);
    auto dirs   = ofKind(report, RedundancyKind::Electronegativity);
    ASSERT_EQ(2u, dirs.size());
    EXPECT_EQ("chi", dirs[0].fixed.name);
    EXPECT_EQ("chi", dirs[1].fixed.name);
    for (const auto &d : dirs)
    {
        const auto before = chiCorr(pd, frags);
        ASSERT_TRUE(moveAlongNullDirection(&pd, d, value(pd, d.fixed) + 0.7));
        expectSameCharges(before, chiCorr(pd, frags));
    }
    // With chi of the hydrogen fixed, chi(ow) and delta_chi remain
    pd.findForces(eem)->findParameterType(Identifier("hw_z"), "chi")->setMutability(Mutability::Fixed);
    auto fixedH = ofKind(analyseRedundancy(pd, frags, {}, chiOnly), RedundancyKind::Electronegativity);
    ASSERT_EQ(1u, fixedH.size());
    EXPECT_EQ(Identifier("ow_z"), fixedH[0].fixed.id);
}

// Test: Methanol has four different atoms, so three combinations of its
// seven chi and delta_chi are determined, and four are redundant
TEST(ParameterRedundancy, ElectronegativityMethanol)
{
    auto pd = methanolForceField();
    const std::vector<RedundancyFragment> frags = { methanol() };
    auto report = analyseRedundancy(pd, frags, {}, RedundancyOptions());
    EXPECT_EQ(7u, report.nparameters[RedundancyKind::Electronegativity]);
    auto dirs   = ofKind(report, RedundancyKind::Electronegativity);
    ASSERT_EQ(4u, dirs.size());
    // The most frequent type is fixed for the constant of the fragment
    EXPECT_EQ(Identifier("hc_z"), dirs.back().fixed.id);
    for (const auto &d : dirs)
    {
        const auto before = chiCorr(pd, frags);
        ASSERT_TRUE(moveAlongNullDirection(&pd, d, value(pd, d.fixed) - 0.3));
        expectSameCharges(before, chiCorr(pd, frags));
    }
}

// Test: Without bond charge corrections (EEM), only one constant for all
// the chi is redundant when fragments share a type
TEST(ParameterRedundancy, ElectronegativityEEM)
{
    auto pd = acmForceField({ "a_z", "b_z", "c_z" }, {});
    RedundancyFragment ab, ac;
    ab.acm = { Identifier("a_z"), Identifier("b_z") };
    ac.acm = { Identifier("a_z"), Identifier("c_z") };
    const std::vector<RedundancyFragment> frags = { ab, ac };
    const auto report = analyseRedundancy(pd, frags, {}, RedundancyOptions());
    auto dirs   = ofKind(report, RedundancyKind::Electronegativity);
    ASSERT_EQ(1u, dirs.size());
    EXPECT_EQ(Identifier("a_z"), dirs[0].fixed.id);
    const auto before = chiCorr(pd, frags);
    ASSERT_TRUE(moveAlongNullDirection(&pd, dirs[0], value(pd, dirs[0].fixed) + 1));
    expectSameCharges(before, chiCorr(pd, frags));
    EXPECT_TRUE(ofKind(report, RedundancyKind::Hardness).empty());
}

// Test: The hardness of a hydrogen appears only together with the
// delta_eta of its bonds, which is exact for a neutral fragment and only
// broken by the reference charge in a charged one
TEST(ParameterRedundancy, HardnessMethanol)
{
    for (int charge : { 0, -1 })
    {
        auto pd = methanolForceField();
        const std::vector<RedundancyFragment> frags = { methanol(charge) };
        RedundancyOptions etaOnly;
        etaOnly.fit = { "eta", "delta_eta" };
        auto report = analyseRedundancy(pd, frags, {}, etaOnly);
        EXPECT_EQ(7u, report.nparameters[RedundancyKind::Hardness]);
        EXPECT_TRUE(ofKind(report, RedundancyKind::Electronegativity).empty());
        const auto dirs   = ofKind(report, RedundancyKind::Hardness);
        ASSERT_EQ(2u, dirs.size());
        std::set<std::string> fixed;
        for (const auto &d : dirs)
        {
            fixed.insert(d.fixed.id.id());
            EXPECT_EQ("eta", d.fixed.name);
            EXPECT_EQ(charge != 0, d.weak);
            ASSERT_EQ(1u, d.others.size());
            EXPECT_EQ("delta_eta", d.others[0].first.name);
            EXPECT_NEAR(1, d.others[0].second, 1e-10);
            auto before = sqeEntries(pd, frags, false);
            ASSERT_TRUE(moveAlongNullDirection(&pd, d, value(pd, d.fixed) + 2));
            auto after  = sqeEntries(pd, frags, false);
            ASSERT_EQ(before.size(), after.size());
            for (size_t i = 0; i < before.size(); i++)
            {
                EXPECT_NEAR(before[i], after[i], 1e-10);
            }
        }
        EXPECT_EQ(std::set<std::string>({ "hc_z", "ho_z" }), fixed);
    }
}

} // namespace

} // namespace alexandria
