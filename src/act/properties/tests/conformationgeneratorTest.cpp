/*
 * This source file is part of the Alexandria Chemistry Toolkit.
 *
 * Copyright (C) 2027
 *
 * Developers:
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
 * Tests of the conformations made by rotation around bonds.
 * \author David van der Spoel <david.vanderspoel@icm.uu.se>
 */
#include "actpre.h"

#include <cmath>
#include <gtest/gtest.h>
#include <random>
#include <vector>

#include "act/properties/conformationgenerator.h"
#include "act/properties/rotatablebonds.h"
#include "gromacs/math/vectypes.h"

namespace alexandria
{

namespace
{

//! A chain of atoms without hydrogens, all trans in a plane
struct Chain
{
    //! Atomic numbers
    std::vector<int>          Z;
    //! The bonds
    std::vector<ChemicalBond> bonds;
    //! The coordinates in nm: bonds of 0.154 nm
    std::vector<gmx::RVec>    x;

    /*! \brief Constructor
     * \param[in] natom The number of atoms
     */
    explicit Chain(int natom)
    {
        for(int i = 0; i < natom; i++)
        {
            Z.push_back(6);
            x.emplace_back(static_cast<real>(0.125*i), static_cast<real>(0.09*(i % 2)), 0);
            if (i > 0)
            {
                bonds.push_back({ i - 1, i, 1.0 });
            }
        }
    }
};

//! \return the distance between two atoms in nm
double distance(const std::vector<gmx::RVec> &x, int i, int j)
{
    double d2 = 0;
    for(int m = 0; m < 3; m++)
    {
        d2 += (static_cast<double>(x[i][m]) - x[j][m])*(static_cast<double>(x[i][m]) - x[j][m]);
    }
    return std::sqrt(d2);
}

//! \return the angle of the torsion of four atoms in degrees
double torsion(const std::vector<gmx::RVec> &x, int i, int j, int k, int l)
{
    const auto diff = [&x](int a, int b)
    {
        return std::vector<double>{ static_cast<double>(x[b][0]) - x[a][0],
                                    static_cast<double>(x[b][1]) - x[a][1],
                                    static_cast<double>(x[b][2]) - x[a][2] };
    };
    const auto cross = [](const std::vector<double> &a, const std::vector<double> &b)
    {
        return std::vector<double>{ a[1]*b[2] - a[2]*b[1], a[2]*b[0] - a[0]*b[2], a[0]*b[1] - a[1]*b[0] };
    };
    const auto dot = [](const std::vector<double> &a, const std::vector<double> &b)
    {
        return a[0]*b[0] + a[1]*b[1] + a[2]*b[2];
    };
    const auto b1 = diff(i, j), b2 = diff(j, k), b3 = diff(k, l);
    const auto n1 = cross(b1, b2), n2 = cross(b2, b3);
    const double y = dot(cross(n1, n2), b2)/std::sqrt(dot(b2, b2));
    return std::atan2(y, dot(n1, n2))*180/M_PI;
}

/*! \brief Check that a structure has the bonds and angles of another one
 * \param[in] chain The chain with the structure to compare to
 * \param[in] x     The structure
 */
void expectSameBondsAndAngles(const Chain &chain, const std::vector<gmx::RVec> &x)
{
    ASSERT_EQ(chain.x.size(), x.size());
    const int natom = static_cast<int>(x.size());
    for(int i = 0; i + 1 < natom; i++)
    {
        EXPECT_NEAR(distance(chain.x, i, i + 1), distance(x, i, i + 1), 1e-5) << i;
    }
    for(int i = 0; i + 2 < natom; i++)
    {
        EXPECT_NEAR(distance(chain.x, i, i + 2), distance(x, i, i + 2), 1e-5) << i;
    }
}

TEST(ConformationGeneratorTest, TheSmallerSideTurns)
{
    const Chain                 chain(6);
    const ConformationGenerator generator(chain.Z, chain.bonds);
    // The bonds between atoms that both have another atom
    const auto &rotations = generator.rotations();
    ASSERT_EQ(3U, rotations.size());
    EXPECT_EQ(1, rotations[0].ai);
    EXPECT_EQ(2, rotations[0].aj);
    EXPECT_EQ(std::vector<int>({ 0 }), rotations[0].moving);
    EXPECT_EQ(2, rotations[1].ai);
    EXPECT_EQ(3, rotations[1].aj);
    EXPECT_EQ(std::vector<int>({ 4, 5 }), rotations[1].moving);
    EXPECT_EQ(std::vector<int>({ 5 }), rotations[2].moving);
    EXPECT_EQ(45, generator.defaultNumber());
    // Fifteen for each bond up to a limit: 300, or less for many atoms
    const Chain middle(25);
    EXPECT_EQ(22U, ConformationGenerator(middle.Z, middle.bonds).rotations().size());
    EXPECT_EQ(300, ConformationGenerator(middle.Z, middle.bonds).defaultNumber());
    const Chain longChain(40);
    EXPECT_EQ(37U, ConformationGenerator(longChain.Z, longChain.bonds).rotations().size());
    EXPECT_EQ(225, ConformationGenerator(longChain.Z, longChain.bonds).defaultNumber());
    const Chain longer(120);
    EXPECT_EQ(25, ConformationGenerator(longer.Z, longer.bonds).defaultNumber());
    const Chain longest(400);
    EXPECT_EQ(10, ConformationGenerator(longest.Z, longest.bonds).defaultNumber());
}

TEST(ConformationGeneratorTest, FrozenAtomsDoNotMove)
{
    const Chain chain(6);
    {
        // The other side turns if the smaller one has a frozen atom
        const ConformationGenerator generator(chain.Z, chain.bonds, { 0 });
        const auto &rotations = generator.rotations();
        ASSERT_EQ(3U, rotations.size());
        EXPECT_EQ(std::vector<int>({ 3, 4, 5 }), rotations[0].moving);
        EXPECT_EQ(std::vector<int>({ 4, 5 }), rotations[1].moving);
        EXPECT_EQ(std::vector<int>({ 5 }), rotations[2].moving);
        std::mt19937 rng(3);
        const auto   conformations = generator.generate(chain.x, 40, &rng);
        EXPECT_FALSE(conformations.empty());
        for(const auto &x : conformations)
        {
            for(int m = 0; m < 3; m++)
            {
                EXPECT_EQ(chain.x[0][m], x[0][m]);
            }
        }
    }
    {
        // The atoms of the bond are on the axis and may be frozen
        const ConformationGenerator generator(chain.Z, chain.bonds, { 4 });
        const auto &rotations = generator.rotations();
        ASSERT_EQ(3U, rotations.size());
        EXPECT_EQ(std::vector<int>({ 0 }), rotations[0].moving);
        EXPECT_EQ(std::vector<int>({ 0, 1 }), rotations[1].moving);
        EXPECT_EQ(std::vector<int>({ 5 }), rotations[2].moving);
    }
    {
        // A frozen atom at both sides: nothing turns. An atom that is not
        // there is not frozen
        EXPECT_TRUE(ConformationGenerator(chain.Z, chain.bonds, { 0, 5 }).rotations().empty());
        EXPECT_EQ(0, ConformationGenerator(chain.Z, chain.bonds, { 0, 5 }).defaultNumber());
        EXPECT_EQ(3U, ConformationGenerator(chain.Z, chain.bonds, { -1, 6, 100 }).rotations().size());
    }
    {
        // A frozen nitrogen does not invert: the nitrogen of a chain of
        // five with a hydrogen
        Chain amine(5);
        amine.Z[2] = 7;
        amine.Z.push_back(1);
        amine.x.emplace_back(static_cast<real>(0.25), static_cast<real>(-0.06), static_cast<real>(0.08));
        amine.bonds.push_back({ 2, 5, 1.0 });
        EXPECT_EQ(1U, ConformationGenerator(amine.Z, amine.bonds).inversions().size());
        EXPECT_TRUE(ConformationGenerator(amine.Z, amine.bonds, { 2 }).inversions().empty());
        EXPECT_EQ(1U, ConformationGenerator(amine.Z, amine.bonds, { 1 }).inversions().size());
    }
}

TEST(ConformationGeneratorTest, ComplexTurnsEachCompound)
{
    // A chain of six and one of four atoms, 0.5 nm apart: the smaller
    // side of a bond is that within its compound, and the other compound
    // stays where it is
    Chain       both(6);
    const Chain second(4);
    for(int i = 0; i < 4; i++)
    {
        both.Z.push_back(6);
        both.x.emplace_back(second.x[i][0], second.x[i][1], static_cast<real>(0.5));
        if (i > 0)
        {
            both.bonds.push_back({ 6 + i - 1, 6 + i, 1.0 });
        }
    }
    const ConformationGenerator generator(both.Z, both.bonds);
    const auto &rotations = generator.rotations();
    ASSERT_EQ(4U, rotations.size());
    EXPECT_EQ(std::vector<int>({ 0 }), rotations[0].moving);
    EXPECT_EQ(std::vector<int>({ 4, 5 }), rotations[1].moving);
    EXPECT_EQ(std::vector<int>({ 5 }), rotations[2].moving);
    EXPECT_EQ(7, rotations[3].ai);
    EXPECT_EQ(8, rotations[3].aj);
    EXPECT_EQ(std::vector<int>({ 9 }), rotations[3].moving);
    // The shortest contact is within the first chain, not between the two
    int ai = -1, aj = -1;
    EXPECT_NEAR(std::sqrt(0.375*0.375 + 0.09*0.09), generator.shortestContact(both.x, false, &ai, &aj), 1e-6);
    EXPECT_EQ(0, ai);
    EXPECT_EQ(3, aj);
    // Closer together it is between them
    auto x = both.x;
    for(int i = 6; i < 10; i++)
    {
        x[i][2] = static_cast<real>(0.2);
    }
    EXPECT_NEAR(0.2, generator.shortestContact(x, false, &ai, &aj), 1e-6);
    EXPECT_EQ(0, ai);
    EXPECT_EQ(6, aj);
}

TEST(ConformationGeneratorTest, ShortestContact)
{
    Chain chain(5);
    const double third = std::sqrt(0.375*0.375 + 0.09*0.09);
    {
        // Atoms with a bond or an angle between them do not count
        const ConformationGenerator generator(chain.Z, chain.bonds);
        int ai = -1, aj = -1;
        EXPECT_NEAR(third, generator.shortestContact(chain.x, false, &ai, &aj), 1e-6);
        EXPECT_EQ(0, ai);
        EXPECT_EQ(3, aj);
        EXPECT_NEAR(third, generator.shortestContact(chain.x, true), 1e-6);
        // Folded, as a force field without enough repulsion would have it
        auto x = chain.x;
        x[4] = { 0, static_cast<real>(0.12), 0 };
        EXPECT_NEAR(0.12, generator.shortestContact(x, false, &ai, &aj), 1e-6);
        EXPECT_EQ(0, ai);
        EXPECT_EQ(4, aj);
    }
    {
        // Without hydrogens
        chain.Z[0] = 1;
        chain.Z[3] = 1;
        const ConformationGenerator generator(chain.Z, chain.bonds);
        int ai = -1, aj = -1;
        EXPECT_NEAR(third, generator.shortestContact(chain.x, false, &ai, &aj), 1e-6);
        EXPECT_EQ(0, ai);
        EXPECT_EQ(3, aj);
        EXPECT_NEAR(third, generator.shortestContact(chain.x, true, &ai, &aj), 1e-6);
        EXPECT_EQ(1, ai);
        EXPECT_EQ(4, aj);
    }
    {
        // Three atoms have a bond or an angle between each two of them
        const Chain                 small(3);
        const ConformationGenerator generator(small.Z, small.bonds);
        int ai = -1, aj = -1;
        EXPECT_EQ(0.0, generator.shortestContact(small.x, false, &ai, &aj));
        EXPECT_EQ(-1, ai);
        EXPECT_EQ(-1, aj);
    }
}

TEST(ConformationGeneratorTest, NothingToTurn)
{
    const Chain                 chain(3);
    const ConformationGenerator generator(chain.Z, chain.bonds);
    EXPECT_TRUE(generator.rotations().empty());
    EXPECT_EQ(0, generator.defaultNumber());
    std::mt19937 rng(1);
    EXPECT_TRUE(generator.generate(chain.x, 10, &rng).empty());
    EXPECT_FALSE(generator.overlap(chain.x));
    EXPECT_TRUE(generator.sameIsomer(chain.x, chain.x));
    // No compound at all
    const ConformationGenerator none(nullptr);
    EXPECT_TRUE(none.rotations().empty());
    EXPECT_TRUE(none.generate({}, 10, &rng).empty());
    EXPECT_FALSE(none.overlap({}));
}

TEST(ConformationGeneratorTest, RotationKeepsBondsAndAngles)
{
    const Chain                 chain(4);
    const ConformationGenerator generator(chain.Z, chain.bonds);
    ASSERT_EQ(1U, generator.rotations().size());
    EXPECT_NEAR(180.0, std::abs(torsion(chain.x, 0, 1, 2, 3)), 1e-3);
    // From trans to cis
    auto x = chain.x;
    generator.rotate(0, M_PI, &x);
    EXPECT_NEAR(0.0, torsion(x, 0, 1, 2, 3), 1e-3);
    expectSameBondsAndAngles(chain, x);
    EXPECT_LT(distance(x, 0, 3), distance(chain.x, 0, 3) - 0.05);
    // Only the last atom moved
    for(int i = 0; i < 3; i++)
    {
        for(int m = 0; m < 3; m++)
        {
            EXPECT_EQ(chain.x[i][m], x[i][m]) << i;
        }
    }
    // And back
    generator.rotate(0, M_PI, &x);
    for(int m = 0; m < 3; m++)
    {
        EXPECT_NEAR(chain.x[3][m], x[3][m], 1e-6);
    }
    // Sixty degrees
    generator.rotate(0, M_PI/3, &x);
    EXPECT_NEAR(120.0, std::abs(torsion(x, 0, 1, 2, 3)), 1e-3);
    expectSameBondsAndAngles(chain, x);
}

TEST(ConformationGeneratorTest, NitrogenInverts)
{
    // Methyl-ethyl-amine without the hydrogens of the carbons: C-N(H)-C-C
    const std::vector<int>          Z     = { 6, 7, 1, 6, 6 };
    const std::vector<ChemicalBond> bonds = { { 0, 1, 1.0 }, { 1, 2, 1.0 }, { 1, 3, 1.0 }, { 3, 4, 1.0 } };
    const std::vector<gmx::RVec>    x     = { { 0.14, 0, 0 }, { 0, 0, 0.04 }, { -0.05, 0.085, 0 },
                                              { -0.07, -0.12, 0 }, { -0.22, -0.12, 0.02 } };
    const ConformationGenerator generator(Z, bonds);
    // The bond from the nitrogen to the ethyl group turns
    EXPECT_EQ(1U, generator.rotations().size());
    ASSERT_EQ(1U, generator.inversions().size());
    EXPECT_EQ(2U, generator.nmoves());
    EXPECT_EQ(30, generator.defaultNumber());
    EXPECT_EQ(std::vector<int>({ 1 }), generator.inversions()[0].moving);
    // The nitrogen goes to the other side of the plane of its neighbors, which is z = 0
    auto y = x;
    EXPECT_TRUE(generator.invert(0, &y));
    EXPECT_NEAR(-0.04, y[1][2], 1e-6);
    EXPECT_NEAR(0.0, y[1][0], 1e-6);
    EXPECT_NEAR(0.0, y[1][1], 1e-6);
    for(int i : { 0, 2, 3, 4 })
    {
        for(int m = 0; m < 3; m++)
        {
            EXPECT_EQ(x[i][m], y[i][m]) << i;
        }
        if (i != 4)
        {
            EXPECT_NEAR(distance(x, 1, i), distance(y, 1, i), 1e-6) << i;
        }
    }
    // And back
    EXPECT_TRUE(generator.invert(0, &y));
    EXPECT_NEAR(0.04, y[1][2], 1e-6);
    // A flat nitrogen, as in an amide, stays
    auto flat = x;
    flat[1][2] = 0.002;
    EXPECT_FALSE(generator.invert(0, &flat));
    EXPECT_FLOAT_EQ(0.002, flat[1][2]);
    // Both alone, and together with random angles
    std::mt19937 rng(5);
    const auto   conformations = generator.generate(x, 30, &rng);
    ASSERT_GE(conformations.size(), 6U);
    for(int k = 0; k < 5; k++)
    {
        EXPECT_FLOAT_EQ(0.04, conformations[k][1][2]) << k;
    }
    EXPECT_NEAR(-0.04, conformations[5][1][2], 1e-6);
    size_t ninverted = 0;
    for(const auto &c : conformations)
    {
        EXPECT_NEAR(distance(x, 1, 0), distance(c, 1, 0), 1e-5);
        EXPECT_NEAR(distance(x, 3, 4), distance(c, 3, 4), 1e-5);
        ninverted += c[1][2] < 0 ? 1 : 0;
    }
    // The random ones have both
    EXPECT_EQ(conformations.size() - 5, ninverted);
    {
        // The nitrogen of a primary amine or of ammonia does not count: a rotation does the same
        const std::vector<int>          ZP     = { 6, 6, 7, 1, 1 };
        const std::vector<ChemicalBond> bondsP = { { 0, 1, 1.0 }, { 1, 2, 1.0 }, { 2, 3, 1.0 }, { 2, 4, 1.0 } };
        const ConformationGenerator     primary(ZP, bondsP);
        EXPECT_TRUE(primary.inversions().empty());
        EXPECT_EQ(1U, primary.rotations().size());
        // Nor phosphorus, which does not invert at room temperature, or a nitrogen with four bonds
        const std::vector<int>          ZQ     = { 6, 15, 6, 6, 6, 7, 6, 6, 6 };
        const std::vector<ChemicalBond> bondsQ = { { 0, 1, 1.0 }, { 1, 2, 1.0 }, { 1, 3, 1.0 },
                                                   { 4, 5, 1.0 }, { 5, 6, 1.0 }, { 5, 7, 1.0 }, { 5, 8, 1.0 } };
        const ConformationGenerator     other(ZQ, bondsQ);
        EXPECT_TRUE(other.inversions().empty());
        // Trimethylamine has one
        const std::vector<int>          ZT     = { 7, 6, 6, 6 };
        const std::vector<ChemicalBond> bondsT = { { 0, 1, 1.0 }, { 0, 2, 1.0 }, { 0, 3, 1.0 } };
        const ConformationGenerator     amine(ZT, bondsT);
        EXPECT_EQ(1U, amine.inversions().size());
        EXPECT_TRUE(amine.rotations().empty());
        EXPECT_EQ(15, amine.defaultNumber());
    }
}

TEST(ConformationGeneratorTest, Overlap)
{
    const Chain                 chain(6);
    const ConformationGenerator generator(chain.Z, chain.bonds);
    EXPECT_FALSE(generator.overlap(chain.x));
    EXPECT_GT(ConformationGenerator::overlapDistance(), 0.05);
    EXPECT_LT(ConformationGenerator::overlapDistance(), 0.15);
    // The last atom on top of the first one
    auto x  = chain.x;
    x[5]    = x[0];
    x[5][2] += 0.05;
    EXPECT_TRUE(generator.overlap(x));
    x[5][2] += 0.1;
    EXPECT_FALSE(generator.overlap(x));
    // Atoms with a bond to the same atom are close in every structure
    x       = chain.x;
    x[2]    = x[0];
    x[2][2] += 0.05;
    EXPECT_FALSE(generator.overlap(x));
}

TEST(ConformationGeneratorTest, SameIsomer)
{
    {
        // An atom with four neighbors
        const std::vector<int>          Z     = { 6, 9, 17, 35, 1 };
        const std::vector<ChemicalBond> bonds = { { 0, 1, 1.0 }, { 0, 2, 1.0 }, { 0, 3, 1.0 }, { 0, 4, 1.0 } };
        const std::vector<gmx::RVec>    x     = { { 0, 0, 0 }, { 0.1, 0.1, 0.1 }, { 0.1, -0.1, -0.1 },
                                                  { -0.1, 0.1, -0.1 }, { -0.1, -0.1, 0.1 } };
        const ConformationGenerator generator(Z, bonds);
        EXPECT_TRUE(generator.rotations().empty());
        EXPECT_TRUE(generator.sameIsomer(x, x));
        // The mirror image
        auto mirror = x;
        for(auto &xi : mirror)
        {
            xi[0] = -xi[0];
        }
        EXPECT_FALSE(generator.sameIsomer(x, mirror));
        EXPECT_FALSE(generator.sameIsomer(mirror, x));
        // Turned as a whole
        auto turned = x;
        for(auto &xi : turned)
        {
            xi = { xi[1], xi[2], xi[0] };
        }
        EXPECT_TRUE(generator.sameIsomer(x, turned));
        // A flat atom has no isomers
        auto flat = x;
        for(auto &xi : flat)
        {
            xi[2] = 0;
        }
        EXPECT_TRUE(generator.sameIsomer(flat, mirror));
        EXPECT_TRUE(generator.sameIsomer(flat, x));
    }
    {
        // A double bond
        const std::vector<int>          Z     = { 9, 6, 6, 9 };
        const std::vector<ChemicalBond> bonds = { { 0, 1, 1.0 }, { 1, 2, 2.0 }, { 2, 3, 1.0 } };
        const std::vector<gmx::RVec>    cis   = { { -0.07, 0.12, 0 }, { 0, 0, 0 }, { 0.134, 0, 0 }, { 0.204, 0.12, 0 } };
        auto                            trans = cis;
        trans[3][1] = -0.12;
        const ConformationGenerator generator(Z, bonds);
        EXPECT_TRUE(generator.rotations().empty());
        EXPECT_TRUE(generator.sameIsomer(cis, cis));
        EXPECT_FALSE(generator.sameIsomer(cis, trans));
        EXPECT_FALSE(generator.sameIsomer(trans, cis));
        // Out of the plane by a quarter of the width
        auto twisted = cis;
        twisted[3][2] = 0.03;
        EXPECT_TRUE(generator.sameIsomer(cis, twisted));
        // A bond that is a quarter longer or shorter, or no number at all
        auto apart = cis;
        apart[3][0] += 0.07;
        EXPECT_FALSE(generator.sameIsomer(cis, apart));
        apart[3][0] -= 0.03;
        EXPECT_TRUE(generator.sameIsomer(cis, apart));
        apart[3] = cis[2];
        apart[3][1] += 0.1;
        EXPECT_FALSE(generator.sameIsomer(cis, apart));
        apart = cis;
        apart[0][1] = std::nanf("");
        EXPECT_FALSE(generator.sameIsomer(cis, apart));
        // Without a side to start with
        auto half = cis;
        half[3][1] = 0;
        half[3][2] = 0.12;
        EXPECT_TRUE(generator.sameIsomer(half, cis));
        EXPECT_TRUE(generator.sameIsomer(half, trans));
        // The same bond as a single one turns
        const std::vector<ChemicalBond> single = { { 0, 1, 1.0 }, { 1, 2, 1.0 }, { 2, 3, 1.0 } };
        const ConformationGenerator     free(Z, single);
        EXPECT_EQ(1U, free.rotations().size());
        EXPECT_TRUE(free.sameIsomer(cis, trans));
    }
}

TEST(ConformationGeneratorTest, Generate)
{
    const Chain                 chain(7);
    const ConformationGenerator generator(chain.Z, chain.bonds);
    ASSERT_EQ(4U, generator.rotations().size());
    EXPECT_EQ(60, generator.defaultNumber());
    std::mt19937 rng(1993);
    const auto   conformations = generator.generate(chain.x, 60, &rng);
    // Each bond alone by steps of sixty degrees first, none of which overlaps
    ASSERT_GE(conformations.size(), 20U);
    EXPECT_LE(conformations.size(), 60U);
    for(int r = 0; r < 4; r++)
    {
        for(int k = 1; k <= 5; k++)
        {
            const auto &x = conformations[5*r + k - 1];
            for(int b = 0; b < 4; b++)
            {
                const double turned = torsion(x, b, b + 1, b + 2, b + 3) - torsion(chain.x, b, b + 1, b + 2, b + 3);
                EXPECT_NEAR(b == r ? std::cos(k*M_PI/3) : 1.0, std::cos(turned*M_PI/180), 1e-4)
                    << "bond " << r << " step " << k << " torsion " << b;
            }
        }
    }
    // The others have more than one bond turned
    size_t nmore = 0;
    for(size_t i = 0; i < conformations.size(); i++)
    {
        expectSameBondsAndAngles(chain, conformations[i]);
        EXPECT_FALSE(generator.overlap(conformations[i])) << i;
        EXPECT_TRUE(generator.sameIsomer(chain.x, conformations[i])) << i;
        int nturned = 0;
        for(int b = 0; b < 4; b++)
        {
            const double turned = torsion(conformations[i], b, b + 1, b + 2, b + 3) - torsion(chain.x, b, b + 1, b + 2, b + 3);
            nturned += (std::cos(turned*M_PI/180) < 1 - 1e-6) ? 1 : 0;
        }
        EXPECT_GE(nturned, 1) << i;
        if (i >= 20)
        {
            EXPECT_GE(nturned, 2) << i;
            nmore += 1;
        }
    }
    EXPECT_GT(nmore, 30U);
    // The same random numbers give the same conformations
    std::mt19937 again(1993);
    const auto   same = generator.generate(chain.x, 60, &again);
    ASSERT_EQ(conformations.size(), same.size());
    for(size_t i = 0; i < same.size(); i++)
    {
        for(size_t a = 0; a < same[i].size(); a++)
        {
            for(int m = 0; m < 3; m++)
            {
                EXPECT_EQ(conformations[i][a][m], same[i][a][m]);
            }
        }
    }
    // Too few for each bond alone: random turns of one bond or more
    std::mt19937 few(7);
    const auto   ten = generator.generate(chain.x, 10, &few);
    EXPECT_GT(ten.size(), 5U);
    EXPECT_LE(ten.size(), 10U);
    for(const auto &x : ten)
    {
        expectSameBondsAndAngles(chain, x);
        EXPECT_FALSE(generator.overlap(x));
    }
    EXPECT_TRUE(generator.generate(chain.x, 0, &few).empty());
    EXPECT_TRUE(generator.generate(chain.x, -1, &few).empty());
}

} // namespace

} // namespace alexandria
