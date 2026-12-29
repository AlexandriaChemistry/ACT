/*
 * This source file is part of the Alexandria Chemistry Toolkit.
 *
 * Copyright (C) 2026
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
 * Tests for the number of rotatable bonds and the entropy of the conformations.
 * \author David van der Spoel <david.vanderspoel@icm.uu.se>
 */
#include <gtest/gtest.h>
#include <vector>

#include "act/properties/rotatablebonds.h"
#include "gromacs/math/units.h"

namespace alexandria
{

namespace
{

//! A compound that is built from its atoms that are not hydrogens
struct Compound
{
    //! Atomic numbers
    std::vector<int>          Z;
    //! The bonds
    std::vector<ChemicalBond> bonds;

    /*! \brief Add an atom with its hydrogens
     * \param[in] z  The atomic number
     * \param[in] nh The number of hydrogens on it
     * \return the index of the atom
     */
    int atom(int z, int nh = 0)
    {
        const int index = static_cast<int>(Z.size());
        Z.push_back(z);
        for(int i = 0; i < nh; i++)
        {
            bonds.push_back({ index, static_cast<int>(Z.size()), 1.0 });
            Z.push_back(1);
        }
        return index;
    }

    /*! \brief Add an atom with its hydrogens that is bound to another atom
     * \param[in] to    The atom it is bound to
     * \param[in] z     The atomic number
     * \param[in] nh    The number of hydrogens on it
     * \param[in] order The order of the bond
     * \return the index of the atom
     */
    int atom(int to, int z, int nh, double order)
    {
        const int index = atom(z, nh);
        bond(to, index, order);
        return index;
    }

    //! Add a bond
    void bond(int ai, int aj, double order = 1.0) { bonds.push_back({ ai, aj, order }); }

    //! \return the number of rotatable bonds
    int rotatable() const { return numberOfRotatableBonds(Z, bonds); }
};

/*! \brief Make an unbranched alkane
 * \param[in] ncarbon The number of carbons
 * \param[in] nfree   The number of hydrogens that the first carbon, atom 0, lacks
 * \return the compound
 */
Compound alkane(int ncarbon, int nfree = 0)
{
    Compound c;
    int      last = -1;
    for(int i = 0; i < ncarbon; i++)
    {
        const int nh = (0 == i || ncarbon - 1 == i) ? 3 : 2;
        last = (last < 0) ? c.atom(6, (ncarbon == 1 ? 4 : nh) - nfree) : c.atom(last, 6, nh, 1.0);
    }
    return c;
}

/*! \brief Make a ring of six carbons
 * \param[in]  aromatic Benzene if true, cyclohexane otherwise
 * \param[in]  nfree    The number of carbons, the first ones, that lack one hydrogen
 * \param[out] carbons  The carbons
 * \return the compound
 */
Compound sixRing(bool aromatic, int nfree, std::vector<int> *carbons)
{
    Compound c;
    carbons->clear();
    for(int i = 0; i < 6; i++)
    {
        const int nh = (aromatic ? 1 : 2) - (i < nfree ? 1 : 0);
        carbons->push_back(c.atom(6, nh));
    }
    for(int i = 0; i < 6; i++)
    {
        c.bond((*carbons)[i], (*carbons)[(i+1) % 6], aromatic ? 1.5 : 1.0);
    }
    return c;
}

TEST(RotatableBondsTest, Alkanes)
{
    // The bond to a methyl group gives no other conformation
    EXPECT_EQ(0, alkane(1).rotatable());
    EXPECT_EQ(0, alkane(2).rotatable());
    EXPECT_EQ(0, alkane(3).rotatable());
    EXPECT_EQ(1, alkane(4).rotatable());
    EXPECT_EQ(3, alkane(6).rotatable());
    EXPECT_EQ(33, alkane(36).rotatable());
}

TEST(RotatableBondsTest, NothingToCount)
{
    EXPECT_EQ(0, numberOfRotatableBonds({}, {}));
    EXPECT_EQ(0, numberOfRotatableBonds({ 18 }, {}));
    EXPECT_EQ(0, numberOfRotatableBonds(nullptr));
    // Bonds to atoms that are not there are left out
    auto butane = alkane(4);
    butane.bond(0, 99);
    butane.bond(-1, 2);
    butane.bond(3, 3);
    EXPECT_EQ(1, butane.rotatable());
}

TEST(RotatableBondsTest, Rings)
{
    std::vector<int> ring;
    EXPECT_EQ(0, sixRing(false, 0, &ring).rotatable());
    EXPECT_EQ(0, sixRing(true, 0, &ring).rotatable());
    {
        // Toluene and methylcyclohexane
        auto toluene = sixRing(true, 1, &ring);
        toluene.atom(ring[0], 6, 3, 1.0);
        EXPECT_EQ(0, toluene.rotatable());
        auto methyl = sixRing(false, 1, &ring);
        methyl.atom(ring[0], 6, 3, 1.0);
        EXPECT_EQ(0, methyl.rotatable());
    }
    {
        // Ethylbenzene: the bond to the ring
        auto ethyl = sixRing(true, 1, &ring);
        const int ch2 = ethyl.atom(ring[0], 6, 2, 1.0);
        ethyl.atom(ch2, 6, 3, 1.0);
        EXPECT_EQ(1, ethyl.rotatable());
    }
    {
        // Biphenyl: the single bond between the rings is not in a ring
        std::vector<int> other;
        auto biphenyl = sixRing(true, 1, &ring);
        for(int i = 0; i < 6; i++)
        {
            other.push_back(biphenyl.atom(6, 0 == i ? 0 : 1));
        }
        for(int i = 0; i < 6; i++)
        {
            biphenyl.bond(other[i], other[(i+1) % 6], 1.5);
        }
        biphenyl.bond(ring[0], other[0], 1.0);
        EXPECT_EQ(1, biphenyl.rotatable());
    }
    {
        // Cyclopropane, the smallest ring
        Compound c;
        const int c1 = c.atom(6, 2);
        const int c2 = c.atom(c1, 6, 2, 1.0);
        const int c3 = c.atom(c2, 6, 2, 1.0);
        c.bond(c3, c1);
        EXPECT_EQ(0, c.rotatable());
    }
}

TEST(RotatableBondsTest, EndGroups)
{
    {
        // Ethanol: neither the methyl nor the hydroxyl group counts
        auto c = alkane(2, 1);
        c.atom(0, 8, 1, 1.0);
        EXPECT_EQ(0, c.rotatable());
    }
    {
        // 1-butanol
        auto c = alkane(4, 1);
        c.atom(0, 8, 1, 1.0);
        EXPECT_EQ(2, c.rotatable());
    }
    {
        // 2-aminoethanol
        Compound c;
        const int n  = c.atom(7, 2);
        const int c1 = c.atom(n, 6, 2, 1.0);
        const int c2 = c.atom(c1, 6, 2, 1.0);
        c.atom(c2, 8, 1, 1.0);
        EXPECT_EQ(1, c.rotatable());
    }
    {
        // 1-chloropropane has one, chloroethane none: a halogen is an end
        auto propyl = alkane(3, 1);
        propyl.atom(0, 17, 0, 1.0);
        EXPECT_EQ(1, propyl.rotatable());
        auto ethyl = alkane(2, 1);
        ethyl.atom(0, 17, 0, 1.0);
        EXPECT_EQ(0, ethyl.rotatable());
    }
    {
        // Diethyl ether
        Compound c;
        const int c1 = c.atom(6, 3);
        const int c2 = c.atom(c1, 6, 2, 1.0);
        const int o  = c.atom(c2, 8, 0, 1.0);
        const int c3 = c.atom(o, 6, 2, 1.0);
        c.atom(c3, 6, 3, 1.0);
        EXPECT_EQ(2, c.rotatable());
    }
}

TEST(RotatableBondsTest, SymmetricTops)
{
    // X-CH2-CH3 with a group X that turns into itself, or not
    const auto ethyl = [](Compound *c)
    {
        const int ch2 = c->atom(6, 2);
        c->atom(ch2, 6, 3, 1.0);
        return ch2;
    };
    {
        // 2,2-dimethylbutane: tert-butyl
        Compound c;
        const int ch2 = ethyl(&c);
        const int q   = c.atom(ch2, 6, 0, 1.0);
        for(int i = 0; i < 3; i++)
        {
            c.atom(q, 6, 3, 1.0);
        }
        EXPECT_EQ(0, c.rotatable());
    }
    {
        // 2-methylbutane: an isopropyl group has a hydrogen as well
        Compound c;
        const int ch2 = ethyl(&c);
        const int ch  = c.atom(ch2, 6, 1, 1.0);
        for(int i = 0; i < 2; i++)
        {
            c.atom(ch, 6, 3, 1.0);
        }
        EXPECT_EQ(1, c.rotatable());
    }
    {
        // 1,1,1-trifluoropropane, and with one chlorine instead of a fluorine
        for(int halogen : { 9, 17 })
        {
            Compound c;
            const int ch2 = ethyl(&c);
            const int cf3 = c.atom(ch2, 6, 0, 1.0);
            c.atom(cf3, 9, 0, 1.0);
            c.atom(cf3, 9, 0, 1.0);
            c.atom(cf3, halogen, 0, 1.0);
            EXPECT_EQ(9 == halogen ? 0 : 1, c.rotatable());
        }
    }
    {
        // 1,1,1,3,3-pentafluoropropane: only the bond to the CHF2 group
        Compound c;
        const int cf3 = c.atom(6, 0);
        for(int i = 0; i < 3; i++)
        {
            c.atom(cf3, 9, 0, 1.0);
        }
        const int ch2  = c.atom(cf3, 6, 2, 1.0);
        const int chf2 = c.atom(ch2, 6, 1, 1.0);
        c.atom(chf2, 9, 0, 1.0);
        c.atom(chf2, 9, 0, 1.0);
        EXPECT_EQ(1, c.rotatable());
    }
    {
        // Nitroethane, with either description of the nitro group
        for(double order : { 1.0, 1.5 })
        {
            Compound c;
            const int ch2 = ethyl(&c);
            const int n   = c.atom(ch2, 7, 0, 1.0);
            c.atom(n, 8, 0, 3.0 - order);
            c.atom(n, 8, 0, order);
            EXPECT_EQ(0, c.rotatable());
        }
    }
    {
        // Propanoate has a symmetric group, propanoic acid has not
        for(int nh : { 0, 1 })
        {
            Compound c;
            const int ch2 = ethyl(&c);
            const int co  = c.atom(ch2, 6, 0, 1.0);
            c.atom(co, 8, 0, 2.0);
            c.atom(co, 8, nh, 1.0);
            EXPECT_EQ(nh, c.rotatable());
        }
    }
    {
        // N,N-dimethylethanamine: the nitrogen is not planar, and with
        // its lone pair the two methyl groups do not make a symmetric top
        Compound c;
        const int ch2 = ethyl(&c);
        const int n   = c.atom(ch2, 7, 0, 1.0);
        c.atom(n, 6, 3, 1.0);
        c.atom(n, 6, 3, 1.0);
        EXPECT_EQ(1, c.rotatable());
    }
    {
        // Ethanesulfonate
        Compound c;
        const int ch2 = ethyl(&c);
        const int s   = c.atom(ch2, 16, 0, 1.0);
        c.atom(s, 8, 0, 2.0);
        c.atom(s, 8, 0, 2.0);
        c.atom(s, 8, 0, 1.0);
        EXPECT_EQ(0, c.rotatable());
    }
}

TEST(RotatableBondsTest, LinearAtoms)
{
    {
        // Butanenitrile: the bond to the nitrile carbon does not count
        Compound c;
        const int c1 = c.atom(6, 3);
        const int c2 = c.atom(c1, 6, 2, 1.0);
        const int c3 = c.atom(c2, 6, 2, 1.0);
        const int cn = c.atom(c3, 6, 0, 1.0);
        c.atom(cn, 7, 0, 3.0);
        EXPECT_EQ(1, c.rotatable());
    }
    {
        // Hex-3-yne
        Compound c;
        const int c1 = c.atom(6, 3);
        const int c2 = c.atom(c1, 6, 2, 1.0);
        const int c3 = c.atom(c2, 6, 0, 1.0);
        const int c4 = c.atom(c3, 6, 0, 3.0);
        const int c5 = c.atom(c4, 6, 2, 1.0);
        c.atom(c5, 6, 3, 1.0);
        EXPECT_EQ(0, c.rotatable());
    }
    {
        // Penta-2,3-diene: the middle carbon of the allene is linear,
        // and the other bonds go to methyl groups
        Compound c;
        const int c1 = c.atom(6, 3);
        const int c2 = c.atom(c1, 6, 1, 1.0);
        const int c3 = c.atom(c2, 6, 0, 2.0);
        const int c4 = c.atom(c3, 6, 1, 2.0);
        c.atom(c4, 6, 3, 1.0);
        EXPECT_EQ(0, c.rotatable());
    }
    {
        // Diethyl sulfone: the sulfur has two double bonds and is not linear
        Compound c;
        const int c1 = c.atom(6, 3);
        const int c2 = c.atom(c1, 6, 2, 1.0);
        const int s  = c.atom(c2, 16, 0, 1.0);
        c.atom(s, 8, 0, 2.0);
        c.atom(s, 8, 0, 2.0);
        const int c3 = c.atom(s, 6, 2, 1.0);
        c.atom(c3, 6, 3, 1.0);
        EXPECT_EQ(2, c.rotatable());
    }
}

TEST(RotatableBondsTest, AmidesAndEsters)
{
    // CH3-C(=X)-Y-CH2-CH3
    const auto compound = [](int x, int y, int nhy)
    {
        Compound c;
        const int c1 = c.atom(6, 3);
        const int co = c.atom(c1, 6, 0, 1.0);
        c.atom(co, x, 0, 2.0);
        const int yy = c.atom(co, y, nhy, 1.0);
        const int c2 = c.atom(yy, 6, 2, 1.0);
        c.atom(c2, 6, 3, 1.0);
        return c;
    };
    // N-ethylacetamide: the amide bond does not count, the next one does
    EXPECT_EQ(1, compound(8, 7, 1).rotatable());
    // The thioamide likewise
    EXPECT_EQ(1, compound(16, 7, 1).rotatable());
    // Ethyl acetate: both bonds of the oxygen
    EXPECT_EQ(2, compound(8, 8, 0).rotatable());
    // Pentan-2-one
    EXPECT_EQ(2, compound(8, 6, 2).rotatable());
}

TEST(RotatableBondsTest, DoubleBondsDoNotRotate)
{
    // Hex-3-ene has the two bonds next to the double bond, hexane three
    Compound c;
    const int c1 = c.atom(6, 3);
    const int c2 = c.atom(c1, 6, 2, 1.0);
    const int c3 = c.atom(c2, 6, 1, 1.0);
    const int c4 = c.atom(c3, 6, 1, 2.0);
    const int c5 = c.atom(c4, 6, 2, 1.0);
    c.atom(c5, 6, 3, 1.0);
    EXPECT_EQ(2, c.rotatable());
}

TEST(ConformationalEntropyTest, GasConstantForEachBond)
{
    EXPECT_EQ(0.0, conformationalEntropy(0));
    EXPECT_EQ(0.0, conformationalEntropy(-2));
    EXPECT_DOUBLE_EQ(RGAS, conformationalEntropy(1));
    EXPECT_DOUBLE_EQ(33*RGAS, conformationalEntropy(33));
    EXPECT_NEAR(8.314462618, conformationalEntropy(1), 1e-8);
}

} // namespace

} // namespace alexandria
