/*
 * This source file is part of the Alexandria program.
 *
 * Copyright (C) 2021-2026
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

#include "actpre.h"

#include <cmath>
#include <cstdlib>
#include <gtest/gtest.h>
#include <set>
#include <string>
#include <vector>

#include "act/basics/interactiontype.h"
#include "act/basics/msg_handler.h"
#include "act/molprop/topologyentry.h"
#include "act/topology/topology.h"
#include "gromacs/math/vectypes.h"
#include "gromacs/utility/exceptions.h"
#include "gromacs/utility/stringutil.h"
#include "testutils/cmdlinetest.h"
#include "testutils/refdata.h"

namespace alexandria
{

class TopologyTest : public gmx::test::CommandLineTestBase
{
protected:
    MsgHandler             msghandler_;
    std::vector<Bond>      bonds_;
    std::vector<gmx::RVec> x_, y_;
    //! Constructor that does initialization and reads an input file
    TopologyTest()
    {
        bonds_ = {
            { Bond(1, 2, 1.0) },
            { Bond(2, 3, 2.0) },
            { Bond(2, 4, 1.0) },
            { Bond(4, 5, 1.0) },
            { Bond(5, 6, 1.0) },
            { Bond(6, 1, 1.0) },
        };
        x_ = {
            { 0.0, 0.0, 0.0 },
            { 0.0, 0.0, 0.0 },
            { 1.0, 0.0, 0.0 },
            { 1.6, 0.3, 0.0 },
            { 1.3,-0.6, 0.0 },
            { 1.3, 0.6, 0.0 },
            { 0.6, 0.3, 0.0 },
        };
        y_ = {
            { 0.0, 0.0, 0.0 },
            { 0.0, 0.0, 0.0 },
            { 1.0, 0.0, 0.0 },
            { 2.0, 0.0, 0.0 },
            { 1.6,-0.6, 0.0 },
            { 1.2, 0.6, 0.0 },
            { 0.6, 0.3, 0.0 },
        };
    }

    //! Static initiation, only run once every test.
    static void SetUpTestCase()
    {
    }
    
    //! Do the actual testing
    void testTopology ()
    {
    }

    //! Test the generation of angles
    void testAngles (const std::vector<gmx::RVec> &xx)
    {
        gmx::test::TestReferenceChecker myCheck(this->rootChecker());
        Topology top;
        top.init(bonds_);
        top.makeAngles(&msghandler_, nullptr, xx, 175.0);
        auto &angles = top.entry(InteractionType::ANGLES);
        myCheck.checkInteger(angles.size(), "#angles");
        std::vector<std::string> astrings;
        for(auto &a: angles)
        {
            auto &ai = a->atomIndices();
            astrings.push_back(gmx::formatString("%d-%d-%d", ai[0], ai[1], ai[2]));
        }
        myCheck.checkSequence(astrings.begin(), astrings.end(), "Angle");
    }

    //! Test the generation of linear angles
    void testLinearAngles (const std::vector<gmx::RVec> &xx)
    {
        gmx::test::TestReferenceChecker myCheck(this->rootChecker());
        Topology top;
        top.init(bonds_);
        top.makeAngles(&msghandler_, nullptr, xx, 175.0);
        {
            auto &angles = top.entry(InteractionType::ANGLES);
            myCheck.checkInteger(angles.size(), "#angles");
            std::vector<std::string> astrings;
            for(auto &a: angles)
            {
                auto &ai = a->atomIndices();
                astrings.push_back(gmx::formatString("%d-%d-%d", ai[0], ai[1], ai[2]));
            }
            myCheck.checkSequence(astrings.begin(), astrings.end(), "Angle");
        }
        {
            auto &linangles = top.entry(InteractionType::LINEAR_ANGLES);
            std::vector<std::string> lastrings;
            for(auto &a: linangles)
            {
                auto &ai = a->atomIndices();
                lastrings.push_back(gmx::formatString("%d-%d-%d", ai[0], ai[1], ai[2]));
            }
            myCheck.checkSequence(lastrings.begin(), lastrings.end(), "LinearAngle");
        }
    }

    //! Test the generation of impropers
    void testImpropers (double PlanarAngleMax)
    {
        gmx::test::TestReferenceChecker myCheck(this->rootChecker());
        Topology top;
        top.init(bonds_);
        top.makeImpropers(&msghandler_, nullptr, x_, PlanarAngleMax);
        auto &imps = top.entry(InteractionType::IMPROPER_DIHEDRALS);
        myCheck.checkInteger(imps.size(), "#impropers");
        std::vector<std::string> astrings;
        for(auto &a: imps)
        {
            auto &ai = a->atomIndices();
            astrings.push_back(gmx::formatString("%d-%d-%d-%d", ai[0], ai[1], ai[2], ai[3]));
        }
        myCheck.checkSequence(astrings.begin(), astrings.end(), "Improper");
    }

    //! Test the generation of propers
    void testPropers (const std::vector<gmx::RVec> &xx)
    {
        gmx::test::TestReferenceChecker myCheck(this->rootChecker());
        Topology top;
        top.init(bonds_);
        top.makeAngles(&msghandler_, nullptr, xx, 175.0);
        top.makePropers(&msghandler_, nullptr);
        auto &imps = top.entry(InteractionType::PROPER_DIHEDRALS);
        myCheck.checkInteger(imps.size(), "#propers");
        std::vector<std::string> astrings;
        for(auto &a: imps)
        {
            auto &ai = a->atomIndices();
            astrings.push_back(gmx::formatString("%d-%d-%d-%d", ai[0], ai[1], ai[2], ai[3]));
        }
        myCheck.checkSequence(astrings.begin(), astrings.end(), "Proper");
    }

    /*! \brief Make the angles and the proper dihedrals of a molecule
     * The atoms are put on a helix, such that no angle is linear.
     * \param[in] natom The number of atoms
     * \param[in] bonds The bonds
     * \return the atoms of each proper dihedral
     */
    std::vector<std::vector<int>> propersOf(int natom, const std::vector<Bond> &bonds)
    {
        std::vector<gmx::RVec> xx;
        for(int i = 0; i < natom; i++)
        {
            xx.emplace_back(static_cast<real>(std::cos(1.0*i)),
                            static_cast<real>(std::sin(1.0*i)),
                            static_cast<real>(0.3*i));
        }
        Topology top;
        top.init(bonds);
        top.makeAngles(&msghandler_, nullptr, xx, 175.0);
        top.makePropers(&msghandler_, nullptr);
        std::vector<std::vector<int>> propers;
        if (top.hasEntry(InteractionType::PROPER_DIHEDRALS))
        {
            for(const auto &p : top.entry(InteractionType::PROPER_DIHEDRALS))
            {
                propers.push_back(p->atomIndices());
            }
        }
        return propers;
    }

    /*! \brief Check the proper dihedrals of a molecule
     * Each dihedral must consist of four different atoms, and there must
     * be one for each pair of a neighbor of the one atom and a neighbor of
     * the other atom of a bond, except when the two neighbors are the same
     * atom, as in a three-membered ring.
     * \param[in] natom    The number of atoms
     * \param[in] bonds    The bonds
     * \param[in] expected The number of proper dihedrals counted by hand
     */
    void checkPropers(int natom, const std::vector<Bond> &bonds, size_t expected)
    {
        const auto propers = propersOf(natom, bonds);
        EXPECT_EQ(propers.size(), expected);
        std::vector<std::set<int>> neighbors(natom);
        for(const auto &b : bonds)
        {
            neighbors[b.aI()].insert(b.aJ());
            neighbors[b.aJ()].insert(b.aI());
        }
        std::set<std::vector<int>> independent;
        for(const auto &b : bonds)
        {
            const int j = b.aI();
            const int k = b.aJ();
            for(const int i : neighbors[j])
            {
                for(const int l : neighbors[k])
                {
                    if (i != k && l != j && i != l)
                    {
                        // The same dihedral in the other direction is the same one
                        independent.insert(i < l ? std::vector<int>{ i, j, k, l } :
                                           std::vector<int>{ l, k, j, i });
                    }
                }
            }
        }
        std::set<std::vector<int>> found;
        for(const auto &p : propers)
        {
            ASSERT_EQ(p.size(), 4u);
            const std::set<int> different(p.begin(), p.end());
            EXPECT_EQ(different.size(), 4u) << "Proper dihedral " << p[0] << "-" << p[1] << "-"
                                            << p[2] << "-" << p[3] << " has an atom twice";
            found.insert(p[0] < p[3] ? p : std::vector<int>{ p[3], p[2], p[1], p[0] });
        }
        // No dihedral twice, and the same ones as counted from the neighbors
        EXPECT_EQ(found.size(), propers.size());
        EXPECT_EQ(found, independent);
    }

    void testInteraction(InteractionType            itype,
                         const TopologyEntryVector &entry)
    {
        gmx::test::TestReferenceChecker myCheck(this->rootChecker());
        Topology top;
        top.init(bonds_);
        top.addEntry(itype, entry);
        auto &imps = top.entry(itype);
        myCheck.checkInteger(imps.size(), "#custom");
        std::vector<std::string> astrings;
        for(auto &a: imps)
        {
            std::string astring;
            for(auto &ai : a->atomIndices())
            {
                if (!astring.empty())
                {
                    astring += "-";
                }
                astring += gmx::formatString("%d", ai);
            }
            astrings.push_back(astring);
        }
        myCheck.checkSequence(astrings.begin(), astrings.end(), interactionTypeToString(itype).c_str());
        
    }
    
    //! Clean the test data.
    static void TearDownTestCase()
    {
    }
    
};

TEST_F (TopologyTest, OneBond){
    const Bond b(2, 3, 2.0);
    EXPECT_TRUE(b.aI() == 2);
    EXPECT_FALSE(b.aJ() == 2);
    EXPECT_TRUE(b.bondOrder() == 2.0);
}

TEST_F (TopologyTest, FindBond){
    Topology top;
    top.init(bonds_);
    for(const auto &b : bonds_)
    {
        const auto bb = top.findBond(b.aI(), b.aJ());
        EXPECT_TRUE(bb.bondOrder() == b.bondOrder());
    }
}

TEST_F (TopologyTest, DontFindBond){
    Topology top;
    top.init(bonds_);
    EXPECT_THROW((void) top.findBond(8, 9), gmx::InternalError);
}

TEST_F (TopologyTest, OneAngle) {
    const Bond bij(1, 2, 1);
    const Bond bjk(2, 3, 2);
    const Bond bkl(3, 4, 3);
    const Angle a(bij, bjk);
    EXPECT_FALSE(a.isLinear());
    EXPECT_THROW(Angle(bij, bkl), gmx::InvalidInputError);
}

TEST_F (TopologyTest, MakeAngles){
    testLinearAngles(x_);
}

TEST_F (TopologyTest, MakeLinearAngles){
    testLinearAngles(y_);
}

TEST_F (TopologyTest, MakeImpropers){
    testImpropers(5.0);
}

TEST_F (TopologyTest, MakePropers){
    testPropers(x_);
}

TEST_F (TopologyTest, MakePropersLinearAngles){
    testPropers(y_);
}

TEST_F (TopologyTest, ProperNeedsFourAtoms) {
    const Bond bij(1, 2, 1);
    const Bond bjk(2, 3, 1);
    const Bond bkl(3, 4, 1);
    const Bond bki(3, 1, 1);
    EXPECT_NO_THROW(Proper(bij, bjk, bkl));
    // The three bonds of a three-membered ring
    EXPECT_THROW(Proper(bij, bjk, bki), gmx::InvalidInputError);
}

TEST_F (TopologyTest, PropersButane) {
    // Carbon chain only, one dihedral
    checkPropers(4, { Bond(0, 1, 1), Bond(1, 2, 1), Bond(2, 3, 1) }, 1);
}

TEST_F (TopologyTest, PropersEthane) {
    // Three hydrogen atoms at each side, nine dihedrals
    checkPropers(8, { Bond(0, 1, 1),
                      Bond(0, 2, 1), Bond(0, 3, 1), Bond(0, 4, 1),
                      Bond(1, 5, 1), Bond(1, 6, 1), Bond(1, 7, 1) }, 9);
}

TEST_F (TopologyTest, PropersThreeRing) {
    // The ring atoms alone: three angles but no dihedral
    checkPropers(3, { Bond(0, 1, 1), Bond(1, 2, 1), Bond(2, 0, 1) }, 0);
}

TEST_F (TopologyTest, PropersCyclopropane) {
    // 12 H-C-C-H and 12 C-C-C-H, no C-C-C-C
    checkPropers(9, { Bond(0, 1, 1), Bond(1, 2, 1), Bond(2, 0, 1),
                      Bond(0, 3, 1), Bond(0, 4, 1),
                      Bond(1, 5, 1), Bond(1, 6, 1),
                      Bond(2, 7, 1), Bond(2, 8, 1) }, 24);
}

TEST_F (TopologyTest, PropersFourRing) {
    // The ring atoms alone: one dihedral for each bond
    checkPropers(4, { Bond(0, 1, 1), Bond(1, 2, 1), Bond(2, 3, 1), Bond(3, 0, 1) }, 4);
}

TEST_F (TopologyTest, PropersBicyclobutane) {
    // Two three-membered rings that share the bond 0-1. Two dihedrals
    // around that bond (2-0-1-3 and 3-0-1-2) and one around each of the
    // other four bonds (3-0-2-1, 3-1-2-0, 2-0-3-1 and 2-1-3-0).
    checkPropers(4, { Bond(0, 1, 1), Bond(0, 2, 1), Bond(1, 2, 1),
                      Bond(0, 3, 1), Bond(1, 3, 1) }, 6);
}

TEST_F (TopologyTest, AddPolarization){
    const TopologyEntryVector pols = {
        Bond(1, 2, 1.0),
        Bond(3, 4, 1.0)
    };
    testInteraction(InteractionType::POLARIZATION, pols); 
}

TEST_F (TopologyTest, AddVsite2){
    const TopologyEntryVector vs2 = {
        Vsite2(1, 2, 0),
    };
    testInteraction(InteractionType::VSITE2, vs2); 
}

TEST_F (TopologyTest, AddVsite3out){
    const TopologyEntryVector vs3 = {
        Vsite3(1, 2, 3, 0),
    };
    testInteraction(InteractionType::VSITE3OUT, vs3); 
}

TEST_F (TopologyTest, AddVsite3fad){
    const TopologyEntryVector vs3 = {
        Vsite3(1, 3, 5, 0),
    };
    testInteraction(InteractionType::VSITE3FAD, vs3); 
}

} // namespace alexandria
