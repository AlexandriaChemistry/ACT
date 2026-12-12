/*
 * This source file is part of the Alexandria Chemistry Toolkit.
 *
 * Copyright (C) 2023-2026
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
/*! \internal \file
 * \brief
 * Implements test of bonded force routines
 *
 * \author David van der Spoel <david.vanderspoel@icm.uu.se>
 * \author A. Najla Hosseini <atiyeh.hosseini@icm.uu.se>
 * \ingroup group_forces_tests
 */
#include "actpre.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <gtest/gtest.h>
#include <set>
#include <string>
#include <utility>
#include <vector>

#include "../vsitehandler.h"
#include "act/basics/act_particle.h"
#include "act/basics/coordinate.h"
#include "act/basics/identifier.h"
#include "act/basics/interactiontype.h"
#include "act/basics/msg_handler.h"
#include "act/forcefield/forcefield_parametername.h"
#include "act/forcefield/potential.h"
#include "act/forces/forcecomputer.h"
#include "act/import/import.h"
#include "act/molprop/experiment.h"
#include "act/molprop/molprop.h"
#include "act/molprop/topologyentry.h"
#include "act/testutils/forcefield_utils.h"
#include "act/topology/actatom.h"
#include "act/topology/actmol.h"
#include "act/topology/actmol_low.h"
#include "act/topology/topology.h"
#include "gromacs/math/vec.h"
#include "gromacs/math/vectypes.h"
#include "gromacs/utility/real.h"
#include "gromacs/utility/stringutil.h"
#include "testutils/cmdlinetest.h"
#include "testutils/refdata.h"
#include "testutils/testasserts.h"
#include "testutils/testfilemanager.h"

namespace alexandria
{

namespace
{

class VsiteHandlerTest : public gmx::test::CommandLineTestBase
{
protected:
    bool setup(const std::string &ff,
               const std::string &molName,
               ACTMol            *mol)
    {
        const std::string fileName = gmx::formatString("molecules/%s.sdf", molName.c_str());
        return setupFile(ff, gmx::test::TestFileManager::getInputFilePath(fileName), mol);
    }

    //! Read a molecule from a file and generate the topology
    bool setupFile(const std::string &ff,
                   const std::string &dataName,
                   ACTMol            *mol)
    {
        // Get forcefield
        auto pd  = getForceField(ff);
        
        std::vector<alexandria::MolProp> molprops;
        bool   userqtot   = false;
        double qtot_babel = 0;
        const char           *conf      = (char *)"minimum";
        MsgHandler msghandler;
        msghandler.setPrintLevel(ACTStatus::Warning);
        importFile(&msghandler, pd, dataName, &molprops,
                   conf, JobType::OPT, userqtot ,&qtot_babel,
                   true);
        EXPECT_TRUE(msghandler.ok());
        EXPECT_TRUE(molprops.size() == 1);
        if (molprops.size() != 1)
        {
            return false;
        }
        auto &molprop = molprops[0];
        const alexandria::ACTMol         mp_;

        mol->Merge(&molprop);
        // Uncomment in case of issues
        // msghandler.setPrintLevel(ACTStatus::Debug);
        // Generate charges and topology
        mol->GenerateTopology(&msghandler, pd, missingParameters::Ignore);

        return msghandler.ok();
    }
    void testX(const std::string &ff,
               const std::string &molName)
    {
        ACTMol mp_;

        bool ok = setup(ff, molName, &mp_);
        EXPECT_TRUE(ok);
        if (ok)
        {
            std::vector<gmx::RVec> coords = mp_.xOriginal();

            const VsiteHandler vh;
            vh.constructPositions(mp_.topology(), &coords);

            gmx::test::TestReferenceChecker checker_(this->rootChecker());
            const auto tolerance = gmx::test::relativeToleranceAsFloatingPoint(1.0, GMX_DOUBLE ? 1e-10 : 5e-2);
            checker_.setDefaultTolerance(tolerance);
            auto  myatoms = mp_.topology()->atoms();
            const char *xyz[DIM] = { "X", "Y", "Z" };
            for(size_t i = 0; i < coords.size(); i++)
            {
                for(int m = 0; m < DIM; m++)
                {
                    const auto label = gmx::formatString("coords[%s-%zu][%s]", myatoms[i].name().c_str(), i, xyz[m]);
                    checker_.checkReal(coords[i][m], label.c_str());
                }
            }
        }
    }
    /*! \brief Construct the four particle virtual sites of a compound
     * \param[in]  file   Structure file
     * \param[out] mol    The compound
     * \param[out] coords The coordinates with the virtual sites
     */
    void constructVsite4(const std::string &file, ACTMol *mol, std::vector<gmx::RVec> *coords)
    {
        ASSERT_TRUE(setupFile("ACS-pg-vs3", file, mol));
        *coords = mol->xOriginal();
        const VsiteHandler vh;
        vh.constructPositions(mol->topology(), coords);
    }

    //! \return the elements of the constructing atoms of a virtual site
    template <typename Entry>
    static std::string elements(const Topology *top, const Entry &entry)
    {
        std::string elem;
        auto        ai = entry->atomIndices();
        for (size_t i = 0; i + 1 < ai.size(); i++)
        {
            elem += top->atoms()[ai[i]].element();
        }
        return elem;
    }

    //! \return the distance between two particles
    static double distance(const std::vector<gmx::RVec> &x, int i, int j)
    {
        gmx::RVec dx;
        rvec_sub(x[i], x[j], dx);
        return norm(dx);
    }

    void testF(const std::string &ff,
               const std::string &molName)
    {
        ACTMol mp_;
        bool ok = setup(ff, molName, &mp_);
        EXPECT_TRUE(ok);
        if (ok)
        {
            std::vector<gmx::RVec> coords = mp_.xOriginal();

            const VsiteHandler vh;
            vh.constructPositions(mp_.topology(), &coords);
            const gmx::RVec fzero = { 0, 0, 0 };
            std::vector<gmx::RVec> forces(coords.size(), fzero);
            auto  myatoms = mp_.topology()->atoms();
            size_t i = 0;
            int    m = 0;
            for (const auto &a : myatoms)
            {
                if (a.pType() == ActParticle::Vsite)
                {
                    forces[i][m] = 1;
                    m = (m+1) % DIM;
                }
                i += 1;
            }
            vh.distributeForces(mp_.topology(), coords, &forces);
            gmx::test::TestReferenceChecker checker_(this->rootChecker());
            const auto tolerance = gmx::test::relativeToleranceAsFloatingPoint(1.0, GMX_DOUBLE ? 1e-10 : 5e-2);
            checker_.setDefaultTolerance(tolerance);
            const char *xyz[DIM] = { "X", "Y", "Z" };

            for(size_t i = 0; i < forces.size(); i++)
            {
                for(int m = 0; m < DIM; m++)
                {
                    const auto label = gmx::formatString("forces[%s-%zu][%s]", myatoms[i].name().c_str(), i, xyz[m]);
                    checker_.checkReal(forces[i][m], label.c_str());
                }
            }
        }
    }

    /*! \brief Check the distribution of forces on virtual sites by finite differences
     *
     * A constant force F_v on each virtual site corresponds to the energy
     * E = -sum_v F_v . x_v(x), where the virtual site positions x_v depend on
     * the positions x of the atoms. The force on atom a is then
     * -dE/dx_a = sum_v F_v . dx_v/dx_a, which is computed numerically.
     * \param[in] ff       The force field
     * \param[in] dataName The molecule file
     * \param[in] vsites   The virtual site types that should be present
     */
    void testSpread(const std::string                 &ff,
                    const std::string                 &dataName,
                    const std::set<InteractionType>   &vsites)
    {
        ACTMol mol;
        ASSERT_TRUE(setupFile(ff, dataName, &mol));
        auto top = mol.topology();
        // The virtual site types in the topology
        std::set<InteractionType> found;
        for (const auto &entry : top->entries())
        {
            if (isVsite(entry.first) && !entry.second.empty())
            {
                found.insert(entry.first);
            }
        }
        const auto names = [](const std::set<InteractionType> &its)
        {
            std::string str;
            for (auto it : its)
            {
                str += interactionTypeToString(it) + " ";
            }
            return str;
        };
        EXPECT_EQ(names(vsites), names(found));
        VsiteHandler vh;
        std::vector<gmx::RVec> coords = mol.xOriginal();
        vh.constructPositions(top, &coords);
        // A different force on each virtual site
        const auto &atoms = top->atoms();
        std::vector<gmx::RVec> fvsite(coords.size(), { 0, 0, 0 });
        int nvsite = 0;
        for (size_t i = 0; i < atoms.size(); i++)
        {
            if (atoms[i].pType() == ActParticle::Vsite)
            {
                nvsite += 1;
                fvsite[i] = { static_cast<real>(1.0*nvsite), -0.5, static_cast<real>(0.25*nvsite) };
            }
        }
        ASSERT_GT(nvsite, 0);
        std::vector<gmx::RVec> forces = fvsite;
        vh.distributeForces(top, coords, &forces);
        // Energy as a function of the coordinates
        auto energy = [&](std::vector<gmx::RVec> x)
        {
            vh.constructPositions(top, &x);
            double e = 0;
            for (size_t i = 0; i < x.size(); i++)
            {
                e -= iprod(fvsite[i], x[i]);
            }
            return e;
        };
        // Central differences of fourth order. In single precision the step
        // is larger, since the rounding error of the energy is divided by
        // it, and a power of two, such that the displaced coordinates are
        // exact.
        double h = GMX_DOUBLE ? 1e-6 : 1.0/256;
        for (size_t i = 0; i < atoms.size(); i++)
        {
            for (int m = 0; m < DIM; m++)
            {
                if (atoms[i].pType() == ActParticle::Vsite)
                {
                    // The force has been moved to the atoms
                    EXPECT_EQ(0, forces[i][m]) << "vsite " << i;
                    continue;
                }
                const auto shifted = [&](double dx)
                {
                    auto xs = coords;
                    xs[i][m] += dx;
                    return energy(xs);
                };
                double fnum = -(8*(shifted(h) - shifted(-h)) - (shifted(2*h) - shifted(-2*h)))/(12*h);
                EXPECT_NEAR(fnum, forces[i][m], gmx::test::precisionTolerance(1e-5, 1e-4))
                    << "atom " << i << " " << atoms[i].name() << " dim " << m;
            }
        }
    }
};

TEST_F (VsiteHandlerTest, SpreadVsite2HF)
{
    testSpread("ACS-pg-vs2", gmx::test::TestFileManager::getInputFilePath("molecules/hydrogen-fluoride.sdf"),
               { InteractionType::VSITE1, InteractionType::VSITE2 });
}

TEST_F (VsiteHandlerTest, SpreadVsite3Water)
{
    testSpread("ACS-pg-vs3", gmx::test::TestFileManager::getInputFilePath("molecules/water.sdf"),
               { InteractionType::VSITE3, InteractionType::VSITE3OUT });
}

TEST_F (VsiteHandlerTest, SpreadVsite3SWater)
{
    testSpread("water_hyperpol2", gmx::test::TestFileManager::getInputFilePath("molecules/water.sdf"),
               { InteractionType::VSITE3S });
}

TEST_F (VsiteHandlerTest, SpreadVsite3FDWater)
{
    testSpread("ACS-v3fds", gmx::test::TestFileManager::getInputFilePath("molecules/water.sdf"),
               { InteractionType::VSITE3FD });
}

TEST_F (VsiteHandlerTest, SpreadVsite3FADWater)
{
    testSpread("ACS-v3fad", gmx::test::TestFileManager::getInputFilePath("molecules/water.sdf"),
               { InteractionType::VSITE3FAD });
}

// Test: The force field ACS-v3fad has a VSITE3FAD site on H~O~H, which is
// attached to the first atom, such that water gets one site on each
// hydrogen, at 0.03 nm from it and at 110 degrees with the bond to the
// oxygen, in the plane of the molecule
TEST_F (VsiteHandlerTest, Vsite3FADWater)
{
    ACTMol mol;
    ASSERT_TRUE(setup("ACS-v3fad", "water", &mol));
    const auto *top    = mol.topology();
    auto        coords = mol.xOriginal();
    const VsiteHandler vh;
    vh.constructPositions(top, &coords);
    ASSERT_TRUE(top->hasEntry(InteractionType::VSITE3FAD));
    const auto &sites = top->entry(InteractionType::VSITE3FAD);
    ASSERT_EQ(2u, sites.size());
    std::set<int> hydrogens;
    const double  toler = gmx::test::precisionTolerance(1e-10, 1e-5);
    for (const auto &site : sites)
    {
        const auto ai = site->atomIndices();
        ASSERT_EQ(4u, ai.size());
        EXPECT_EQ("HOH", elements(top, site));
        hydrogens.insert(ai[0]);
        EXPECT_NEAR(0.03, distance(coords, ai[3], ai[0]), toler);
        gmx::RVec xiv, xij, xjk, normal;
        rvec_sub(coords[ai[3]], coords[ai[0]], xiv);
        rvec_sub(coords[ai[1]], coords[ai[0]], xij);
        rvec_sub(coords[ai[2]], coords[ai[1]], xjk);
        EXPECT_NEAR(std::cos(110*M_PI/180), iprod(xiv, xij)/(norm(xiv)*norm(xij)), toler);
        cprod(xij, xjk, normal);
        EXPECT_NEAR(0, iprod(normal, xiv)/(norm(normal)*norm(xiv)), toler);
    }
    EXPECT_EQ(2u, hydrogens.size()) << "one site on each hydrogen";
}

TEST_F (VsiteHandlerTest, VSite2HF)
{
    testX("ACS-pg-vs2", "hydrogen-fluoride");
}

TEST_F (VsiteHandlerTest, VSite2HBr)
{
    testX("ACS-pg-vs2", "hydrogen-bromide");
}

TEST_F (VsiteHandlerTest, VSite3H20)
{
    testX("ACS-pg-vs3", "water");
}

TEST_F (VsiteHandlerTest, VSite2HFForce)
{
    testF("ACS-pg-vs2", "hydrogen-fluoride");
}

TEST_F (VsiteHandlerTest, VSite2HBrForce)
{
    testF("ACS-pg-vs2", "hydrogen-bromide");
}

TEST_F (VsiteHandlerTest, VSite3H20Force)
{
    testF("ACS-pg-vs3", "water");
}

// Test: The virtual site of ammonia with three symmetric hydrogens is at
// the same distance from each of them
TEST_F (VsiteHandlerTest, Vsite4S3Ammonia)
{
    ACTMol                 mol;
    std::vector<gmx::RVec> x;
    constructVsite4(gmx::test::TestFileManager::getInputFilePath("molecules/ammonia.sdf"),
                    &mol, &x);
    auto top = mol.topology();
    ASSERT_TRUE(top->hasEntry(InteractionType::VSITE4S3));
    EXPECT_FALSE(top->hasEntry(InteractionType::VSITE4));
    EXPECT_FALSE(top->hasEntry(InteractionType::VSITE4S));
    auto &vs = top->entry(InteractionType::VSITE4S3);
    ASSERT_EQ(1u, vs.size());
    EXPECT_EQ("NHHH", elements(top, vs[0]));
    auto ai = vs[0]->atomIndices();
    for (int h = 2; h <= 3; h++)
    {
        // The N-H bonds of the structure differ by up to 3e-5 nm, an
        // asymmetric construction is off by 0.16 nm
        EXPECT_NEAR(distance(x, ai[4], ai[1]), distance(x, ai[4], ai[h]), 1e-4) << "hydrogen " << h;
    }
}

// Test: Methylamine has a virtual site with an amine hydrogen, the other
// amine hydrogen and the carbon, and one with the carbon and the two
// symmetric amine hydrogens, which is at the same distance from both
TEST_F (VsiteHandlerTest, Vsite4Methylamine)
{
    ACTMol                 mol;
    std::vector<gmx::RVec> x;
    constructVsite4(gmx::test::TestFileManager::getInputFilePath("molecules/methylamine.sdf"), &mol, &x);
    auto top = mol.topology();
    EXPECT_FALSE(top->hasEntry(InteractionType::VSITE4S3));
    ASSERT_TRUE(top->hasEntry(InteractionType::VSITE4));
    ASSERT_EQ(1u, top->entry(InteractionType::VSITE4).size());
    EXPECT_EQ("NHHC", elements(top, top->entry(InteractionType::VSITE4)[0]));
    ASSERT_TRUE(top->hasEntry(InteractionType::VSITE4S));
    auto &vs = top->entry(InteractionType::VSITE4S);
    ASSERT_EQ(1u, vs.size());
    EXPECT_EQ("NCHH", elements(top, vs[0]));
    auto ai = vs[0]->atomIndices();
    EXPECT_NEAR(distance(x, ai[4], ai[2]), distance(x, ai[4], ai[3]), 1e-8);
    // In the mirror plane of the molecule
    EXPECT_NEAR(0, x[ai[4]][YY], 1e-8);
}

TEST(Vsite1, HF)
{
    const std::string forcefield("ACS-pg-vs2");
    // Get forcefield
    auto pd  = getForceField(forcefield);

    const auto fh = Identifier({ "f", "v1f1" }, { 9 }, CanSwap::Yes);

    auto itype = InteractionType::VSITE1;
    EXPECT_TRUE(pd->interactionPresent(itype));
    auto fs = pd->findForcesConst(itype);
    // Compare values
    EXPECT_TRUE(fs.parameterExists(fh));
    auto vsite1_name = potentialToParameterName(Potential::VSITE1);
    auto param_fh = fs.findParameterType(fh, vsite1_name[vsite1A]);
    EXPECT_TRUE(param_fh->internalValue() == 1);
    const auto fh2 = Identifier({ "g", "v2f1" }, { 9 }, CanSwap::Yes);
    EXPECT_FALSE(fs.parameterExists(fh2));
    
}

TEST(Vsite2, HF)
{
    const std::string forcefield("ACS-pg-vs2");
    // Get forcefield
    auto pd  = getForceField(forcefield);

    const auto fh = Identifier({ "f_b", "h_b", "v2" }, { 1, 9 }, CanSwap::Vsite2);
    const auto hf = Identifier({ "h_b", "f_b", "v2" }, { 1, 9 }, CanSwap::Vsite2);
    // Compare identifiers
    EXPECT_TRUE(fh == hf);
    auto itype = InteractionType::VSITE2;
    EXPECT_TRUE(pd->interactionPresent(itype));
    auto fs = pd->findForcesConst(itype);
    // Compare values
    EXPECT_TRUE(fs.parameterExists(fh));
    auto vsite2_name = potentialToParameterName(Potential::VSITE2);
    auto param_fh = fs.findParameterType(fh, vsite2_name[vsite2A]);
    EXPECT_TRUE(param_fh->internalValue() == -1.05);
    if (fs.parameterExists(hf))
    {
        auto param_hf = fs.findParameterType(hf, vsite2_name[vsite2A]);
        EXPECT_TRUE(param_fh->internalValue() == param_hf->internalValue());
    }
}

TEST(Vsite2FD, HF)
{
    const std::string forcefield("ACS-pg-vs2");
    // Get forcefield
    auto pd  = getForceField(forcefield);

    const auto fh = Identifier({ "f_b", "h_b", "v2" }, { 1, 9 }, CanSwap::Vsite2);
    const auto hf = Identifier({ "h_b", "f_b", "v2" }, { 1, 9 }, CanSwap::Vsite2);
    // Compare identifiers
    EXPECT_TRUE(fh == hf);
    auto itype = InteractionType::VSITE2;
    EXPECT_TRUE(pd->interactionPresent(itype));
    auto fs = pd->findForcesConst(itype);
    // Compare values
    EXPECT_TRUE(fs.parameterExists(fh));
    auto vsite2_name = potentialToParameterName(Potential::VSITE2);
    auto param_fh = fs.findParameterType(fh, vsite2_name[vsite2A]);
    EXPECT_TRUE(param_fh->internalValue() == -1.05);
    if (fs.parameterExists(hf))
    {
        auto param_hf = fs.findParameterType(hf, vsite2_name[vsite2A]);
        EXPECT_TRUE(param_fh->internalValue() == param_hf->internalValue());
    }
}

TEST(Vsite2, HFCanSwapVsite2)
{
    const std::string forcefield("ACS-pg-vs2");
    // Get forcefield
    auto pd  = getForceField(forcefield);

    const auto fh = Identifier({ "f_b", "h_b", "v2" }, { 1, 9 }, CanSwap::Vsite2);
    const auto hf = Identifier({ "h_b", "f_b", "v2" }, { 1, 9 }, CanSwap::Vsite2);
    // Compare identifiers
    EXPECT_TRUE(fh == hf);
    auto itype = InteractionType::VSITE2;
    EXPECT_TRUE(pd->interactionPresent(itype));
    auto fs = pd->findForcesConst(itype);
    // Compare values
    EXPECT_TRUE(fs.parameterExists(fh));
    auto vsite2_name = potentialToParameterName(Potential::VSITE2);
    auto param_fh = fs.findParameterType(fh, vsite2_name[vsite2A]);
    EXPECT_TRUE(param_fh->internalValue() == -1.05);
    EXPECT_TRUE(fs.parameterExists(hf));
}

TEST(Vsite3, hoh)
{
    const std::string forcefield("ACS-pg-vs3");
    // Get forcefield
    auto pd  = getForceField(forcefield);

    const auto hoh = Identifier({ "h_b", "o3_b", "h_b", "v3" }, { 1, 1, 9 }, CanSwap::Vsite3);
    // Compare identifiers
    EXPECT_TRUE(hoh == hoh);
    auto itype = InteractionType::VSITE3;
    EXPECT_TRUE(pd->interactionPresent(itype));
    auto fs = pd->findForcesConst(itype);
    // Compare values
    EXPECT_TRUE(fs.parameterExists(hoh));
    auto vsite3_name = potentialToParameterName(Potential::VSITE3);
    auto param_hoh = fs.findParameterType(hoh, vsite3_name[vsite3A]);
    EXPECT_TRUE(param_hoh->internalValue() == -0.2);
    if (fs.parameterExists(hoh))
    {
        auto param_hoh = fs.findParameterType(hoh, vsite3_name[vsite3A]);
        EXPECT_TRUE(param_hoh->internalValue() == param_hoh->internalValue());
    }
}

TEST(VSite3, hohCanSwapVsite3)
{
    const std::string forcefield("ACS-pg-vs3");
    // Get the forcefield
    auto pd = getForceField(forcefield);

    const auto hoh = Identifier({ "h_b", "o3_b", "h_b", "v3" }, { 1, 1, 9 }, CanSwap::Vsite3);
    const auto coh = Identifier({ "c3_b", "o3_b", "h_b", "v3" }, { 1, 1, 9 }, CanSwap::Vsite3);
    // Compare identifiers
    //9 means v-site
    EXPECT_FALSE(hoh == coh);
    auto itype = InteractionType::VSITE3;
    EXPECT_TRUE(pd->interactionPresent(itype));
    auto fs = pd->findForcesConst(itype);
    // Compare values
    EXPECT_TRUE(fs.parameterExists(hoh));
    auto vsite3_name = potentialToParameterName(Potential::VSITE3);
    auto param_hoh = fs.findParameterType(hoh, vsite3_name[vsite3A]);
    EXPECT_TRUE(param_hoh->internalValue() == -0.2);
    EXPECT_FALSE(fs.parameterExists(coh));
}

TEST(VSite3fd, hohCanSwapNo)
{
    const std::string forcefield("ACS-v3fds");
    // Get the forcefield
    auto pd = getForceField(forcefield);

    const auto hoh = Identifier({ "h_b", "o3_b", "h_b", "v3Ow" }, { 1, 1, 9 }, CanSwap::No);
    const auto coh = Identifier({ "c3_b", "o3_b", "h_b", "v3Ow" }, { 1, 1, 9 }, CanSwap::No);
    // Compare identifiers
    //9 means v-site
    EXPECT_FALSE(hoh == coh);
    auto itype = InteractionType::VSITE3FD;
    EXPECT_TRUE(pd->interactionPresent(itype));
    auto fs = pd->findForcesConst(itype);
    // Compare values
    EXPECT_TRUE(fs.parameterExists(hoh));
    auto vsite3fd_name = potentialToParameterName(Potential::VSITE3FD);
    auto param_hoh = fs.findParameterType(hoh, vsite3fd_name[vsite3fdB]);
    EXPECT_TRUE(param_hoh->internalValue() == 0.15);
    EXPECT_FALSE(fs.parameterExists(coh));
}



TEST(VSite3OUT, hohCanSwapNo)
{
    const std::string forcefield("ACS-pg-vs3");
    // Get the forcefield
    auto pd = getForceField(forcefield);

    const auto hoh = Identifier({ "h_b", "o3_b", "h_b", "v3out" }, { 1, 1, 9 }, CanSwap::No);
    const auto coh = Identifier({ "c3_b", "o3_b", "h_b", "v3out" }, { 1, 1, 9 }, CanSwap::No);
    // Compare identifiers
    EXPECT_FALSE(hoh == coh);
    auto itype = InteractionType::VSITE3OUT;
    EXPECT_TRUE(pd->interactionPresent(itype));
    auto fs = pd->findForcesConst(itype);
    // Compare values
    EXPECT_TRUE(fs.parameterExists(hoh));
    auto vsite3out_name = potentialToParameterName(Potential::VSITE3OUT);
    auto param_hoh = fs.findParameterType(hoh, vsite3out_name[vsite3outA]);
    EXPECT_TRUE(param_hoh->internalValue() == -0.35);
    EXPECT_FALSE(fs.parameterExists(coh));
}

TEST(VSite4, nh3CanSwapNo)
{
    const std::string forcefield("ACS-pg-vs3");
    // Get the forcefield
    auto pd = getForceField(forcefield);

    // 9 means v-site
    const auto nh3 = Identifier({ "n3_b", "h_b", "h_b", "c3_b", "v4" }, { 1, 1, 1, 9 }, CanSwap::No);
    const auto cnh = Identifier({ "n3_b", "h_b", "h_b", "h_b", "v4" }, { 1, 1, 1, 9 }, CanSwap::No);
    // Compare identifiers
    EXPECT_FALSE(nh3 == cnh);
    auto itype = InteractionType::VSITE4;
    EXPECT_TRUE(pd->interactionPresent(itype));
    auto fs = pd->findForcesConst(itype);
    // Compare values
    EXPECT_TRUE(fs.parameterExists(nh3));
    auto vsite4_name = potentialToParameterName(Potential::VSITE4);
    EXPECT_TRUE(fs.findParameterType(nh3, vsite4_name[vsite4A])->internalValue() == -0.2);
    EXPECT_TRUE(fs.findParameterType(nh3, vsite4_name[vsite4B])->internalValue() == -0.3);
    EXPECT_TRUE(fs.findParameterType(nh3, vsite4_name[vsite4C])->internalValue() == -0.4);
    EXPECT_FALSE(fs.parameterExists(cnh));
}

TEST(VSite4S, nh3CanSwapNo)
{
    const std::string forcefield("ACS-pg-vs3");
    // Get the forcefield
    auto pd = getForceField(forcefield);

    const auto nh3 = Identifier({ "n3_b", "c3_b", "h_b", "h_b", "v4" }, { 1, 1, 1, 9 }, CanSwap::No);
    // Compare identifiers
    auto itype = InteractionType::VSITE4S;
    EXPECT_TRUE(pd->interactionPresent(itype));
    auto fs = pd->findForcesConst(itype);
    // Compare values
    EXPECT_TRUE(fs.parameterExists(nh3));
    auto vsite4_name = potentialToParameterName(Potential::VSITE4S);
    EXPECT_TRUE(fs.findParameterType(nh3, vsite4_name[vsite4sA])->internalValue() == -0.3);
    EXPECT_TRUE(fs.findParameterType(nh3, vsite4_name[vsite4sB])->internalValue() == -0.5);
}

TEST(VSite4S3, nh3CanSwapNo)
{
    const std::string forcefield("ACS-pg-vs3");
    // Get the forcefield
    auto pd = getForceField(forcefield);

    const auto nh3 = Identifier({ "n3_b", "h_b", "h_b", "h_b", "v4" }, { 1, 1, 1, 9 }, CanSwap::No);
    // Compare identifiers
    auto itype = InteractionType::VSITE4S3;
    EXPECT_TRUE(pd->interactionPresent(itype));
    auto fs = pd->findForcesConst(itype);
    // Compare values
    EXPECT_TRUE(fs.parameterExists(nh3));
    auto vsite4_name = potentialToParameterName(Potential::VSITE4S3);
    EXPECT_TRUE(fs.findParameterType(nh3, vsite4_name[vsite4s3A])->internalValue() == -0.2);
}

/*! \brief A topology with one virtual site of each type
 * Five atoms and the virtual sites, each constructed from some of the
 * atoms.
 * \return the topology
 */
static Topology allVsiteTypes()
{
    Topology top;
    const int natom = 5;
    for(int i = 0; i < natom; i++)
    {
        top.addAtom(ActAtom("A", "C", "c", ActParticle::Atom, 6, 12.0, 0.0, 1));
    }
    struct Type
    {
        InteractionType     itype;
        int                 nparent;
        std::vector<double> params;
        int                 sign;
    };
    const std::vector<Type> types = {
        { InteractionType::VSITE1,     1, { 1.0 },             0 },
        { InteractionType::VSITE2,     2, { 0.3 },             0 },
        { InteractionType::VSITE2FD,   2, { 0.05 },            0 },
        { InteractionType::VSITE3,     3, { 0.2, 0.3 },        0 },
        { InteractionType::VSITE3S,    3, { 0.25 },            0 },
        { InteractionType::VSITE3FD,   3, { 0.4, 0.07 },       0 },
        // An angle of about 115 degrees, in radians, and the distance
        { InteractionType::VSITE3FAD,  3, { 2.0, 0.04 },       0 },
        { InteractionType::VSITE3OUT,  3, { 0.1, 0.2, 2.0 },   1 },
        { InteractionType::VSITE3OUTS, 3, { 0.15, -1.5 },     -1 },
        { InteractionType::VSITE4,     4, { 0.1, 0.2, 0.3 },   0 },
        { InteractionType::VSITE4S,    4, { 0.15, 0.25 },      0 },
        { InteractionType::VSITE4S3,   4, { 0.2 },             0 }
    };
    int vs = natom;
    for(const auto &t : types)
    {
        top.addAtom(ActAtom("V", "X", "v", ActParticle::Vsite, 0, 0.0, 0.0, 1));
        // The parents in an order that differs per type
        std::vector<int> parents;
        for(int k = 0; k < t.nparent; k++)
        {
            parents.push_back((vs + 2*k) % natom);
        }
        TopologyEntryVector entries;
        if (t.sign != 0)
        {
            Vsite3OUT v3(parents[0], parents[1], parents[2], vs, t.sign);
            v3.setParams(t.params);
            entries.emplace_back(std::move(v3));
        }
        else
        {
            TopologyEntry te;
            for(auto p : parents)
            {
                te.addAtom(p);
            }
            te.addAtom(vs);
            te.setParams(t.params);
            entries.emplace_back(std::move(te));
        }
        top.addEntry(t.itype, entries);
        vs += 1;
    }
    return top;
}

//! A vector in double precision for the test of the positions
struct Vec3
{
    double x, y, z;
    Vec3 operator+(const Vec3 &o) const { return { x + o.x, y + o.y, z + o.z }; }
    Vec3 operator-(const Vec3 &o) const { return { x - o.x, y - o.y, z - o.z }; }
    Vec3 operator*(double s) const { return { s*x, s*y, s*z }; }
    double dot(const Vec3 &o) const { return x*o.x + y*o.y + z*o.z; }
    Vec3 cross(const Vec3 &o) const { return { y*o.z - z*o.y, z*o.x - x*o.z, x*o.y - y*o.x }; }
    double norm() const { return std::sqrt(dot(*this)); }
};

/* Test: The position of each type of virtual site from its definition,
 * with p0 to p3 the particles it is constructed from in the order of the
 * topology:
 * - one particle: on that particle,
 * - two: p0 + a (p1 - p0), or at the distance a from p0 towards p1,
 * - three: the weights a for p0 and b for p2 and the rest for p1, also
 *   with a for both; at the distance b from p1 in the direction of
 *   (p0 - p1) + a (p2 - p1); at the distance d from p0 at the angle theta
 *   with the bond to p1 in the plane of the three, at the side to which p2
 *   is from p1; and out of the plane, p1 + a (p0 - p1) + b (p2 - p1)
 *   + sign c (p0 - p1) x (p2 - p1), also with a for both,
 * - four: the weights a, b and c for p0, p2 and p3 and the rest for p1,
 *   also with b for both p2 and p3, and with a for p1, p2 and p3 and the
 *   rest for p0.
 */
TEST(VsiteHandlerArrays, PositionsFromDefinitions)
{
    const auto             top   = allVsiteTypes();
    const size_t           natom = 5;
    std::vector<gmx::RVec> x(top.atoms().size(), { 0, 0, 0 });
    // Five atoms without any symmetry
    const std::vector<gmx::RVec> xatom = {
        { 0.01, 0.02, -0.03 }, { 0.12, -0.03, 0.04 }, { 0.07, 0.13, 0.02 },
        { -0.05, 0.08, 0.11 }, { 0.03, -0.09, 0.12 }
    };
    for (size_t i = 0; i < natom; i++)
    {
        x[i] = xatom[i];
    }
    const VsiteHandler vsiteHandler;
    vsiteHandler.constructPositions(&top, &x);
    const auto P = [&x](int i) { return Vec3{ x[i][XX], x[i][YY], x[i][ZZ] }; };
    const double toler = gmx::test::precisionTolerance(1e-14, 2e-7);
    size_t       ntype = 0;
    for (const auto &entry : top.entries())
    {
        if (!isVsite(entry.first))
        {
            continue;
        }
        SCOPED_TRACE(interactionTypeToString(entry.first));
        ASSERT_EQ(1u, entry.second.size());
        const auto &vs   = entry.second[0];
        const auto &ia   = vs->atomIndices();
        const auto &par  = vs->params();
        const Vec3  site = P(ia.back());
        Vec3        expected = { 0, 0, 0 };
        switch (entry.first)
        {
        case InteractionType::VSITE1:
            expected = P(ia[0]);
            break;
        case InteractionType::VSITE2:
            expected = P(ia[0]) + (P(ia[1]) - P(ia[0]))*par[0];
            break;
        case InteractionType::VSITE2FD:
            {
                const Vec3 bond = P(ia[1]) - P(ia[0]);
                expected = P(ia[0]) + bond*(par[0]/bond.norm());
                EXPECT_NEAR(par[0], (site - P(ia[0])).norm(), toler);
            }
            break;
        case InteractionType::VSITE3:
            expected = P(ia[1])*(1 - par[0] - par[1]) + P(ia[0])*par[0] + P(ia[2])*par[1];
            break;
        case InteractionType::VSITE3S:
            expected = P(ia[1])*(1 - 2*par[0]) + (P(ia[0]) + P(ia[2]))*par[0];
            break;
        case InteractionType::VSITE3FD:
            {
                const Vec3 dir = (P(ia[0]) - P(ia[1])) + (P(ia[2]) - P(ia[1]))*par[0];
                expected = P(ia[1]) + dir*(par[1]/dir.norm());
                EXPECT_NEAR(par[1], (site - P(ia[1])).norm(), toler);
                // In the plane of the three particles
                const Vec3 normal = (P(ia[0]) - P(ia[1])).cross(P(ia[2]) - P(ia[1]));
                EXPECT_NEAR(0, (site - P(ia[1])).dot(normal)/normal.norm(), toler);
            }
            break;
        case InteractionType::VSITE3FAD:
            {
                const Vec3   bond  = P(ia[1]) - P(ia[0]);
                const Vec3   u     = bond*(1/bond.norm());
                const Vec3   jk    = P(ia[2]) - P(ia[1]);
                const Vec3   perp  = jk - u*jk.dot(u);
                const Vec3   w     = perp*(1/perp.norm());
                const double theta = par[0], d = par[1];
                expected = P(ia[0]) + u*(d*std::cos(theta)) + w*(d*std::sin(theta));
                EXPECT_NEAR(d, (site - P(ia[0])).norm(), toler);
                EXPECT_NEAR(std::cos(theta), (site - P(ia[0])).dot(u)/d, 1e-5);
            }
            break;
        case InteractionType::VSITE3OUT:
        case InteractionType::VSITE3OUTS:
            {
                const int    sign   = static_cast<const Vsite3OUT *>(vs->self())->sign();
                const bool   same   = InteractionType::VSITE3OUTS == entry.first;
                const double a      = par[0], b = same ? par[0] : par[1], c = same ? par[1] : par[2];
                const Vec3   r1     = P(ia[0]) - P(ia[1]);
                const Vec3   r2     = P(ia[2]) - P(ia[1]);
                const Vec3   normal = r1.cross(r2);
                expected = P(ia[1]) + r1*a + r2*b + normal*(sign*c);
                // The distance from the plane is c times the area spanned by the two bonds
                EXPECT_NEAR(sign*c*normal.norm(), (site - P(ia[1])).dot(normal)/normal.norm(), toler);
                EXPECT_EQ(same ? -1 : 1, sign);
            }
            break;
        case InteractionType::VSITE4:
            expected = P(ia[1])*(1 - par[0] - par[1] - par[2]) + P(ia[0])*par[0] + P(ia[2])*par[1] + P(ia[3])*par[2];
            break;
        case InteractionType::VSITE4S:
            expected = P(ia[1])*(1 - par[0] - 2*par[1]) + P(ia[0])*par[0] + (P(ia[2]) + P(ia[3]))*par[1];
            break;
        case InteractionType::VSITE4S3:
            expected = P(ia[0])*(1 - 3*par[0]) + (P(ia[1]) + P(ia[2]) + P(ia[3]))*par[0];
            break;
        default:
            FAIL() << "A type of virtual site without a definition here";
        }
        EXPECT_NEAR(expected.x, site.x, toler);
        EXPECT_NEAR(expected.y, site.y, toler);
        EXPECT_NEAR(expected.z, site.z, toler);
        // Not on the first particle, except when that is the definition
        if (InteractionType::VSITE1 != entry.first)
        {
            EXPECT_GT((site - P(ia[0])).norm(), 1e-3);
        }
        ntype++;
    }
    EXPECT_EQ(12u, ntype);
    // The atoms did not move
    for (size_t i = 0; i < natom; i++)
    {
        for (int m = 0; m < DIM; m++)
        {
            EXPECT_EQ(xatom[i][m], x[i][m]);
        }
    }
}

// Test: The virtual sites of many conformations at once, in the layout of
// ConformationArrays, are the same as one conformation at a time, for all
// types, to rounding, such that optimizing one of the routines does not
// change results. Spreading the forces keeps the total force and torque.
TEST(VsiteHandlerArrays, AllTypes)
{
    const auto top    = allVsiteTypes();
    size_t natom  = top.atoms().size();
    // More than four times the widest SIMD, and padding slots
    size_t nconf  = 37;
    size_t stride = 40;
    std::vector<std::vector<gmx::RVec>> x(nconf), f(nconf);
    unsigned int seed = 1993;
    const auto random = [&seed]()
    {
        seed = 1103515245*seed + 12345;
        return ((seed >> 8) % 2001)/1000.0 - 1.0;
    };
    for(size_t c = 0; c < nconf; c++)
    {
        x[c].resize(natom);
        f[c].resize(natom);
        for(size_t a = 0; a < natom; a++)
        {
            for(int m = 0; m < DIM; m++)
            {
                // Atoms about 0.1 nm apart, the virtual sites are constructed.
                // On the integer grid, such that both routines start from
                // the same parents.
                x[c][a][m] = fromCoordinate(toCoordinate(0.1*random() + (m == 0 ? 0.1*a : 0.0)));
                f[c][a][m] = 100*random();
            }
        }
    }
    std::vector<Coordinate> xa(DIM*natom*stride);
    std::vector<double>     fa(DIM*natom*stride);
    for(size_t c = 0; c < stride; c++)
    {
        size_t cc = std::min(c, nconf-1);
        for(size_t a = 0; a < natom; a++)
        {
            for(int m = 0; m < DIM; m++)
            {
                xa[(DIM*a+m)*stride + c] = toCoordinate(x[cc][a][m]);
                fa[(DIM*a+m)*stride + c] = f[cc][a][m];
            }
        }
    }
    // All types are there
    size_t ntype = 0;
    for(const auto &entry : top.entries())
    {
        ntype += isVsite(entry.first) ? 1 : 0;
    }
    EXPECT_EQ(12u, ntype);
    auto         xstart = x;
    const VsiteHandler vsiteHandler;
    vsiteHandler.constructPositions(&top, xa.data(), stride, stride, nconf);
    vsiteHandler.distributeForces(&top, xa.data(), fa.data(), stride, stride, nconf);
    // The total force and torque, that spreading the forces of the virtual
    // sites must not change, and the sums of the absolute values of their
    // terms, which give their rounding error
    const auto totals = [natom](const std::vector<gmx::RVec> &xc, const std::vector<gmx::RVec> &fc,
                                gmx::RVec *ftot, gmx::RVec *torque, double *fabs, double *tabs)
    {
        clear_rvec(*ftot);
        clear_rvec(*torque);
        *fabs = 0;
        *tabs = 0;
        for(size_t a = 0; a < natom; a++)
        {
            gmx::RVec t;
            cprod(xc[a], fc[a], t);
            rvec_inc(*ftot, fc[a]);
            rvec_inc(*torque, t);
            *fabs += norm(fc[a]);
            *tabs += norm(xc[a])*norm(fc[a]);
        }
    };
    for(size_t c = 0; c < nconf; c++)
    {
        vsiteHandler.constructPositions(&top, &x[c]);
        gmx::RVec ftot0, torque0, ftot1, torque1;
        double    fabs0, tabs0, fabs1, tabs1;
        totals(x[c], f[c], &ftot0, &torque0, &fabs0, &tabs0);
        vsiteHandler.distributeForces(&top, x[c], &f[c]);
        totals(x[c], f[c], &ftot1, &torque1, &fabs1, &tabs1);
        for(int m = 0; m < DIM; m++)
        {
            double ftoler = GMX_DOUBLE ? 1e-10*std::max<double>(1.0, std::abs(ftot0[m])) : 1e-6*std::max({ 1.0, fabs0, fabs1 });
            double ttoler = GMX_DOUBLE ? 1e-10*std::max<double>(1.0, std::abs(torque0[m])) : 1e-6*std::max({ 1.0, tabs0, tabs1 });
            EXPECT_NEAR(ftot0[m], ftot1[m], ftoler) << "conformation " << c;
            EXPECT_NEAR(torque0[m], torque1[m], ttoler) << "conformation " << c;
        }
        for(size_t a = 0; a < natom; a++)
        {
            for(int m = 0; m < DIM; m++)
            {
                // The positions of the virtual sites are rounded to the
                // unit of the coordinates. The compiler may fuse the
                // multiplications and additions differently in both loops,
                // which changes the last bits. In single precision the
                // sites are constructed from coordinates relative to their
                // first parent here, which rounds them differently.
                double xs    = x[c][a][m], fs = f[c][a][m];
                double toler = gmx::test::precisionTolerance(1e-13, 1e-6);
                EXPECT_NEAR(xs, fromCoordinate(xa[(DIM*a+m)*stride + c]), 0.5*coordinateUnit + toler*std::max(1.0, std::abs(xs)))
                    << "conformation " << c << " particle " << a;
                // The spread forces are sums of the random forces, up to 100
                EXPECT_NEAR(fs, fa[(DIM*a+m)*stride + c], toler*std::max(100.0, std::abs(fs)))
                    << "conformation " << c << " particle " << a;
                if (top.atoms()[a].pType() == ActParticle::Vsite)
                {
                    EXPECT_EQ(0, f[c][a][m]) << "the force on virtual site " << a << " is spread";
                    EXPECT_NE(xstart[c][a][m], x[c][a][m]) << "virtual site " << a << " is constructed";
                }
            }
        }
    }
}

// Test: Spreading the forces on the virtual sites of all types agrees with
// finite differences of the energy E = -sum_v F_v . x_v(x) of constant
// forces F_v on the sites, as in VsiteHandlerTest::testSpread, which needs
// a force field with the types. Each site is tested on its own, since a
// site is not a parent of another one.
TEST(VsiteHandlerArrays, FiniteDifferences)
{
    const auto   top   = allVsiteTypes();
    const auto  &atoms = top.atoms();
    const size_t natom = atoms.size();
    std::vector<gmx::RVec> x(natom, { 0, 0, 0 });
    unsigned int seed = 1993;
    const auto random = [&seed]()
    {
        seed = 1103515245*seed + 12345;
        return ((seed >> 8) % 2001)/1000.0 - 1.0;
    };
    for (size_t a = 0; a < natom; a++)
    {
        for (int m = 0; m < DIM; m++)
        {
            x[a][m] = 0.1*random() + (m == 0 ? 0.1*a : 0.0);
        }
    }
    const VsiteHandler vh;
    vh.constructPositions(&top, &x);
    std::vector<gmx::RVec> fvsite(natom, { 0, 0, 0 });
    int nvsite = 0;
    for (size_t i = 0; i < natom; i++)
    {
        if (atoms[i].pType() == ActParticle::Vsite)
        {
            nvsite += 1;
            fvsite[i] = { static_cast<real>(1.0*nvsite), -0.5, static_cast<real>(0.25*nvsite) };
        }
    }
    ASSERT_EQ(12, nvsite);
    auto forces = fvsite;
    vh.distributeForces(&top, x, &forces);
    const auto energy = [&](std::vector<gmx::RVec> xs)
    {
        vh.constructPositions(&top, &xs);
        double e = 0;
        for (size_t i = 0; i < natom; i++)
        {
            e -= iprod(fvsite[i], xs[i]);
        }
        return e;
    };
    // As in testSpread
    const double h = GMX_DOUBLE ? 1e-6 : 1.0/256;
    for (size_t i = 0; i < natom; i++)
    {
        for (int m = 0; m < DIM; m++)
        {
            if (atoms[i].pType() == ActParticle::Vsite)
            {
                EXPECT_EQ(0, forces[i][m]) << "vsite " << i;
                continue;
            }
            const auto shifted = [&](double dx)
            {
                auto xs = x;
                xs[i][m] += dx;
                return energy(xs);
            };
            double fnum = -(8*(shifted(h) - shifted(-h)) - (shifted(2*h) - shifted(-2*h)))/(12*h);
            EXPECT_NEAR(fnum, forces[i][m], gmx::test::precisionTolerance(1e-5, 1e-3)*std::max(1.0, std::abs(fnum)))
                << "atom " << i << " dim " << m;
        }
    }
}

// Test: VSITE3FAD is at its distance from the first atom, at its angle with
// the bond to the second atom, in the plane of the three atoms, on the side
// of the third atom
TEST(VsiteHandlerArrays, Vsite3FADGeometry)
{
    Topology top;
    for (int i = 0; i < 3; i++)
    {
        top.addAtom(ActAtom("A", "C", "c", ActParticle::Atom, 6, 12.0, 0.0, 1));
    }
    top.addAtom(ActAtom("V", "X", "v", ActParticle::Vsite, 0, 0.0, 0.0, 1));
    const double theta = 2.0, d = 0.04;
    TopologyEntry te;
    for (int a = 0; a < 4; a++)
    {
        te.addAtom(a);
    }
    te.setParams({ theta, d });
    TopologyEntryVector entries;
    entries.emplace_back(std::move(te));
    top.addEntry(InteractionType::VSITE3FAD, entries);
    std::vector<gmx::RVec> x = { { 0.1, 0.2, 0.3 }, { 0.22, 0.25, 0.28 }, { 0.3, 0.35, 0.2 }, { 0, 0, 0 } };
    const VsiteHandler vh;
    vh.constructPositions(&top, &x);
    gmx::RVec xiv, xij, xjk, normal;
    rvec_sub(x[3], x[0], xiv);
    rvec_sub(x[1], x[0], xij);
    rvec_sub(x[2], x[1], xjk);
    const double toler = gmx::test::precisionTolerance(1e-12, 1e-5);
    EXPECT_NEAR(d, norm(xiv), toler);
    EXPECT_NEAR(std::cos(theta), iprod(xiv, xij)/(norm(xiv)*norm(xij)), toler);
    // In the plane
    cprod(xij, xjk, normal);
    EXPECT_NEAR(0, iprod(normal, xiv)/(norm(normal)*norm(xiv)), toler);
    // On the side of the third atom: the parts perpendicular to the bond
    // point the same way
    gmx::RVec pv, pk;
    const double cv = iprod(xiv, xij)/iprod(xij, xij), ck = iprod(xjk, xij)/iprod(xij, xij);
    for (int m = 0; m < DIM; m++)
    {
        pv[m] = xiv[m] - cv*xij[m];
        pk[m] = xjk[m] - ck*xij[m];
    }
    EXPECT_GT(iprod(pv, pk), 0);
}

// Test: The weights of the particles of a virtual site add up to one and
// their positions times the weights give the position of the site, for
// all types, such that a charge that is spread with them keeps its total
// and its dipole. For the out-of-plane types what is left is perpendicular
// to the plane of the three particles.
TEST(VsiteWeights, AllTypes)
{
    const auto top   = allVsiteTypes();
    size_t     natom = top.atoms().size();
    std::vector<gmx::RVec> x(natom);
    unsigned int seed = 2026;
    const auto random = [&seed]()
    {
        seed = 1103515245*seed + 12345;
        return ((seed >> 8) % 2001)/1000.0 - 1.0;
    };
    for(size_t a = 0; a < natom; a++)
    {
        for(int m = 0; m < DIM; m++)
        {
            x[a][m] = 0.1*random() + (m == 0 ? 0.1*a : 0.0);
        }
    }
    const VsiteHandler vh;
    vh.constructPositions(&top, &x);
    const auto weights = vsiteWeights(&top, x);
    const double toler = gmx::test::precisionTolerance(1e-12, 1e-5);
    size_t nsite = 0;
    for(const auto &entry : top.entries())
    {
        if (!isVsite(entry.first))
        {
            continue;
        }
        const bool outOfPlane = (InteractionType::VSITE3OUT == entry.first ||
                                 InteractionType::VSITE3OUTS == entry.first);
        for(const auto &vs : entry.second)
        {
            SCOPED_TRACE(interactionTypeToString(entry.first));
            nsite += 1;
            const auto &ia   = vs->atomIndices();
            const int   site = ia.back();
            double      sum  = 0;
            gmx::RVec   diff = { -x[site][XX], -x[site][YY], -x[site][ZZ] };
            size_t      nw   = 0;
            for(const auto &w : weights)
            {
                if (w.vsite != site)
                {
                    continue;
                }
                // Only the particles of the site
                EXPECT_NE(ia.end() - 1, std::find(ia.begin(), ia.end() - 1, w.particle));
                nw  += 1;
                sum += w.weight;
                for(int m = 0; m < DIM; m++)
                {
                    diff[m] += w.weight*x[w.particle][m];
                }
            }
            EXPECT_EQ(ia.size() - 1, nw);
            EXPECT_NEAR(1, sum, toler);
            if (outOfPlane)
            {
                gmx::RVec xij, xik;
                rvec_sub(x[ia[0]], x[ia[1]], xij);
                rvec_sub(x[ia[2]], x[ia[1]], xik);
                EXPECT_GT(norm(diff), 0.001);
                EXPECT_NEAR(0, iprod(diff, xij), toler);
                EXPECT_NEAR(0, iprod(diff, xik), toler);
            }
            else
            {
                EXPECT_NEAR(0, norm(diff), toler);
            }
        }
    }
    EXPECT_EQ(natom - 5, nsite);
}

// Test: The weights of the sites that are linear in the positions are
// those that the forces are spread with.
TEST(VsiteWeights, AsForces)
{
    const auto top   = allVsiteTypes();
    size_t     natom = top.atoms().size();
    std::vector<gmx::RVec> x(natom);
    for(size_t a = 0; a < natom; a++)
    {
        x[a] = { static_cast<real>(0.1*a), static_cast<real>(0.03*a*a), static_cast<real>(0.05*(a % 3)) };
    }
    const VsiteHandler vh;
    vh.constructPositions(&top, &x);
    const auto weights = vsiteWeights(&top, x);
    const std::set<InteractionType> linear = {
        InteractionType::VSITE1, InteractionType::VSITE2, InteractionType::VSITE3,
        InteractionType::VSITE3S, InteractionType::VSITE4, InteractionType::VSITE4S,
        InteractionType::VSITE4S3
    };
    const double toler = gmx::test::precisionTolerance(1e-12, 1e-5);
    for(const auto &entry : top.entries())
    {
        if (linear.count(entry.first) == 0)
        {
            continue;
        }
        for(const auto &vs : entry.second)
        {
            SCOPED_TRACE(interactionTypeToString(entry.first));
            const int site = vs->atomIndices().back();
            std::vector<gmx::RVec> f(natom, { 0, 0, 0 });
            f[site] = { 1, 0, 0 };
            vh.distributeForces(&top, x, &f);
            for(const auto &w : weights)
            {
                if (w.vsite == site)
                {
                    EXPECT_NEAR(w.weight, f[w.particle][XX], toler);
                }
            }
        }
    }
}

/* Test: The weights as functions of the parameters of the sites, see
 * vsiteLinearWeights, exist for all types but those at a fixed distance or
 * angle, whose weights depend on the positions. Evaluated with the
 * parameters of the topology they are the weights of vsiteWeights, for any
 * structure, and the constant parts of each site add up to one, the parts
 * with each parameter to zero.
 */
TEST(VsiteWeights, LinearInParameters)
{
    const auto top   = allVsiteTypes();
    size_t     natom = top.atoms().size();
    std::vector<gmx::RVec> x(natom);
    for(size_t a = 0; a < natom; a++)
    {
        x[a] = { static_cast<real>(0.1*a), static_cast<real>(0.03*a*a), static_cast<real>(0.05*(a % 3)) };
    }
    const VsiteHandler vh;
    vh.constructPositions(&top, &x);
    const auto weights = vsiteWeights(&top, x);
    const std::set<InteractionType> positionDependent = {
        InteractionType::VSITE2FD, InteractionType::VSITE3FD, InteractionType::VSITE3FAD
    };
    const double toler = gmx::test::precisionTolerance(1e-12, 1e-5);
    size_t nlinear = 0;
    for(const auto &entry : top.entries())
    {
        if (!isVsite(entry.first))
        {
            continue;
        }
        for(const auto &vs : entry.second)
        {
            SCOPED_TRACE(interactionTypeToString(entry.first));
            const auto &ia     = vs->atomIndices();
            const auto &params = vs->params();
            std::vector<VsiteLinearWeight> linear;
            bool ok = vsiteLinearWeights(entry.first, ia, &linear);
            EXPECT_EQ(positionDependent.count(entry.first) == 0, ok);
            if (!ok)
            {
                EXPECT_TRUE(linear.empty());
                continue;
            }
            nlinear += 1;
            ASSERT_EQ(ia.size() - 1, linear.size());
            double              constant = 0;
            std::vector<double> factor(params.size(), 0.0);
            for(size_t k = 0; k < linear.size(); k++)
            {
                const auto &lw = linear[k];
                EXPECT_EQ(ia.back(), lw.vsite);
                EXPECT_EQ(ia[k], lw.particle);
                double weight = lw.constant;
                constant     += lw.constant;
                for(int m = 0; m < 3; m++)
                {
                    if (lw.index[m] >= 0)
                    {
                        ASSERT_LT(static_cast<size_t>(lw.index[m]), params.size());
                        weight              += lw.factor[m]*params[lw.index[m]];
                        factor[lw.index[m]] += lw.factor[m];
                    }
                }
                bool found = false;
                for(const auto &w : weights)
                {
                    if (w.vsite == lw.vsite && w.particle == lw.particle)
                    {
                        EXPECT_NEAR(w.weight, weight, toler);
                        found = true;
                    }
                }
                EXPECT_TRUE(found);
            }
            EXPECT_DOUBLE_EQ(1, constant);
            for(auto f : factor)
            {
                EXPECT_DOUBLE_EQ(0, f);
            }
        }
    }
    EXPECT_GE(nlinear, 9);
    // Not a virtual site
    std::vector<VsiteLinearWeight> none;
    EXPECT_FALSE(vsiteLinearWeights(InteractionType::BONDS, { 0, 1 }, &none));
    EXPECT_TRUE(none.empty());
}

}  // namespace

}  // namespace alexandria
