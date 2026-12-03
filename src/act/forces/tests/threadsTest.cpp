/*
 * This source file is part of the Alexandria Chemistry Toolkit.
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
 * Implements part of the alexandria program.
 * \author David van der Spoel <david.vanderspoel@icm.uu.se>
 */

#include "actpre.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <gtest/gtest.h>
#include <map>
#include <string>
#include <vector>

#include "act/basics/interactiontype.h"
#include "act/basics/msg_handler.h"
#include "act/forcefield/forcefield.h"
#include "act/forcefield/forcefield_xml.h"
#include "act/forces/forcecomputer.h"
#include "act/import/compound_reader.h"
#include "act/topology/actmol.h"
#include "config.h"
#include "gromacs/math/vectypes.h"
#include "gromacs/utility/gmxomp.h"
#include "testutils/testfilemanager.h"

namespace alexandria
{

namespace
{

//! The energies and forces of one calculation
struct Result
{
    //! The energy terms of each conformation
    std::vector<std::map<InteractionType, double>> energies;
    //! The forces of each conformation
    std::vector<std::vector<gmx::RVec>>            forces;
};

/*! \brief Compute a cluster of 64 waters with a number of threads
 * One conformation through ForceComputer::compute, and several, the
 * cluster moved apart a little, through ForceComputer::computeTotal.
 * \param[in] ffName   The force field in the test data
 * \param[in] nthreads The number of OpenMP threads
 * \param[out] single  The result of one conformation
 * \param[out] several The result of several conformations
 */
void computeCluster(const std::string &ffName, int nthreads, Result *single, Result *several)
{
    MsgHandler msghandler;
    msghandler.setPrintLevel(ACTStatus::Fatal);
    ForceField pd;
    readForceField(gmx::test::TestFileManager::getInputFilePath("forcefields/" + ffName), &pd, &msghandler);
    const ForceComputer forceComp(1e-8, 100, pd.epsilonr());
    CompoundReader      compR;
    compR.setFileName(gmx::test::TestFileManager::getInputFilePath("molecules/water_64.pdb"));
    std::vector<ACTMol> mols;
    compR.read(&msghandler, pd, &forceComp, &mols);
    ASSERT_EQ(1U, mols.size());
    const auto *top = mols[0].topology();
    gmx_omp_set_num_threads(nthreads);
    // One conformation
    auto                              x = mols[0].xOriginal();
    std::vector<gmx::RVec>            f;
    std::map<InteractionType, double> e;
    forceComp.compute(&msghandler, &pd, top, &x, &f, &e);
    single->energies = { e };
    single->forces   = { f };
    // Several, the waters further apart in each
    std::vector<std::vector<gmx::RVec>> xs;
    for (int c = 0; c < 4; c++)
    {
        auto xc = mols[0].xOriginal();
        for (auto &xi : xc)
        {
            for (int m = 0; m < DIM; m++)
            {
                xi[m] *= 1 + 0.02*c;
            }
        }
        xs.push_back(xc);
    }
    ConformationSet set;
    set.top = top;
    set.setCoordinates(xs);
    const ShellOptions options;
    forceComp.computeTotal(&msghandler, &pd, &set, options, &several->energies);
    for (size_t c = 0; c < xs.size(); c++)
    {
        several->forces.push_back(set.data.f(c).toRVec());
    }
    EXPECT_TRUE(msghandler.ok());
}

/*! \brief Compare the results of two calculations
 * \param[in] ref   The reference
 * \param[in] test  The result to compare
 * \param[in] label For messages
 */
void compare(const Result &ref, const Result &test, const std::string &label)
{
    ASSERT_EQ(ref.energies.size(), test.energies.size()) << label;
    // The sums are in another order with threads. In single precision the
    // shells are relaxed to slightly different places then, which changes
    // the forces on the atoms by up to 3e-5 of the largest one.
    const double toler = GMX_DOUBLE ? 1e-9 : 1e-4;
    for (size_t c = 0; c < ref.energies.size(); c++)
    {
        double emax = 1;
        for (const auto &t : ref.energies[c])
        {
            emax = std::max(emax, std::abs(t.second));
        }
        ASSERT_EQ(ref.energies[c].size(), test.energies[c].size()) << label;
        for (const auto &t : ref.energies[c])
        {
            ASSERT_EQ(1U, test.energies[c].count(t.first)) << label;
            EXPECT_NEAR(t.second, test.energies[c].at(t.first), toler*emax)
                << label << " conformation " << c << " " << interactionTypeToString(t.first);
        }
        ASSERT_EQ(ref.forces[c].size(), test.forces[c].size()) << label;
        double fmax = 1;
        for (const auto &fi : ref.forces[c])
        {
            for (int m = 0; m < DIM; m++)
            {
                fmax = std::max(fmax, static_cast<double>(std::abs(fi[m])));
            }
        }
        for (size_t i = 0; i < ref.forces[c].size(); i++)
        {
            for (int m = 0; m < DIM; m++)
            {
                EXPECT_NEAR(ref.forces[c][i][m], test.forces[c][i][m], toler*fmax)
                    << label << " conformation " << c << " particle " << i;
            }
        }
    }
}

TEST(ForceThreadsTest, SameAsOneThread)
{
    // A cluster that is large enough to be divided over the threads, with
    // point charges and with shells, which are relaxed. Without OpenMP
    // both calculations have one thread.
    const int maxThreads = gmx_omp_get_max_threads();
    for (const std::string ff : { "SPCE.xml", "SWM4-NDP.xml" })
    {
        Result single1, several1, single4, several4;
        computeCluster(ff, 1, &single1, &several1);
        computeCluster(ff, 4, &single4, &several4);
        compare(single1, single4, ff + " one conformation");
        compare(several1, several4, ff + " four conformations");
    }
    gmx_omp_set_num_threads(maxThreads);
}

} // namespace

} // namespace alexandria
