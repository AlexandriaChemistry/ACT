/*
 * This source file is part of the Alexandria program.
 *
 * Copyright (C) 2024,2026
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
#include <limits>
#include <string>
#include <vector>

#include "act/basics/dataset.h"
#include "act/ga/gene_pool.h"
#include "act/ga/genome.h"
#include "gromacs/utility/basenetwork.h"
#include "gromacs/utility/exceptions.h"
#include "gromacs/utility/stringutil.h"
#include "testutils/cmdlinetest.h"
#include "testutils/refdata.h"
#include "testutils/testasserts.h"
#include "testutils/testfilemanager.h"


namespace ga
{

namespace
{

class GenePoolTest : public gmx::test::CommandLineTestBase
{
protected:
 
    GenePoolTest () = default;

    // Static initiation, only run once every test.
    static void SetUpTestCase()
    {
    }

    static void TearDownTestCase()
    {
    }

    void compare(const GenePool &gp)
    {
        gmx::test::TestReferenceChecker checker(this->rootChecker());
        const auto tolerance = gmx::test::relativeToleranceAsFloatingPoint(1.0, 1e-8);
        checker.setDefaultTolerance(tolerance);
        int gene = 0;
        for(const auto &g : gp.genePool())
        {
            gene++;
            const std::string buf = "Gene " + std::to_string(gene);
            checker.checkSequence(g.bases().begin(), g.bases().end(),
                                  buf.c_str());
        }
    }

    void write()
    {
        GenePool gp;
        const std::vector<std::vector<double> > bases = {
                  { 3.4, 5.6, 0.1, 2.3 },
                  { 6.7, 7.8, 0.9, 2.4 },
                  { 1.2, 3.4, 5.4,-2.1 }
              };
        const FitnessMap fm = { { iMolSelect::Train, 0.1 } };
        for(const auto &b : bases)
        {
            const Genome g(b, fm);
            gp.addGenome(g);
        }
        // Each MPI rank writes its own file
        const std::string fileName = fileManager().getTemporaryFilePath(gmx::formatString("gptest%d.csv", gmx_node_rank()));
        gp.write(fileName);
        GenePool gp2;
        gp2.read(fileName);
        compare(gp2);
    }

    void read()
    {
        GenePool gp;
        gp.read(gmx::test::TestFileManager::getInputFilePath("other/gp.csv"));
        compare(gp);
    }
};

TEST_F (GenePoolTest, Write)
{
    write();
}

TEST_F (GenePoolTest, Read)
{
    read();
}

// Test: Genomes read back from a file are the same, also for parameters
// that need many digits
TEST_F (GenePoolTest, WritePrecision)
{
    const std::vector<double> bases = { 1.2345678901234567e-7, 0.12345678901234567, -98765.432109876543, 1e-300 };
    GenePool gp;
    gp.addGenome(Genome(bases, { { iMolSelect::Train, 0.1 } }));
    const auto fileName = fileManager().getTemporaryFilePath(gmx::formatString("precision%d.csv", gmx_node_rank()));
    gp.write(fileName);
    GenePool gp2;
    gp2.read(fileName);
    ASSERT_EQ(1u, gp2.popSize());
    EXPECT_EQ(bases, gp2.genome(0).bases());
}

//! \return a pool of genomes with one base each and these fitnesses for the training set
static GenePool poolWithFitness(const std::vector<double> &fitness)
{
    GenePool gp;
    for (size_t i = 0; i < fitness.size(); i++)
    {
        gp.addGenome(Genome({ static_cast<double>(i) }, { { iMolSelect::Train, fitness[i] } }));
    }
    return gp;
}

// Test: The best genome is found whatever the size of the fitness. With
// random parameters between wide bounds all of a population had a chi2
// above 1e20, the limit below which a best genome was searched for, and
// the training stopped with an internal error.
TEST(GenePoolBestTest, LargeFitness)
{
    const auto gp = poolWithFitness({ 3e33, 9.2723e32, 5e35, 2e300 });
    EXPECT_EQ(1.0, gp.getBest(iMolSelect::Train).base(0));
    EXPECT_EQ(9.2723e32, gp.getBest(iMolSelect::Train).fitness(iMolSelect::Train));
    // And an ordinary one still wins
    const auto gp2 = poolWithFitness({ 3e33, 12.5, 5e35, 13 });
    EXPECT_EQ(1.0, gp2.getBest(iMolSelect::Train).base(0));
}

// Test: A fitness that is not finite does not hide the genomes that have
// one, and a pool with such values only still has a best genome: an
// infinite fitness is better than one that is not a number.
TEST(GenePoolBestTest, FitnessNotFinite)
{
    const double inf = std::numeric_limits<double>::infinity();
    const double nan = std::numeric_limits<double>::quiet_NaN();
    EXPECT_EQ(3.0, poolWithFitness({ nan, inf, nan, 1e300, inf }).getBest(iMolSelect::Train).base(0));
    EXPECT_EQ(2.0, poolWithFitness({ nan, nan, inf, nan }).getBest(iMolSelect::Train).base(0));
    EXPECT_EQ(0.0, poolWithFitness({ inf, inf }).getBest(iMolSelect::Train).base(0));
    const auto  gp   = poolWithFitness({ nan, nan });
    const auto &best = gp.getBest(iMolSelect::Train);
    EXPECT_EQ(0.0, best.base(0));
    EXPECT_TRUE(std::isnan(best.fitness(iMolSelect::Train)));
}

// Test: Sorting puts numbers first, in increasing order, then the infinite
// fitness and last the ones that are not a number
TEST(GenePoolBestTest, SortFitnessNotFinite)
{
    const double inf = std::numeric_limits<double>::infinity();
    const double nan = std::numeric_limits<double>::quiet_NaN();
    auto gp = poolWithFitness({ nan, 2, inf, 1, nan, 4e25, -inf });
    gp.sort(iMolSelect::Train);
    const std::vector<double> expected = { 6, 3, 1, 5, 2 };
    for (size_t i = 0; i < expected.size(); i++)
    {
        EXPECT_EQ(expected[i], gp.genome(i).base(0)) << "at position " << i;
    }
    EXPECT_TRUE(std::isnan(gp.genome(5).fitness(iMolSelect::Train)));
    EXPECT_TRUE(std::isnan(gp.genome(6).fitness(iMolSelect::Train)));
}

// Test: Without a genome that has a fitness for the data set there is no
// best one
TEST(GenePoolBestTest, NoFitness)
{
    const GenePool empty;
    EXPECT_THROW(empty.getBest(iMolSelect::Train), gmx::InternalError);
    const auto gp = poolWithFitness({ 1, 2 });
    EXPECT_THROW(gp.getBest(iMolSelect::Test), gmx::InternalError);
}

TEST_F (GenePoolTest, WrongInput)
{
    GenePool gp;
    EXPECT_THROW(gp.read(gmx::test::TestFileManager::getInputFilePath("other/gpwrong.csv")), gmx::InvalidInputError);
 }

}

} 
