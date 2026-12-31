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
 * Tests of the train_ff module with a population of four individuals on
 * four cores, using the HYBRID, GA and MCMC optimizers with input derived
 * from the benchmarks in ACTdata/Performance.
 * \author David van der Spoel <david.vanderspoel@icm.uu.se>
 */

#include "actpre.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <gtest/gtest.h>
#include <map>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include "act/basics/chargemodel.h"
#include "act/forcefield/forcefield.h"
#include "act/forcefield/forcefield_xml.h"
#include "act/forces/forcecomputer.h"
#include "act/gpu/gpu.h"
#include "config.h"
#include "gromacs/utility/basenetwork.h"
#include "gromacs/utility/gmxmpi.h"
#include "gromacs/utility/stringutil.h"
#include "testutils/cmdlinetest.h"
#include "testutils/gputests.h"
#include "testutils/refdata.h"
#include "testutils/testasserts.h"
#include "trainffTestUtil.h"

namespace alexandria
{

namespace
{

using trainfftest::TrainOutput;
using Options = std::vector<std::pair<std::string, std::string>>;

//! The population size, one individual per core
const int popSize = 4;

//! Options for the genetic algorithm, as in the benchmarks
Options gaOptions(const std::string &optimizer, int maxGenerations)
{
    return {
        { "-seed", "219463979" },
        { "-v", "3" },
        { "-optimizer", optimizer },
        { "-pop_size", std::to_string(popSize) },
        { "-max_generations", std::to_string(maxGenerations) },
        { "-max_test_generations", "10" },
        { "-random_init", "" },
        { "-n_crossovers", "1" },
        { "-ga_boltz_temp", "0.5" },
        { "-ga_boltz_anneal", "0.5" },
        { "-cp_gen_interval", "2" },
        { "-cp_pop_frac", "0.2" },
        { "-fc_bound", "10000" },
        { "-ener_boltz_temp", "3000" }
    };
}

//! Options for the MCMC part of HYBRID and MCMC
Options mcmcOptions(int maxIter)
{
    return {
        { "-max_iter", std::to_string(maxIter) },
        { "-temp", "0.025" },
        { "-anneal_begin", "0.1" },
        { "-anneal_end", "0.9" },
        { "-anneal_global_begin", "0.1" },
        { "-anneal_global_end", "0.9" }
    };
}

//! \return the options combined
Options combine(Options a, const Options &b)
{
    a.insert(a.end(), b.begin(), b.end());
    return a;
}

class TrainFFMpiTest : public gmx::test::CommandLineTestBase
{
protected:
    /*! \brief Start the relaxations in the steps of the chains on the GPU from the forces on the shells
     * By default the steps that follow one in which many conformations
     * stalled start from the forces on all particles, see ShellStartChoice.
     * The tests compute the same way every time, the way that takes the
     * forces on the atoms for stalled conformations only, which several of
     * them test. ShellStartChoiceGpu tests the choice.
     */
    void SetUp() override
    {
        setenv("ACT_GPU_SHELL_START", "1", 1);
    }

    void TearDown() override
    {
        unsetenv("ACT_GPU_SHELL_START");
    }

    /*! \brief Run train_ff and check the output on the master
     * All ranks wait until the master has read the output, since the
     * temporary files are removed by each rank at the end of the test.
     * \param[in] ffName      Force field file
     * \param[in] molName     Base name of the molprop and selection file
     * \param[in] options     The options
     * \param[in] nFitness    Expected number of lines in the fitness file,
     *                        zero if there is none
     */
    void runAndCheck(const std::string &ffName,
                     const std::string &molName,
                     const Options     &options,
                     size_t             nFitness)
    {
        const auto output = trainfftest::runTrainFF(&fileManager(), "train", ffName, molName, options);
        EXPECT_EQ(0, output.status);
        if (gmx_node_rank() == 0)
        {
            EXPECT_GT(output.finalChi2, 0);
            EXPECT_NE(std::string::npos, output.forceField.find("</alexandria_chemistry>"));
            EXPECT_EQ(nFitness, output.fitness.size());
            // Each line has the fitness of each individual
            for (const auto &line : output.fitness)
            {
                std::istringstream iss(line);
                double             f;
                int                n = 0;
                while (iss >> f)
                {
                    // The file has six decimals
                    EXPECT_GE(f, output.finalChi2*(1 - 1e-6) - 1e-6);
                    n += 1;
                }
                EXPECT_EQ(popSize, n) << line;
            }
            gmx::test::TestReferenceChecker checker(rootChecker());
            checker.setDefaultTolerance(gmx::test::relativeToleranceAsFloatingPoint(1.0, 1e-4));
            trainfftest::checkOutput(&checker, output);
        }
        trainfftest::barrier();
    }
};

// Test: HYBRID training of the hydrogen fluoride dimer, with virtual sites
// and a catastrophe in the second generation
TEST_F(TrainFFMpiTest, HybridHydrogenFluoride)
{
    auto options = combine(gaOptions("HYBRID", 3), mcmcOptions(2));
    options.emplace_back("-fit", "charge eta chi zeta vs2a sigma epsilon gamma delta");
    options.emplace_back("-fc_allelec", "1");
    options.emplace_back("-fc_exch", "1");
    options.emplace_back("-fc_disp", "1");
    options.emplace_back("-fc_mu", "1");
    options.emplace_back("-fc_quad", "1");
    // The initial population and one line per generation
    runAndCheck("4S-lj14-7-pg-hvdw.xml", "hf-hf", options, 4);
}

// Test: With -maxh the genetic algorithm stops after the generation in which
// the time is up, here the first of many, in which no individual starts a
// Monte Carlo iteration. The training ends in an orderly way on all
// processes, with the gene pool to continue from.
TEST_F(TrainFFMpiTest, HybridMaxHours)
{
    auto options = combine(gaOptions("HYBRID", 1000000), mcmcOptions(100000000));
    options.emplace_back("-fit", "charge eta chi zeta vs2a sigma epsilon gamma delta");
    options.emplace_back("-fc_allelec", "1");
    options.emplace_back("-fc_exch", "1");
    options.emplace_back("-fc_disp", "1");
    options.emplace_back("-maxh", "1e-9");
    const auto progress = fileManager().getTemporaryFilePath("hybrid-maxh.jsonl");
    options.emplace_back("-progress", progress);
    const auto output = trainfftest::runTrainFF(&fileManager(), "hybridmaxh", "4S-lj14-7-pg-hvdw.xml", "hf-hf", options);
    EXPECT_EQ(0, output.status);
    if (gmx_node_rank() == 0)
    {
        ASSERT_TRUE(output.json["train_ff"].contains("time_limit"));
        EXPECT_EQ("yes", output.json["train_ff"]["time_limit"]["reached"].get<std::string>());
        EXPECT_TRUE(output.sensitivity.is_null());
        bool terminated = false;
        for (const auto &line : output.log)
        {
            terminated = terminated || line.find("TimeTerminator: evolution will be terminated after generation 1 ") != std::string::npos;
        }
        EXPECT_TRUE(terminated);
        // One generation, and the individuals it ended with
        const auto lines = trainfftest::readProgress(progress);
        ASSERT_EQ(2U, lines.size());
        EXPECT_EQ("generation", lines[1]["event"].get<std::string>());
        EXPECT_EQ(1, lines[1]["generation"].get<int>());
        const auto pool = trainfftest::readLines(fileManager().getTemporaryFilePath("hybridmaxh-pool.csv"));
        int        n    = 0;
        for (const auto &line : pool)
        {
            n += line.find_first_not_of(" \t\r") != std::string::npos ? 1 : 0;
        }
        EXPECT_EQ(popSize, n);
    }
    trainfftest::barrier();
}

// Test: With -progress the master writes a line with a JSON object for the
// start and for each generation of HYBRID training, with the best chi
// squared so far
TEST_F(TrainFFMpiTest, HybridProgress)
{
    auto options = combine(gaOptions("HYBRID", 3), mcmcOptions(2));
    options.emplace_back("-fit", "charge eta chi zeta vs2a sigma epsilon gamma delta");
    options.emplace_back("-fc_allelec", "1");
    options.emplace_back("-fc_exch", "1");
    options.emplace_back("-fc_disp", "1");
    const auto progress = fileManager().getTemporaryFilePath("hybrid-progress.jsonl");
    options.emplace_back("-progress", progress);
    const auto output = trainfftest::runTrainFF(&fileManager(), "hybridprogress", "4S-lj14-7-pg-hvdw.xml", "hf-hf", options);
    EXPECT_EQ(0, output.status);
    if (gmx_node_rank() == 0)
    {
        const auto lines = trainfftest::readProgress(progress);
        ASSERT_GE(lines.size(), 4U);
        const auto &start = lines.front();
        EXPECT_EQ("start", start["event"].get<std::string>());
        EXPECT_EQ("HYBRID", start["optimizer"].get<std::string>());
        EXPECT_EQ(3, start["ngenerations"].get<int>());
        EXPECT_EQ(2, start["niterations"].get<int>());
        EXPECT_EQ(popSize, start["population"].get<int>());
        EXPECT_GT(start["nparameters"].get<int>(), 0);
        // One line for each generation, in order, others are steps of the
        // chain of the master
        int    generation = 0;
        double best       = 0;
        for (size_t i = 1; i < lines.size(); i++)
        {
            const auto &js    = lines[i];
            const auto  event = js["event"].get<std::string>();
            if (event == "step")
            {
                EXPECT_EQ(generation + 1, js["generation"].get<int>());
                continue;
            }
            ASSERT_EQ("generation", event);
            generation += 1;
            EXPECT_EQ(generation, js["generation"].get<int>());
            EXPECT_EQ(3, js["ngenerations"].get<int>());
            ASSERT_TRUE(js["improved"].is_boolean());
            ASSERT_TRUE(js["best"]["train"].is_number());
            const double chi2 = js["best"]["train"].get<double>();
            EXPECT_GT(chi2, 0);
            if (generation > 1)
            {
                // The best individual so far never gets worse
                EXPECT_LE(chi2, best);
            }
            best = chi2;
            EXPECT_GE(js["elapsed"]["value"].get<double>(), 0);
        }
        EXPECT_EQ(3, generation);
        EXPECT_EQ("generation", lines.back()["event"].get<std::string>());
        // The log file has six digits
        EXPECT_NEAR(output.finalChi2, best, 1e-5*output.finalChi2);
    }
    trainfftest::barrier();
}

// Test: GA training of Lennard-Jones parameters on alcohol and water dimers
TEST_F(TrainFFMpiTest, GAInterBooze)
{
    auto options = gaOptions("GA", 5);
    options.emplace_back("-fit", "sigma epsilon");
    options.emplace_back("-fc_allelec", "1");
    options.emplace_back("-fc_exch", "1");
    options.emplace_back("-fc_disp", "1");
    // An individual for each process, as in the reference data: with a GPU
    // the default of -lockstep would plan groups and leave a process idle
    options.emplace_back("-lockstep", "1");
    // The initial population and one line per generation
    runAndCheck("lj-pc.xml", "booze-inter", options, 6);
}

/* Test: The options of the genetic algorithm that no other test switches
 * on change the evolution, or do not where they should not. All runs start
 * from the same population. The algorithm for the selection probabilities
 * (-prob_computer) matters, and RANK is the default. More mutations
 * (-pr_mut), larger ones (-percent) and more crossovers (-pr_cross) give
 * other individuals; without crossovers, mutations and catastrophes all
 * individuals are copies of those of the first population. Randomizing
 * individuals when the volume of the population is small (-vfp_vol_frac_limit
 * and -vfp_pop_frac) changes the evolution, and the logarithm of the volume
 * (-log_volume) gives the same decisions. The lowest chi squared never is
 * above that of the first population.
 */
TEST_F(TrainFFMpiTest, GAOptions)
{
    const int nGenerations = 6;
    auto      base         = gaOptions("GA", nGenerations);
    base.emplace_back("-fit", "sigma epsilon");
    base.emplace_back("-fc_allelec", "1");
    base.emplace_back("-fc_exch", "1");
    base.emplace_back("-fc_disp", "1");
    // An individual for each process, which makes its own first individual:
    // with a GPU the default of -lockstep would plan groups from a queue,
    // whose first population depends on the options
    base.emplace_back("-lockstep", "1");
    // Replace the value of an option, or add the option
    const auto with = [](Options options, const Options &changes)
    {
        for (const auto &c : changes)
        {
            bool found = false;
            for (auto &o : options)
            {
                if (o.first == c.first)
                {
                    o.second = c.second;
                    found    = true;
                }
            }
            if (!found)
            {
                options.push_back(c);
            }
        }
        return options;
    };
    const std::vector<std::pair<std::string, Options>> variants = {
        { "base", {} },
        { "rank", { { "-prob_computer", "RANK" } } },
        { "fitness", { { "-prob_computer", "FITNESS" } } },
        { "boltzmann", { { "-prob_computer", "BOLTZMANN" } } },
        { "mut", { { "-pr_mut", "0.9" } } },
        { "mutpercent", { { "-pr_mut", "0.9" }, { "-percent", "0.5" } } },
        { "cross", { { "-pr_cross", "0.95" } } },
        { "copies", { { "-pr_cross", "0" }, { "-pr_mut", "0" }, { "-cp_gen_interval", "-1" } } },
        { "vfp", { { "-vfp_vol_frac_limit", "1" }, { "-vfp_pop_frac", "0.5" } } },
        { "vfplog", { { "-vfp_vol_frac_limit", "1" }, { "-vfp_pop_frac", "0.5" }, { "-log_volume", "" } } }
    };
    std::map<std::string, TrainOutput> output;
    for (const auto &v : variants)
    {
        output[v.first] = trainfftest::runTrainFF(&fileManager(), "gaopt-" + v.first, "lj-pc.xml", "booze-inter",
                                                  with(base, v.second));
        EXPECT_EQ(0, output[v.first].status) << v.first;
    }
    if (gmx_node_rank() == 0)
    {
        // The fitness of all individuals of a line of the fitness file
        const auto values = [](const std::string &line)
        {
            std::istringstream  iss(line);
            std::vector<double> f;
            for (double x; iss >> x; )
            {
                f.push_back(x);
            }
            return f;
        };
        const auto &first = output["base"].fitness;
        ASSERT_EQ(static_cast<size_t>(nGenerations + 1), first.size());
        const auto initial     = values(first[0]);
        ASSERT_EQ(static_cast<size_t>(popSize), initial.size());
        const double initialBest = *std::min_element(initial.begin(), initial.end());
        for (const auto &v : variants)
        {
            SCOPED_TRACE(v.first);
            const auto &out = output[v.first];
            ASSERT_EQ(first.size(), out.fitness.size());
            // The same first population
            EXPECT_EQ(first[0], out.fitness[0]);
            EXPECT_GT(out.finalChi2, 0);
            // The fitness file has six decimals
            EXPECT_LE(out.finalChi2, initialBest*(1 + 1e-6) + 1e-6);
            EXPECT_NE(std::string::npos, out.forceField.find("</alexandria_chemistry>"));
        }
        const auto same = [&output](const std::string &a, const std::string &b)
        {
            return output[a].fitness == output[b].fitness;
        };
        EXPECT_TRUE(same("base", "rank"));
        EXPECT_FALSE(same("base", "fitness"));
        EXPECT_FALSE(same("base", "boltzmann"));
        EXPECT_FALSE(same("fitness", "boltzmann"));
        EXPECT_FALSE(same("base", "mut"));
        EXPECT_FALSE(same("mut", "mutpercent"));
        EXPECT_FALSE(same("base", "cross"));
        EXPECT_FALSE(same("base", "copies"));
        EXPECT_FALSE(same("base", "vfp"));
        EXPECT_TRUE(same("vfp", "vfplog"));
        // Without crossovers, mutations and catastrophes there are no new individuals
        for (const auto &line : output["copies"].fitness)
        {
            for (double f : values(line))
            {
                EXPECT_TRUE(std::find(initial.begin(), initial.end(), f) != initial.end()) << line;
            }
        }
        // With them there are
        size_t nnew = 0;
        for (const auto &line : first)
        {
            for (double f : values(line))
            {
                if (std::find(initial.begin(), initial.end(), f) == initial.end())
                {
                    nnew += 1;
                }
            }
        }
        EXPECT_GT(nnew, 0u);
    }
    trainfftest::barrier();
}

//! An individual as the verbose log file has it: the genes and the fitness as printed
struct LoggedGenome
{
    //! The genes
    std::vector<std::string> genes;
    //! The fitness for the training set
    double                   fitness = 0;
};

/*! \brief The populations that the log file has after a header
 * \param[in] log    The lines of the log file
 * \param[in] header The line before the populations to return
 * \return the population after each line with the header
 */
std::vector<std::vector<LoggedGenome>> loggedPopulations(const std::vector<std::string> &log,
                                                         const std::string              &header)
{
    std::vector<std::vector<LoggedGenome>> populations;
    bool                                   reading = false;
    const std::string                      start("Genome: [");
    const std::string                      fitness("fitness_[Train]:");
    for (const auto &line : log)
    {
        if (line == header)
        {
            populations.emplace_back();
            reading = true;
        }
        else if (reading && line.rfind(start, 0) == 0)
        {
            LoggedGenome       genome;
            std::istringstream iss(line.substr(start.size(), line.find(']') - start.size()));
            for (std::string gene; iss >> gene; )
            {
                genome.genes.push_back(gene);
            }
            const auto fpos = line.find(fitness);
            if (fpos != std::string::npos)
            {
                genome.fitness = std::stod(line.substr(fpos + fitness.size()));
            }
            populations.back().push_back(genome);
        }
        else if (reading && !line.empty() && line != ".")
        {
            reading = false;
        }
    }
    return populations;
}

/*! \brief Check the generations of a run of the genetic algorithm
 *
 * In a function of its own, such that a failed assertion on the master
 * does not skip the barrier at the end of the test, for which the other
 * processes wait.
 * \param[in] output       The output of train_ff with verbosity 4
 * \param[in] nGenerations The number of generations
 * \param[in] nElites      The number of elites
 * \param[in] prCross      The probability of a crossover
 * \param[in] prMut        The probability of a mutation
 */
void checkGenerations(const TrainOutput &output,
                      int                nGenerations,
                      int                nElites,
                      double             prCross,
                      double             prMut)
{
    const auto oldPops = loggedPopulations(output.log, "Old population after probability calculation.");
    const auto newPops = loggedPopulations(output.log, "Population after mutating.");
    ASSERT_EQ(static_cast<size_t>(nGenerations), oldPops.size());
    ASSERT_EQ(static_cast<size_t>(nGenerations), newPops.size());
    double best       = oldPops[0][0].fitness;
    size_t nNewGenes  = 0;
    size_t nRecombine = 0;
    for (int g = 0; g < nGenerations; g++)
    {
        SCOPED_TRACE("generation " + std::to_string(g + 1));
        const auto &oldPop = oldPops[g];
        const auto &newPop = newPops[g];
        ASSERT_EQ(static_cast<size_t>(popSize), oldPop.size());
        ASSERT_EQ(static_cast<size_t>(popSize), newPop.size());
        const size_t nGenes = oldPop[0].genes.size();
        ASSERT_GT(nGenes, 1u);
        for (int i = 0; i < popSize; i++)
        {
            ASSERT_EQ(nGenes, oldPop[i].genes.size());
            ASSERT_EQ(nGenes, newPop[i].genes.size());
            best = std::min(best, std::min(oldPop[i].fitness, newPop[i].fitness));
        }
        // The old population is sorted, the best first
        for (int i = 1; i < popSize; i++)
        {
            EXPECT_LE(oldPop[i-1].fitness, oldPop[i].fitness);
        }
        if (g > 0)
        {
            // It is the new population of the previous generation
            std::vector<double> before, now;
            for (int i = 0; i < popSize; i++)
            {
                before.push_back(newPops[g-1][i].fitness);
                now.push_back(oldPop[i].fitness);
            }
            std::sort(before.begin(), before.end());
            EXPECT_EQ(before, now);
        }
        // The elites
        for (int i = 0; i < nElites; i++)
        {
            EXPECT_EQ(oldPop[i].genes, newPop[i].genes) << "elite " << i;
            EXPECT_EQ(oldPop[i].fitness, newPop[i].fitness) << "elite " << i;
        }
        if (nElites > 0)
        {
            // The best is the first of the elites, nothing is worse than that
            double newBest = newPop[0].fitness;
            for (int i = 1; i < popSize; i++)
            {
                newBest = std::min(newBest, newPop[i].fitness);
            }
            EXPECT_LE(newBest, oldPop[0].fitness);
        }
        // The children, in pairs
        for (int child = nElites; child < popSize; child += 2)
        {
            const auto &c1 = newPop[child].genes;
            const auto &c2 = newPop[child+1].genes;
            // The pairs of different parents that these children can have
            int nParents  = 0;
            // Whether the children are the unchanged parents
            bool copies   = false;
            for (int p1 = 0; p1 < popSize; p1++)
            {
                for (int p2 = 0; p2 < popSize; p2++)
                {
                    if (p1 == p2)
                    {
                        continue;
                    }
                    const auto &g1 = oldPop[p1].genes;
                    const auto &g2 = oldPop[p2].genes;
                    bool        ok = true;
                    for (size_t j = 0; ok && j < nGenes; j++)
                    {
                        ok = ((c1[j] == g1[j] && c2[j] == g2[j]) ||
                              (c1[j] == g2[j] && c2[j] == g1[j]));
                    }
                    if (ok)
                    {
                        nParents += 1;
                        if (c1 == g1 && c2 == g2)
                        {
                            copies = true;
                        }
                    }
                }
            }
            // Genes that no individual of the old population has at this place
            size_t newGenes = 0;
            for (const auto &c : { c1, c2 })
            {
                for (size_t j = 0; j < nGenes; j++)
                {
                    bool found = false;
                    for (int p = 0; p < popSize; p++)
                    {
                        found = found || (c[j] == oldPop[p].genes[j]);
                    }
                    if (!found)
                    {
                        newGenes += 1;
                    }
                }
            }
            nNewGenes += newGenes;
            if (0 == prMut)
            {
                EXPECT_EQ(0u, newGenes) << "children " << child << " and " << child + 1;
                EXPECT_GT(nParents, 0) << "children " << child << " and " << child + 1;
                if (0 == prCross)
                {
                    EXPECT_TRUE(copies) << "children " << child << " and " << child + 1;
                }
                if (nParents > 0 && !copies)
                {
                    nRecombine += 1;
                }
            }
        }
    }
    if (0 == prMut)
    {
        EXPECT_EQ(0u, nNewGenes);
        if (0 == prCross)
        {
            EXPECT_EQ(0u, nRecombine);
        }
        else
        {
            EXPECT_GT(nRecombine, 0u);
        }
    }
    else
    {
        // All genes of all children are changed, but for those at a bound
        const size_t nChildGenes = nGenerations*(popSize - nElites)*oldPops[0][0].genes.size();
        EXPECT_GT(nNewGenes, nChildGenes*3/4);
    }
    // The result is the best of all generations, the log file has six digits
    EXPECT_NEAR(best, output.finalChi2, 2e-6*best);
}

// Test: The generations of the genetic algorithm, as the verbose log file
// shows them. With two elites the two best individuals go unchanged, with
// their fitness, to the next generation, and the best fitness never gets
// worse. Without mutations and catastrophes each pair of children has all
// the genes of two different parents, each gene once and at its own place,
// and nothing else. With mutations the children have genes that were not in
// the old population. In all cases the result is the best individual
// of all generations, also without elites.
TEST_F(TrainFFMpiTest, GADriver)
{
    const int nGenerations = 6;
    auto      base         = gaOptions("GA", nGenerations);
    base.emplace_back("-fit", "sigma epsilon");
    base.emplace_back("-fc_allelec", "1");
    base.emplace_back("-fc_exch", "1");
    base.emplace_back("-fc_disp", "1");
    for (auto &o : base)
    {
        if (o.first == "-v")
        {
            o.second = "4";
        }
        else if (o.first == "-cp_gen_interval")
        {
            o.second = "-1";
        }
    }
    struct Variant
    {
        //! Label of the run
        std::string label;
        //! Number of elites
        int         nElites;
        //! Probability of a crossover
        double      prCross;
        //! Probability of a mutation
        double      prMut;
    };
    const std::vector<Variant> variants = {
        { "cross", 2, 1, 0 },
        { "crosshalf", 2, 0.5, 0 },
        { "nocross", 2, 0, 0 },
        { "mutate", 2, 1, 1 },
        { "noelites", 0, 1, 1 },
        { "noelitescross", 0, 1, 0 }
    };
    for (const auto &v : variants)
    {
        SCOPED_TRACE(v.label);
        auto options = base;
        options.emplace_back("-n_elites", std::to_string(v.nElites));
        options.emplace_back("-pr_cross", std::to_string(v.prCross));
        options.emplace_back("-pr_mut", std::to_string(v.prMut));
        const auto output = trainfftest::runTrainFF(&fileManager(), "gadriver-" + v.label, "lj-pc.xml", "booze-inter", options);
        EXPECT_EQ(0, output.status);
        if (gmx_node_rank() == 0)
        {
            checkGenerations(output, nGenerations, v.nElites, v.prCross, v.prMut);
        }
    }
    trainfftest::barrier();
}

// Test: GA training continued from the gene pool of a previous run starts
// with the best individual of that run
TEST_F(TrainFFMpiTest, GAGenePool)
{
    auto options = gaOptions("GA", 2);
    options.emplace_back("-fit", "sigma epsilon");
    options.emplace_back("-fc_allelec", "1");
    options.emplace_back("-fc_exch", "1");
    options.emplace_back("-fc_disp", "1");
    const auto first = trainfftest::runTrainFF(&fileManager(), "first", "lj-pc.xml", "booze-inter", options);
    EXPECT_EQ(0, first.status);
    // The pool is written by the master when there is a new best individual
    const auto pool = fileManager().getTemporaryFilePath("first-pool.csv");
    auto continued = options;
    continued.emplace_back("-gpin", pool);
    auto second = trainfftest::runTrainFF(&fileManager(), "second", "lj-pc.xml", "booze-inter", continued);
    EXPECT_EQ(0, second.status);
    if (gmx_node_rank() == 0)
    {
        ASSERT_FALSE(second.fitness.empty());
        std::istringstream iss(second.fitness[0]);
        double             best = 1e30;
        int                n    = 0;
        for (double f; iss >> f; n++)
        {
            best = std::min(best, f);
        }
        EXPECT_EQ(popSize, n);
        // The fitness file has six decimals
        EXPECT_NEAR(first.finalChi2, best, 1e-6*first.finalChi2 + 1e-6);
        EXPECT_LE(second.finalChi2, first.finalChi2*(1 + 1e-6) + 1e-6);
    }
    trainfftest::barrier();
}

/*! \brief Check that a run started from the gene pool of another run
 *
 * In a function of its own, see checkGenerations.
 * \param[in] first    The output of the run that wrote the pool, with verbosity 4
 * \param[in] second   The output of the run that read it, with verbosity 4
 * \param[in] poolFile The gene pool
 */
void checkGenePoolRestart(const TrainOutput &first,
                          const TrainOutput &second,
                          const std::string &poolFile)
{
    // The genomes in the pool
    std::vector<std::vector<double>> genomes;
    for (const auto &line : trainfftest::readLines(poolFile))
    {
        std::istringstream  iss(line);
        std::vector<double> genome;
        for (double gene; iss >> gene; )
        {
            genome.push_back(gene);
        }
        if (!genome.empty())
        {
            genomes.push_back(genome);
        }
    }
    ASSERT_EQ(static_cast<size_t>(popSize), genomes.size());
    // Whether an individual of the log file, with six digits, is one of the pool
    const auto same = [](const LoggedGenome &logged, const std::vector<double> &genome)
    {
        if (logged.genes.size() != genome.size())
        {
            return false;
        }
        for (size_t j = 0; j < genome.size(); j++)
        {
            if (std::abs(std::stod(logged.genes[j]) - genome[j]) > 1e-5*std::abs(genome[j]) + 1e-12)
            {
                return false;
            }
        }
        return true;
    };
    // The population of the first run that was written: that of the last
    // generation with a new best individual, or the first population,
    // which the log file has sorted. The fitness of each individual of
    // the pool comes from that population.
    auto       populations = loggedPopulations(first.log, "Population after mutating.");
    const auto sorted      = loggedPopulations(first.log, "Old population after probability calculation.");
    ASSERT_FALSE(sorted.empty());
    populations.insert(populations.begin(), sorted[0]);
    std::vector<double> expected;
    int                 generation = -1;
    for (size_t p = 0; p < populations.size(); p++)
    {
        std::vector<double> fitness;
        std::vector<bool>   used(populations[p].size(), false);
        for (const auto &genome : genomes)
        {
            for (size_t i = 0; i < populations[p].size(); i++)
            {
                if (!used[i] && same(populations[p][i], genome))
                {
                    used[i] = true;
                    fitness.push_back(populations[p][i].fitness);
                    break;
                }
            }
        }
        if (fitness.size() == genomes.size())
        {
            expected   = fitness;
            generation = p;
        }
    }
    ASSERT_GE(generation, 0) << "No generation of the first run has the population of the gene pool";
    // A generation with a better individual than the first population had
    EXPECT_GT(generation, 0);
    // The second run starts with these individuals, in the order of the pool
    ASSERT_FALSE(second.fitness.empty());
    std::istringstream  iss(second.fitness[0]);
    std::vector<double> fitness;
    for (double f; iss >> f; )
    {
        fitness.push_back(f);
    }
    ASSERT_EQ(static_cast<size_t>(popSize), fitness.size());
    double best = fitness[0];
    for (int i = 0; i < popSize; i++)
    {
        EXPECT_NEAR(expected[i], fitness[i], 1e-5*fitness[i] + 1e-6) << "individual " << i;
        best = std::min(best, fitness[i]);
    }
    // The best one is the result of the first run
    EXPECT_NEAR(first.finalChi2, best, 1e-6*first.finalChi2 + 1e-6);
    // The first generation of the second run is made from this population, sorted
    const auto oldPops = loggedPopulations(second.log, "Old population after probability calculation.");
    ASSERT_FALSE(oldPops.empty());
    ASSERT_EQ(static_cast<size_t>(popSize), oldPops[0].size());
    std::sort(fitness.begin(), fitness.end());
    for (int i = 0; i < popSize; i++)
    {
        EXPECT_NEAR(fitness[i], oldPops[0][i].fitness, 1e-5*fitness[i] + 1e-6) << "individual " << i;
        bool inPool = false;
        for (const auto &genome : genomes)
        {
            inPool = inPool || same(oldPops[0][i], genome);
        }
        EXPECT_TRUE(inPool) << "individual " << i;
    }
}

// Test: A gene pool that is read back gives the population that was
// written, with the same fitness for each individual. The pool has the
// population of the last generation with a new best individual, which the
// verbose log file of the first run has with its fitness values. The run
// that continues from the pool starts with these individuals in the same
// order, and its fitness file starts with their fitness values, within the
// six digits of the log file.
TEST_F(TrainFFMpiTest, GAGenePoolReproducesFitnesses)
{
    // Mutations of all genes, such that a better individual is found
    auto options = gaOptions("GA", 8);
    options.emplace_back("-fit", "sigma epsilon");
    options.emplace_back("-fc_allelec", "1");
    options.emplace_back("-fc_exch", "1");
    options.emplace_back("-fc_disp", "1");
    options.emplace_back("-n_elites", "2");
    options.emplace_back("-pr_mut", "1");
    for (auto &o : options)
    {
        if (o.first == "-v")
        {
            o.second = "4";
        }
    }
    const auto first = trainfftest::runTrainFF(&fileManager(), "poolfirst", "lj-pc.xml", "booze-inter", options);
    EXPECT_EQ(0, first.status);
    const auto pool = fileManager().getTemporaryFilePath("poolfirst-pool.csv");
    auto continued = options;
    continued.emplace_back("-gpin", pool);
    const auto second = trainfftest::runTrainFF(&fileManager(), "poolsecond", "lj-pc.xml", "booze-inter", continued);
    EXPECT_EQ(0, second.status);
    if (gmx_node_rank() == 0)
    {
        checkGenePoolRestart(first, second, pool);
    }
    trainfftest::barrier();
}

// Test: with fewer individuals than processes, the process left over is idle
// and leaves the communicator of ACT. The others must not use a collective
// of all processes then: the charge map was broadcast to all of them, which
// the barrier of the idle process matched, such that the processes hung at
// the end of the program, or here.
TEST_F(TrainFFMpiTest, IdleProcess)
{
    if (gmx_node_num() != popSize)
    {
        // Only with as many processes as the other tests have individuals
        return;
    }
    // The GA needs an even population
    auto options = combine(gaOptions("MCMC", 1), mcmcOptions(2));
    for (auto &o : options)
    {
        if (o.first == "-pop_size")
        {
            o.second = std::to_string(popSize - 1);
        }
    }
    options.emplace_back("-fit", "sigma epsilon");
    options.emplace_back("-fc_allelec", "1");
    options.emplace_back("-fc_exch", "1");
    options.emplace_back("-fc_disp", "1");
    const auto output = trainfftest::runTrainFF(&fileManager(), "idle", "lj-pc.xml", "booze-inter", options);
    EXPECT_EQ(0, output.status);
    if (gmx_node_rank() == 0)
    {
        EXPECT_GT(output.finalChi2, 0);
        EXPECT_NE(std::string::npos, output.forceField.find("</alexandria_chemistry>"));
    }
    // A collective of all processes, as at the end of the program
    int rank = gmx_node_rank();
    int sum  = 0;
#if GMX_MPI
    MPI_Allreduce(&rank, &sum, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
#endif
    EXPECT_EQ(gmx_node_num()*(gmx_node_num() - 1)/2, sum);
    trainfftest::barrier();
}

//! \return the contents of a file
static std::string fileContents(const std::string &fileName)
{
    const std::ifstream in(fileName);
    std::ostringstream ss;
    ss << in.rdbuf();
    return ss.str();
}

// Test: The gene pool written every five generations and at the end is that
// written in each generation with a better individual. This training finds
// better individuals in generations 1, 2, 5, 6 and 7, so the last one is
// only written at the end.
TEST_F(TrainFFMpiTest, GenePoolInterval)
{
    auto options = combine(gaOptions("HYBRID", 7), mcmcOptions(2));
    options.emplace_back("-fit", "sigma epsilon");
    options.emplace_back("-fc_allelec", "1");
    options.emplace_back("-fc_exch", "1");
    options.emplace_back("-fc_disp", "1");
    auto each = options;
    each.emplace_back("-gpout_interval", "1");
    auto five = options;
    five.emplace_back("-gpout_interval", "5");
    const auto first  = trainfftest::runTrainFF(&fileManager(), "each", "lj-pc.xml", "booze-inter", each);
    const auto second = trainfftest::runTrainFF(&fileManager(), "five", "lj-pc.xml", "booze-inter", five);
    EXPECT_EQ(0, first.status);
    EXPECT_EQ(0, second.status);
    if (gmx_node_rank() == 0)
    {
        const auto poolEach = fileContents(fileManager().getTemporaryFilePath("each-pool.csv"));
        const auto poolFive = fileContents(fileManager().getTemporaryFilePath("five-pool.csv"));
        EXPECT_FALSE(poolEach.empty());
        EXPECT_EQ(poolEach, poolFive);
        EXPECT_EQ(first.finalChi2, second.finalChi2);
    }
    trainfftest::barrier();
}

//! \return the number of tables of the components of the training function for the training set in a log file
static int countComponents(const std::vector<std::string> &log)
{
    return std::count_if(log.begin(), log.end(), [](const std::string &line)
    {
        return line.find("Components of training function for Train set") != std::string::npos;
    });
}

// Test: With more individuals than processes the middlemen compute them
// from the queue, also the one of the master, and send the components of
// the training function with their fitness. The master writes them to the
// log file in each generation, as often as when it computes an individual
// itself with one individual per process.
TEST_F(TrainFFMpiTest, QueueComponents)
{
    if (gmx_node_num() != popSize)
    {
        // Only with as many processes as the other tests have individuals
        return;
    }
    auto options = combine(gaOptions("HYBRID", 3), mcmcOptions(2));
    options.emplace_back("-fit", "sigma epsilon");
    options.emplace_back("-fc_allelec", "1");
    options.emplace_back("-fc_exch", "1");
    options.emplace_back("-fc_disp", "1");
    auto queue = options;
    for (auto &o : queue)
    {
        if (o.first == "-pop_size")
        {
            o.second = std::to_string(2*popSize);
        }
    }
    const auto direct = trainfftest::runTrainFF(&fileManager(), "direct", "lj-pc.xml", "booze-inter", options);
    const auto queued = trainfftest::runTrainFF(&fileManager(), "queued", "lj-pc.xml", "booze-inter", queue);
    EXPECT_EQ(0, direct.status);
    EXPECT_EQ(0, queued.status);
    if (gmx_node_rank() == 0)
    {
        // At the start, in each generation and at the end
        EXPECT_EQ(3 + 2, countComponents(direct.log));
        EXPECT_EQ(countComponents(direct.log), countComponents(queued.log));
    }
    trainfftest::barrier();
}

// Test: MCMC training of bonded parameters of alcohols on four cores
TEST_F(TrainFFMpiTest, MCMCIntraBooze)
{
    auto options = combine(gaOptions("MCMC", 1), mcmcOptions(2));
    options.emplace_back("-fit", "De b c bondlength angle kt c1 c2 c3 c4 c5");
    options.emplace_back("-fc_epot", "1");
    options.emplace_back("-fc_force", "0.1");
    // MCMC does not write fitness files
    runAndCheck("halgren-PG.xml", "booze-mono", options, 0);
}

// Test: A name given to -fit that the force field has no parameter for
// stops all processes with an error, which the master writes
TEST_F(TrainFFMpiTest, UnknownFitName)
{
    const auto log = fileManager().getTemporaryFilePath("unknownfit.log");
    gmx::test::CommandLine cmd;
    cmd.append("train_ff");
    cmd.addOption("-ff", fileManager().getInputFilePath("forcefields/halgren-PG.xml"));
    cmd.addOption("-mp", fileManager().getInputFilePath("molprop/booze-mono.xml"));
    cmd.addOption("-sel", fileManager().getInputFilePath("molprop/booze-mono.dat"));
    cmd.addOption("-o", fileManager().getTemporaryFilePath("unknownfit-ff.xml"));
    cmd.addOption("-g", log);
    auto options = combine(gaOptions("MCMC", 1), mcmcOptions(2));
    options.emplace_back("-fit", "kb bondlength");
    options.emplace_back("-fc_epot", "1");
    for (const auto &opt : options)
    {
        if (opt.second.empty())
        {
            cmd.append(opt.first);
        }
        else
        {
            cmd.addOption(opt.first.c_str(), opt.second);
        }
    }
    int status = 0;
    {
        const trainfftest::ScopedWorkingDirectory cwd(std::filesystem::path(log).parent_path());
        status = train_ff(cmd.argc(), cmd.argv());
    }
    // In all processes
    EXPECT_EQ(1, status);
    if (gmx_node_rank() == 0)
    {
        bool told = false;
        for (const auto &line : trainfftest::readLines(log))
        {
            told = told || line.find("no parameter with the name 'kb' given to -fit") != std::string::npos;
        }
        EXPECT_TRUE(told);
    }
    trainfftest::barrier();
}

// Test: MCMC with two individuals, on four cores each has a helper that
// computes part of the compounds. The reference data are from a run on
// two cores without helpers, such that the helpers give the same result.
TEST_F(TrainFFMpiTest, MCMCHelpers)
{
    auto options = combine(gaOptions("MCMC", 1), mcmcOptions(2));
    for (auto &o : options)
    {
        if (o.first == "-pop_size")
        {
            o.second = "2";
        }
    }
    options.emplace_back("-fit", "De b c bondlength angle kt c1 c2 c3 c4 c5");
    options.emplace_back("-fc_epot", "1");
    options.emplace_back("-fc_force", "0.1");
    runAndCheck("halgren-PG.xml", "booze-mono", options, 0);
}

/*! \brief The components of chi squared of the initial parameters of the training set
 * \param[in] log The lines of the log file
 * \return for each component but the total its chi squared and its total weight
 */
static std::map<std::string, std::pair<double, double>> trainComponents(const std::vector<std::string> &log)
{
    std::map<std::string, std::pair<double, double>> values;
    bool                                             reading = false;
    for (const auto &line : log)
    {
        if (line.find("initial parameter vector chi2 components") != std::string::npos)
        {
            reading = true;
        }
        else if (reading && line.find("weighted:") != std::string::npos)
        {
            std::istringstream iss(line);
            std::string        name, tw, fc, weighted, ims;
            double             chi2, total, force, product;
            if ((iss >> name >> chi2 >> tw >> total >> fc >> force >> weighted >> product >> ims) &&
                ims == "Train" && name != "TOT")
            {
                values[name] = { chi2, total };
            }
        }
        else if (reading && line.rfind("TOT", 0) == 0)
        {
            break;
        }
    }
    return values;
}

/*! \brief A selection of the alcohol and water dimers with weights for the training compounds
 * \param[in] fileManager The test files
 * \param[in] label       For the name of the file
 * \param[in] first       The weight of the first training compound, none if empty
 * \param[in] second      The same for the second one
 * \return The selection file, written by the first process
 */
static std::string weightedSelection(gmx::test::TestFileManager *fileManager,
                                     const std::string          &label,
                                     const std::string          &first,
                                     const std::string          &second)
{
    const auto selFile = fileManager->getTemporaryFilePath(label + ".dat");
    if (gmx_node_rank() == 0)
    {
        std::ofstream sel(selFile);
        sel << "methanol#water|Train" << (first.empty() ? "" : "|" + first) << "\n";
        sel << "methanol#methanol|Train" << (second.empty() ? "" : "|" + second) << "\n";
        sel << "water#water|Test\n";
    }
    trainfftest::barrier();
    return selFile;
}

// Test: The weights of the compounds in the selection file reach the
// processes that compute them (issue 1569): the chi squared and the total
// weight of each component are the sums over the compounds of their weight
// times their part, such that those with weight three for one training
// compound and those with weight three for the other one add up to four
// times the ones without weights, see TrainFFTest.SelectionWeights.
TEST_F(TrainFFMpiTest, SelectionWeights)
{
    auto options = combine(gaOptions("MCMC", 1), mcmcOptions(1));
    for (auto &o : options)
    {
        if (o.first == "-pop_size")
        {
            o.second = "2";
        }
        else if (o.first == "-ener_boltz_temp")
        {
            // The total weights are numbers of structures
            o.second = "0";
        }
    }
    options.emplace_back("-fit", "sigma epsilon");
    options.emplace_back("-fc_allelec", "1");
    options.emplace_back("-fc_exch", "1");
    options.emplace_back("-fc_disp", "1");
    options.emplace_back("-lockstep", "1");
    const auto train = [this, &options](const std::string &label, const std::string &first, const std::string &second)
    {
        return trainfftest::runTrainFF(&fileManager(), label, "lj-pc.xml", "booze-inter", options, "",
                                       weightedSelection(&fileManager(), label, first, second));
    };
    const auto plain  = train("mpi-weights-none", "", "");
    const auto first  = train("mpi-weights-first", "3", "");
    const auto second = train("mpi-weights-second", "", "3");
    const auto same   = train("mpi-weights-same", "0.5", "0.5");
    for (const auto *output : { &plain, &first, &second, &same })
    {
        EXPECT_EQ(0, output->status);
    }
    if (gmx_node_rank() == 0)
    {
        const auto p = trainComponents(plain.log);
        const auto a = trainComponents(first.log);
        const auto b = trainComponents(second.log);
        const auto s = trainComponents(same.log);
        ASSERT_FALSE(p.empty());
        ASSERT_EQ(p.size(), a.size());
        ASSERT_EQ(p.size(), b.size());
        ASSERT_EQ(p.size(), s.size());
        for (const auto &c : p)
        {
            SCOPED_TRACE(c.first);
            const auto &pc = c.second;
            const auto &ac = a.at(c.first);
            const auto &bc = b.at(c.first);
            const auto &sc = s.at(c.first);
            EXPECT_GT(pc.second, 0);
            EXPECT_NE(pc.second, ac.second);
            EXPECT_NE(pc.second, bc.second);
            EXPECT_DOUBLE_EQ(4*pc.second, ac.second + bc.second);
            // The log has three decimals
            EXPECT_NEAR(4*pc.first, ac.first + bc.first, 0.004 + 1e-9*pc.first);
            EXPECT_DOUBLE_EQ(0.5*pc.second, sc.second);
            EXPECT_NEAR(0.5*pc.first, sc.first, 0.001 + 1e-9*pc.first);
        }
        ASSERT_GT(plain.initialChi2, 0);
        // The same weight for all changes nothing, the log has six digits
        EXPECT_NEAR(plain.initialChi2, same.initialChi2, 1e-5*plain.initialChi2);
        EXPECT_GT(std::abs(plain.initialChi2 - first.initialChi2), 1e-3*plain.initialChi2);
    }
    trainfftest::barrier();
}

// Test: As MCMCHelpers, with the charges of hydrogen fluoride generated
// from the monomer and copied to the dimer, see -qcompound, which each
// processor does for its own molecules. The reference data are from a run on
// two cores without helpers.
TEST_F(TrainFFMpiTest, MCMCHelpersCompound)
{
    auto options = combine(gaOptions("MCMC", 1), mcmcOptions(2));
    for (auto &o : options)
    {
        if (o.first == "-pop_size")
        {
            o.second = "2";
        }
    }
    options.emplace_back("-fit", "chi eta zeta sigma epsilon");
    options.emplace_back("-fc_allelec", "1");
    options.emplace_back("-fc_mu", "1");
    options.emplace_back("-qcompound", "");
    runAndCheck("4S-lj14-7-pg-hvdw.xml", "hf-hf", options, 0);
}

// Test: The two-dimensional sensitivity analysis of a force field, with
// the chi-squared divided over the master and the middlemen. The reference
// data are a copy of those of TrainFFTest.Sensitivity2DJson, such that the
// distributed analysis has to give the same result as on a single core.
TEST_F(TrainFFMpiTest, Sensitivity2DMiddlemen)
{
    const Options options = {
        { "-seed", "219463979" },
        { "-v", "3" },
        { "-optimizer", "MCMC" },
        { "-pop_size", std::to_string(popSize) },
        { "-max_iter", "1" },
        { "-nooptimize", "" },
        { "-norandom_init", "" },
        { "-sensitivity", "2D" },
        { "-fc_bound", "10000" },
        { "-ener_boltz_temp", "3000" },
        { "-fit", "sigma epsilon" },
        { "-fc_allelec", "1" },
        { "-fc_exch", "1" },
        { "-fc_disp", "1" }
    };
    const auto output = trainfftest::runTrainFF(&fileManager(), "sens2d", "lj-pc-trained.xml",
                                                "booze-inter", options);
    EXPECT_EQ(0, output.status);
    if (gmx_node_rank() == 0)
    {
        gmx::test::TestReferenceChecker checker(rootChecker());
        trainfftest::checkSensitivity2D(&checker, output);
    }
    trainfftest::barrier();
}

// Test: As Sensitivity2DMiddlemen, with two individuals on four cores, such
// that the master has a helper that computes part of the compounds, and has
// to get the parameters of each point. The reference data are a copy of
// those of TrainFFTest.Sensitivity2DJson.
TEST_F(TrainFFMpiTest, Sensitivity2DHelpers)
{
    const Options options = {
        { "-seed", "219463979" },
        { "-v", "3" },
        { "-optimizer", "MCMC" },
        { "-pop_size", "2" },
        { "-max_iter", "1" },
        { "-nooptimize", "" },
        { "-norandom_init", "" },
        { "-sensitivity", "2D" },
        { "-fc_bound", "10000" },
        { "-ener_boltz_temp", "3000" },
        { "-fit", "sigma epsilon" },
        { "-fc_allelec", "1" },
        { "-fc_exch", "1" },
        { "-fc_disp", "1" }
    };
    const auto output = trainfftest::runTrainFF(&fileManager(), "sens2dh", "lj-pc-trained.xml",
                                                "booze-inter", options);
    EXPECT_EQ(0, output.status);
    if (gmx_node_rank() == 0)
    {
        gmx::test::TestReferenceChecker checker(rootChecker());
        trainfftest::checkSensitivity2D(&checker, output);
    }
    trainfftest::barrier();
}

// Test: HYBRID with the two-dimensional analysis as the test for a local
// minimum in each generation, the middlemen compute part of it
TEST_F(TrainFFMpiTest, HybridCurvature2D)
{
    auto options = combine(gaOptions("HYBRID", 3), mcmcOptions(2));
    options.emplace_back("-fit", "charge eta chi zeta vs2a sigma epsilon gamma delta");
    options.emplace_back("-fc_allelec", "1");
    options.emplace_back("-fc_exch", "1");
    options.emplace_back("-fc_disp", "1");
    options.emplace_back("-fc_mu", "1");
    options.emplace_back("-fc_quad", "1");
    options.emplace_back("-sensitivity", "2D");
    options.emplace_back("-max_local_minimum_generations", "1");
    auto output = trainfftest::runTrainFF(&fileManager(), "curv2d", "4S-lj14-7-pg-hvdw.xml",
                                          "hf-hf", options);
    EXPECT_EQ(0, output.status);
    if (gmx_node_rank() == 0)
    {
        // The test in each generation is two-dimensional
        int ngen = 0;
        for (const auto &line : output.log)
        {
            if (line.find("Curvature analysis (2D)") != std::string::npos)
            {
                EXPECT_NE(std::string::npos, line.find("pairs converged")) << line;
                ngen += 1;
            }
            EXPECT_EQ(std::string::npos, line.find("Curvature analysis (1D)")) << line;
        }
        EXPECT_GT(ngen, 0);
        // And so is the analysis after training
        ASSERT_TRUE(output.sensitivity.contains("sensitivity"));
        EXPECT_EQ("2D", output.sensitivity["sensitivity"]["mode"].get<std::string>());
        EXPECT_TRUE(output.sensitivity["sensitivity"].contains("pairs"));
    }
    trainfftest::barrier();
}

// Test: Adaptive step sizes are not implemented yet. HYBRID with
// -adaptive_steps therefore does no curvature analysis in each generation,
// which costs two evaluations per parameter and used to be done without any
// use of the result, the log file says that the option is ignored, and
// the training is the same as without the option.
TEST_F(TrainFFMpiTest, AdaptiveStepsNoCurvatureAnalysis)
{
    auto options = combine(gaOptions("HYBRID", 3), mcmcOptions(2));
    options.emplace_back("-fit", "charge eta chi zeta vs2a sigma epsilon gamma delta");
    options.emplace_back("-fc_allelec", "1");
    options.emplace_back("-fc_exch", "1");
    options.emplace_back("-fc_disp", "1");
    options.emplace_back("-fc_mu", "1");
    options.emplace_back("-fc_quad", "1");
    const auto plain = trainfftest::runTrainFF(&fileManager(), "plainsteps", "4S-lj14-7-pg-hvdw.xml",
                                               "hf-hf", options);
    EXPECT_EQ(0, plain.status);
    options.emplace_back("-adaptive_steps", "");
    const auto output = trainfftest::runTrainFF(&fileManager(), "adaptive", "4S-lj14-7-pg-hvdw.xml",
                                                "hf-hf", options);
    EXPECT_EQ(0, output.status);
    if (gmx_node_rank() == 0)
    {
        bool warned = false;
        for (const auto &line : output.log)
        {
            EXPECT_EQ(std::string::npos, line.find("Curvature analysis")) << line;
            if (line.find("-adaptive_steps") != std::string::npos &&
                line.find("option is ignored") != std::string::npos)
            {
                warned = true;
            }
        }
        EXPECT_TRUE(warned);
        for (const auto &line : plain.log)
        {
            EXPECT_EQ(std::string::npos, line.find("option is ignored")) << line;
        }
        // The same training with and without the option
        ASSERT_FALSE(plain.fitness.empty());
        ASSERT_EQ(plain.fitness.size(), output.fitness.size());
        for (size_t i = 0; i < plain.fitness.size(); i++)
        {
            EXPECT_EQ(plain.fitness[i], output.fitness[i]) << "line " << i;
        }
    }
    trainfftest::barrier();
}

//! \return whether each rank trains polarizable models on the GPU
bool gpuTraining()
{
    int use = (!GMX_DOUBLE && gpu::useGpu()) ? 1 : 0;
    int all = 0;
    MPI_Allreduce(&use, &all, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
    return all == 1;
}

//! Options for short HYBRID runs of a polarizable model, as the alcohol benchmarks
Options polarizableOptions(int populationSize, int maxIter, const std::string &fit)
{
    return {
        { "-seed", "219463979" },
        { "-v", "3" },
        { "-optimizer", "HYBRID" },
        { "-pop_size", std::to_string(populationSize) },
        { "-max_generations", "1" },
        { "-random_init", "" },
        { "-n_crossovers", "1" },
        { "-max_iter", std::to_string(maxIter) },
        { "-temp", "0.025" },
        { "-fc_bound", "10000" },
        { "-fc_inter", "1" },
        { "-fit", fit }
    };
}

/*! \brief Train on the GPU twice in ways that have to give the same result
 * The shells are relaxed from the same positions each time, such that the
 * energies of the same parameters are the same, see -shell_keep.
 * \param[in] fileManager The test files
 * \param[in] label       Prefix of the output files
 * \param[in] options     The options of the first run
 * \param[in] other       The options of the second run
 * \param[in] otherEnv    The environment variable set during the second run, if any
 * \param[in] ffName      The force field
 * \param[in] selFile     The selection of the molecules of booze-inter, all if empty
 */
void compareGpuTrainings(gmx::test::TestFileManager *fileManager,
                         const std::string          &label,
                         const Options              &options,
                         const Options              &other,
                         const char                 *otherEnv = nullptr,
                         const std::string          &ffName   = "alc-pol-wbh.xml",
                         const std::string          &selFile  = "")
{
    auto first = trainfftest::runTrainFF(fileManager, label + "-1", ffName,
                                         "booze-inter", options, "", selFile);
    EXPECT_EQ(0, first.status);
    if (otherEnv)
    {
        setenv(otherEnv, "1", 1);
    }
    auto second = trainfftest::runTrainFF(fileManager, label + "-2", ffName,
                                          "booze-inter", other, "", selFile);
    if (otherEnv)
    {
        unsetenv(otherEnv);
    }
    EXPECT_EQ(0, second.status);
    if (gmx_node_rank() == 0)
    {
        for (const auto *output : { &first, &second })
        {
            EXPECT_TRUE(std::any_of(output->log.begin(), output->log.end(), [](const std::string &line)
                                    { return line.find("GPU resident relaxation") != std::string::npos; }))
                << "The GPU did not train";
        }
        ASSERT_GT(first.finalChi2, 0);
        // The log has six significant digits
        EXPECT_NEAR(first.finalChi2, second.finalChi2, 2e-5*first.finalChi2);
    }
    trainfftest::barrier();
}

// Test: With -lockstep, the GPU computes the individuals of a middleman
// together, each with the bounds of its own charges, as one at a time. The
// second charges of the polarizable model are trained with the charges, such
// that they differ between the individuals.
TEST_F(TrainFFMpiTest, LockstepChargesGpu)
{
    if (!gmx::test::gpuTestRuns(gpuTraining(), "no GPU or double precision"))
    {
        return;
    }
    // Four individuals on each of the three middlemen
    auto options = polarizableOptions(12, 2, "charge");
    options.emplace_back("-noshell_keep", "");
    auto together = options, oneByOne = options;
    together.emplace_back("-lockstep", "4");
    oneByOne.emplace_back("-lockstep", "1");
    compareGpuTrainings(&fileManager(), "lockstep", together, oneByOne);
}

// Test: As LockstepChargesGpu with -qcompound, where the GPU generates the
// charges of the compounds of each replica from their structures, see
// FragmentHandler::chargeStructure: those of a stretched water monomer for
// the water dimer, with a polarizable model of which the charges depend on
// the structure
TEST_F(TrainFFMpiTest, LockstepCompoundChargesGpu)
{
    if (!gmx::test::gpuTestRuns(gpuTraining(), "no GPU or double precision"))
    {
        return;
    }
    const auto selFile = fileManager().getTemporaryFilePath("water-dimer.dat");
    if (gmx_node_rank() == 0)
    {
        std::ofstream sel(selFile);
        sel << "water#water|Train\n";
    }
    trainfftest::barrier();
    auto options = polarizableOptions(12, 2, "chi eta");
    options.emplace_back("-noshell_keep", "");
    options.emplace_back("-qcompound", "");
    options.emplace_back("-charges", fileManager().getInputFilePath("molprop/water-stretched.xml"));
    auto together = options, oneByOne = options;
    together.emplace_back("-lockstep", "4");
    oneByOne.emplace_back("-lockstep", "1");
    compareGpuTrainings(&fileManager(), "lockstep-compound", together, oneByOne, nullptr,
                        "water_hyperpol2.xml", selFile);
}

// Test: A polarizable model with Slater charges of the first row is trained
// on the GPU, which generates the charges too: -lockstep gives the same as
// one individual at a time, and the processor finds the same deviation for
// the first parameters, within single precision.
TEST_F(TrainFFMpiTest, SlaterFirstRowGpu)
{
    if (!gmx::test::gpuTestRuns(gpuTraining(), "no GPU or double precision"))
    {
        return;
    }
    // The alcohol model with all its charges Slater charges of the first row
    const auto ffFile = fileManager().getTemporaryFilePath("alc-pol-slater.xml");
    if (gmx_node_rank() == 0)
    {
        ForceField pd;
        readForceField(fileManager().getInputFilePath("forcefields/alc-pol-wbh.xml"), &pd);
        pd.setChargeDistribution(ChargeDistributionType::Slater);
        for (auto &pt : *pd.particleTypes())
        {
            pt.second.removeOption("row");
            pt.second.setOption("row", "1");
        }
        ASSERT_TRUE(ForceComputer::gpuTrainable(&pd));
        writeForceField(ffFile, &pd, false);
        ForceField written;
        readForceField(ffFile, &written);
        ASSERT_EQ(ChargeDistributionType::Slater, written.chargeDistribution());
        ASSERT_TRUE(ForceComputer::gpuTrainable(&written));
    }
    trainfftest::barrier();
    auto options = polarizableOptions(12, 2, "chi eta");
    options.emplace_back("-noshell_keep", "");
    auto together = options, oneByOne = options;
    together.emplace_back("-lockstep", "4");
    oneByOne.emplace_back("-lockstep", "1");
    const auto train = [this, &ffFile](const std::string &label, const Options &opts)
    {
        return trainfftest::runTrainFF(&fileManager(), label, "", "booze-inter", opts, "", "", ffFile);
    };
    const auto first     = train("slater-1", together);
    const auto second    = train("slater-2", oneByOne);
    const bool gpuBefore = gpu::setUseGpu(false);
    const auto processor = train("slater-3", oneByOne);
    (void) gpu::setUseGpu(gpuBefore);
    EXPECT_EQ(0, first.status);
    EXPECT_EQ(0, second.status);
    EXPECT_EQ(0, processor.status);
    if (gmx_node_rank() == 0)
    {
        const auto gpuTrained = [](const TrainOutput &output)
        {
            return std::any_of(output.log.begin(), output.log.end(), [](const std::string &line)
                               { return line.find("GPU resident relaxation") != std::string::npos; });
        };
        EXPECT_TRUE(gpuTrained(first)) << "The GPU did not train";
        EXPECT_TRUE(gpuTrained(second)) << "The GPU did not train";
        EXPECT_FALSE(gpuTrained(processor));
        ASSERT_GT(first.finalChi2, 0);
        // The log has six significant digits
        EXPECT_NEAR(first.finalChi2, second.finalChi2, 2e-5*first.finalChi2);
        ASSERT_GT(processor.initialChi2, 0);
        EXPECT_NEAR(processor.initialChi2, first.initialChi2, 1e-4*processor.initialChi2);
        EXPECT_NEAR(processor.initialChi2, second.initialChi2, 1e-4*processor.initialChi2);
    }
    trainfftest::barrier();
}

// Test: -lockstep 0 chooses groups of 6 on 2 middlemen for 12 individuals
// on one GPU, see planLockstep, and leaves the fourth process idle, which
// trains as -lockstep 6 does with all processes
TEST_F(TrainFFMpiTest, LockstepAutoGpu)
{
    if (!gmx::test::gpuTestRuns(gpuTraining(), "no GPU or double precision"))
    {
        return;
    }
    auto options = polarizableOptions(12, 2, "charge");
    options.emplace_back("-noshell_keep", "");
    auto automatic = options, explicitly = options;
    automatic.emplace_back("-lockstep", "0");
    explicitly.emplace_back("-lockstep", "6");
    compareGpuTrainings(&fileManager(), "lockstep-auto", automatic, explicitly);
}

//! Options for short HYBRID runs of the alcohol monomers with their potential energies and forces as targets
Options monomerForceOptions(int populationSize, int maxIter)
{
    return {
        { "-seed", "219463979" },
        { "-v", "3" },
        { "-optimizer", "HYBRID" },
        { "-pop_size", std::to_string(populationSize) },
        { "-max_generations", "1" },
        { "-norandom_init", "" },
        { "-n_crossovers", "1" },
        { "-max_iter", std::to_string(maxIter) },
        { "-temp", "0.025" },
        { "-fc_bound", "10000" },
        { "-fc_epot", "1" },
        { "-fc_force", "1" },
        { "-noshell_keep", "" },
        { "-fit", "De bondlength kt angle alpha" }
    };
}

//! \return whether a line of the log has the text
bool logHas(const trainfftest::TrainOutput &output, const std::string &text)
{
    return std::any_of(output.log.begin(), output.log.end(), [&text](const std::string &line)
                       { return line.find(text) != std::string::npos; });
}

/*! \brief The seconds per middleman of a part of the program, from the table of the timings in the log
 * The columns after the name of the part are the seconds, their
 * percentage, and the seconds per master and per middleman.
 * \return the seconds per middleman, -1 if the part is not in the table
 */
double middlemenSeconds(const trainfftest::TrainOutput &output, const std::string &part)
{
    for (const auto &line : output.log)
    {
        if (line.compare(0, part.size(), part) == 0 && line.size() > part.size() && line[part.size()] == ' ')
        {
            std::istringstream in(line.substr(part.size()));
            double             seconds = 0, percent = 0, master = 0, middlemen = -1;
            in >> seconds >> percent >> master >> middlemen;
            return in ? middlemen : -1;
        }
    }
    return -1;
}

/*! \brief Expect that the middlemen trained on the GPU, not only the master
 * A process whose GPU failed when it started computes everything on the
 * processor, which the master reports, see gpu::gpuFailure. The relaxation
 * of the shells on the GPU then has no time in the middlemen.
 */
void expectMiddlemenOnGpu(const trainfftest::TrainOutput &output)
{
    EXPECT_FALSE(logHas(output, "could not use their GPU")) << "Processes computed on the processor";
    EXPECT_GT(middlemenSeconds(output, "GPU resident relaxation"), 0) << "The middlemen did not train on the GPU";
}

// Test: With the forces on the atoms as a target the GPU trains as well: it
// computes the forces and their deviations, and -lockstep 0 chooses groups
// of individuals for it, which train as the same -lockstep given explicitly.
// If a developer turns the forces on the GPU off, each middleman gets one
// individual at a time, and the log says why the processor computes the
// molecules (issue 1711).
TEST_F(TrainFFMpiTest, LockstepAutoForcesGpu)
{
    if (!gmx::test::gpuTestRuns(gpuTraining(), "no GPU or double precision"))
    {
        return;
    }
    auto automatic = monomerForceOptions(12, 2), explicitly = automatic;
    automatic.emplace_back("-lockstep", "0");
    explicitly.emplace_back("-lockstep", "6");
    auto first  = trainfftest::runTrainFF(&fileManager(), "lockstep-forces-1", "alc-pol-wbh.xml",
                                          "booze-mono", automatic);
    auto second = trainfftest::runTrainFF(&fileManager(), "lockstep-forces-2", "alc-pol-wbh.xml",
                                          "booze-mono", explicitly);
    setenv("ACT_NO_GPU_FORCES", "1", 1);
    const auto third  = trainfftest::runTrainFF(&fileManager(), "lockstep-forces-3", "alc-pol-wbh.xml",
                                                "booze-mono", automatic);
    unsetenv("ACT_NO_GPU_FORCES");
    EXPECT_EQ(0, first.status);
    EXPECT_EQ(0, second.status);
    EXPECT_EQ(0, third.status);
    if (gmx_node_rank() == 0)
    {
        const std::string warning = "The GPU does not compute the molecules of the training, since the forces of the atoms are a target";
        for (const auto *output : { &first, &second })
        {
            EXPECT_TRUE(logHas(*output, "GPU resident relaxation")) << "The GPU did not train";
            EXPECT_TRUE(logHas(*output, "GPU resident forces")) << "The GPU did not compute the forces";
            EXPECT_FALSE(logHas(*output, warning)) << "The processor computed the molecules";
            expectMiddlemenOnGpu(*output);
        }
        EXPECT_TRUE(logHas(first, "-lockstep 0: with ")) << "-lockstep 0 planned no groups for the GPU";
        ASSERT_GT(first.finalChi2, 0);
        // The log has six significant digits
        EXPECT_NEAR(first.finalChi2, second.finalChi2, 2e-5*first.finalChi2);
        EXPECT_TRUE(logHas(third, "-lockstep 0: the GPU was told not to compute the forces of the atoms"))
            << "-lockstep 0 planned groups for the GPU";
        EXPECT_TRUE(logHas(third, warning)) << "No warning that the processor computes the molecules";
        EXPECT_FALSE(logHas(third, "GPU resident relaxation")) << "The GPU trained after all";
        // The processor and the GPU differ within single precision
        EXPECT_NEAR(first.finalChi2, third.finalChi2, 1e-3*first.finalChi2);
    }
    trainfftest::barrier();
}

// Test: -lockstep 0 measures the GPU memory of the molecules on the GPU of
// the master when it has read them, and plans the middlemen with it, which
// trains as with the plan made before the molecules are read
// (ACT_NO_GPU_MEASURE): both are groups of 6 on 2 middlemen here
TEST_F(TrainFFMpiTest, LockstepAutoMeasuredGpu)
{
    if (!gmx::test::gpuTestRuns(gpuTraining(), "no GPU or double precision"))
    {
        return;
    }
    auto options = polarizableOptions(12, 2, "charge");
    options.emplace_back("-noshell_keep", "");
    options.emplace_back("-lockstep", "0");
    const auto measured = trainfftest::runTrainFF(&fileManager(), "lockstep-measured-1", "alc-pol-wbh.xml",
                                                  "booze-inter", options);
    setenv("ACT_NO_GPU_MEASURE", "1", 1);
    const auto early = trainfftest::runTrainFF(&fileManager(), "lockstep-measured-2", "alc-pol-wbh.xml",
                                               "booze-inter", options);
    unsetenv("ACT_NO_GPU_MEASURE");
    EXPECT_EQ(0, measured.status);
    EXPECT_EQ(0, early.status);
    if (gmx_node_rank() == 0)
    {
        EXPECT_TRUE(logHas(measured, "The molecules take ")) << "The memory of the molecules was not measured";
        EXPECT_FALSE(logHas(early, "The molecules take ")) << "The memory of the molecules was measured";
        for (const auto *output : { &measured, &early })
        {
            EXPECT_TRUE(logHas(*output, "-lockstep 0: with ")) << "-lockstep 0 planned no groups for the GPU";
            EXPECT_TRUE(logHas(*output, "GPU resident relaxation")) << "The GPU did not train";
        }
        ASSERT_GT(measured.finalChi2, 0);
        // The log has six significant digits
        EXPECT_NEAR(measured.finalChi2, early.finalChi2, 2e-5*measured.finalChi2);
    }
    trainfftest::barrier();
}

// Test: -lockstep 0 puts no more middlemen on a GPU than hold their
// molecules. With the memory of a GPU set to 1000 MB with
// ACT_GPU_DEVICE_MEMORY, three processes on a GPU would get 300 MB each,
// less than a context, so one GPU gets one middleman next to the master
// instead of the two it aims for, with a message, and the training runs on
// the GPU. Without measurement the estimate gives the same, with its own
// message.
TEST_F(TrainFFMpiTest, LockstepAutoMemoryGpu)
{
    if (!gmx::test::gpuTestRuns(gpuTraining(), "no GPU or double precision"))
    {
        return;
    }
    auto options = polarizableOptions(12, 2, "charge");
    options.emplace_back("-noshell_keep", "");
    options.emplace_back("-lockstep", "0");
    const auto all = trainfftest::runTrainFF(&fileManager(), "lockstep-memory-1", "alc-pol-wbh.xml",
                                             "booze-inter", options);
    setenv("ACT_GPU_DEVICE_MEMORY", "1000", 1);
    const auto little = trainfftest::runTrainFF(&fileManager(), "lockstep-memory-2", "alc-pol-wbh.xml",
                                                "booze-inter", options);
    setenv("ACT_NO_GPU_MEASURE", "1", 1);
    const auto estimated = trainfftest::runTrainFF(&fileManager(), "lockstep-memory-3", "alc-pol-wbh.xml",
                                                   "booze-inter", options);
    unsetenv("ACT_NO_GPU_MEASURE");
    unsetenv("ACT_GPU_DEVICE_MEMORY");
    EXPECT_EQ(0, all.status);
    EXPECT_EQ(0, little.status);
    EXPECT_EQ(0, estimated.status);
    if (gmx_node_rank() == 0)
    {
        EXPECT_FALSE(logHas(all, "The memory of the GPUs limits this plan")) << "The memory of the GPU limited the middlemen";
        // With several GPUs each process may have one for itself
        if (logHas(little, "-lockstep 0: with 1 GPU(s), "))
        {
            EXPECT_TRUE(logHas(little, "-lockstep 0: with 1 GPU(s), 1 middlemen compute groups of 12 individuals"));
            EXPECT_TRUE(logHas(little, "The memory of the GPUs limits this plan"))
                << "The memory of the GPU did not limit the middlemen";
            EXPECT_TRUE(logHas(estimated, "The memory of a GPU, 1.0 GB, holds at most 1 middleman:"))
                << "The estimated memory did not limit the middlemen";
        }
        for (const auto *output : { &all, &little, &estimated })
        {
            EXPECT_TRUE(logHas(*output, "-lockstep 0: with ")) << "-lockstep 0 planned no groups for the GPU";
            EXPECT_TRUE(logHas(*output, "GPU resident relaxation")) << "The GPU did not train";
            expectMiddlemenOnGpu(*output);
            EXPECT_GT(output->finalChi2, 0);
        }
        // The same plan, measured or estimated
        EXPECT_NEAR(little.finalChi2, estimated.finalChi2, 2e-5*little.finalChi2);
    }
    trainfftest::barrier();
}

// Test: A group of individuals that does not fit into the GPU memory, here
// set to 1 MB with ACT_GPU_MEMORY_BUDGET, is computed one individual at a
// time, with the same result as all at once, see ForceComputer::setGpuMemoryBudget
TEST_F(TrainFFMpiTest, LockstepInPartsGpu)
{
    if (!gmx::test::gpuTestRuns(gpuTraining(), "no GPU or double precision"))
    {
        return;
    }
    auto options = polarizableOptions(12, 2, "charge");
    options.emplace_back("-noshell_keep", "");
    options.emplace_back("-lockstep", "4");
    compareGpuTrainings(&fileManager(), "lockstep-parts", options, options, "ACT_GPU_MEMORY_BUDGET");
}

/*! \brief The number of calls of the GPU chain in the time table of a log file
 * \param[in] log The lines of the log file
 * \return the number of calls, 0 if the chain did not run
 */
double gpuChainCalls(const std::vector<std::string> &log)
{
    for (const auto &line : log)
    {
        if (line.compare(0, 10, "GPU chain ") == 0)
        {
            const auto fields = gmx::splitString(line);
            return fields.empty() ? 0 : std::stod(fields.back());
        }
    }
    return 0;
}

// Test: With the forces on the atoms as a target, the Monte Carlo steps run
// as a chain on the GPU, which adds the deviations of the forces to the chi
// squared there, with the same result as the steps as separate evaluations
// (ACT_NO_GPU_CHAIN), one individual at a time and in groups (-lockstep).
TEST_F(TrainFFMpiTest, ChainForcesGpu)
{
    if (!gmx::test::gpuTestRuns(gpuTraining(), "no GPU or double precision"))
    {
        return;
    }
    for (const std::string lockstep : { "1", "2" })
    {
        SCOPED_TRACE("-lockstep " + lockstep);
        auto options = monomerForceOptions(6, 6);
        options.emplace_back("-lockstep", lockstep);
        auto chain = trainfftest::runTrainFF(&fileManager(), "chain-forces-1-" + lockstep, "alc-pol-wbh.xml",
                                             "booze-mono", options);
        setenv("ACT_NO_GPU_CHAIN", "1", 1);
        auto steps = trainfftest::runTrainFF(&fileManager(), "chain-forces-2-" + lockstep, "alc-pol-wbh.xml",
                                             "booze-mono", options);
        unsetenv("ACT_NO_GPU_CHAIN");
        EXPECT_EQ(0, chain.status);
        EXPECT_EQ(0, steps.status);
        if (gmx_node_rank() == 0)
        {
            EXPECT_GT(gpuChainCalls(chain.log), 0) << "The GPU chain did not run";
            EXPECT_EQ(0, gpuChainCalls(steps.log)) << "The GPU chain ran";
            for (const auto *output : { &chain, &steps })
            {
                EXPECT_TRUE(logHas(*output, "GPU resident forces")) << "The GPU did not compute the forces";
            }
            ASSERT_GT(chain.finalChi2, 0);
            // The log has six significant digits
            EXPECT_NEAR(chain.finalChi2, steps.finalChi2, 2e-5*chain.finalChi2);
        }
        trainfftest::barrier();
    }
}

/*! \brief The alcohol monomers with the hydrogen type of the force field ACS-g1
 * \param[in] fileManager The test files
 * \return The molprop file, written by the first process
 */
std::string hydrogenMonomers(gmx::test::TestFileManager *fileManager)
{
    const auto mpFile = fileManager->getTemporaryFilePath("booze-mono-h.xml");
    if (gmx_node_rank() == 0)
    {
        const std::ifstream in(fileManager->getInputFilePath("molprop/booze-mono.xml"));
        std::stringstream buffer;
        buffer << in.rdbuf();
        std::string text = buffer.str();
        for (const std::string type : { "hc", "h1", "ho" })
        {
            const std::string from = "obtype=\"" + type + "\"";
            for (auto pos = text.find(from); pos != std::string::npos; pos = text.find(from, pos))
            {
                text.replace(pos, from.size(), "obtype=\"h\"");
            }
        }
        std::ofstream out(mpFile);
        out << text;
    }
    trainfftest::barrier();
    return mpFile;
}

// Test: A force field without shells trains with the Monte Carlo chain on the
// GPU as well, with the result of the steps as separate evaluations
// (ACT_NO_GPU_CHAIN). The oxygen and the carbon of methanol have no Van der
// Waals interactions within the molecule, such that the GPU has no value for
// their parameters: the steps that change those change nothing else. The
// test set is computed after the steps of each individual, for which the
// molecules on the GPU are made again: the chain of the next individual still
// runs, see ACMFitnessComputer::chainRetry.
TEST_F(TrainFFMpiTest, ChainWithoutShellsGpu)
{
    if (!gmx::test::gpuTestRuns(gpuTraining(), "no GPU or double precision"))
    {
        return;
    }
    const auto mpFile = hydrogenMonomers(&fileManager());
    const Options options = {
        { "-seed", "219463979" },
        { "-v", "3" },
        { "-optimizer", "HYBRID" },
        { "-pop_size", "6" },
        { "-max_generations", "1" },
        { "-norandom_init", "" },
        { "-n_crossovers", "1" },
        { "-max_iter", "2" },
        { "-temp", "0.025" },
        { "-fc_epot", "1" },
        { "-fc_force", "1" },
        { "-max_test_generations", "1" },
        { "-lockstep", "1" },
        // Its points would be chains as well, see SensitivityChainGpu
        { "-sensitivity", "No" },
        { "-fit", "kb bondlength kt angle sigma epsilon" }
    };
    const auto chain = trainfftest::runTrainFF(&fileManager(), "chain-noshells-1", "ACS-g1.xml",
                                               "booze-mono", options, mpFile);
    setenv("ACT_NO_GPU_CHAIN", "1", 1);
    const auto steps = trainfftest::runTrainFF(&fileManager(), "chain-noshells-2", "ACS-g1.xml",
                                               "booze-mono", options, mpFile);
    unsetenv("ACT_NO_GPU_CHAIN");
    EXPECT_EQ(0, chain.status);
    EXPECT_EQ(0, steps.status);
    if (gmx_node_rank() == 0)
    {
        EXPECT_TRUE(logHas(chain, "Minimum chi2 for Test")) << "The test set was not computed";
        // A chain for each individual
        EXPECT_EQ(6, gpuChainCalls(chain.log)) << "The GPU chain did not run for each individual";
        EXPECT_EQ(0, gpuChainCalls(steps.log)) << "The GPU chain ran";
        ASSERT_GT(chain.finalChi2, 0);
        // The log has six significant digits
        EXPECT_NEAR(chain.finalChi2, steps.finalChi2, 2e-5*chain.finalChi2);
    }
    trainfftest::barrier();
}

// Test: With a limit on the wall time (-maxh) the Monte Carlo steps run on
// the GPU in blocks of iterations, with the time looked at in between,
// instead of all iterations as one chain. A limit that is not reached
// gives more chains with the same result, without shells and one
// individual at a time and with shells and two at once. That a limit stops
// the steps is tested with the Python interface, which starts the program
// anew: here the time counts from the start of the tests.
TEST_F(TrainFFMpiTest, ChainTimeLimitGpu)
{
    if (!gmx::test::gpuTestRuns(gpuTraining(), "no GPU or double precision"))
    {
        return;
    }
    const auto mpFile = hydrogenMonomers(&fileManager());
    for (const bool withShells : { false, true })
    {
        SCOPED_TRACE(withShells ? "with shells, -lockstep 2" : "without shells, -lockstep 1");
        auto options = monomerForceOptions(6, 40);
        if (!withShells)
        {
            for (auto &o : options)
            {
                if (o.first == "-fit")
                {
                    o.second = "kb bondlength kt angle sigma epsilon";
                }
            }
        }
        options.emplace_back("-lockstep", withShells ? "2" : "1");
        options.emplace_back("-sensitivity", "No");
        const std::string ff    = withShells ? "alc-pol-wbh.xml" : "ACS-g1.xml";
        const std::string label = withShells ? "chain-maxh-pol" : "chain-maxh";
        const auto        file  = withShells ? std::string() : mpFile;
        const auto whole = trainfftest::runTrainFF(&fileManager(), label + "-1", ff, "booze-mono", options, file);
        auto limited = options;
        limited.emplace_back("-maxh", "10");
        const auto blocks = trainfftest::runTrainFF(&fileManager(), label + "-2", ff, "booze-mono", limited, file);
        EXPECT_EQ(0, whole.status);
        EXPECT_EQ(0, blocks.status);
        if (gmx_node_rank() == 0)
        {
            const double calls = gpuChainCalls(whole.log);
            ASSERT_GT(calls, 0) << "The GPU chain did not run";
            EXPECT_GT(gpuChainCalls(blocks.log), calls) << "No blocks with a limit on the time";
            ASSERT_GT(whole.finalChi2, 0);
            // The log has six significant digits
            EXPECT_EQ(whole.finalChi2, blocks.finalChi2);
        }
        trainfftest::barrier();
    }
}

/*! \brief Train a force field without shells on energies and forces, and on dipoles
 * Checks what the log file says about the GPU and the processor, which of
 * them ran the Monte Carlo steps, and what the default of -lockstep planned.
 * \param[in] fileManager The files of the test
 */
void checkTrainingDevice(gmx::test::TestFileManager *fileManager)
{
    const bool gpu    = gpuTraining();
    const auto mpFile = hydrogenMonomers(fileManager);
    const Options options = {
        { "-seed", "219463979" },
        { "-v", "3" },
        { "-optimizer", "HYBRID" },
        { "-pop_size", "6" },
        { "-max_generations", "1" },
        { "-norandom_init", "" },
        { "-n_crossovers", "1" },
        { "-max_iter", "1" },
        { "-temp", "0.025" },
        { "-max_test_generations", "1" },
        { "-sensitivity", "No" },
        { "-fit", "kb bondlength kt angle sigma epsilon" }
    };
    auto energies = options, dipoles = options;
    energies.emplace_back("-fc_epot", "1");
    energies.emplace_back("-fc_force", "1");
    dipoles.emplace_back("-fc_mu", "1");
    const auto first  = trainfftest::runTrainFF(fileManager, "device-note-1", "ACS-g1.xml",
                                                "booze-mono", energies, mpFile);
    // The alcohols with dipoles
    const auto second = trainfftest::runTrainFF(fileManager, "device-note-2", "ACS-g1.xml",
                                                "testAlcohol", dipoles);
    EXPECT_EQ(0, first.status);
    EXPECT_EQ(0, second.status);
    if (gmx_node_rank() == 0)
    {
        const std::string onGpu       = "The GPU computes the training, for this force field without shells";
        const std::string onProcessor = "The processor computes the training, not a GPU: ";
        EXPECT_TRUE(logHas(first, gpu ? onGpu : onProcessor));
        EXPECT_FALSE(logHas(first, gpu ? onProcessor : onGpu));
        EXPECT_EQ(gpu, gpuChainCalls(first.log) > 0) << "The Monte Carlo steps ran on the wrong device";
        // Without -lockstep, train_ff plans groups for the GPU, and without
        // a GPU one individual at a time
        EXPECT_TRUE(logHas(first, gpu ? "-lockstep 0: with " : "-lockstep 0: the GPU does not train this force field here"));
        EXPECT_TRUE(logHas(second, "-lockstep 0: the GPU does not train this force field here"));
        EXPECT_TRUE(logHas(second, onProcessor + (gpu ? "without shells the GPU needs energies or forces" : "")));
        EXPECT_FALSE(logHas(second, onGpu));
        EXPECT_EQ(0, gpuChainCalls(second.log)) << "The GPU chain ran for the dipoles alone";
    }
    trainfftest::barrier();
}

// Test: The log file says whether the GPU or the processor computes the
// training. Without a GPU that is the processor.
TEST_F(TrainFFMpiTest, TrainingDeviceNote)
{
    checkTrainingDevice(&fileManager());
}

// Test: A force field without shells is trained on the GPU by default, if
// the energies or the forces are a target, and on the processor if only the
// dipoles are, and the log file says which.
TEST_F(TrainFFMpiTest, TrainingDeviceNoteGpu)
{
    if (!gmx::test::gpuTestRuns(gpuTraining(), "no GPU or double precision"))
    {
        return;
    }
    checkTrainingDevice(&fileManager());
}

/*! \brief Compare the points of the sensitivity analysis of two trainings
 * \param[in] chain The training with the chains on the GPU
 * \param[in] steps The training with separate evaluations
 */
void compareSensitivityPoints(const trainfftest::TrainOutput &chain,
                              const trainfftest::TrainOutput &steps)
{
    ASSERT_TRUE(chain.sensitivity.contains("sensitivity"));
    ASSERT_TRUE(steps.sensitivity.contains("sensitivity"));
    const auto &a = chain.sensitivity["sensitivity"]["parameters"];
    const auto &b = steps.sensitivity["sensitivity"]["parameters"];
    ASSERT_GT(a.size(), 0);
    ASSERT_EQ(a.size(), b.size());
    for (size_t i = 0; i < a.size(); i++)
    {
        SCOPED_TRACE(a[i]["name"].get<std::string>());
        ASSERT_EQ(a[i]["points"].size(), b[i]["points"].size());
        for (size_t k = 0; k < a[i]["points"].size(); k++)
        {
            const double pa = a[i]["points"][k]["p"].get<double>();
            const double pb = b[i]["points"][k]["p"].get<double>();
            const double ca = a[i]["points"][k]["chi2"].get<double>();
            const double cb = b[i]["points"][k]["chi2"].get<double>();
            // The parameters after training agree to the digits of the chi squared
            EXPECT_NEAR(pa, pb, 2e-5*std::max(1.0, std::abs(pa)));
            EXPECT_NEAR(ca, cb, 2e-5*std::max(1.0, std::abs(ca)));
        }
    }
}

// Test: The sensitivity analysis takes the two values of each parameter as
// steps of the Monte Carlo chains on the GPU that only compute, see
// ACMFitnessComputer::calcPointDeviations, with the chi squared of separate
// evaluations (ACT_NO_GPU_CHAIN): without shells one individual at a time,
// where the master and each middleman run a chain for their part of the
// points, and with shells in groups (-lockstep), where each replica of a
// middleman takes points.
TEST_F(TrainFFMpiTest, SensitivityChainGpu)
{
    if (!gmx::test::gpuTestRuns(gpuTraining(), "no GPU or double precision"))
    {
        return;
    }
    const auto mpFile = hydrogenMonomers(&fileManager());
    const Options noShells = {
        { "-seed", "219463979" },
        { "-v", "3" },
        { "-optimizer", "HYBRID" },
        { "-pop_size", "6" },
        { "-max_generations", "1" },
        { "-norandom_init", "" },
        { "-n_crossovers", "1" },
        { "-max_iter", "2" },
        { "-temp", "0.025" },
        { "-fc_epot", "1" },
        { "-fc_force", "1" },
        { "-lockstep", "1" },
        { "-sensitivity", "1D" },
        { "-fit", "kb bondlength kt angle sigma epsilon" }
    };
    auto shells = polarizableOptions(12, 2, "charge");
    shells.emplace_back("-noshell_keep", "");
    shells.emplace_back("-lockstep", "4");
    shells.emplace_back("-sensitivity", "1D");
    for (const bool withShells : { false, true })
    {
        SCOPED_TRACE(withShells ? "with shells" : "without shells");
        const std::string label = withShells ? "sens-shells" : "sens-noshells";
        const auto run = [&](const std::string &name)
        {
            return withShells ? trainfftest::runTrainFF(&fileManager(), name, "alc-pol-wbh.xml", "booze-inter", shells)
                              : trainfftest::runTrainFF(&fileManager(), name, "ACS-g1.xml", "booze-mono", noShells, mpFile);
        };
        const auto chain = run(label + "-1");
        setenv("ACT_NO_GPU_CHAIN", "1", 1);
        const auto steps = run(label + "-2");
        unsetenv("ACT_NO_GPU_CHAIN");
        EXPECT_EQ(0, chain.status);
        EXPECT_EQ(0, steps.status);
        if (gmx_node_rank() == 0)
        {
            // More chains than those of the individuals, or of their groups
            EXPECT_GT(gpuChainCalls(chain.log), withShells ? 3 : 6) << "No GPU chain for the sensitivity analysis";
            EXPECT_EQ(0, gpuChainCalls(steps.log)) << "The GPU chain ran";
            compareSensitivityPoints(chain, steps);
        }
        trainfftest::barrier();
    }
}

// Test: A group of 4 individuals of which only 3 fit into the GPU memory,
// here set with ACT_GPU_REPLICAS_FIT, is computed in 2 sets of 2, both with
// the Monte Carlo chains on the GPU, see replicasOfEqualSets: twice the calls
// of the chain of the whole group at once, with the same result.
TEST_F(TrainFFMpiTest, LockstepEqualSetsGpu)
{
    if (!gmx::test::gpuTestRuns(gpuTraining(), "no GPU or double precision"))
    {
        return;
    }
    auto options = polarizableOptions(12, 2, "charge");
    options.emplace_back("-noshell_keep", "");
    options.emplace_back("-lockstep", "4");
    // Its points would be chains as well, see SensitivityChainGpu
    options.emplace_back("-sensitivity", "No");
    const auto whole = trainfftest::runTrainFF(&fileManager(), "equal-sets-1", "alc-pol-wbh.xml",
                                               "booze-inter", options);
    setenv("ACT_GPU_REPLICAS_FIT", "3", 1);
    const auto sets = trainfftest::runTrainFF(&fileManager(), "equal-sets-2", "alc-pol-wbh.xml",
                                              "booze-inter", options);
    unsetenv("ACT_GPU_REPLICAS_FIT");
    EXPECT_EQ(0, whole.status);
    EXPECT_EQ(0, sets.status);
    if (gmx_node_rank() == 0)
    {
        ASSERT_GT(whole.finalChi2, 0);
        // The log has six significant digits
        EXPECT_NEAR(whole.finalChi2, sets.finalChi2, 2e-5*whole.finalChi2);
        const double calls = gpuChainCalls(whole.log);
        ASSERT_GT(calls, 0) << "The GPU chain did not run";
        EXPECT_EQ(2*calls, gpuChainCalls(sets.log));
    }
    trainfftest::barrier();
}

// Test: A group of individuals that is not full runs the Monte Carlo chains
// on the GPU as well. With 2 elites, which are not computed again, 10 of 12
// individuals are handed out in groups of 4, 4 and 2: all three run chains,
// the replicas without an individual computing the last one once more, with
// the result of the steps as separate evaluations (ACT_NO_GPU_CHAIN) and of
// one individual at a time. Before, the last group took its steps one
// evaluation at a time while the other processes waited for it.
TEST_F(TrainFFMpiTest, ChainIncompleteGroupGpu)
{
    if (!gmx::test::gpuTestRuns(gpuTraining(), "no GPU or double precision"))
    {
        return;
    }
    auto options = polarizableOptions(12, 2, "charge");
    options.emplace_back("-noshell_keep", "");
    options.emplace_back("-n_elites", "2");
    // Its points would be chains as well, see SensitivityChainGpu
    options.emplace_back("-sensitivity", "No");
    auto groups = options, oneByOne = options;
    groups.emplace_back("-lockstep", "4");
    oneByOne.emplace_back("-lockstep", "1");
    const auto chains = trainfftest::runTrainFF(&fileManager(), "incomplete-1", "alc-pol-wbh.xml",
                                                "booze-inter", groups);
    setenv("ACT_NO_GPU_CHAIN", "1", 1);
    const auto steps = trainfftest::runTrainFF(&fileManager(), "incomplete-2", "alc-pol-wbh.xml",
                                               "booze-inter", groups);
    unsetenv("ACT_NO_GPU_CHAIN");
    const auto single = trainfftest::runTrainFF(&fileManager(), "incomplete-3", "alc-pol-wbh.xml",
                                                "booze-inter", oneByOne);
    EXPECT_EQ(0, chains.status);
    EXPECT_EQ(0, steps.status);
    EXPECT_EQ(0, single.status);
    if (gmx_node_rank() == 0)
    {
        // A chain for each of the three groups, and for each of the ten individuals
        EXPECT_EQ(3, gpuChainCalls(chains.log)) << "Not all groups ran the chain";
        EXPECT_EQ(0, gpuChainCalls(steps.log)) << "The GPU chain ran";
        EXPECT_EQ(10, gpuChainCalls(single.log));
        ASSERT_GT(chains.finalChi2, 0);
        // The log has six significant digits
        EXPECT_NEAR(chains.finalChi2, steps.finalChi2, 2e-5*chains.finalChi2);
        EXPECT_NEAR(chains.finalChi2, single.finalChi2, 2e-5*chains.finalChi2);
    }
    trainfftest::barrier();
}

// Test: The weights of the compounds in the selection file (issue 1569) on
// the GPU, which multiplies the deviations of each molecule by its weight
// when it adds them to chi squared, see gpu::ChainMolecule::weight. With
// different weights for the two training compounds the Monte Carlo chain on
// the GPU gives the result of the steps as separate evaluations
// (ACT_NO_GPU_CHAIN), where the processor adds the deviations of the GPU,
// and the processor alone finds the same chi squared for the first
// parameters, within single precision, which differs from the one without
// weights. For a polarizable model with the interaction energies of dimers
// and the bounds of the charges, and for a model without shells with the
// potential energies and forces of monomers.
TEST_F(TrainFFMpiTest, SelectionWeightsGpu)
{
    if (!gmx::test::gpuTestRuns(gpuTraining(), "no GPU or double precision"))
    {
        return;
    }
    struct Case
    {
        //! For the names of the files
        std::string label;
        //! The force field, the compounds and their molprop file, that of the compounds if empty
        std::string forceField;
        std::string molName;
        std::string mpFile;
        //! The selection with and without weights
        std::string weighted;
        std::string plain;
        //! The options
        Options     options;
    };
    std::vector<Case> cases;
    {
        Case c = { "weights-pol", "alc-pol-wbh.xml", "booze-inter", "",
                   weightedSelection(&fileManager(), "gpu-weights-pol", "3", "0.4"),
                   weightedSelection(&fileManager(), "gpu-weights-pol-plain", "", ""),
                   polarizableOptions(12, 2, "charge") };
        c.options.emplace_back("-noshell_keep", "");
        c.options.emplace_back("-n_elites", "2");
        c.options.emplace_back("-lockstep", "4");
        cases.push_back(c);
    }
    {
        const Case c = { "weights-noshells", "ACS-g1.xml", "booze-mono", hydrogenMonomers(&fileManager()),
                   fileManager().getTemporaryFilePath("gpu-weights-mono.dat"),
                   fileManager().getTemporaryFilePath("gpu-weights-mono-plain.dat"),
                   { { "-seed", "219463979" }, { "-v", "3" }, { "-optimizer", "HYBRID" }, { "-pop_size", "6" },
                     { "-max_generations", "1" }, { "-norandom_init", "" }, { "-n_crossovers", "1" },
                     { "-max_iter", "2" }, { "-temp", "0.025" }, { "-fc_epot", "1" }, { "-fc_force", "1" },
                     { "-lockstep", "1" }, { "-fit", "kb bondlength kt angle sigma epsilon" } } };
        if (gmx_node_rank() == 0)
        {
            std::ofstream weighted(c.weighted), plain(c.plain);
            weighted << "methanol|Train|3\nethanol|Train|0.4\n";
            plain << "methanol|Train\nethanol|Train\n";
        }
        trainfftest::barrier();
        cases.push_back(c);
    }
    for (auto &c : cases)
    {
        SCOPED_TRACE(c.label);
        // Its points would be chains as well, see SensitivityChainGpu
        c.options.emplace_back("-sensitivity", "No");
        const auto train = [this, &c](const std::string &label, const std::string &selFile)
        {
            return trainfftest::runTrainFF(&fileManager(), c.label + label, c.forceField, c.molName,
                                           c.options, c.mpFile, selFile);
        };
        const auto chain = train("-1", c.weighted);
        setenv("ACT_NO_GPU_CHAIN", "1", 1);
        const auto steps = train("-2", c.weighted);
        unsetenv("ACT_NO_GPU_CHAIN");
        const auto plain     = train("-3", c.plain);
        const bool gpuBefore = gpu::setUseGpu(false);
        const auto processor = train("-4", c.weighted);
        (void) gpu::setUseGpu(gpuBefore);
        for (const auto *output : { &chain, &steps, &plain, &processor })
        {
            EXPECT_EQ(0, output->status);
        }
        if (gmx_node_rank() == 0)
        {
            EXPECT_GT(gpuChainCalls(chain.log), 0) << "The GPU chain did not run";
            EXPECT_EQ(0, gpuChainCalls(steps.log)) << "The GPU chain ran";
            EXPECT_EQ(0, gpuChainCalls(processor.log)) << "The GPU chain ran";
            for (const auto *output : { &chain, &steps, &processor })
            {
                EXPECT_TRUE(logHas(*output, "2 Train and 0 Test compounds have a weight that is not one"));
            }
            ASSERT_GT(chain.finalChi2, 0);
            // The log has six significant digits
            EXPECT_NEAR(chain.finalChi2, steps.finalChi2, 2e-5*chain.finalChi2);
            ASSERT_GT(processor.initialChi2, 0);
            EXPECT_NEAR(processor.initialChi2, chain.initialChi2, 1e-4*processor.initialChi2);
            EXPECT_NEAR(processor.initialChi2, steps.initialChi2, 1e-4*processor.initialChi2);
            // The weights matter
            ASSERT_GT(plain.initialChi2, 0);
            EXPECT_GT(std::abs(plain.initialChi2 - chain.initialChi2), 1e-2*plain.initialChi2);
        }
        trainfftest::barrier();
    }
}

// Test: The molecules whose parameters did not change are not computed again
// on the GPU, their deviations, including the bounds of their charges, are
// those kept from before. ACT_NO_GPU_SKIP computes all of them each time.
TEST_F(TrainFFMpiTest, SkippedMoleculesGpu)
{
    if (!gmx::test::gpuTestRuns(gpuTraining(), "no GPU or double precision"))
    {
        return;
    }
    // Two individuals on each middleman, one after the other
    auto options = polarizableOptions(6, 6, "zeta charge alpha eta chi sigma epsilon gamma");
    options.emplace_back("-noshell_keep", "");
    compareGpuTrainings(&fileManager(), "skipped", options, options, "ACT_NO_GPU_SKIP");
}

// Test: The individuals of a group train with the Monte Carlo chains on the
// GPU, where the forces on the shells of the replicas of a molecule are
// computed side by side, while each individual changes its own parameter and
// so computes its own molecules. The result is that of every replica by
// itself in the work items (ACT_NO_GPU_PACK).
TEST_F(TrainFFMpiTest, ReplicasSideBySideGpu)
{
    if (!gmx::test::gpuTestRuns(gpuTraining(), "no GPU or double precision"))
    {
        return;
    }
    // Four individuals on each of the three middlemen
    auto options = polarizableOptions(12, 6, "zeta charge alpha eta chi sigma epsilon gamma");
    options.emplace_back("-noshell_keep", "");
    options.emplace_back("-lockstep", "4");
    compareGpuTrainings(&fileManager(), "side-by-side", options, options, "ACT_NO_GPU_PACK");
}

// Test: In the steps of the Monte Carlo chains on the GPU, the parameters of
// Coulomb are made for the molecules whose charges changed only, while each
// individual of a group changes its own parameter. The result is that of
// making all of them in each step (ACT_NO_GPU_UPDATE_SKIP).
TEST_F(TrainFFMpiTest, ChangedChargesOnlyGpu)
{
    if (!gmx::test::gpuTestRuns(gpuTraining(), "no GPU or double precision"))
    {
        return;
    }
    // Four individuals on each of the three middlemen
    auto options = polarizableOptions(12, 6, "zeta charge alpha eta chi sigma epsilon gamma");
    options.emplace_back("-noshell_keep", "");
    options.emplace_back("-lockstep", "4");
    compareGpuTrainings(&fileManager(), "changed-charges", options, options, "ACT_NO_GPU_UPDATE_SKIP");
}

// Test: As ChangedChargesOnlyGpu for charges that the GPU generates, those
// of the molecules whose parameters changed since their last generation
// only: a polarizable water model of which the charges depend on the
// structure, with parameters of the charge generation and others.
TEST_F(TrainFFMpiTest, ChangedGeneratedChargesOnlyGpu)
{
    if (!gmx::test::gpuTestRuns(gpuTraining(), "no GPU or double precision"))
    {
        return;
    }
    const auto selFile = fileManager().getTemporaryFilePath("water-dimer.dat");
    if (gmx_node_rank() == 0)
    {
        std::ofstream sel(selFile);
        sel << "water#water|Train\n";
    }
    trainfftest::barrier();
    auto options = polarizableOptions(12, 6, "chi eta alpha sigma epsilon");
    options.emplace_back("-noshell_keep", "");
    options.emplace_back("-lockstep", "4");
    compareGpuTrainings(&fileManager(), "changed-generated", options, options, "ACT_NO_GPU_UPDATE_SKIP",
                        "water_hyperpol2.xml", selFile);
}

// Test: The charge generation on the GPU has a work item for each parameter
// of the keys, each particle and each class of particles with the same
// symmetry, the hydrogens of water. A training gives the result of a work
// item for each molecule (ACT_NO_GPU_CHARGE_SPLIT), with the charges of the
// molecules whose parameters changed generated only, and with all of them.
TEST_F(TrainFFMpiTest, ChargeSplitGpu)
{
    if (!gmx::test::gpuTestRuns(gpuTraining(), "no GPU or double precision"))
    {
        return;
    }
    const auto selFile = fileManager().getTemporaryFilePath("water-dimer.dat");
    if (gmx_node_rank() == 0)
    {
        std::ofstream sel(selFile);
        sel << "water#water|Train\n";
    }
    trainfftest::barrier();
    auto options = polarizableOptions(12, 6, "chi eta alpha sigma epsilon");
    options.emplace_back("-noshell_keep", "");
    options.emplace_back("-lockstep", "4");
    compareGpuTrainings(&fileManager(), "charge-split", options, options, "ACT_NO_GPU_CHARGE_SPLIT",
                        "water_hyperpol2.xml", selFile);
    setenv("ACT_NO_GPU_UPDATE_SKIP", "1", 1);
    compareGpuTrainings(&fileManager(), "charge-split-all", options, options, "ACT_NO_GPU_CHARGE_SPLIT",
                        "water_hyperpol2.xml", selFile);
    unsetenv("ACT_NO_GPU_UPDATE_SKIP");
}

// Test: The elimination of the SQE on the GPU, with one reduction for the
// pivot of each step, gives the same training with the reductions in local
// memory (the default), all in global memory (ACT_NO_GPU_SQE_LOCAL) and all
// in local memory (ACT_GPU_SQE_LOCAL_ALL), for the polarizable water model
// and for the molecules of polarizableOptions.
TEST_F(TrainFFMpiTest, SqeLocalMemoryGpu)
{
    if (!gmx::test::gpuTestRuns(gpuTraining(), "no GPU or double precision"))
    {
        return;
    }
    const auto selFile = fileManager().getTemporaryFilePath("water-dimer.dat");
    if (gmx_node_rank() == 0)
    {
        std::ofstream sel(selFile);
        sel << "water#water|Train\n";
    }
    trainfftest::barrier();
    auto water = polarizableOptions(12, 6, "chi eta alpha sigma epsilon");
    water.emplace_back("-noshell_keep", "");
    water.emplace_back("-lockstep", "4");
    auto options = polarizableOptions(12, 6, "zeta charge alpha eta chi sigma epsilon gamma");
    options.emplace_back("-noshell_keep", "");
    options.emplace_back("-lockstep", "4");
    for (const char *sw : { "ACT_NO_GPU_SQE_LOCAL", "ACT_GPU_SQE_LOCAL_ALL" })
    {
        compareGpuTrainings(&fileManager(), std::string("sqe-water-") + sw, water, water, sw,
                            "water_hyperpol2.xml", selFile);
        compareGpuTrainings(&fileManager(), std::string("sqe-") + sw, options, options, sw);
    }
}

// Test: The work-groups of the elimination of the SQE on the GPU take the
// costliest fragments first. A training gives the same result with the
// fragments in their order (ACT_NO_GPU_SQE_ORDER), for the molecules of
// polarizableOptions, whose fragments differ in size.
TEST_F(TrainFFMpiTest, SqeOrderGpu)
{
    if (!gmx::test::gpuTestRuns(gpuTraining(), "no GPU or double precision"))
    {
        return;
    }
    auto options = polarizableOptions(12, 6, "zeta charge alpha eta chi sigma epsilon gamma");
    options.emplace_back("-noshell_keep", "");
    options.emplace_back("-lockstep", "4");
    compareGpuTrainings(&fileManager(), "sqe-order", options, options, "ACT_NO_GPU_SQE_ORDER");
}

// Test: The forces on the shells on the GPU have work items for the slots
// of the replicas of a molecule that are in use only. A training with
// replicas in lockstep, of which only some are in use in each step, gives
// the result with work items for all replicas (ACT_NO_GPU_SHELL_PACK), for
// the molecules of polarizableOptions and the polarizable water model.
TEST_F(TrainFFMpiTest, ShellPackGpu)
{
    if (!gmx::test::gpuTestRuns(gpuTraining(), "no GPU or double precision"))
    {
        return;
    }
    const auto selFile = fileManager().getTemporaryFilePath("water-dimer.dat");
    if (gmx_node_rank() == 0)
    {
        std::ofstream sel(selFile);
        sel << "water#water|Train\n";
    }
    trainfftest::barrier();
    auto water = polarizableOptions(12, 6, "chi eta alpha sigma epsilon");
    water.emplace_back("-noshell_keep", "");
    water.emplace_back("-lockstep", "4");
    auto options = polarizableOptions(12, 6, "zeta charge alpha eta chi sigma epsilon gamma");
    options.emplace_back("-noshell_keep", "");
    options.emplace_back("-lockstep", "4");
    compareGpuTrainings(&fileManager(), "shell-pack", options, options, "ACT_NO_GPU_SHELL_PACK");
    compareGpuTrainings(&fileManager(), "shell-pack-water", water, water, "ACT_NO_GPU_SHELL_PACK",
                        "water_hyperpol2.xml", selFile);
}

// Test: After each step of the Monte Carlo chains on the GPU the deviations
// of the molecules are kept by a work item for each value. A training gives
// the result of a work item for each molecule (ACT_NO_GPU_KEEP_SPLIT), for
// the molecules of polarizableOptions and the polarizable water model.
TEST_F(TrainFFMpiTest, KeepSplitGpu)
{
    if (!gmx::test::gpuTestRuns(gpuTraining(), "no GPU or double precision"))
    {
        return;
    }
    auto options = polarizableOptions(12, 6, "zeta charge alpha eta chi sigma epsilon gamma");
    options.emplace_back("-noshell_keep", "");
    options.emplace_back("-lockstep", "4");
    compareGpuTrainings(&fileManager(), "keep-split", options, options, "ACT_NO_GPU_KEEP_SPLIT");
    const auto selFile = fileManager().getTemporaryFilePath("water-dimer.dat");
    if (gmx_node_rank() == 0)
    {
        std::ofstream sel(selFile);
        sel << "water#water|Train\n";
    }
    trainfftest::barrier();
    auto water = polarizableOptions(12, 6, "chi eta alpha sigma epsilon");
    water.emplace_back("-noshell_keep", "");
    water.emplace_back("-lockstep", "4");
    compareGpuTrainings(&fileManager(), "keep-split-water", water, water, "ACT_NO_GPU_KEEP_SPLIT",
                        "water_hyperpol2.xml", selFile);
}

// Test: In the Monte Carlo chains on the GPU a work-group adds the pairs of
// weight and loss of each term in order from local memory. A training
// gives the result of one work item that loads and adds them
// (ACT_NO_GPU_TERM_LOCAL), for the dimers of polarizableOptions and for the
// alcohol monomers with their potential energies and forces as targets.
TEST_F(TrainFFMpiTest, TermLocalGpu)
{
    if (!gmx::test::gpuTestRuns(gpuTraining(), "no GPU or double precision"))
    {
        return;
    }
    auto options = polarizableOptions(12, 6, "zeta charge alpha eta chi sigma epsilon gamma");
    options.emplace_back("-noshell_keep", "");
    options.emplace_back("-lockstep", "4");
    compareGpuTrainings(&fileManager(), "term-local", options, options, "ACT_NO_GPU_TERM_LOCAL");
    auto forces = monomerForceOptions(12, 2);
    forces.emplace_back("-lockstep", "6");
    const auto first = trainfftest::runTrainFF(&fileManager(), "term-local-forces-1", "alc-pol-wbh.xml",
                                               "booze-mono", forces);
    setenv("ACT_NO_GPU_TERM_LOCAL", "1", 1);
    const auto second = trainfftest::runTrainFF(&fileManager(), "term-local-forces-2", "alc-pol-wbh.xml",
                                                "booze-mono", forces);
    unsetenv("ACT_NO_GPU_TERM_LOCAL");
    EXPECT_EQ(0, first.status);
    EXPECT_EQ(0, second.status);
    if (gmx_node_rank() == 0)
    {
        for (const auto *output : { &first, &second })
        {
            EXPECT_TRUE(logHas(*output, "GPU resident forces")) << "The GPU did not compute the forces";
        }
        ASSERT_GT(first.finalChi2, 0);
        // The log has six significant digits
        EXPECT_NEAR(first.finalChi2, second.finalChi2, 2e-5*first.finalChi2);
    }
    trainfftest::barrier();
}

// Test: Over the compacted lists of Coulomb, the parameters on the GPU are
// made by a fixed number of work items, each going over the parameters that
// many apart. A training with 64 of them (ACT_GPU_PARAM_ITEMS), such that
// each goes around many times, gives the result of one work item for each
// parameter (ACT_NO_GPU_PARAM_STRIDE), for the dimers of polarizableOptions,
// whose charges change.
TEST_F(TrainFFMpiTest, ParamStrideGpu)
{
    if (!gmx::test::gpuTestRuns(gpuTraining(), "no GPU or double precision"))
    {
        return;
    }
    auto options = polarizableOptions(12, 6, "zeta charge alpha eta chi sigma epsilon gamma");
    options.emplace_back("-noshell_keep", "");
    options.emplace_back("-lockstep", "4");
    setenv("ACT_GPU_PARAM_ITEMS", "64", 1);
    compareGpuTrainings(&fileManager(), "param-stride", options, options, "ACT_NO_GPU_PARAM_STRIDE");
    unsetenv("ACT_GPU_PARAM_ITEMS");
}

// Test: On the GPU the virtual sites of a block are constructed again only
// if their parameters or the coordinates of the block changed. A training
// of the water dimer, whose virtual site parameter is trained, gives the
// result of constructing all of them each time (ACT_NO_GPU_VSITE_SKIP).
TEST_F(TrainFFMpiTest, VsiteSkipGpu)
{
    if (!gmx::test::gpuTestRuns(gpuTraining(), "no GPU or double precision"))
    {
        return;
    }
    const auto selFile = fileManager().getTemporaryFilePath("water-dimer.dat");
    if (gmx_node_rank() == 0)
    {
        std::ofstream sel(selFile);
        sel << "water#water|Train\n";
    }
    trainfftest::barrier();
    auto options = polarizableOptions(12, 6, "chi eta alpha sigma epsilon vs3sa");
    options.emplace_back("-noshell_keep", "");
    options.emplace_back("-lockstep", "4");
    compareGpuTrainings(&fileManager(), "vsite-skip", options, options, "ACT_NO_GPU_VSITE_SKIP",
                        "water_hyperpol2.xml", selFile);
}

// Test: On the GPU a work-group adds the weights and losses of the
// conformations of each target of each dimer in order, from local memory.
// A training gives the result of a work item for each target of each dimer
// (ACT_NO_GPU_DIMER_LOCAL), for the dimers of polarizableOptions.
TEST_F(TrainFFMpiTest, DimerLocalGpu)
{
    if (!gmx::test::gpuTestRuns(gpuTraining(), "no GPU or double precision"))
    {
        return;
    }
    auto options = polarizableOptions(12, 6, "zeta charge alpha eta chi sigma epsilon gamma");
    options.emplace_back("-noshell_keep", "");
    options.emplace_back("-lockstep", "4");
    compareGpuTrainings(&fileManager(), "dimer-local", options, options, "ACT_NO_GPU_DIMER_LOCAL");
}

// Test: In the Monte Carlo chains on the GPU a work item for each pair of
// weight and loss gathers it, after one for each bound of the charges. A
// training gives the result of one work item for each molecule
// (ACT_NO_GPU_GATHER_SPLIT), for the dimers of polarizableOptions and for
// the alcohol monomers with their potential energies and forces as targets.
TEST_F(TrainFFMpiTest, GatherSplitGpu)
{
    if (!gmx::test::gpuTestRuns(gpuTraining(), "no GPU or double precision"))
    {
        return;
    }
    auto options = polarizableOptions(12, 6, "zeta charge alpha eta chi sigma epsilon gamma");
    options.emplace_back("-noshell_keep", "");
    options.emplace_back("-lockstep", "4");
    compareGpuTrainings(&fileManager(), "gather-split", options, options, "ACT_NO_GPU_GATHER_SPLIT");
    auto forces = monomerForceOptions(12, 2);
    forces.emplace_back("-lockstep", "6");
    const auto first = trainfftest::runTrainFF(&fileManager(), "gather-split-forces-1", "alc-pol-wbh.xml",
                                               "booze-mono", forces);
    setenv("ACT_NO_GPU_GATHER_SPLIT", "1", 1);
    const auto second = trainfftest::runTrainFF(&fileManager(), "gather-split-forces-2", "alc-pol-wbh.xml",
                                                "booze-mono", forces);
    unsetenv("ACT_NO_GPU_GATHER_SPLIT");
    EXPECT_EQ(0, first.status);
    EXPECT_EQ(0, second.status);
    if (gmx_node_rank() == 0)
    {
        for (const auto *output : { &first, &second })
        {
            EXPECT_TRUE(logHas(*output, "GPU resident forces")) << "The GPU did not compute the forces";
        }
        ASSERT_GT(first.finalChi2, 0);
        // The log has six significant digits
        EXPECT_NEAR(first.finalChi2, second.finalChi2, 2e-5*first.finalChi2);
    }
    trainfftest::barrier();
}

// Test: The force kernels on the GPU take the partner, the potential and the
// parameters of each interaction of a particle from its record. A training
// gives the result of taking them from the lists (ACT_NO_GPU_RECORDS).
TEST_F(TrainFFMpiTest, InteractionRecordsGpu)
{
    if (!gmx::test::gpuTestRuns(gpuTraining(), "no GPU or double precision"))
    {
        return;
    }
    // Four individuals on each of the three middlemen
    auto options = polarizableOptions(12, 6, "zeta charge alpha eta chi sigma epsilon gamma");
    options.emplace_back("-noshell_keep", "");
    options.emplace_back("-lockstep", "4");
    compareGpuTrainings(&fileManager(), "records", options, options, "ACT_NO_GPU_RECORDS");
}

// Test: In the steps of the Monte Carlo chains on the GPU the shells of the
// monomers and of the dimers relax in one pass, which gives the result of
// relaxing the monomers and then the dimers (ACT_NO_GPU_RELAX_ONCE), with
// the shells starting at their cores and with those kept from the step before.
TEST_F(TrainFFMpiTest, RelaxOnceGpu)
{
    if (!gmx::test::gpuTestRuns(gpuTraining(), "no GPU or double precision"))
    {
        return;
    }
    // Four individuals on each of the three middlemen
    auto kept = polarizableOptions(12, 6, "zeta charge alpha eta chi sigma epsilon gamma");
    kept.emplace_back("-lockstep", "4");
    auto fromCores = kept;
    fromCores.emplace_back("-noshell_keep", "");
    compareGpuTrainings(&fileManager(), "relax-once", fromCores, fromCores, "ACT_NO_GPU_RELAX_ONCE");
    compareGpuTrainings(&fileManager(), "relax-once-kept", kept, kept, "ACT_NO_GPU_RELAX_ONCE");
}

// Test: After the relaxation in the steps of the Monte Carlo chains on the
// GPU, only the energies of the interactions with shells are computed
// again, those of the other interactions are the ones from before the
// relaxation. The result is that of computing all of them again
// (ACT_NO_GPU_ENERGY_REUSE), with the shells starting at their cores and
// with those kept from the step before.
TEST_F(TrainFFMpiTest, EnergyReuseGpu)
{
    if (!gmx::test::gpuTestRuns(gpuTraining(), "no GPU or double precision"))
    {
        return;
    }
    // Four individuals on each of the three middlemen
    auto kept = polarizableOptions(12, 6, "zeta charge alpha eta chi sigma epsilon gamma");
    kept.emplace_back("-lockstep", "4");
    auto fromCores = kept;
    fromCores.emplace_back("-noshell_keep", "");
    compareGpuTrainings(&fileManager(), "energy-reuse", fromCores, fromCores, "ACT_NO_GPU_ENERGY_REUSE");
    compareGpuTrainings(&fileManager(), "energy-reuse-kept", kept, kept, "ACT_NO_GPU_ENERGY_REUSE");
}

// Test: The forces on the GPU are computed for the particles of a molecule
// in the order of their lists of interactions, such that work items that
// execute together compute the same potentials. A training gives the
// result of the order of the particles (ACT_NO_GPU_ORDER).
TEST_F(TrainFFMpiTest, ParticleOrderGpu)
{
    if (!gmx::test::gpuTestRuns(gpuTraining(), "no GPU or double precision"))
    {
        return;
    }
    // Four individuals on each of the three middlemen
    auto options = polarizableOptions(12, 6, "zeta charge alpha eta chi sigma epsilon gamma");
    options.emplace_back("-noshell_keep", "");
    options.emplace_back("-lockstep", "4");
    compareGpuTrainings(&fileManager(), "order", options, options, "ACT_NO_GPU_ORDER");
}

// Test: The energy and force kernels on the GPU run over the work of the
// lists and blocks in use only, which in the chain are often few. A
// training gives the result of running them over all (ACT_NO_GPU_COMPACT).
TEST_F(TrainFFMpiTest, CompactWorkGpu)
{
    if (!gmx::test::gpuTestRuns(gpuTraining(), "no GPU or double precision"))
    {
        return;
    }
    // Four individuals on each of the three middlemen
    auto options = polarizableOptions(12, 6, "zeta charge alpha eta chi sigma epsilon gamma");
    options.emplace_back("-noshell_keep", "");
    options.emplace_back("-lockstep", "4");
    compareGpuTrainings(&fileManager(), "compact", options, options, "ACT_NO_GPU_COMPACT");
}

// Test: In the steps of the Monte Carlo chains on the GPU the relaxation
// starts from the forces on the shells, which it computes itself, without
// the forces on all particles. The result is that of computing those first
// (ACT_NO_GPU_SHELL_START), with the shells starting at their cores and
// with those kept from the step before.
TEST_F(TrainFFMpiTest, ShellStartGpu)
{
    if (!gmx::test::gpuTestRuns(gpuTraining(), "no GPU or double precision"))
    {
        return;
    }
    // Four individuals on each of the three middlemen
    auto kept = polarizableOptions(12, 6, "zeta charge alpha eta chi sigma epsilon gamma");
    kept.emplace_back("-lockstep", "4");
    auto fromCores = kept;
    fromCores.emplace_back("-noshell_keep", "");
    compareGpuTrainings(&fileManager(), "shell-start", fromCores, fromCores, "ACT_NO_GPU_SHELL_START");
    compareGpuTrainings(&fileManager(), "shell-start-kept", kept, kept, "ACT_NO_GPU_SHELL_START");
    // When conformations wait for the forces on their atoms, these are
    // computed for all that are not done, not each time for those that wait
    compareGpuTrainings(&fileManager(), "shell-start-once", kept, kept, "ACT_NO_GPU_FORCES_ONCE");
}

// Test: As ShellStartGpu with a tolerance that the forces on the shells
// cannot reach in single precision, such that every relaxation stalls at
// the noise floor of the forces. That floor follows from the largest force
// on the atoms at the start, which is then computed for the conformations
// that stall only, with their shells where they started. Each conformation
// is to converge at the floor or not as with the forces on all particles
// computed first, with the same result.
TEST_F(TrainFFMpiTest, ShellStartAtNoiseFloorGpu)
{
    if (!gmx::test::gpuTestRuns(gpuTraining(), "no GPU or double precision"))
    {
        return;
    }
    // Four individuals on each of the three middlemen
    auto kept = polarizableOptions(12, 4, "zeta charge alpha eta chi sigma epsilon gamma");
    kept.emplace_back("-lockstep", "4");
    kept.emplace_back("-shellTolerance", "1e-14");
    auto fromCores = kept;
    fromCores.emplace_back("-noshell_keep", "");
    compareGpuTrainings(&fileManager(), "shell-start-floor", fromCores, fromCores, "ACT_NO_GPU_SHELL_START");
    compareGpuTrainings(&fileManager(), "shell-start-floor-kept", kept, kept, "ACT_NO_GPU_SHELL_START");
    // With few iterations, conformations stall close to the last one: those
    // that waited for their forces have the iterations they waited after it
    auto few = fromCores;
    few.emplace_back("-shell_max_iter", "8");
    compareGpuTrainings(&fileManager(), "shell-start-floor-few", few, few, "ACT_NO_GPU_SHELL_START");
    // As in ShellStartGpu
    compareGpuTrainings(&fileManager(), "shell-start-floor-once", fromCores, fromCores, "ACT_NO_GPU_FORCES_ONCE");
    compareGpuTrainings(&fileManager(), "shell-start-floor-few-once", few, few, "ACT_NO_GPU_FORCES_ONCE");
}

// Test: By default a step of the Monte Carlo chains on the GPU starts from
// the forces on all particles after a step in which the forces on the atoms
// of the stalled conformations took a pass over all conformations, see
// ShellStartChoice. That needs more stalled conformations than these
// molecules have, so the particles of stalled conformations are not listed
// here (ACT_NO_GPU_SPLIT), and with a tolerance that the forces cannot
// reach, conformations stall in every step. The result is that of either
// way in every step (ACT_GPU_SHELL_START, ACT_NO_GPU_SHELL_START).
TEST_F(TrainFFMpiTest, ShellStartChoiceGpu)
{
    if (!gmx::test::gpuTestRuns(gpuTraining(), "no GPU or double precision"))
    {
        return;
    }
    // The choice, see SetUp
    unsetenv("ACT_GPU_SHELL_START");
    setenv("ACT_NO_GPU_SPLIT", "1", 1);
    // Four individuals on each of the three middlemen
    auto kept = polarizableOptions(12, 6, "zeta charge alpha eta chi sigma epsilon gamma");
    kept.emplace_back("-lockstep", "4");
    compareGpuTrainings(&fileManager(), "shell-start-choice", kept, kept, "ACT_GPU_SHELL_START");
    compareGpuTrainings(&fileManager(), "shell-start-choice-all", kept, kept, "ACT_NO_GPU_SHELL_START");
    auto floor = kept;
    floor.emplace_back("-shellTolerance", "1e-14");
    floor.emplace_back("-noshell_keep", "");
    compareGpuTrainings(&fileManager(), "shell-start-choice-floor", floor, floor, "ACT_GPU_SHELL_START");
    compareGpuTrainings(&fileManager(), "shell-start-choice-floor-all", floor, floor, "ACT_NO_GPU_SHELL_START");
    unsetenv("ACT_NO_GPU_SPLIT");
}

// Test: In the relaxation on the GPU, the forces on the atoms of the
// conformations that stall are computed by work items over the particles of
// those conformations only. A training gives the result of running them over
// all conformations of the molecules in use (ACT_NO_GPU_STALLED), with
// the tolerance of ShellStartGpu, where some stall, and with that of
// ShellStartAtNoiseFloorGpu, where all do.
TEST_F(TrainFFMpiTest, StalledSlotsGpu)
{
    if (!gmx::test::gpuTestRuns(gpuTraining(), "no GPU or double precision"))
    {
        return;
    }
    // Four individuals on each of the three middlemen
    auto options = polarizableOptions(12, 4, "zeta charge alpha eta chi sigma epsilon gamma");
    options.emplace_back("-lockstep", "4");
    options.emplace_back("-noshell_keep", "");
    compareGpuTrainings(&fileManager(), "stalled-slots", options, options, "ACT_NO_GPU_STALLED");
    auto floor = options;
    floor.emplace_back("-shellTolerance", "1e-14");
    floor.emplace_back("-shell_max_iter", "8");
    compareGpuTrainings(&fileManager(), "stalled-slots-floor", floor, floor, "ACT_NO_GPU_STALLED");
}

// Test: When few conformations are left in a relaxation on the GPU, the
// forces of the interactions of each of their shells, and of each of their
// particles when they stall, are computed side by side and then summed in
// order. A training gives the result of computing them one after the other
// (ACT_NO_GPU_SPLIT), with the tolerances of StalledSlotsGpu.
TEST_F(TrainFFMpiTest, SplitLoopsGpu)
{
    if (!gmx::test::gpuTestRuns(gpuTraining(), "no GPU or double precision"))
    {
        return;
    }
    // Four individuals on each of the three middlemen
    auto options = polarizableOptions(12, 4, "zeta charge alpha eta chi sigma epsilon gamma");
    options.emplace_back("-lockstep", "4");
    options.emplace_back("-noshell_keep", "");
    compareGpuTrainings(&fileManager(), "split-loops", options, options, "ACT_NO_GPU_SPLIT");
    auto floor = options;
    floor.emplace_back("-shellTolerance", "1e-14");
    floor.emplace_back("-shell_max_iter", "8");
    compareGpuTrainings(&fileManager(), "split-loops-floor", floor, floor, "ACT_NO_GPU_SPLIT");
}

// Test: A relaxation on the GPU asks whether all conformations are done
// before their shells move, such that it moves and computes only those left,
// and nothing if none are, and after a poll the kernels of an iteration run
// over the conformations left only. A training gives the result of asking
// after the forces (ACT_NO_GPU_EARLY_POLL) and of running them over all
// (ACT_NO_GPU_RELAX_ACTIVE), with the tolerances of StalledSlotsGpu.
TEST_F(TrainFFMpiTest, RelaxPollGpu)
{
    if (!gmx::test::gpuTestRuns(gpuTraining(), "no GPU or double precision"))
    {
        return;
    }
    // Four individuals on each of the three middlemen
    auto options = polarizableOptions(12, 4, "zeta charge alpha eta chi sigma epsilon gamma");
    options.emplace_back("-lockstep", "4");
    options.emplace_back("-noshell_keep", "");
    auto floor = options;
    floor.emplace_back("-shellTolerance", "1e-14");
    floor.emplace_back("-shell_max_iter", "8");
    for (const char *sw : { "ACT_NO_GPU_EARLY_POLL", "ACT_NO_GPU_RELAX_ACTIVE" })
    {
        compareGpuTrainings(&fileManager(), std::string("relax-poll-") + sw, options, options, sw);
        compareGpuTrainings(&fileManager(), std::string("relax-poll-floor-") + sw, floor, floor, sw);
    }
}

// Test: At a poll of a relaxation, the GPU counts the conformations left
// and lists them, their shells, and the particles of those that stall, such
// that the host adds the counts of parts of them only. A training gives the
// result of copying what each conformation is doing to the host, which
// counts and lists them (ACT_NO_GPU_POLL_LISTS), with the tolerances of
// StalledSlotsGpu.
TEST_F(TrainFFMpiTest, RelaxPollListsGpu)
{
    if (!gmx::test::gpuTestRuns(gpuTraining(), "no GPU or double precision"))
    {
        return;
    }
    // Four individuals on each of the three middlemen
    auto options = polarizableOptions(12, 4, "zeta charge alpha eta chi sigma epsilon gamma");
    options.emplace_back("-lockstep", "4");
    options.emplace_back("-noshell_keep", "");
    auto floor = options;
    floor.emplace_back("-shellTolerance", "1e-14");
    floor.emplace_back("-shell_max_iter", "8");
    compareGpuTrainings(&fileManager(), "relax-poll-lists", options, options, "ACT_NO_GPU_POLL_LISTS");
    compareGpuTrainings(&fileManager(), "relax-poll-lists-floor", floor, floor, "ACT_NO_GPU_POLL_LISTS");
}

// Test: Before the relaxation in the chain on the GPU, the lists with shells
// whose energies before it the deviations do not use (ACT_NO_GPU_ELEC_BEFORE),
// and the lists without shells whose parameters, charges and coordinates did
// not change since their energies were computed (ACT_NO_GPU_LIST_REUSE), are
// not computed. A training gives the result of computing them all.
TEST_F(TrainFFMpiTest, ListReuseGpu)
{
    if (!gmx::test::gpuTestRuns(gpuTraining(), "no GPU or double precision"))
    {
        return;
    }
    // Four individuals on each of the three middlemen
    auto options = polarizableOptions(12, 6, "zeta charge alpha eta chi sigma epsilon gamma");
    options.emplace_back("-lockstep", "4");
    compareGpuTrainings(&fileManager(), "list-reuse", options, options, "ACT_NO_GPU_LIST_REUSE");
    compareGpuTrainings(&fileManager(), "elec-before", options, options, "ACT_NO_GPU_ELEC_BEFORE");
}

// Test: In the chain on the GPU, only the rows of the parameter tables whose
// parameters changed and those of the shells, which follow the charges, are
// made again (ACT_NO_GPU_ROW_SKIP makes all). A training gives the result of
// making them all.
TEST_F(TrainFFMpiTest, RowSkipGpu)
{
    if (!gmx::test::gpuTestRuns(gpuTraining(), "no GPU or double precision"))
    {
        return;
    }
    // Four individuals on each of the three middlemen
    auto options = polarizableOptions(12, 6, "zeta charge alpha eta chi sigma epsilon gamma");
    options.emplace_back("-lockstep", "4");
    compareGpuTrainings(&fileManager(), "row-skip", options, options, "ACT_NO_GPU_ROW_SKIP");
}

// Test: With the forces on the atoms as a target, the GPU trains alcohol
// monomers on their potential energies and forces: it computes the
// deviations of the forces, and molecules whose parameters did not change
// are skipped with the same result as computing them all.
TEST_F(TrainFFMpiTest, SkippedMoleculesForcesGpu)
{
    if (!gmx::test::gpuTestRuns(gpuTraining(), "no GPU or double precision"))
    {
        return;
    }
    // Two individuals on each middleman, one after the other
    const auto options  = monomerForceOptions(6, 6);
    auto       skipping = trainfftest::runTrainFF(&fileManager(), "skipped-forces-1", "alc-pol-wbh.xml",
                                                  "booze-mono", options);
    setenv("ACT_NO_GPU_SKIP", "1", 1);
    auto all = trainfftest::runTrainFF(&fileManager(), "skipped-forces-2", "alc-pol-wbh.xml",
                                       "booze-mono", options);
    unsetenv("ACT_NO_GPU_SKIP");
    EXPECT_EQ(0, skipping.status);
    EXPECT_EQ(0, all.status);
    if (gmx_node_rank() == 0)
    {
        for (const auto *output : { &skipping, &all })
        {
            EXPECT_TRUE(logHas(*output, "GPU resident relaxation")) << "The GPU did not train";
            EXPECT_TRUE(logHas(*output, "GPU resident forces")) << "The GPU did not compute the forces";
            EXPECT_FALSE(logHas(*output, "The GPU does not compute the molecules")) << "The processor computed the molecules";
        }
        ASSERT_GT(skipping.finalChi2, 0);
        // The log has six significant digits
        EXPECT_NEAR(skipping.finalChi2, all.finalChi2, 2e-5*skipping.finalChi2);
    }
    trainfftest::barrier();
}

/*! \brief The number of evaluations that failed, as the log reports them
 * See ACMFitnessComputer::reportFailures.
 * \param[in] log The lines of the log file
 * \return the number, 0 if none were reported
 */
long failedEvaluations(const std::vector<std::string> &log)
{
    const std::string what = " evaluations of the parameters failed and were rejected";
    for (const auto &line : log)
    {
        auto pos = line.find(what);
        if (pos != std::string::npos)
        {
            auto start = line.find_last_not_of("0123456789", pos - 1);
            return std::stol(line.substr(start + 1, pos - start - 1));
        }
    }
    return 0;
}

/*! \brief Train with an evaluation of each process failing, see ACT_FAIL_RELAXATION
 * The evaluations that fail are rejected and counted, and the training
 * finishes (issue 1701).
 * \param[in] fileManager The test files
 * \param[in] label       Prefix of the output files
 * \param[in] options     The options
 * \param[in] which       Which evaluation of each process in training fails
 * \return The output
 */
trainfftest::TrainOutput trainWithFailures(gmx::test::TestFileManager *fileManager,
                                           const std::string          &label,
                                           const Options              &options,
                                           const char                 *which)
{
    setenv("ACT_FAIL_RELAXATION", which, 1);
    auto output = trainfftest::runTrainFF(fileManager, label, "alc-pol-wbh.xml", "booze-inter", options);
    unsetenv("ACT_FAIL_RELAXATION");
    EXPECT_EQ(0, output.status);
    if (gmx_node_rank() == 0)
    {
        EXPECT_GT(failedEvaluations(output.log), 0) << "No evaluation failed";
        std::string chi2Lines;
        for (const auto &line : output.log)
        {
            if (line.find("chi2") != std::string::npos || line.find("failed") != std::string::npos)
            {
                chi2Lines += line + "\n";
            }
        }
        EXPECT_TRUE(std::isfinite(output.finalChi2)) << chi2Lines;
        EXPECT_GT(output.finalChi2, 0);
    }
    return output;
}

// Test: Evaluations in which a displacement of a shell is not a number fail
// without ending the training, see ACMFitnessComputer::calcDeviation. Two
// individuals on four cores, such that each has a helper. Only the helper of
// the master, rank 1, fails, and the master rejects the step.
TEST_F(TrainFFMpiTest, FailedEvaluationsRejected)
{
    auto options = polarizableOptions(2, 2, "alpha");
    options.emplace_back("-nogpu_resident", "");
    const auto output = trainWithFailures(&fileManager(), "failures", options, "3:1");
    if (gmx_node_rank() == 0 && gmx_node_num() == 4)
    {
        EXPECT_EQ(1, failedEvaluations(output.log));
        EXPECT_TRUE(std::any_of(output.log.begin(), output.log.end(), [](const std::string &line)
                                { return line.find("in a helper process") != std::string::npos; }))
            << "The master did not report the failure of its helper";
    }
    trainfftest::barrier();
}

// Test: The same on the GPU, where a step of the Monte Carlo chain on the
// GPU that fails is rejected, see ACMFitnessComputer::runChains
TEST_F(TrainFFMpiTest, FailedEvaluationsRejectedGpu)
{
    if (!gmx::test::gpuTestRuns(gpuTraining(), "no GPU or double precision"))
    {
        return;
    }
    const auto options = polarizableOptions(4, 4, "charge alpha");
    // After the evaluations before the chain starts
    const auto output = trainWithFailures(&fileManager(), "failures-gpu", options, "6");
    if (gmx_node_rank() == 0)
    {
        EXPECT_GT(gpuChainCalls(output.log), 0) << "The GPU chain did not run";
        EXPECT_TRUE(std::any_of(output.log.begin(), output.log.end(), [](const std::string &line)
                                { return line.find("of the chain on the GPU") != std::string::npos; }))
            << "No step of the chain on the GPU failed";
    }
    trainfftest::barrier();
}

} // namespace

} // namespace alexandria
