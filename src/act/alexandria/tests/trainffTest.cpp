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
 * Tests of the train_ff module with the MCMC optimizer on one core, using
 * input derived from the benchmarks in ACTdata/Performance: the
 * intermolecular and intramolecular training of alcohols and water, and
 * the hydrogen fluoride dimer with virtual sites.
 * \author David van der Spoel <david.vanderspoel@icm.uu.se>
 */

#include "actpre.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <filesystem>
#include <fstream>
#include <gtest/gtest.h>
#include <limits>
#include <map>
#include <nlohmann/json_fwd.hpp>
#include <set>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include "act/alexandria/acminitializer.h"
#include "act/basics/identifier.h"
#include "act/basics/interactiontype.h"
#include "act/basics/msg_handler.h"
#include "act/basics/mutability.h"
#include "act/forcefield/forcefield.h"
#include "act/forcefield/forcefield_parameter.h"
#include "act/forcefield/forcefield_xml.h"
#include "act/forcefield/generate_dependent.h"
#include "act/forcefield/particletype.h"
#include "act/gpu/gpu.h"
#include "act/molprop/molprop.h"
#include "act/molprop/molprop_xml.h"
#include "act/qgen/qgen_acm.h"
#include "gromacs/math/units.h"
#include "gromacs/utility/exceptions.h"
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

//! Options for MCMC on a single core, as in the benchmarks
Options mcmcOptions(int maxIter, const std::string &seed = "219463979")
{
    return {
        { "-seed", seed },
        { "-v", "3" },
        { "-optimizer", "MCMC" },
        { "-pop_size", "1" },
        { "-max_iter", std::to_string(maxIter) },
        { "-temp", "0.025" },
        { "-anneal_begin", "0.1" },
        { "-anneal_end", "0.9" },
        { "-sensitivity", "1D" },
        { "-printSP", "" },
        { "-fc_bound", "10000" },
        { "-ener_boltz_temp", "3000" }
    };
}

//! Intermolecular terms of alcohol and water dimers
Options interOptions()
{
    return {
        { "-fit", "sigma epsilon" },
        { "-fc_allelec", "1" },
        { "-fc_exch", "1" },
        { "-fc_disp", "1" }
    };
}

//! Intramolecular terms of alcohols
Options intraOptions()
{
    return {
        { "-fit", "De b c bondlength angle kt c1 c2 c3 c4 c5" },
        { "-fc_epot", "1" },
        { "-fc_force", "0.1" }
    };
}

//! Electrostatics, induction and van der Waals of hydrogen fluoride
Options hfOptions()
{
    return {
        { "-fit", "charge eta chi zeta vs2a sigma epsilon gamma delta" },
        { "-fc_allelec", "1" },
        { "-fc_exch", "1" },
        { "-fc_disp", "1" },
        { "-fc_mu", "1" },
        { "-fc_quad", "1" }
    };
}

//! \return the options combined
Options combine(Options a, const Options &b)
{
    a.insert(a.end(), b.begin(), b.end());
    return a;
}

/*! \brief Set the value of an option
 * \param[in] options The options
 * \param[in] name    The option
 * \param[in] value   Its value
 * \return the options with the value replaced, or added if not there
 */
Options setOption(Options options, const std::string &name, const std::string &value)
{
    for (auto &opt : options)
    {
        if (opt.first == name)
        {
            opt.second = value;
            return options;
        }
    }
    options.emplace_back(name, value);
    return options;
}

/*! \brief Options to analyse a force field without training it
 * The Lennard-Jones parameters of the trained force field are analysed on
 * the alcohol and water dimers, see analysedForceField. These are sigma
 * and epsilon of c3, o3 and ow, the ones of the hydrogens are fixed.
 * \param[in] mode The sensitivity analysis
 * \return the options
 */
Options analyseOnly(const std::string &mode)
{
    auto options = setOption(combine(mcmcOptions(1), interOptions()), "-sensitivity", mode);
    options.emplace_back("-nooptimize", "");
    options.emplace_back("-norandom_init", "");
    return options;
}

//! The trained force field that is analysed with analyseOnly
const char *analysedForceField = "lj-pc-trained.xml";

//! The compounds it is analysed on
const char *analysedCompounds  = "booze-inter";

//! \return whether a line of the log file contains a text
bool logContains(const std::vector<std::string> &log, const std::string &text)
{
    for (const auto &line : log)
    {
        if (line.find(text) != std::string::npos)
        {
            return true;
        }
    }
    return false;
}

class TrainFFTest : public gmx::test::CommandLineTestBase
{
protected:
    /*! \brief Run train_ff and check the output
     * \param[in] ffName  Force field file
     * \param[in] molName Base name of the molprop and selection file
     * \param[in] options The options
     */
    void runAndCheck(const std::string &ffName,
                     const std::string &molName,
                     const Options     &options)
    {
        const auto output = trainfftest::runTrainFF(&fileManager(), "train", ffName, molName, options);
        ASSERT_EQ(0, output.status);
        // MCMC never accepts a worse best parameter vector
        ASSERT_GT(output.initialChi2, 0);
        ASSERT_GT(output.finalChi2, 0);
        EXPECT_LE(output.finalChi2, output.initialChi2);
        // The trained force field is written
        EXPECT_NE(std::string::npos, output.forceField.find("</alexandria_chemistry>"));
        gmx::test::TestReferenceChecker checker(rootChecker());
        checker.setDefaultTolerance(gmx::test::relativeToleranceAsFloatingPoint(1.0, 1e-4));
        trainfftest::checkOutput(&checker, output);
    }
};

// Test: Training Lennard-Jones parameters on alcohol and water dimers
TEST_F(TrainFFTest, MCMCInterBooze)
{
    runAndCheck("lj-pc.xml", "booze-inter", combine(mcmcOptions(10), interOptions()));
}

// Test: Training bonded parameters on the energies and forces of alcohols
TEST_F(TrainFFTest, MCMCIntraBooze)
{
    runAndCheck("halgren-PG.xml", "booze-mono", combine(mcmcOptions(3), intraOptions()));
}

// Test: Training the hydrogen fluoride dimer, with virtual sites, on the
// interaction energy components and the multipoles of the monomer
TEST_F(TrainFFTest, MCMCHydrogenFluoride)
{
    runAndCheck("4S-lj14-7-pg-hvdw.xml", "hf-hf", combine(mcmcOptions(3), hfOptions()));
}

// Test: As MCMCHydrogenFluoride, with the charges of hydrogen fluoride
// generated once from the monomer for each set of parameters, and copied to
// the dimer, see -qcompound
TEST_F(TrainFFTest, MCMCHydrogenFluorideCompound)
{
    auto options = combine(mcmcOptions(3), hfOptions());
    options.emplace_back("-qcompound", "");
    const auto output = trainfftest::runTrainFF(&fileManager(), "train", "4S-lj14-7-pg-hvdw.xml", "hf-hf", options);
    ASSERT_EQ(0, output.status);
    EXPECT_TRUE(logContains(output.log, "The charges of compound hydrogen-fluoride are those of the monomer in the molecules"));
    ASSERT_GT(output.finalChi2, 0);
    EXPECT_LE(output.finalChi2, output.initialChi2);
    gmx::test::TestReferenceChecker checker(rootChecker());
    checker.setDefaultTolerance(gmx::test::relativeToleranceAsFloatingPoint(1.0, 1e-4));
    trainfftest::checkOutput(&checker, output);
}

//! \return the parameters listed as trained in the log, as identifier and type
static std::set<std::pair<std::string, std::string>> trainedParameters(const TrainOutput &output)
{
    std::set<std::pair<std::string, std::string>> trained;
    const auto &log = output.log;
    for (size_t i = 0; i < log.size(); i++)
    {
        if (log[i].find("parameters to train.") == std::string::npos)
        {
            continue;
        }
        // After the header, a line per parameter with its bounds
        for (size_t j = i + 2; j < log.size(); j++)
        {
            std::istringstream iss(log[j]);
            std::string        id, type;
            double             minimum, maximum;
            if (!(iss >> id >> type >> minimum >> maximum))
            {
                break;
            }
            trained.insert({ id, type });
        }
        break;
    }
    return trained;
}

/*! \brief A parameter of a particle type or of an interaction
 * \param[in] pd   The force field
 * \param[in] id   The identifier
 * \param[in] type The parameter type
 * \return the parameter, nullptr if there is none
 */
static const ForceFieldParameter *findParameter(const ForceField  &pd,
                                                const std::string &id,
                                                const std::string &type)
{
    if (pd.hasParticleType(id) && pd.findParticleType(id)->hasParameter(type))
    {
        return &pd.findParticleType(id)->parameterConst(type);
    }
    for (const auto &fs : pd.forcesConst())
    {
        for (const auto &p : fs.second.parametersConst())
        {
            const auto pp = p.second.find(type);
            if (p.first.id() == id && p.second.end() != pp)
            {
                return &pp->second;
            }
        }
    }
    return nullptr;
}

/*! \brief Check that the trained parameters have data, stay within their
 * bounds and that some changed, and that the chi squared decreased
 * \param[in] fileManager For temporary files
 * \param[in] output      The output of train_ff
 * \param[in] ffFile      The force field that was trained
 * \param[in] expected    The parameters that are trained
 */
static void expectTrained(gmx::test::TestFileManager                          *fileManager,
                          const TrainOutput                                   &output,
                          const std::string                                   &ffFile,
                          const std::set<std::pair<std::string, std::string>> &expected)
{
    ASSERT_EQ(0, output.status);
    ASSERT_FALSE(output.forceField.empty()) << "No force field written";
    EXPECT_EQ(expected, trainedParameters(output));
    ForceField input, trained;
    readForceField(ffFile, &input);
    const auto trainedFile = fileManager->getTemporaryFilePath("trained.xml");
    {
        std::ofstream out(trainedFile);
        out << output.forceField;
    }
    readForceField(trainedFile, &trained);
    int nchanged = 0;
    for (const auto &e : expected)
    {
        auto p0 = findParameter(input, e.first, e.second);
        auto p1 = findParameter(trained, e.first, e.second);
        ASSERT_TRUE(p0 && p1) << e.first << " " << e.second;
        EXPECT_EQ(Mutability::Bounded, p1->mutability()) << e.first << " " << e.second;
        EXPECT_LT(0u, p1->ntrain()) << e.first << " " << e.second;
        EXPECT_LE(p1->minimum(), p1->value()) << e.first << " " << e.second;
        EXPECT_GE(p1->maximum(), p1->value()) << e.first << " " << e.second;
        nchanged += (p0->value() != p1->value()) ? 1 : 0;
    }
    EXPECT_LT(0, nchanged);
    ASSERT_GT(output.initialChi2, 0);
    EXPECT_LT(output.finalChi2, output.initialChi2);
}

//! \return a selection file with these compounds in the training set
static std::string trainSelection(gmx::test::TestFileManager *fileManager, const std::string &label,
                                  const std::vector<std::string> &compounds)
{
    auto selFile = fileManager->getTemporaryFilePath(label + ".dat");
    std::ofstream sel(selFile);
    for (const auto &c : compounds)
    {
        sel << c << "|Train\n";
    }
    return selFile;
}

/*! \brief A chi squared component of the training set from the log
 * \param[in] output    The output of train_ff
 * \param[in] component The name of the component, as in the log
 * \param[in] best      Of the best parameters, otherwise of the initial ones
 * \return the chi squared, -1 if it is not in the log
 */
static double componentChi2(const TrainOutput &output, const std::string &component, bool best)
{
    const char *header = best ? "Chi2 components of the best parameter vector found (for Train)" :
        "initial parameter vector chi2 components";
    bool found = false;
    for (const auto &line : output.log)
    {
        if (line.find(header) != std::string::npos)
        {
            found = true;
        }
        else if (found && line.rfind(component + " ", 0) == 0)
        {
            std::istringstream iss(line);
            std::string        name;
            double             chi2;
            return (iss >> name >> chi2) ? chi2 : -1;
        }
        else if (found && line.rfind("TOT", 0) == 0)
        {
            break;
        }
    }
    return -1;
}

/*! \brief A chi squared component of the best parameters for the training set
 * \param[in] output    The output of train_ff
 * \param[in] component The name of the component, as in the log
 * \return the chi squared and its total weight, which is the number of
 * data points without Boltzmann weighting, -1 for both if not in the log
 */
static std::pair<double, double> bestComponent(const TrainOutput &output, const std::string &component)
{
    bool found = false;
    for (const auto &line : output.log)
    {
        if (line.find("Chi2 components of the best parameter vector found (for Train)") != std::string::npos)
        {
            found = true;
        }
        else if (found && line.rfind(component + " ", 0) == 0)
        {
            std::istringstream iss(line);
            std::string        name, tw;
            double             chi2, weight;
            if (iss >> name >> chi2 >> tw >> weight)
            {
                return { chi2, weight };
            }
            break;
        }
        else if (found && line.rfind("TOT", 0) == 0)
        {
            break;
        }
    }
    return { -1, -1 };
}

/*! \brief The statistics that train_ff prints for an energy term of the training set
 * \param[in] output The output of train_ff
 * \param[in] term   The name of the term, as in the log
 * \return the number of data points and the RMSD, -1 for both if not in the log
 */
static std::pair<int, double> trainStatistics(const TrainOutput &output, const std::string &term)
{
    bool found = false;
    for (const auto &line : output.log)
    {
        if (line.find("*** Results for Train data set ***") != std::string::npos)
        {
            found = true;
        }
        else if (found && line.rfind(term + " (kJ/mol)", 0) == 0)
        {
            std::istringstream iss(line);
            std::string        name, unit, slope;
            int                npoints;
            double             r, rmsd;
            if (iss >> name >> unit >> npoints >> slope >> r >> rmsd)
            {
                return { npoints, rmsd };
            }
            break;
        }
        else if (found && line.find("*** Results for") != std::string::npos)
        {
            break;
        }
    }
    return { -1, -1 };
}

/*! \brief Check that the printed statistics are those of the trained energies
 * For each target the statistics of the training set should have as many
 * data points as the chi squared, and the same sum of squared deviations.
 * \param[in] output  The output of train_ff, without Boltzmann weighting
 * \param[in] targets The names of the chi squared components and of their
 *                    energy terms in the statistics
 */
static void expectStatisticsAsTrained(const TrainOutput                        &output,
                                      const std::map<std::string, std::string> &targets)
{
    for (const auto &t : targets)
    {
        const auto trained = bestComponent(output, t.first);
        const auto printed = trainStatistics(output, t.second);
        ASSERT_GT(trained.second, 0) << "No data points for " << t.first;
        EXPECT_EQ(trained.second, printed.first) << t.first;
        if (printed.first > 0)
        {
            // The log has four decimals of the RMSD and three of the chi squared
            const double toler = 2*printed.first*printed.second*1e-4 + 2e-3;
            EXPECT_NEAR(trained.first, printed.first*printed.second*printed.second, toler) << t.first;
        }
    }
}

/*! \brief A molprop file with compounds with and without data for the induction correction
 * \param[in] fileManager To find and make files
 * \param[in] label       Unique label for the file
 * \return the file, with the dimers of methanol-ethane-deltaHF.xml, which
 * have the data, and those of mpdimer.xml, which do not
 */
static std::string mixedInductionCorrectionFile(gmx::test::TestFileManager *fileManager,
                                                const std::string          &label)
{
    MsgHandler           msghandler;
    std::vector<MolProp> all;
    for (const char *fn : { "molprop/methanol-ethane-deltaHF.xml", "molprop/mpdimer.xml" })
    {
        std::vector<MolProp> mps;
        MolPropRead(&msghandler, fileManager->getInputFilePath(fn).c_str(), &mps);
        EXPECT_FALSE(mps.empty()) << fn;
        for (auto &mp : mps)
        {
            all.push_back(std::move(mp));
        }
    }
    const auto mpFile = fileManager->getTemporaryFilePath(label + "-molprop.xml");
    MolPropWrite(mpFile.c_str(), all, false);
    return mpFile;
}

//! \return whether a chi squared component is in the log of the initial parameters
static bool hasInitialComponent(const TrainOutput &output, const std::string &component)
{
    return componentChi2(output, component, false) >= 0;
}

// Test: The widths of the charge distributions, which are parameters of the
// particle types, are trained, also those of shells, and reach the atoms
TEST_F(TrainFFTest, ParticleZeta)
{
    const auto ffFile = fileManager().getInputFilePath("forcefields/ACS-pol.xml");
    const auto output = trainfftest::runTrainFF(&fileManager(), "zeta", "", "booze-inter",
                                                combine(mcmcOptions(10),
                                                        { { "-fit", "zeta" }, { "-fc_allelec", "1" },
                                                    { "-fc_exch", "1" }, { "-fc_disp", "1" } }),
                                                "", "", ffFile);
    expectTrained(&fileManager(), output, ffFile,
                  { { "c3_s", "zeta" }, { "h1", "zeta" }, { "ho", "zeta" },
                    { "hw", "zeta" }, { "o3_s", "zeta" }, { "ow_s", "zeta" } });
}

// Test: Polarizabilities and the parameters of the induction correction are
// trained on the induction and its correction
TEST_F(TrainFFTest, PolarizabilityAndInductionCorrection)
{
    const auto ffFile = fileManager().getInputFilePath("forcefields/ACS-pol.xml");
    const auto output = trainfftest::runTrainFF(&fileManager(), "induction", "", "",
                                                combine(mcmcOptions(10),
                                                        { { "-fit", "alpha a1dexp a2dexp bdexp" },
                                                    { "-fc_induc", "1" }, { "-fc_deltahf", "1" } }),
                                                fileManager().getInputFilePath("molprop/methanol-ethane-deltaHF.xml"),
                                                trainSelection(&fileManager(), "induction", { "methanol#ethane" }),
                                                ffFile);
    std::set<std::pair<std::string, std::string>> expected = { { "c3_s", "alpha" }, { "o3_s", "alpha" } };
    for (const char *atype : { "c3", "h1", "hc", "ho", "o3" })
    {
        for (const char *ptype : { "a1dexp", "a2dexp", "bdexp" })
        {
            expected.insert({ atype, ptype });
        }
    }
    expectTrained(&fileManager(), output, ffFile, expected);
    EXPECT_TRUE(hasInitialComponent(output, "Induction"));
    EXPECT_TRUE(hasInitialComponent(output, "DeltaHF"));
}

// Test: With a fixed force constant of the shells (issue #1565), training
// the polarizabilities changes the charges of the shells with them, such
// that the force constants stay the same, and the log and json files list
// the shells
TEST_F(TrainFFTest, PolarizabilityWithFixedForceConstant)
{
    ForceField pd;
    readForceField(fileManager().getInputFilePath("forcefields/ACS-pol.xml"), &pd);
    std::map<std::string, double> kfixed;
    for (const char *shell : { "c3_s", "o3_s" })
    {
        // The force constant of the charge of the shell and alpha = 1 A^3,
        // with alpha trained between 0.5 and 2 A^3
        auto &pmap  = pd.findForces(InteractionType::POLARIZATION)->parametersNoRemoval()->find(Identifier(shell))->second;
        auto &alpha = pmap.find("alpha")->second;
        alpha.setMaximum(2);
        (void) alpha.setMinimum(0.5);
        alpha.setValue(1);
        auto   charge = pd.findParticleType(shell)->parameter("charge");
        double k      = ONE_4PI_EPS0*charge->value()*charge->value()/alpha.internalValue();
        pmap.insert_or_assign(kshellName, ForceFieldParameter("kJ/mol nm2", k, 0, 1, k, k,
                                                              Mutability::Fixed, true, true));
        charge->setMutability(Mutability::Dependent);
        kfixed[shell] = k;
    }
    const auto ffFile = fileManager().getTemporaryFilePath("fixed-kshell-input.xml");
    writeForceField(ffFile, &pd, false);
    const auto output = trainfftest::runTrainFF(&fileManager(), "fixedk", "", "",
                                                combine(mcmcOptions(10),
                                                        { { "-fit", "alpha" }, { "-fc_induc", "1" } }),
                                                fileManager().getInputFilePath("molprop/methanol-ethane-deltaHF.xml"),
                                                trainSelection(&fileManager(), "fixedk", { "methanol#ethane" }),
                                                ffFile);
    expectTrained(&fileManager(), output, ffFile, { { "c3_s", "alpha" }, { "o3_s", "alpha" } });
    ForceField trained;
    const auto trainedFile = fileManager().getTemporaryFilePath("fixed-kshell-trained.xml");
    {
        std::ofstream out(trainedFile);
        out << output.forceField;
    }
    readForceField(trainedFile, &trained);
    int nchanged = 0;
    for (const auto &kf : kfixed)
    {
        const auto *alpha  = findParameter(trained, kf.first, "alpha");
        const auto *charge = findParameter(trained, kf.first, "charge");
        const auto *kshell = findParameter(trained, kf.first, kshellName);
        ASSERT_TRUE(alpha && charge && kshell) << kf.first;
        EXPECT_EQ(Mutability::Dependent, charge->mutability()) << kf.first;
        EXPECT_EQ(Mutability::Fixed, kshell->mutability()) << kf.first;
        EXPECT_NEAR(kf.second, kshell->value(), 1e-5*kf.second) << kf.first;
        // As the force computation has it, to the precision of the file
        double q = charge->value();
        EXPECT_NEAR(kf.second, ONE_4PI_EPS0*q*q/alpha->internalValue(), 1e-4*kf.second) << kf.first;
        EXPECT_LT(q, 0) << kf.first;
        nchanged += (findParameter(pd, kf.first, "charge")->value() != q) ? 1 : 0;
    }
    EXPECT_LT(0, nchanged);
    ASSERT_TRUE(output.json.contains("train_ff"));
    ASSERT_TRUE(output.json["train_ff"].contains("fixed_shell_force_constants"));
    const auto &shells = output.json["train_ff"]["fixed_shell_force_constants"];
    for (const auto &kf : kfixed)
    {
        ASSERT_TRUE(shells.contains(kf.first)) << shells.dump();
        EXPECT_EQ("charge", shells[kf.first]["dependent"].get<std::string>());
    }
    bool logged = false;
    for (const auto &line : output.log)
    {
        logged = logged || line.find("Shells with a fixed force constant") != std::string::npos;
    }
    EXPECT_TRUE(logged);
}

// Test: The components of the interaction energy, electrostatics, exchange
// and induction together, and the total are training targets
TEST_F(TrainFFTest, InteractionComponents)
{
    const auto ffFile = fileManager().getInputFilePath("forcefields/ACS-pol.xml");
    const auto output = trainfftest::runTrainFF(&fileManager(), "components", "", "",
                                                combine(mcmcOptions(5),
                                                        { { "-fit", "zeta" }, { "-fc_elec", "1" },
                                                    { "-fc_exchind", "1" }, { "-fc_inter", "1" } }),
                                                fileManager().getInputFilePath("molprop/mpdimer.xml"),
                                                trainSelection(&fileManager(), "components",
                                                               { "1-propanol#ethane", "water#1-butanol", "guanidinium#water" }),
                                                ffFile);
    ASSERT_EQ(0, output.status);
    for (const char *component : { "Electrostatics", "ExchInd", "Interaction" })
    {
        EXPECT_TRUE(hasInitialComponent(output, component)) << component;
    }
    EXPECT_LT(0u, trainedParameters(output).size());
    ASSERT_GT(output.initialChi2, 0);
    EXPECT_LT(output.finalChi2, output.initialChi2);
}

// Test: The statistics that train_ff prints for the energy terms are those
// of the energies it trained on, in a data set where only some compounds
// have data for the induction correction. Without a weight for the
// induction correction it is part of the induction, also for the
// compounds that have data for it.
TEST_F(TrainFFTest, StatisticsAsTrainedInductionCorrectionNotSeparate)
{
    const auto ffFile  = fileManager().getInputFilePath("forcefields/ACS-pol.xml");
    auto       options = combine(mcmcOptions(2),
                                 { { "-fit", "alpha" }, { "-fc_induc", "1" },
                                   { "-fc_elec", "1" }, { "-fc_allelec", "1" } });
    // No Boltzmann weighting, such that the total weights are numbers of structures
    options = setOption(options, "-ener_boltz_temp", "0");
    const auto output = trainfftest::runTrainFF(&fileManager(), "statnosep", "", "", options,
                                                mixedInductionCorrectionFile(&fileManager(), "statnosep"),
                                                trainSelection(&fileManager(), "statnosep",
                                                               { "methanol#ethane", "1-propanol#ethane" }),
                                                ffFile);
    ASSERT_EQ(0, output.status);
    expectStatisticsAsTrained(output, { { "Induction", "INDUCTION" },
                                        { "Electrostatics", "COULOMB" },
                                        { "AllElec", "ALLELEC" } });
    // No statistics for the induction correction on its own
    EXPECT_EQ(-1, trainStatistics(output, "INDUCTIONCORRECTION").first);
}

// Test: The same with a weight for the induction correction, which then is
// a term of its own, also for the compounds that have no data for it. Those
// have no reference for the sums that include the induction correction.
TEST_F(TrainFFTest, StatisticsAsTrainedInductionCorrectionSeparate)
{
    const auto ffFile  = fileManager().getInputFilePath("forcefields/ACS-pol.xml");
    auto       options = combine(mcmcOptions(2),
                                 { { "-fit", "alpha a1dexp a2dexp bdexp" }, { "-fc_induc", "1" },
                                   { "-fc_deltahf", "1" }, { "-fc_elec", "1" }, { "-fc_allelec", "1" } });
    options = setOption(options, "-ener_boltz_temp", "0");
    const auto output = trainfftest::runTrainFF(&fileManager(), "statsep", "", "", options,
                                                mixedInductionCorrectionFile(&fileManager(), "statsep"),
                                                trainSelection(&fileManager(), "statsep",
                                                               { "methanol#ethane", "1-propanol#ethane" }),
                                                ffFile);
    ASSERT_EQ(0, output.status);
    expectStatisticsAsTrained(output, { { "Induction", "INDUCTION" },
                                        { "DeltaHF", "INDUCTIONCORRECTION" },
                                        { "Electrostatics", "COULOMB" },
                                        { "AllElec", "ALLELEC" } });
    // Fewer structures have data for the induction correction than for the induction
    EXPECT_LT(bestComponent(output, "DeltaHF").second, bestComponent(output, "Induction").second);
    EXPECT_EQ(bestComponent(output, "DeltaHF").second, bestComponent(output, "AllElec").second);
}

// Test: The van der Waals energy, exchange plus dispersion, is a training
// target, for a Buffered 14-7 potential that describes both together
TEST_F(TrainFFTest, VdwComponent)
{
    const auto ffFile = fileManager().getInputFilePath("forcefields/ACS-v3fds.xml");
    const auto output = trainfftest::runTrainFF(&fileManager(), "vdw", "", "",
                                                combine(mcmcOptions(5),
                                                        { { "-fit", "sigma epsilon" }, { "-fc_vdw", "1" } }),
                                                fileManager().getInputFilePath("molprop/water-butanol.xml"),
                                                trainSelection(&fileManager(), "vdw", { "water#1-butanol" }),
                                                ffFile);
    ASSERT_EQ(0, output.status);
    EXPECT_TRUE(hasInitialComponent(output, "Vdw"));
    EXPECT_LT(0u, trainedParameters(output).size());
    ASSERT_GT(output.initialChi2, 0);
    EXPECT_LT(output.finalChi2, output.initialChi2);
}

// Test: With another loss function the chi squared of the same parameters
// differs, and training works with each of them
TEST_F(TrainFFTest, LossFunctions)
{
    std::map<std::string, double> initial;
    for (const char *lf : { "MSE", "MAE", "Huber", "Asinh" })
    {
        SCOPED_TRACE(lf);
        const auto output = trainfftest::runTrainFF(&fileManager(), std::string("loss") + lf, "lj-pc.xml", "booze-inter",
                                                    combine(combine(mcmcOptions(5), interOptions()),
                                                            { { "-loss_function", lf } }));
        ASSERT_EQ(0, output.status);
        ASSERT_GT(output.initialChi2, 0);
        EXPECT_LE(output.finalChi2, output.initialChi2);
        initial[lf] = output.initialChi2;
    }
    for (const char *lf : { "MAE", "Huber", "Asinh" })
    {
        EXPECT_NE(initial["MSE"], initial[lf]) << lf;
    }
}

// Test: The Morse bonds of the hydrogen halides are trained on their
// harmonic frequencies and intensities
TEST_F(TrainFFTest, FrequenciesAndIntensities)
{
    const auto output = trainfftest::runTrainFF(&fileManager(), "hhfreq", "hh-intra.xml", "hh-freq",
                                                combine(mcmcOptions(10),
                                                        { { "-fit", "De bondlength b c" },
                                                    { "-fc_freq", "1" }, { "-fc_inten", "1" } }));
    std::set<std::pair<std::string, std::string>> expected;
    for (const char *bond : { "br_b~hbr_b", "cl_b~hcl_b", "f_b~hf_b", "hi_b~i_b" })
    {
        for (const char *ptype : { "De", "bondlength", "b", "c" })
        {
            expected.insert({ bond, ptype });
        }
    }
    expectTrained(&fileManager(), output, fileManager().getInputFilePath("forcefields/hh-intra.xml"), expected);
    EXPECT_TRUE(hasInitialComponent(output, "FREQUENCY"));
    EXPECT_TRUE(hasInitialComponent(output, "INTENSITY"));
}

// Test: The Morse bonds, the ACM parameters, the charges and widths of the
// virtual sites and their positions of the hydrogen halides are trained on
// the dipoles, quadrupoles, harmonic frequencies and intensities, which all
// decrease
TEST_F(TrainFFTest, ElectrostaticsAndFrequencies)
{
    const auto output = trainfftest::runTrainFF(&fileManager(), "hhelec", "hh-intra.xml", "hh-freq",
                                                combine(mcmcOptions(10),
                                                        { { "-fit", "De bondlength b c eta chi chargeVS zeta zetaVS charge vs2a" },
                                                    { "-fc_mu", "1" }, { "-fc_quad", "5" },
                                                    { "-fc_freq", "1" }, { "-fc_inten", "1" } }));
    std::set<std::pair<std::string, std::string>> expected;
    for (const char *bond : { "br_b~hbr_b", "cl_b~hcl_b", "f_b~hf_b", "hi_b~i_b" })
    {
        for (const char *ptype : { "De", "bondlength", "b", "c" })
        {
            expected.insert({ bond, ptype });
        }
    }
    for (const char *vsite : { "br_b~hbr_b!v2br1", "cl_b~hcl_b!v2cl1", "f_b~hf_b!v2f1", "i_b~hi_b!v2i1" })
    {
        expected.insert({ vsite, "vs2a" });
    }
    for (const char *atom : { "br", "cl", "f", "i", "hbr", "hcl", "hf", "hi" })
    {
        expected.insert({ std::string(atom) + "_z", "chi" });
        expected.insert({ std::string(atom) + "_z", "eta" });
        // The virtual sites on top of the atoms
        expected.insert({ std::string("v1") + atom, "charge" });
        expected.insert({ std::string("v1") + atom, "zeta" });
    }
    for (const char *vsite : { "v2br1", "v2cl1", "v2f1", "v2i1" })
    {
        expected.insert({ vsite, "charge" });
    }
    expectTrained(&fileManager(), output, fileManager().getInputFilePath("forcefields/hh-intra.xml"), expected);
    for (const char *component : { "MU", "QUAD", "FREQUENCY", "INTENSITY" })
    {
        double initial = componentChi2(output, component, false);
        ASSERT_GT(initial, 0) << component;
        EXPECT_LT(componentChi2(output, component, true), initial) << component;
    }
}

// Test: The second charges of particles, which replace virtual sites on top
// of atoms when reading the force field, and the widths of their
// distributions are trained, see ForceField::convertVsite1 and
// https://github.com/AlexandriaChemistry/ACT/issues/870
TEST_F(TrainFFTest, SecondCharges)
{
    auto output = trainfftest::runTrainFF(&fileManager(), "chargevs", "4S-lj14-7-pg-hvdw.xml", "hf-hf",
                                          combine(mcmcOptions(20),
                                                  { { "-fit", "chargeVS zetaVS" },
                                                    { "-fc_allelec", "1" }, { "-fc_mu", "1" } }));
    ASSERT_EQ(0, output.status);
    ASSERT_FALSE(output.forceField.empty()) << "No force field written";
    // The input force field has virtual sites, which become second charges
    ForceField input, trained;
    readForceField(fileManager().getInputFilePath("forcefields/4S-lj14-7-pg-hvdw.xml"), &input);
    const auto trainedFile = fileManager().getTemporaryFilePath("chargevs-trained.xml");
    {
        std::ofstream out(trainedFile);
        out << output.forceField;
    }
    readForceField(trainedFile, &trained);
    int nchanged = 0;
    for(const char *atype : { "f", "hf" })
    {
        ASSERT_TRUE(input.findParticleType(atype)->hasChargeVS()) << atype;
        for(const char *pname : { chargeVSName, zetaVSName })
        {
            // The parameter is listed with those that are trained
            EXPECT_TRUE(std::any_of(output.log.begin(), output.log.end(),
                                    [atype, pname](const std::string &line)
                                    {
                                        std::istringstream iss(line);
                                        std::string        id, type;
                                        return (iss >> id >> type) && id == atype && type == pname;
                                    })) << atype << " " << pname;
            const auto &p0 = input.findParticleType(atype)->parameterConst(pname);
            const auto &p1 = trained.findParticleType(atype)->parameterConst(pname);
            EXPECT_EQ(Mutability::Bounded, p1.mutability()) << atype << " " << pname;
            EXPECT_LT(0, p1.ntrain()) << atype << " " << pname;
            EXPECT_LE(p1.minimum(), p1.value()) << atype << " " << pname;
            EXPECT_GE(p1.maximum(), p1.value()) << atype << " " << pname;
            nchanged += (p0.value() != p1.value()) ? 1 : 0;
        }
    }
    EXPECT_LT(0, nchanged);
}

// Test: The second charges of particles and the widths of their
// distributions are trained with the charges and widths, see
// MolGen::fillIopt and https://github.com/AlexandriaChemistry/ACT/issues/1491
TEST_F(TrainFFTest, SecondChargesWithCharges)
{
    auto output = trainfftest::runTrainFF(&fileManager(), "chargeall", "4S-lj14-7-pg-hvdw.xml", "hf-hf",
                                          combine(mcmcOptions(1),
                                                  { { "-fit", "charge zeta" },
                                                    { "-fc_allelec", "1" }, { "-fc_mu", "1" } }));
    ASSERT_EQ(0, output.status);
    for(const char *atype : { "f", "hf" })
    {
        for(const char *pname : { chargeVSName, zetaVSName })
        {
            // The parameter is listed with those that are trained
            EXPECT_TRUE(std::any_of(output.log.begin(), output.log.end(),
                                    [atype, pname](const std::string &line)
                                    {
                                        std::istringstream iss(line);
                                        std::string        id, type;
                                        return (iss >> id >> type) && id == atype && type == pname;
                                    })) << atype << " " << pname;
        }
    }
}

// Test: The files with the correlation of the energy components get the
// prefix given with -compound_file
TEST_F(TrainFFTest, CompoundFilePrefix)
{
    const auto prefix  = fileManager().getTemporaryFilePath("hf-");
    auto options = combine(mcmcOptions(1), hfOptions());
    options.emplace_back("-compound_file", prefix);
    const auto output = trainfftest::runTrainFF(&fileManager(), "prefix", "4S-lj14-7-pg-hvdw.xml", "hf-hf", options);
    ASSERT_EQ(0, output.status);
    for (const std::string term : { "ALLELEC", "DISPERSION", "EXCHANGE" })
    {
        EXPECT_TRUE(std::filesystem::exists(prefix + term + ".xvg")) << prefix + term + ".xvg";
    }
}

// Test: In verbose mode MCMC writes the convergence of each class of
// parameters and of the chi-squared, one line per iteration
TEST_F(TrainFFTest, ConvergenceFiles)
{
    auto options = combine(mcmcOptions(3), intraOptions());
    for (auto &o : options)
    {
        if (o.first == "-v")
        {
            o.second = "4";
        }
    }
    const auto output = trainfftest::runTrainFF(&fileManager(), "conv", "halgren-PG.xml", "booze-mono", options);
    ASSERT_EQ(0, output.status);
    // The files are in the directory of the individual, named after the
    // file names given
    const auto dir = std::filesystem::path(fileManager().getTemporaryFilePath("conv.log")).parent_path() / "inds";
    const auto convName = std::filesystem::path(fileManager().getTemporaryFilePath("conv-conv.xvg")).filename().string();
    const auto chi2Name = std::filesystem::path(fileManager().getTemporaryFilePath("conv-chi2.xvg")).filename().string();
    // The parameters of halgren-PG.xml that are trained
    std::vector<std::string> files = { "ind0-" + chi2Name };
    for (const char *pclass : { "De", "b", "c", "bondlength", "angle", "kt", "c1", "c2", "c3", "c4", "c5" })
    {
        files.push_back("ind0-" + std::string(pclass) + "-" + convName);
    }
    int nlines = -1;
    for (const auto &f : files)
    {
        std::ifstream in(dir / f);
        ASSERT_TRUE(in.good()) << f;
        int n = 0;
        for (std::string line; std::getline(in, line); )
        {
            if (!line.empty() && line[0] != '#' && line[0] != '@')
            {
                n++;
            }
        }
        // The same steps in each file
        EXPECT_GT(n, 0) << f;
        if (nlines >= 0)
        {
            EXPECT_EQ(nlines, n) << f;
        }
        nlines = n;
    }
    std::filesystem::remove_all(dir);
}

// Test: With -checkpoint MCMC writes the force field of each new minimum in
// the directory of the individual, named after the output file
TEST_F(TrainFFTest, Checkpoint)
{
    auto options = combine(mcmcOptions(3), intraOptions());
    options.emplace_back("-checkpoint", "");
    const auto output = trainfftest::runTrainFF(&fileManager(), "checkpoint", "halgren-PG.xml", "booze-mono", options);
    ASSERT_EQ(0, output.status);
    const auto dir  = std::filesystem::path(fileManager().getTemporaryFilePath("checkpoint.log")).parent_path() / "inds";
    const auto name = std::filesystem::path(fileManager().getTemporaryFilePath("checkpoint-ff.xml")).filename().string();
    const auto file = dir / ("ind0-" + name);
    const std::ifstream in(file);
    ASSERT_TRUE(in.good()) << file;
    std::stringstream ff;
    ff << in.rdbuf();
    EXPECT_NE(std::string::npos, ff.str().find("</alexandria_chemistry>"));
    std::filesystem::remove_all(dir);
}

// Test: With -progress the master writes a line with a JSON object when
// the training starts, for steps of its Monte Carlo chain and when the
// training is done, such that a program can follow the training
TEST_F(TrainFFTest, ProgressFile)
{
    auto options = combine(mcmcOptions(3), intraOptions());
    const auto progress = fileManager().getTemporaryFilePath("progress.jsonl");
    options.emplace_back("-progress", progress);
    const auto output = trainfftest::runTrainFF(&fileManager(), "progress", "halgren-PG.xml", "booze-mono", options);
    ASSERT_EQ(0, output.status);
    ASSERT_GT(output.finalChi2, 0);
    const auto lines = trainfftest::readProgress(progress);
    // The start, at least one step and the end
    ASSERT_GE(lines.size(), 3U);
    const auto &start = lines.front();
    EXPECT_EQ("start", start["event"].get<std::string>());
    EXPECT_EQ("MCMC", start["optimizer"].get<std::string>());
    EXPECT_EQ(1, start["ngenerations"].get<int>());
    EXPECT_EQ(3, start["niterations"].get<int>());
    EXPECT_EQ(1, start["population"].get<int>());
    EXPECT_GT(start["nparameters"].get<int>(), 0);

    double iteration = 0;
    double best      = start["chi2"]["train"].get<double>();
    EXPECT_GT(best, 0);
    for (size_t i = 1; i + 1 < lines.size(); i++)
    {
        const auto &step = lines[i];
        EXPECT_EQ("step", step["event"].get<std::string>());
        EXPECT_EQ(1, step["generation"].get<int>());
        // The iteration with the fraction of the parameters that were changed
        ASSERT_TRUE(step["iteration"].is_number());
        EXPECT_GE(step["iteration"].get<double>(), iteration);
        EXPECT_LT(step["iteration"].get<double>(), 3);
        iteration = step["iteration"].get<double>();
        ASSERT_TRUE(step["chi2"]["train"].is_number());
        // The best parameters so far never get worse
        ASSERT_TRUE(step["best"]["train"].is_number());
        EXPECT_LE(step["best"]["train"].get<double>(), best);
        EXPECT_LE(step["best"]["train"].get<double>(), step["chi2"]["train"].get<double>());
        best = step["best"]["train"].get<double>();
        EXPECT_EQ("s", step["elapsed"]["unit"].get<std::string>());
        EXPECT_GE(step["elapsed"]["value"].get<double>(), 0);
    }
    const auto &end = lines.back();
    EXPECT_EQ("generation", end["event"].get<std::string>());
    EXPECT_EQ(1, end["generation"].get<int>());
    EXPECT_EQ(1, end["ngenerations"].get<int>());
    ASSERT_TRUE(end["improved"].is_boolean());
    EXPECT_LE(end["best"]["train"].get<double>(), best);
    // The log file has six digits
    EXPECT_NEAR(output.finalChi2, end["best"]["train"].get<double>(), 1e-5*output.finalChi2);
    EXPECT_GE(end["elapsed"]["value"].get<double>(), 0);
}

// Test: Without the option there is no progress file, and without training
// there is none either
// Test: Without a selection of compounds (-sel) no compound would be used,
// so train_ff stops before reading the compounds and says why
TEST_F(TrainFFTest, NeedsSelection)
{
    for (const bool emptySelection : { false, true })
    {
        const std::string label(emptySelection ? "emptysel" : "nosel");
        const auto log = fileManager().getTemporaryFilePath(label + ".log");
        gmx::test::CommandLine cmd;
        cmd.append("train_ff");
        cmd.addOption("-ff", fileManager().getInputFilePath("forcefields/halgren-PG.xml"));
        cmd.addOption("-mp", fileManager().getInputFilePath("molprop/booze-mono.xml"));
        if (emptySelection)
        {
            const auto sel = fileManager().getTemporaryFilePath("empty.dat");
            std::ofstream(sel).close();
            cmd.addOption("-sel", sel);
        }
        cmd.addOption("-o", fileManager().getTemporaryFilePath(label + "-ff.xml"));
        cmd.addOption("-g", log);
        for (const auto &opt : combine(mcmcOptions(1), intraOptions()))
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
        EXPECT_EQ(1, status) << label;
        bool told = false;
        for (const auto &line : trainfftest::readLines(log))
        {
            told = told || line.find("selection of compounds (-sel)") != std::string::npos;
        }
        EXPECT_TRUE(told) << label;
    }
}

// Test: A lowest chi squared of the initial population that is beyond
// 1e12, or infinite, gives a warning that names its cause: random
// parameters between bounds that are too wide, or else the values in the
// force field. One that is not a number stops the training, an ordinary one
// is not mentioned.
TEST(InitialChi2Test, LargeAndNotFinite)
{
    const double inf = std::numeric_limits<double>::infinity();
    const double nan = std::numeric_limits<double>::quiet_NaN();
    for (const bool randInit : { false, true })
    {
        MsgHandler                      msghandler;
        std::vector<ACTRecordedMessage> messages;
        msghandler.record(&messages);
        for (const double chi2 : { 0.0, 272320.0, 1e12 })
        {
            checkInitialChi2(&msghandler, chi2, randInit);
        }
        EXPECT_TRUE(messages.empty());
        for (const double chi2 : { 4.3678e18, 9.2723e32, inf })
        {
            messages.clear();
            checkInitialChi2(&msghandler, chi2, randInit);
            ASSERT_EQ(1u, messages.size()) << chi2;
            EXPECT_EQ(ACTStatus::Warning, messages[0].level);
            const auto &text = messages[0].text;
            EXPECT_NE(std::string::npos, text.find(chi2 == inf ? "is inf" : (chi2 > 1e30 ? "is 9.2723e+32" : "is 4.3678e+18"))) << text;
            EXPECT_EQ(randInit, text.find("-norandom_init") != std::string::npos) << text;
            EXPECT_EQ(randInit, text.find("values in the force field give such energies") == std::string::npos) << text;
        }
        EXPECT_THROW(checkInitialChi2(&msghandler, nan, randInit), gmx::InvalidInputError);
        // Without a message handler there is nothing to write to
        checkInitialChi2(nullptr, inf, randInit);
        EXPECT_THROW(checkInitialChi2(nullptr, nan, randInit), gmx::InvalidInputError);
    }
}

// Test: A name given to -fit that the force field has no parameter for,
// here the force constant of a harmonic bond for a force field with Hua
// bonds, stops train_ff with an error that lists what there is. It would
// otherwise leave the bonds untrained.
TEST_F(TrainFFTest, UnknownFitName)
{
    const auto log = fileManager().getTemporaryFilePath("unknownfit.log");
    gmx::test::CommandLine cmd;
    cmd.append("train_ff");
    cmd.addOption("-ff", fileManager().getInputFilePath("forcefields/halgren-PG.xml"));
    cmd.addOption("-mp", fileManager().getInputFilePath("molprop/booze-mono.xml"));
    cmd.addOption("-sel", fileManager().getInputFilePath("molprop/booze-mono.dat"));
    cmd.addOption("-o", fileManager().getTemporaryFilePath("unknownfit-ff.xml"));
    cmd.addOption("-g", log);
    for (const auto &opt : combine(mcmcOptions(1), Options({ { "-fit", "kb bondlength nosuchname" }, { "-fc_epot", "1" } })))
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
    EXPECT_EQ(1, status);
    bool told = false, listed = false, trained = false;
    for (const auto &line : trainfftest::readLines(log))
    {
        told    = told || line.find("no parameter with the names 'kb' 'nosuchname' given to -fit") != std::string::npos;
        listed  = listed || line.find("BONDS (HUA_BONDS): De b bondlength c") != std::string::npos;
        trained = trained || line.find("Components of training function") != std::string::npos;
    }
    EXPECT_TRUE(told);
    EXPECT_TRUE(listed);
    EXPECT_FALSE(trained);
    EXPECT_FALSE(std::filesystem::exists(fileManager().getTemporaryFilePath("unknownfit-ff.xml")));
}

TEST_F(TrainFFTest, NoProgressFileByDefault)
{
    const auto dir = std::filesystem::path(fileManager().getTemporaryFilePath("noprogress.log")).parent_path();
    std::filesystem::remove(dir / "progress.jsonl");
    auto options = combine(mcmcOptions(1), intraOptions());
    auto output  = trainfftest::runTrainFF(&fileManager(), "noprogress", "halgren-PG.xml", "booze-mono", options);
    ASSERT_EQ(0, output.status);
    EXPECT_FALSE(std::filesystem::exists(dir / "progress.jsonl"));

    const auto progress = fileManager().getTemporaryFilePath("nooptimize.jsonl");
    options.emplace_back("-progress", progress);
    options.emplace_back("-nooptimize", "");
    output = trainfftest::runTrainFF(&fileManager(), "nooptimize", "halgren-PG.xml", "booze-mono", options);
    ASSERT_EQ(0, output.status);
    EXPECT_FALSE(std::filesystem::exists(progress));
}

// Test: Without a trained absolute energy the constant c0 of the Fourier
// dihedrals is left out of training by default and listed as undetermined
// in the JSON, the other coefficients are trained, with
// -redundancy none there is no analysis, and -redundancy fix with absolute
// energies runs as well
TEST_F(TrainFFTest, Redundancy)
{
    const Options forces = { { "-fit", "c0 c1 c2" }, { "-fc_force", "1" } };
    auto output = trainfftest::runTrainFF(&fileManager(), "redundancy-auto", "halgren-PG.xml", "booze-mono",
                                          combine(mcmcOptions(1), forces));
    ASSERT_EQ(0, output.status);
    ASSERT_TRUE(output.json["train_ff"].contains("redundancy"));
    const auto &red = output.json["train_ff"]["redundancy"];
    ASSERT_FALSE(red["undetermined"].empty());
    for (const auto &u : red["undetermined"])
    {
        EXPECT_NE(std::string::npos, u.get<std::string>().find(" c0"));
    }
    EXPECT_EQ(red["trained"]["energy constant"].get<int>(), static_cast<int>(red["undetermined"].size()));

    output = trainfftest::runTrainFF(&fileManager(), "redundancy-none", "halgren-PG.xml", "booze-mono",
                                     setOption(combine(mcmcOptions(1), forces), "-redundancy", "none"));
    ASSERT_EQ(0, output.status);
    EXPECT_FALSE(output.json["train_ff"].contains("redundancy"));

    output = trainfftest::runTrainFF(&fileManager(), "redundancy-fix", "halgren-PG.xml", "booze-mono",
                                     setOption(combine(mcmcOptions(1), intraOptions()), "-redundancy", "fix"));
    ASSERT_EQ(0, output.status);
    ASSERT_TRUE(output.json["train_ff"].contains("redundancy"));
    EXPECT_TRUE(output.json["train_ff"]["redundancy"]["undetermined"].empty());
}

// Test: With -maxh the training stops when the time is up and ends in an
// orderly way, without the sensitivity analysis. The time counts from the
// start of the program, so for this test it is up before the first of
// very many iterations.
TEST_F(TrainFFTest, MaxHoursStopsTraining)
{
    auto options = combine(mcmcOptions(100000000), intraOptions());
    options.emplace_back("-maxh", "1e-9");
    const auto progress = fileManager().getTemporaryFilePath("maxh-progress.jsonl");
    options.emplace_back("-progress", progress);
    const auto output = trainfftest::runTrainFF(&fileManager(), "maxh", "halgren-PG.xml", "booze-mono", options);
    ASSERT_EQ(0, output.status);
    ASSERT_TRUE(output.json["train_ff"].contains("time_limit"));
    const auto &limit = output.json["train_ff"]["time_limit"];
    EXPECT_EQ("yes", limit["reached"].get<std::string>());
    EXPECT_NEAR(1e-9, limit["limit"]["value"].get<double>(), 1e-12);
    EXPECT_EQ("h", limit["limit"]["unit"].get<std::string>());
    // No sensitivity analysis, which the log tells with the reason
    EXPECT_TRUE(output.sensitivity.is_null());
    EXPECT_FALSE(output.json["train_ff"].contains("sensitivity"));
    bool told = false;
    for (const auto &line : output.log)
    {
        told = told || (line.find("the time limit of 1e-09 hours (-maxh) was reached") != std::string::npos &&
                        line.find("There is no sensitivity analysis") != std::string::npos);
    }
    EXPECT_TRUE(told);
    // The start and the end of the one generation, without a step in between
    const auto lines = trainfftest::readProgress(progress);
    ASSERT_EQ(2U, lines.size());
    EXPECT_EQ("start", lines[0]["event"].get<std::string>());
    EXPECT_EQ("generation", lines[1]["event"].get<std::string>());
    EXPECT_FALSE(lines[1]["improved"].get<bool>());
    EXPECT_DOUBLE_EQ(lines[0]["chi2"]["train"].get<double>(), lines[1]["best"]["train"].get<double>());
}

// Test: A time limit that is not reached changes nothing but what the json
// file tells about it
TEST_F(TrainFFTest, MaxHoursNotReached)
{
    const auto options = combine(mcmcOptions(3), intraOptions());
    const auto without = trainfftest::runTrainFF(&fileManager(), "nomaxh", "halgren-PG.xml", "booze-mono", options);
    ASSERT_EQ(0, without.status);
    EXPECT_FALSE(without.json["train_ff"].contains("time_limit"));
    auto limited = options;
    limited.emplace_back("-maxh", "1000");
    const auto with = trainfftest::runTrainFF(&fileManager(), "ampleh", "halgren-PG.xml", "booze-mono", limited);
    ASSERT_EQ(0, with.status);
    ASSERT_TRUE(with.json["train_ff"].contains("time_limit"));
    EXPECT_EQ("no", with.json["train_ff"]["time_limit"]["reached"].get<std::string>());
    EXPECT_DOUBLE_EQ(1000, with.json["train_ff"]["time_limit"]["limit"]["value"].get<double>());
    ASSERT_GT(without.finalChi2, 0);
    EXPECT_DOUBLE_EQ(without.finalChi2, with.finalChi2);
    EXPECT_EQ(without.json["train_ff"]["parameters"], with.json["train_ff"]["parameters"]);
    // The sensitivity analysis is done as without a limit
    EXPECT_FALSE(without.sensitivity.is_null());
    EXPECT_FALSE(with.sensitivity.is_null());
    for (const auto &line : with.log)
    {
        EXPECT_EQ(std::string::npos, line.find("was stopped")) << line;
    }
}

// Test: A negative time limit is refused
TEST_F(TrainFFTest, MaxHoursNegative)
{
    auto options = combine(mcmcOptions(1), intraOptions());
    options.emplace_back("-maxh", "-1");
    EXPECT_THROW(trainfftest::runTrainFF(&fileManager(), "negmaxh", "halgren-PG.xml", "booze-mono", options),
                 gmx::GromacsException);
}

// Test: The outliers are listed with their structure, from the largest
// to the smallest deviation
TEST_F(TrainFFTest, OutlierOverview)
{
    const auto output = trainfftest::runTrainFF(&fileManager(), "outliers", "lj-pc.xml", "booze-inter",
                                                combine(mcmcOptions(1), interOptions()));
    ASSERT_EQ(0, output.status);
    int  noutlier = 0;
    bool inTable  = false;
    double previous = 0;
    for (const auto &line : output.log)
    {
        if (line.find("Name") == 0 && line.find("Structure") != std::string::npos)
        {
            inTable  = true;
            previous = std::numeric_limits<double>::max();
            continue;
        }
        if (inTable)
        {
            std::istringstream iss(line);
            std::string        name, structure;
            double             ref, act, diff;
            if (!(iss >> name >> structure >> ref >> act >> diff))
            {
                inTable = false;
                continue;
            }
            EXPECT_NEAR(act - ref, diff, 1e-3*std::abs(diff) + 1e-3) << line;
            EXPECT_LE(std::abs(diff), previous) << line;
            previous  = std::abs(diff);
            noutlier += 1;
        }
    }
    EXPECT_GT(noutlier, 1);
}

// Test: The same seed gives the same parameters, a different one does not
TEST_F(TrainFFTest, Reproducible)
{
    std::vector<nlohmann::json> params;
    int                         run = 0;
    for (const std::string seed : { "1993", "1993", "1997" })
    {
        const auto options = combine(mcmcOptions(3, seed), hfOptions());
        auto output = trainfftest::runTrainFF(&fileManager(), "seed" + std::to_string(run++),
                                              "4S-lj14-7-pg-hvdw.xml", "hf-hf", options);
        ASSERT_EQ(0, output.status);
        params.push_back(output.json["train_ff"]["parameters"]);
    }
    EXPECT_EQ(params[0], params[1]);
    EXPECT_NE(params[0], params[2]);
}

// Test: With -tweight the temperature of each parameter depends on the
// number of its copies in the training set, see TemperatureWeightsTest.
// The parameters of the oxygen of water have one copy and those of the
// alcohols three, which gives the weight sqrt(1/3). Steps to a higher chi
// squared of the parameters of water are then accepted with a lower
// probability, which gives another chain with the same random numbers.
// Without the option, and with -notweight, all parameters have the
// temperature of -temp. The chi squared of each step is in the convergence
// file. The parameters of water change chi squared, which is of the order
// of 1e6, by 0.1 to 100 only, therefore the temperature is 1, without
// annealing: at a much higher temperature all their steps are accepted
// and at a much lower one none of those to a higher chi squared.
TEST_F(TrainFFTest, TemperatureWeightOption)
{
    std::vector<std::string> chains;
    int                      run = 0;
    for (const std::string tweight : { "", "-notweight", "-tweight" })
    {
        auto options = combine(mcmcOptions(40), interOptions());
        for (const auto &o : Options{ { "-temp", "1" }, { "-anneal_begin", "1" }, { "-anneal_end", "1" }, { "-v", "4" } })
        {
            options = setOption(options, o.first, o.second);
        }
        if (!tweight.empty())
        {
            options.emplace_back(tweight, "");
        }
        const auto label  = "tweight" + std::to_string(run++);
        const auto output = trainfftest::runTrainFF(&fileManager(), label, "lj-pc.xml", "booze-inter", options);
        ASSERT_EQ(0, output.status);
        EXPECT_GT(output.finalChi2, 0);
        // The table of the parameters in the log file ends with the weight
        int nweights = 0;
        for (const auto &line : output.log)
        {
            for (const std::string param : { "c3 epsilon", "c3 sigma", "o3 epsilon", "o3 sigma", "ow epsilon", "ow sigma" })
            {
                if (line.rfind(param, 0) == 0 && line.find('%') != std::string::npos)
                {
                    const double weight   = std::stod(line.substr(line.find_last_of(' ')));
                    const double expected = ("-tweight" == tweight && param.rfind("ow", 0) == 0) ? std::sqrt(1.0/3) : 1.0;
                    EXPECT_NEAR(expected, weight, 1e-5) << line;
                    nweights += 1;
                }
            }
        }
        EXPECT_EQ(6, nweights);
        const auto dir      = std::filesystem::path(fileManager().getTemporaryFilePath(label + ".log")).parent_path() / "inds";
        const auto chi2Name = std::filesystem::path(fileManager().getTemporaryFilePath(label + "-chi2.xvg")).filename().string();
        std::ifstream in(dir / ("ind0-" + chi2Name));
        ASSERT_TRUE(in.good()) << chi2Name;
        std::string chain;
        int         nsteps = 0;
        for (std::string line; std::getline(in, line); )
        {
            if (!line.empty() && line[0] != '#' && line[0] != '@')
            {
                chain += line + "\n";
                nsteps++;
            }
        }
        // Six parameters in each of 40 iterations
        EXPECT_EQ(240, nsteps);
        chains.push_back(chain);
        std::filesystem::remove_all(dir);
    }
    EXPECT_EQ(chains[0], chains[1]);
    EXPECT_NE(chains[0], chains[2]);
}

//! \return the lines of the log file with the components of chi squared of the initial parameters
std::vector<std::string> initialComponents(const std::vector<std::string> &log)
{
    std::vector<std::string> lines;
    bool                     reading = false;
    for (const auto &line : log)
    {
        if (line.find("initial parameter vector chi2 components") != std::string::npos)
        {
            reading = true;
        }
        else if (reading)
        {
            if (line.find("weighted:") != std::string::npos)
            {
                lines.push_back(line);
            }
            else if (!line.empty() && line.find("Components of") == std::string::npos &&
                     line.find("A change of") == std::string::npos)
            {
                // The first line that is no part of the tables
                break;
            }
        }
    }
    return lines;
}

// Test: The order of the compounds in the selection file does not matter.
// With the lines in reverse order the components of chi squared of the
// initial parameters, for the training and the test set, are the same in
// the log file, and so are the Monte Carlo chain with the same random
// numbers and its result: the sums over the compounds differ in their
// rounding only.
TEST_F(TrainFFTest, SelectionOrder)
{
    struct Case
    {
        //! The force field
        std::string forceField;
        //! The molprop and selection file
        std::string molName;
        //! The options
        Options     options;
    };
    const std::vector<Case> cases = {
        { "lj-pc.xml", "booze-inter", combine(mcmcOptions(20), interOptions()) },
        { "halgren-PG.xml", "booze-mono", combine(mcmcOptions(3), intraOptions()) }
    };
    for (const auto &c : cases)
    {
        SCOPED_TRACE(c.molName);
        // The selection in reverse order
        std::vector<std::string> selection;
        {
            std::ifstream in(fileManager().getInputFilePath("molprop/" + c.molName + ".dat"));
            for (std::string line; std::getline(in, line); )
            {
                if (!line.empty())
                {
                    selection.push_back(line);
                }
            }
        }
        ASSERT_GE(selection.size(), 2u);
        std::reverse(selection.begin(), selection.end());
        const auto reversed = fileManager().getTemporaryFilePath(c.molName + "-reversed.dat");
        {
            std::ofstream out(reversed);
            for (const auto &line : selection)
            {
                out << line << "\n";
            }
        }
        const auto first  = trainfftest::runTrainFF(&fileManager(), c.molName + "-order", c.forceField, c.molName, c.options);
        const auto second = trainfftest::runTrainFF(&fileManager(), c.molName + "-reversed", c.forceField, c.molName, c.options,
                                                    "", reversed);
        ASSERT_EQ(0, first.status);
        ASSERT_EQ(0, second.status);
        EXPECT_GT(first.initialChi2, 0);
        EXPECT_EQ(first.initialChi2, second.initialChi2);
        const auto components = initialComponents(first.log);
        // At least a component and the total for the training and the test set
        EXPECT_GE(components.size(), 4u);
        EXPECT_EQ(components, initialComponents(second.log));
        EXPECT_GT(first.finalChi2, 0);
        EXPECT_NEAR(first.finalChi2, second.finalChi2, 1e-9*first.finalChi2);
    }
}

/*! \brief The components of chi squared of the initial parameters of a data set
 * \param[in] log     The lines of the log file
 * \param[in] dataset The name of the data set, Train or Test
 * \return for each component but the total its chi squared and its total weight
 */
static std::map<std::string, std::pair<double, double>> componentValues(const std::vector<std::string> &log,
                                                                        const std::string              &dataset)
{
    std::map<std::string, std::pair<double, double>> values;
    for (const auto &line : initialComponents(log))
    {
        std::istringstream iss(line);
        std::string        name, tw, fc, weighted, ims;
        double             chi2, total, force, product;
        if ((iss >> name >> chi2 >> tw >> total >> fc >> force >> weighted >> product >> ims) &&
            ims == dataset && name != "TOT")
        {
            values[name] = { chi2, total };
        }
    }
    return values;
}

// Test: The weight of a compound in the selection file, the optional third
// field of its line (issue 1569). The compound counts as if it were in its
// data set that many times: the chi squared and the total weight of each
// component are the sums over the compounds of their weight times their
// part, such that those of one training compound with weight three and
// those of the other one with weight three add up to four times the ones
// without weights. The same weight for all compounds changes no weighted
// chi squared. The weights are printed for each compound and are in the
// json output, a compound with weight zero is ignored, and a weight that is
// not a number or is negative is an error.
TEST_F(TrainFFTest, SelectionWeights)
{
    const std::vector<std::string> compounds = { "methanol#water", "methanol#methanol", "water#water" };
    const auto selection = [this, &compounds](const std::string &label, const std::vector<std::string> &weights)
    {
        auto          selFile = fileManager().getTemporaryFilePath(label + ".dat");
        std::ofstream sel(selFile);
        for (size_t i = 0; i < compounds.size(); i++)
        {
            sel << compounds[i] << (i < 2 ? "|Train" : "|Test") << (weights[i].empty() ? "" : "|" + weights[i]) << "\n";
        }
        return selFile;
    };
    // No Boltzmann weighting, such that the total weights are numbers of structures
    const auto options = setOption(combine(mcmcOptions(1), interOptions()), "-ener_boltz_temp", "0");
    const auto train   = [this, &selection, &options](const std::string &label, const std::vector<std::string> &weights)
    {
        return trainfftest::runTrainFF(&fileManager(), label, "lj-pc.xml", "booze-inter", options,
                                       "", selection(label, weights));
    };
    const auto plain  = train("weights-none", { "", "", "" });
    const auto same   = train("weights-same", { "2", "2", "2" });
    const auto first  = train("weights-first", { "3", "", "" });
    const auto second = train("weights-second", { "1.0", " 3e0 ", "0.25" });
    for (const auto *output : { &plain, &same, &first, &second })
    {
        ASSERT_EQ(0, output->status);
        ASSERT_GT(output->initialChi2, 0);
    }
    const std::string note("have a weight that is not one");
    EXPECT_FALSE(logContains(plain.log, note));
    EXPECT_TRUE(logContains(same.log, "2 Train and 1 Test compounds " + note));
    EXPECT_TRUE(logContains(first.log, "1 Train and 0 Test compounds " + note));
    EXPECT_TRUE(logContains(second.log, "1 Train and 1 Test compounds " + note));
    // The same weight for all: the log has six digits of the weighted chi
    // squared and three decimals of the components
    EXPECT_NEAR(plain.initialChi2, same.initialChi2, 1e-5*plain.initialChi2);
    // A weight for one of them changes chi squared
    EXPECT_GT(std::abs(plain.initialChi2 - first.initialChi2), 1e-3*plain.initialChi2);
    EXPECT_GT(std::abs(plain.initialChi2 - second.initialChi2), 1e-3*plain.initialChi2);
    for (const std::string dataset : { "Train", "Test" })
    {
        SCOPED_TRACE(dataset);
        const auto p = componentValues(plain.log, dataset);
        const auto t = componentValues(same.log, dataset);
        const auto a = componentValues(first.log, dataset);
        const auto b = componentValues(second.log, dataset);
        ASSERT_FALSE(p.empty());
        ASSERT_EQ(p.size(), t.size());
        ASSERT_EQ(p.size(), a.size());
        ASSERT_EQ(p.size(), b.size());
        for (const auto &c : p)
        {
            SCOPED_TRACE(c.first);
            const auto &pc = c.second;
            const auto &tc = t.at(c.first);
            const auto &ac = a.at(c.first);
            const auto &bc = b.at(c.first);
            EXPECT_GT(pc.second, 0);
            EXPECT_DOUBLE_EQ(2*pc.second, tc.second);
            EXPECT_NEAR(2*pc.first, tc.first, 0.002 + 1e-9*pc.first);
            if (dataset == "Train")
            {
                // Weight three for each of the two compounds in turn
                EXPECT_DOUBLE_EQ(4*pc.second, ac.second + bc.second);
                EXPECT_NEAR(4*pc.first, ac.first + bc.first, 0.004 + 1e-9*pc.first);
                EXPECT_NE(pc.second, ac.second);
                EXPECT_NE(pc.second, bc.second);
            }
            else
            {
                // The only compound of the test set
                EXPECT_DOUBLE_EQ(pc.second, ac.second);
                EXPECT_DOUBLE_EQ(0.25*pc.second, bc.second);
                EXPECT_NEAR(0.25*pc.first, bc.first, 0.001 + 1e-9*pc.first);
            }
        }
    }
    // The weights that are printed for each compound and in the json output
    const std::vector<std::vector<double>> expected = { { 1, 1, 1 }, { 2, 2, 2 }, { 3, 1, 1 }, { 1, 3, 0.25 } };
    const std::vector<const TrainOutput *> outputs  = { &plain, &same, &first, &second };
    for (size_t o = 0; o < outputs.size(); o++)
    {
        SCOPED_TRACE(gmx::formatString("run %zu", o));
        std::map<std::string, double> printed, json;
        for (const auto &line : outputs[o]->log)
        {
            const auto name   = line.find("Name: ");
            const auto weight = line.find(" Weight: ");
            if (line.rfind("Molecule ", 0) == 0 && name != std::string::npos && weight != std::string::npos)
            {
                const auto comma = line.find(',', name);
                printed[line.substr(name + 6, comma - name - 6)] = std::stod(line.substr(weight + 9));
            }
        }
        ASSERT_TRUE(outputs[o]->json.contains("train_ff"));
        const auto &tff = outputs[o]->json.at("train_ff");
        ASSERT_TRUE(tff.contains("molecules"));
        for (const auto &mol : tff.at("molecules"))
        {
            ASSERT_TRUE(mol.contains("name") && mol.contains("weight"));
            json[mol.at("name").get<std::string>()] = trainfftest::jsonNumber(mol.at("weight"));
        }
        for (size_t i = 0; i < compounds.size(); i++)
        {
            ASSERT_EQ(1U, printed.count(compounds[i])) << compounds[i];
            ASSERT_EQ(1U, json.count(compounds[i])) << compounds[i];
            EXPECT_EQ(expected[o][i], printed[compounds[i]]) << compounds[i];
            EXPECT_EQ(expected[o][i], json[compounds[i]]) << compounds[i];
        }
    }
    // A compound with weight zero is ignored, as one that is not in the selection
    const auto zero    = train("weights-zero", { "0", "", "" });
    const auto selFile = fileManager().getTemporaryFilePath("weights-without.dat");
    {
        std::ofstream sel(selFile);
        sel << compounds[1] << "|Train\n" << compounds[2] << "|Test\n";
    }
    const auto without = trainfftest::runTrainFF(&fileManager(), "weights-without", "lj-pc.xml", "booze-inter",
                                                 options, "", selFile);
    ASSERT_EQ(0, zero.status);
    ASSERT_EQ(0, without.status);
    EXPECT_TRUE(logContains(zero.log, "Found 1 Train and 1 Test compounds"));
    EXPECT_FALSE(logContains(zero.log, note));
    EXPECT_FALSE(logContains(zero.log, "Name: " + compounds[0] + ","));
    EXPECT_GT(zero.initialChi2, 0);
    EXPECT_EQ(without.initialChi2, zero.initialChi2);
    EXPECT_EQ(componentValues(without.log, "Train"), componentValues(zero.log, "Train"));
    // A compound with a weight that cannot be used is ignored as well, with a warning
    for (const std::string bad : { "-1", "two", "2x", "nan", "inf", " " })
    {
        SCOPED_TRACE("'" + bad + "'");
        const auto wrong = train("weights-bad", { bad, "", "" });
        ASSERT_EQ(0, wrong.status);
        EXPECT_TRUE(logContains(wrong.log, "Found 1 Train and 1 Test compounds"));
        EXPECT_TRUE(logContains(wrong.log, "Warning: 1 compounds are ignored since their weight is not a number that is zero or larger: " + compounds[0]));
        EXPECT_FALSE(logContains(wrong.log, "Name: " + compounds[0] + ","));
        EXPECT_EQ(without.initialChi2, wrong.initialChi2);
        EXPECT_EQ(componentValues(without.log, "Train"), componentValues(wrong.log, "Train"));
    }
    EXPECT_FALSE(logContains(zero.log, "ignored since their weight"));
}

//! \return the number of points and the legends of the sets in an xvg file
static std::pair<int, std::vector<std::string>> xvgSets(const std::string &fileName)
{
    std::pair<int, std::vector<std::string>> sets = { 0, {} };
    for (const auto &line : trainfftest::readLines(fileName))
    {
        auto legend = line.find("legend \"");
        if (legend != std::string::npos)
        {
            auto begin = legend + std::string("legend \"").size();
            sets.second.push_back(line.substr(begin, line.rfind('"') - begin));
        }
        else if (!line.empty() && line[0] != '@' && line[0] != '#' && line[0] != '&')
        {
            sets.first += 1;
        }
    }
    return sets;
}

// Test: The frequencies of the optimized methanol in the training set are
// compared with the reference, and the forces of both sets, without
// optimizing. The minimized structures are written in a directory that
// is made for optimizing.
TEST_F(TrainFFTest, FrequenciesAndForces)
{
    auto freq   = fileManager().getTemporaryFilePath("freq.xvg");
    auto force  = fileManager().getTemporaryFilePath("force.xvg");
    auto output = trainfftest::runTrainFF(&fileManager(), "freq", "lj-pc-trained.xml", "booze-mono",
                                          { { "-nooptimize", "" }, { "-calc_frequencies", "" },
                                            { "-fit", "kb" }, { "-fc_epot", "1" }, { "-fc_force", "1" },
                                            { "-freqcorr", freq }, { "-forcecorr", force } });
    ASSERT_EQ(0, output.status);
    // The 12 vibrations of methanol
    const auto freqSets = xvgSets(freq);
    EXPECT_EQ(12, freqSets.first);
    EXPECT_EQ(std::vector<std::string>({ "Train" }), freqSets.second);
    const auto forceSets = xvgSets(force);
    EXPECT_GT(forceSets.first, 0);
    EXPECT_EQ(std::vector<std::string>({ "Train", "Test" }), forceSets.second);
    // Each molecule has a frequency analysis
    const auto &molecules = output.json["train_ff"]["molecules"];
    EXPECT_EQ(2u, molecules.size());
    for (const auto &mol : molecules)
    {
        EXPECT_TRUE(mol.contains("FrequencyAnalysis")) << mol["name"];
    }
}

//! \return the points of each set in an xvg file with a correlation: reference and force field
static std::vector<std::vector<std::pair<double, double>>> xvgPoints(const std::string &fileName)
{
    std::vector<std::vector<std::pair<double, double>>> sets;
    std::vector<std::pair<double, double>>              current;
    for (const auto &line : trainfftest::readLines(fileName))
    {
        if (line.empty() || line[0] == '@' || line[0] == '#')
        {
            continue;
        }
        if (line[0] == '&')
        {
            sets.push_back(current);
            current.clear();
            continue;
        }
        std::istringstream iss(line);
        double             x, y;
        EXPECT_TRUE(static_cast<bool>(iss >> x >> y)) << line;
        current.emplace_back(x, y);
    }
    return sets;
}

// Test: The json output has the potential energy of each calculation of a
// compound, with the data file, such that a point in the file of -epotcorr
// can be traced to the structure it is of: the points of a data set in the
// file are those of its compounds in the json output.
TEST_F(TrainFFTest, PotentialEnergyPerCalculation)
{
    const auto epot   = fileManager().getTemporaryFilePath("epot.xvg");
    const auto output = trainfftest::runTrainFF(&fileManager(), "epotcalc", "lj-pc-trained.xml", "booze-mono",
                                                { { "-nooptimize", "" }, { "-fit", "kb" },
                                                  { "-fc_epot", "1" }, { "-epotcorr", epot } });
    ASSERT_EQ(0, output.status);
    const auto legends = xvgSets(epot).second;
    const auto sets    = xvgPoints(epot);
    ASSERT_EQ(std::vector<std::string>({ "Train", "Test" }), legends);
    ASSERT_EQ(legends.size(), sets.size());
    std::map<std::string, std::vector<std::pair<double, double>>> found;
    std::set<std::string>                                         keys;
    const auto &molecules = output.json["train_ff"]["molecules"];
    ASSERT_EQ(2u, molecules.size());
    for (const auto &mol : molecules)
    {
        const auto name = mol["name"].get<std::string>();
        ASSERT_TRUE(mol.contains("potential_energies")) << name;
        const auto &energies = mol["potential_energies"];
        EXPECT_GT(energies.size(), 1u) << name;
        for (const auto &calc : energies.items())
        {
            // The key has the data file, which the molprop file has for one calculation
            EXPECT_EQ(0u, calc.key().find("calculation-")) << calc.key();
            EXPECT_GT(calc.key().size(), std::string("calculation-").size());
            EXPECT_TRUE(keys.insert(name + " " + calc.key()).second) << calc.key();
            ASSERT_TRUE(calc.value().contains("EPOT")) << calc.key();
            const auto &pair = calc.value()["EPOT"];
            found[mol["dataset"].get<std::string>()].emplace_back(trainfftest::jsonNumber(pair["QM"]),
                                                                    trainfftest::jsonNumber(pair["ACT"]));
            for (const auto &what : { "program", "method", "basisset" })
            {
                ASSERT_TRUE(calc.value().contains(what)) << calc.key();
                EXPECT_FALSE(calc.value()[what].get<std::string>().empty()) << calc.key() << " " << what;
            }
        }
    }
    for (size_t s = 0; s < sets.size(); s++)
    {
        SCOPED_TRACE(legends[s]);
        // The calculations of a compound are read in the order of their keys
        auto mine = found[legends[s]];
        auto file = sets[s];
        std::sort(mine.begin(), mine.end());
        std::sort(file.begin(), file.end());
        ASSERT_EQ(file.size(), mine.size());
        ASSERT_GT(mine.size(), 1u);
        bool differ = false;
        for (size_t i = 0; i < mine.size(); i++)
        {
            // The file has six digits
            EXPECT_NEAR(file[i].first, mine[i].first, 1e-5*std::abs(mine[i].first) + 1e-5) << i;
            EXPECT_NEAR(file[i].second, mine[i].second, 1e-5*std::abs(mine[i].second) + 1e-5) << i;
            differ = differ || std::abs(mine[i].first - mine[0].first) > 1e-3;
        }
        // The structures have different energies, so that each is told from the others
        EXPECT_TRUE(differ);
    }

}

// Test: The json output tells for each compound with an electrostatic
// potential where its points are in the file of -espcorr: the first point
// and the number of points of each calculation in the series of its data
// set, with the root mean square deviation over these points.
TEST_F(TrainFFTest, EspPointsPerCompound)
{
    // Two compounds for training and two for testing, not in the order of the molprop file
    const auto selection = fileManager().getTemporaryFilePath("esp-selection.dat");
    {
        std::ofstream out(selection);
        out << "methanol|Train\n1-butanol|Test\nethanol|Train\n1-propanol|Test\n";
    }
    const auto esp    = fileManager().getTemporaryFilePath("esp.xvg");
    const auto output = trainfftest::runTrainFF(&fileManager(), "esppoints", "ACS-g1.xml", "testAlcohol",
                                                { { "-nooptimize", "" }, { "-fit", "kb" },
                                                  { "-fc_esp", "1" }, { "-espcorr", esp } },
                                                "", selection);
    ASSERT_EQ(0, output.status);
    const auto legends = xvgSets(esp).second;
    const auto sets    = xvgPoints(esp);
    ASSERT_EQ(std::vector<std::string>({ "Train", "Test" }), legends);
    ASSERT_EQ(legends.size(), sets.size());
    std::map<std::string, int> next, ncompound;
    const auto &molecules = output.json["train_ff"]["molecules"];
    ASSERT_EQ(4u, molecules.size());
    for (const auto &mol : molecules)
    {
        const auto name    = mol["name"].get<std::string>();
        const auto dataset = mol["dataset"].get<std::string>();
        SCOPED_TRACE(name);
        // Only this compound has an energy in the molprop file
        EXPECT_EQ(name == "1-butanol", mol.contains("potential_energies"));
        ASSERT_TRUE(mol.contains("esp"));
        ASSERT_TRUE(mol["esp"].is_array());
        ASSERT_EQ(1u, mol["esp"].size());
        const auto &calc = mol["esp"][0];
        EXPECT_NE(std::string::npos, calc["datafile"].get<std::string>().find(".log"));
        EXPECT_EQ("B3LYP", calc["method"].get<std::string>());
        EXPECT_EQ("aug-cc-pVTZ", calc["basisset"].get<std::string>());
        EXPECT_EQ("ACM", calc["qtype"].get<std::string>());
        const auto set = std::find(legends.begin(), legends.end(), dataset) - legends.begin();
        ASSERT_LT(static_cast<size_t>(set), sets.size());
        const int  first  = calc["first"].get<int>();
        const int  points = calc["points"].get<int>();
        // The compounds of a data set follow each other without gaps
        EXPECT_EQ(next[dataset], first);
        EXPECT_GT(points, 500);
        ASSERT_LE(static_cast<size_t>(first + points), sets[set].size());
        next[dataset]       = first + points;
        ncompound[dataset] += 1;
        // The deviation of this compound is that of its points in the file
        double sum2 = 0;
        for (int i = first; i < first + points; i++)
        {
            const double diff = sets[set][i].second - sets[set][i].first;
            sum2 += diff*diff;
        }
        const double rmsd = trainfftest::jsonNumber(calc["rmsd"]["value"]);
        EXPECT_EQ("kJ/mol e", calc["rmsd"]["unit"].get<std::string>());
        EXPECT_GT(rmsd, 1);
        EXPECT_NEAR(std::sqrt(sum2/points), rmsd, 1e-3*rmsd);
    }
    for (size_t s = 0; s < sets.size(); s++)
    {
        EXPECT_EQ(2, ncompound[legends[s]]) << legends[s];
        EXPECT_EQ(sets[s].size(), static_cast<size_t>(next[legends[s]])) << legends[s];
    }
    // The compounds differ in size, so that a wrong order would show
    EXPECT_NE(sets[0].size(), sets[1].size());
}

// Test: Without optimizing, structures that change much in the minimization
// are written as well. With the crude starting force field methanol falls
// apart.
TEST_F(TrainFFTest, MinimizedStructures)
{
    const auto output = trainfftest::runTrainFF(&fileManager(), "minimized", "halgren-PG.xml", "booze-mono",
                                                { { "-nooptimize", "" }, { "-calc_frequencies", "" },
                                                  { "-fit", "De" }, { "-fc_epot", "1" } });
    ASSERT_EQ(0, output.status);
    // The structures are written in the working directory of train_ff
    const auto dir = std::filesystem::path(fileManager().getTemporaryFilePath("minimized.log")).parent_path() / "inds";
    const auto pdb = dir / "methanol-original-minimized.pdb";
    EXPECT_TRUE(std::filesystem::exists(pdb)) << pdb;
    std::filesystem::remove_all(dir);
}

// Test: Compounds with parameters that have too little training data are
// removed. Without methanol#water the water parameters have no data in the
// training set, after which the support for methanol#methanol is checked
// again.
TEST_F(TrainFFTest, MinimumData)
{
    auto output = trainfftest::runTrainFF(&fileManager(), "mindata", "lj-pc.xml", "booze-inter",
                                          combine(combine(mcmcOptions(1), interOptions()),
                                                  { { "-mindata", "2" } }));
    ASSERT_EQ(0, output.status);
    const auto hasLine = [&output](const std::string &text)
    {
        return std::any_of(output.log.begin(), output.log.end(),
                           [&text](const std::string &line) { return line.find(text) != std::string::npos; });
    };
    EXPECT_TRUE(hasLine("Found 2 molecules without sufficient support"));
    EXPECT_TRUE(hasLine("There are 1 molecules left to optimize"));
}

// Test: The genetic algorithms hand the individuals to middlemen, so on a
// single process train_ff stops with an error, rather than crashing later
TEST_F(TrainFFTest, GeneticAlgorithmNeedsTwoProcesses)
{
    for (const char *optimizer : { "GA", "HYBRID" })
    {
        SCOPED_TRACE(optimizer);
        EXPECT_THROW(trainfftest::runTrainFF(&fileManager(), std::string("oneproc") + optimizer, "lj-pc.xml", "booze-inter",
                                             setOption(setOption(combine(mcmcOptions(1), interOptions()),
                                                                 "-optimizer", optimizer), "-pop_size", "4")),
                     gmx::InvalidInputError);
    }
}

// Test: Without support for any compound the training set is empty
TEST_F(TrainFFTest, MinimumDataTooLarge)
{
    EXPECT_THROW(trainfftest::runTrainFF(&fileManager(), "mindata", "lj-pc.xml", "booze-inter",
                                         combine(combine(mcmcOptions(1), interOptions()),
                                                 { { "-mindata", "3" } })),
                 gmx::InvalidInputError);
}

//! A table of charge statistics in the log: for each atom type the number of atoms and their average charge
using ChargeTable = std::map<std::string, std::pair<int, double>>;

/*! \brief Read a table of charge statistics from the log
 * \param[in] log   The log file
 * \param[in] title The title of the table
 * \return the table, empty if it is not in the log
 */
static ChargeTable chargeTable(const std::vector<std::string> &log, const std::string &title)
{
    ChargeTable table;
    const auto  header = "*** " + title + " per atomtype ***";
    for (size_t i = 0; i < log.size(); i++)
    {
        if (log[i] != header)
        {
            continue;
        }
        // Two lines of header, then one line for each atom type
        for (size_t j = i + 3; j < log.size(); j++)
        {
            std::istringstream iss(log[j]);
            std::string        atype;
            int                n;
            double             qmin, qaver;
            if (!(iss >> atype >> n >> qmin >> qaver))
            {
                break;
            }
            table[atype] = { n, qaver };
        }
    }
    return table;
}

/*! \brief The sum of the charges in a table of charge statistics
 * \param[in]  table The table
 * \param[out] natom The number of atoms
 * \return the sum of the charges of these atoms
 */
static double chargeSum(const ChargeTable &table, int *natom)
{
    double sum = 0;
    *natom     = 0;
    for (const auto &t : table)
    {
        sum    += t.second.first*t.second.second;
        *natom += t.second.first;
    }
    return sum;
}

/*! \brief Write a force field with another treatment of the fixed charges
 * \param[in] fileManager To find the input and to make the output file
 * \param[in] ffName      The force field
 * \param[in] fc          The treatment
 * \return the name of the file
 */
static std::string forceFieldWithFixedCharges(gmx::test::TestFileManager *fileManager,
                                              const std::string          &ffName,
                                              FixedCharges                fc)
{
    ForceField pd;
    readForceField(fileManager->getInputFilePath("forcefields/" + ffName), &pd);
    pd.findForces(InteractionType::ELECTRONEGATIVITYEQUALIZATION)->addOption(fixedChargesOption, fixedChargesName(fc));
    const auto ffFile = fileManager->getTemporaryFilePath(fixedChargesName(fc) + "-" + ffName);
    writeForceField(ffFile, &pd, false);
    return ffFile;
}

// Test: When the fixed charges are assigned to the atoms (issue #1768) and
// there are virtual sites, the log has a second table of charge statistics
// with the net charges of the atoms. Those add up to the charge of the
// compounds, which are neutral, where the charges of the atoms alone do
// not, since the virtual site of this hydrogen fluoride has a charge.
// Without the option there is no second table.
TEST_F(TrainFFTest, NetChargeStatisticsVirtualSites)
{
    const Options options = { { "-nooptimize", "" }, { "-fit", "sigma epsilon" }, { "-fc_allelec", "1" } };
    for (const auto fc : { FixedCharges::Atom, FixedCharges::Uniform })
    {
        SCOPED_TRACE(fixedChargesName(fc));
        const auto ffFile = forceFieldWithFixedCharges(&fileManager(), "HF-LJ14-7.xml", fc);
        const auto output = trainfftest::runTrainFF(&fileManager(), "net-" + fixedChargesName(fc), "", "hf-hf",
                                                    options, "", "", ffFile);
        ASSERT_EQ(0, output.status);
        const auto plain = chargeTable(output.log, "Charge statistics");
        const auto net   = chargeTable(output.log, "Net charge statistics");
        ASSERT_EQ(2u, plain.size());
        if (FixedCharges::Uniform == fc)
        {
            EXPECT_TRUE(net.empty());
            continue;
        }
        ASSERT_EQ(plain.size(), net.size());
        int          nplain, nnet;
        const double qplain = chargeSum(plain, &nplain);
        const double qnet   = chargeSum(net, &nnet);
        EXPECT_EQ(nplain, nnet);
        ASSERT_GT(nnet, 0);
        // Three decimals in the log
        EXPECT_NEAR(0, qnet/nnet, 0.001);
        EXPECT_GT(std::abs(qplain/nplain), 0.01);
        EXPECT_TRUE(logContains(output.log, "as in the charge generation (fixedcharges = atom)"));
    }
}

// Test: As NetChargeStatisticsVirtualSites for a force field with shells
// and without virtual sites. The first table has the charge of each atom
// with that of its shell, as the second one, so here the two are the same.
TEST_F(TrainFFTest, NetChargeStatisticsShells)
{
    const Options options = { { "-nooptimize", "" }, { "-fit", "sigma epsilon" }, { "-fc_allelec", "1" } };
    const auto ffFile = forceFieldWithFixedCharges(&fileManager(), "ACS-pol.xml", FixedCharges::Atom);
    const auto output = trainfftest::runTrainFF(&fileManager(), "net-shells", "", "booze-inter",
                                                options, "", "", ffFile);
    ASSERT_EQ(0, output.status);
    const auto plain = chargeTable(output.log, "Charge statistics");
    const auto net   = chargeTable(output.log, "Net charge statistics");
    ASSERT_FALSE(net.empty());
    ASSERT_EQ(plain.size(), net.size());
    for (const auto &t : net)
    {
        SCOPED_TRACE(t.first);
        const auto p = plain.find(t.first);
        ASSERT_TRUE(plain.end() != p);
        EXPECT_EQ(p->second.first, t.second.first);
        EXPECT_NEAR(p->second.second, t.second.second, 0.0011);
    }
    int          nnet;
    const double qnet = chargeSum(net, &nnet);
    ASSERT_GT(nnet, 0);
    EXPECT_NEAR(0, qnet/nnet, 0.001);
}

// Test: For a diatomic compound the reference energy minus the
// electrostatic energy is written as a function of the distance, one
// point for each structure
TEST_F(TrainFFTest, Diatomics)
{
    const auto output = trainfftest::runTrainFF(&fileManager(), "diatomics", "4S-lj14-7-pg-hvdw.xml", "hf-hf",
                                                { { "-nooptimize", "" }, { "-diatomics", "" },
                                            { "-fit", "sigma epsilon" }, { "-fc_epot", "1" } });
    ASSERT_EQ(0, output.status);
    // The file is named after the compound, in the working directory
    const auto fileName = (std::filesystem::path(fileManager().getTemporaryFilePath("x")).parent_path() /
                           "hydrogen-fluoride.xvg").string();
    const auto lines    = trainfftest::readLines(fileName);
    int  npoints  = 0;
    for (const auto &line : lines)
    {
        if (line.empty() || line[0] == '#' || line[0] == '@')
        {
            continue;
        }
        std::istringstream iss(line);
        double             r, e;
        ASSERT_TRUE(static_cast<bool>(iss >> r >> e)) << line;
        // The bond lengths of the structures, in nm
        EXPECT_GT(r, 0.07);
        EXPECT_LT(r, 0.11);
        EXPECT_TRUE(std::isfinite(e));
        npoints += 1;
    }
    EXPECT_EQ(10, npoints);
    std::filesystem::remove(fileName);
}

// Test: The electrostatic potential, multipoles and polarizabilities of
// molecules with ESP data are analysed, the molecules with the energies
// written to a molprop file, and the structures of all energies dumped
// even though their data files include a directory
TEST_F(TrainFFTest, ChargesEspPolarizability)
{
    const auto selFile = fileManager().getTemporaryFilePath("acm.dat");
    {
        std::ofstream sel(selFile);
        sel << "1-butanol|Train\nacetone|Train\nwater|Test\n";
    }
    std::map<std::string, std::string> files = {
        { "-alphacorr", "alpha.xvg" }, { "-isopol", "isopol.xvg" }, { "-anisopol", "anisopol.xvg" },
        { "-espcorr", "esp.xvg" }, { "-qhisto", "qhisto.xvg" }, { "-mpout", "mpout.xml" }
    };
    Options options = {
        { "-nooptimize", "" }, { "-fit", "chi eta" }, { "-fc_esp", "1" }, { "-fc_polar", "1" },
        { "-fc_mu", "1" }, { "-fc_epot", "1" }, { "-dump_outliers", "0" }
    };
    for (auto &f : files)
    {
        f.second = fileManager().getTemporaryFilePath(f.second);
        options.emplace_back(f);
    }
    const auto output = trainfftest::runTrainFF(&fileManager(), "acm", "ACS-pg1.xml", "acm", options,
                                                fileManager().getInputFilePath("molprop/molprop.xml"),
                                                selFile);
    ASSERT_EQ(0, output.status);
    for (const auto &f : files)
    {
        ASSERT_TRUE(std::filesystem::exists(f.second)) << f.first;
        EXPECT_GT(std::filesystem::file_size(f.second), 0u) << f.first;
    }
    int nesp = 0, nalpha = 0;
    for (const auto &line : output.log)
    {
        nesp   += line.find("ESP rms:") == 0;
        nalpha += line.find("Isotropic polarizability:") == 0;
    }
    // One potential for each compound, the polarizability for each of the
    // two levels of theory for butanol and water, one for acetone
    EXPECT_EQ(3, nesp);
    EXPECT_EQ(5, nalpha);
    auto mpout = trainfftest::readLines(files["-mpout"]);
    EXPECT_EQ(3, std::count_if(mpout.begin(), mpout.end(),
                               [](const std::string &l) { return l.find("<molecule ") != std::string::npos; }));
    // One structure for each energy, with the atoms
    const auto dir    = std::filesystem::path(files["-mpout"]).parent_path();
    int  nxyz   = 0;
    for (const auto &entry : std::filesystem::directory_iterator(dir))
    {
        const auto name = entry.path().filename().string();
        if (entry.path().extension() == ".xyz" && name.find("-EPOT-") != std::string::npos)
        {
            auto xyz = trainfftest::readLines(entry.path().string());
            ASSERT_FALSE(xyz.empty());
            EXPECT_EQ(xyz.size(), 2 + std::stoul(xyz[0])) << name;
            std::filesystem::remove(entry.path());
            nxyz += 1;
        }
    }
    EXPECT_EQ(5, nxyz);
}

// Test: Without a sensitivity analysis there is no file and no summary
TEST_F(TrainFFTest, SensitivityNo)
{
    auto output = trainfftest::runTrainFF(&fileManager(), "sensno", analysedForceField,
                                          analysedCompounds, analyseOnly("No"));
    ASSERT_EQ(0, output.status);
    EXPECT_TRUE(output.sensitivity.is_null());
    EXPECT_FALSE(logContains(output.log, "Sensitivity analysis ("));
    EXPECT_FALSE(logContains(output.log, "Details of the sensitivity analysis"));
    EXPECT_FALSE(output.json["train_ff"].contains("sensitivity"));
}

// Test: The one-dimensional analysis is written to its own file, the
// log file and train_ff.json get a summary
TEST_F(TrainFFTest, Sensitivity1DJson)
{
    auto output = trainfftest::runTrainFF(&fileManager(), "sens1d", analysedForceField,
                                          analysedCompounds, analyseOnly("1D"));
    ASSERT_EQ(0, output.status);
    ASSERT_TRUE(output.sensitivity.contains("sensitivity"));
    const auto &sens = output.sensitivity["sensitivity"];
    EXPECT_EQ("1D", sens["mode"].get<std::string>());
    EXPECT_EQ("Train", sens["dataset"].get<std::string>());
    auto np = sens["n_parameters"].get<size_t>();
    EXPECT_GT(np, 0u);
    EXPECT_EQ(2*np, sens["n_evaluations"].get<size_t>());
    EXPECT_FALSE(sens.contains("pairs"));
    ASSERT_EQ(np, sens["parameters"].size());
    size_t nconv = 0;
    for (const auto &p : sens["parameters"])
    {
        const auto name = p["name"].get<std::string>();
        EXPECT_EQ(3u, p["points"].size()) << name;
        EXPECT_GE(p["p_orig"].get<double>(), p["lower"].get<double>()) << name;
        EXPECT_LE(p["p_orig"].get<double>(), p["upper"].get<double>()) << name;
        EXPECT_GT(p["chi2_orig"].get<double>(), 0) << name;
        // The force field is trained, all parameters change the chi2
        EXPECT_NE(0, p.value("a", 0.0)) << name;
        if (p["converged"].get<bool>())
        {
            nconv += 1;
        }
    }
    EXPECT_EQ(nconv, sens["n_parameters_converged"].get<size_t>());
    EXPECT_EQ(nconv == np, sens["minimum"].get<bool>());
    // The log file has the summary, not the parabola of each parameter
    EXPECT_TRUE(logContains(output.log, "Sensitivity analysis (1D) of " + std::to_string(np) + " parameters"));
    EXPECT_TRUE(logContains(output.log, "Converged: " + std::to_string(nconv) + "/" + std::to_string(np)));
    EXPECT_FALSE(logContains(output.log, "Fit to parabola"));
    // The summary in train_ff.json
    const auto &summary = output.json["train_ff"]["sensitivity"];
    EXPECT_EQ("1D", summary["mode"].get<std::string>());
    EXPECT_NE(std::string::npos, summary["file"].get<std::string>().find("sens1d-sensitivity.json"));
    EXPECT_EQ(np, trainfftest::jsonNumber(summary["n_parameters"]));
    EXPECT_EQ(nconv, trainfftest::jsonNumber(summary["n_parameters_converged"]));
    EXPECT_EQ(nconv == np ? "yes" : "no", summary["minimum"].get<std::string>());
}

// Test: The two-dimensional analysis has every pair of parameters, the log
// file and train_ff.json the numbers of pairs. The reference data are the
// same as those of TrainFFMpiTest.Sensitivity2DMiddlemen.
TEST_F(TrainFFTest, Sensitivity2DJson)
{
    auto output = trainfftest::runTrainFF(&fileManager(), "sens2d", analysedForceField,
                                          analysedCompounds, analyseOnly("2D"));
    ASSERT_EQ(0, output.status);
    gmx::test::TestReferenceChecker checker(rootChecker());
    trainfftest::checkSensitivity2D(&checker, output);
    const auto &sens   = output.sensitivity["sensitivity"];
    auto        np     = sens["n_parameters"].get<size_t>();
    auto        npairs = sens["n_pairs"].get<size_t>();
    EXPECT_TRUE(logContains(output.log, "Sensitivity analysis (2D) of " + std::to_string(np) +
                            " parameters and " + std::to_string(npairs) + " pairs"));
    EXPECT_TRUE(logContains(output.log, "The Hessian of all parameters is"));
    const auto &summary = output.json["train_ff"]["sensitivity"];
    EXPECT_EQ("2D", summary["mode"].get<std::string>());
    EXPECT_EQ(npairs, trainfftest::jsonNumber(summary["n_pairs"]));
    EXPECT_EQ(sens["n_pairs_converged"].get<size_t>(), trainfftest::jsonNumber(summary["n_pairs_converged"]));
}

// Test: In the force field of hydrogen fluoride that training starts from,
// the Lennard-Jones parameters are zero and the virtual sites have no
// charge, such that the chi2 does not depend on them. The analysis reports
// them as flat, their pairs as degenerate, and says so in the log file.
TEST_F(TrainFFTest, SensitivityFlatParameters)
{
    auto options = setOption(combine(mcmcOptions(1), hfOptions()), "-sensitivity", "2D");
    options.emplace_back("-nooptimize", "");
    options.emplace_back("-norandom_init", "");
    auto output = trainfftest::runTrainFF(&fileManager(), "sensflat", "4S-lj14-7-pg-hvdw.xml",
                                          "hf-hf", options);
    ASSERT_EQ(0, output.status);
    ASSERT_TRUE(output.sensitivity.contains("sensitivity"));
    const auto &sens = output.sensitivity["sensitivity"];
    const std::set<std::string> expected = {
        "f delta", "f epsilon", "f gamma", "f sigma",
        "hf delta", "hf epsilon", "hf gamma", "hf sigma",
        "f_b~hf_b!v2f1 vs2a", "f_b~hf_b!v2f2 vs2a"
    };
    std::set<std::string> flat;
    for (const auto &p : sens["parameters"])
    {
        if (p["flat"].get<bool>())
        {
            flat.insert(p["name"].get<std::string>());
            EXPECT_FALSE(p["converged"].get<bool>()) << p["name"].get<std::string>();
        }
    }
    EXPECT_EQ(expected, flat);
    auto np = sens["n_parameters"].get<size_t>();
    EXPECT_EQ(expected.size(), sens["n_parameters_flat"].get<size_t>());
    EXPECT_FALSE(sens["minimum"].get<bool>());
    // Every pair with a flat parameter is degenerate
    for (const auto &pair : sens["pairs"])
    {
        if (flat.count(pair["names"][0].get<std::string>()) > 0 ||
            flat.count(pair["names"][1].get<std::string>()) > 0)
        {
            EXPECT_EQ("degenerate", pair["shape"].get<std::string>()) << pair["names"].dump();
            EXPECT_FALSE(pair["converged"].get<bool>()) << pair["names"].dump();
        }
    }
    EXPECT_TRUE(logContains(output.log, std::to_string(expected.size()) + " of the " + std::to_string(np) +
                            " parameters do not change the chi2 (flat)"));
    EXPECT_TRUE(logContains(output.log, "Their pairs are degenerate."));
    EXPECT_EQ(expected.size(), trainfftest::jsonNumber(output.json["train_ff"]["sensitivity"]["n_parameters_flat"]));
}

//! \return the lines of a log file with the interaction energy per molecule
static std::vector<std::string> interactionLines(const std::vector<std::string> &log)
{
    std::vector<std::string> lines;
    for (const auto &line : log)
    {
        if (line.find("INTERACTION RMSD") != std::string::npos)
        {
            lines.push_back(line);
        }
    }
    return lines;
}

// Test: After a training on the GPU, the energies of each molecule in the
// log are those of the trained force field, as a new evaluation of it on the
// GPU gives. The output is computed by the processor after the final
// evaluation of all molecules, which therefore makes the charges itself,
// see CalcDev::ComputeAll.
TEST_F(TrainFFTest, FinalOutputGpu)
{
    if (!gmx::test::gpuTestRuns(gpu::useGpu() && !GMX_DOUBLE, "no GPU or double precision"))
    {
        return;
    }
    const std::string fit = "zeta charge alpha eta chi sigma epsilon gamma";
    const Options common  = {
        { "-v", "3" },
        { "-fc_inter", "1" },
        { "-fc_bound", "10000" },
        { "-noshell_keep", "" },
        { "-fit", fit }
    };
    const auto training = combine(common, {
        { "-seed", "219463979" },
        { "-optimizer", "MCMC" },
        { "-pop_size", "1" },
        { "-max_iter", "3" },
        { "-temp", "0.025" },
        { "-random_init", "" }
    });
    const auto trained = trainfftest::runTrainFF(&fileManager(), "final", "alc-pol-wbh.xml",
                                                 "booze-inter", training);
    ASSERT_EQ(0, trained.status);
    EXPECT_TRUE(logContains(trained.log, "GPU resident relaxation"));
    // The force field is only written if the training found a better one
    ASSERT_NE(std::string::npos, trained.forceField.find("</alexandria_chemistry>"));
    const auto again = combine(common, {
        { "-nooptimize", "" },
        { "-norandom_init", "" }
    });
    const auto evaluated = trainfftest::runTrainFF(&fileManager(), "final-again", "", "booze-inter", again,
                                                   "", "", fileManager().getTemporaryFilePath("final-ff.xml"));
    ASSERT_EQ(0, evaluated.status);
    const auto before = interactionLines(trained.log);
    EXPECT_EQ(3u, before.size());
    EXPECT_EQ(before, interactionLines(evaluated.log));
}

// Test: With -qcompound the GPU generates the charges of the compounds from
// their structures for each set of parameters, see
// FragmentHandler::chargeStructure. The structure of water is a stretched
// monomer, whose charges differ much from those of the water molecules in
// the dimer (chi2 8774 instead of 1115), such that the chi2 of the training,
// computed with the charges of the GPU, is that of the processor only if
// the GPU uses the structure of the compound.
TEST_F(TrainFFTest, CompoundChargesGpu)
{
    if (!gmx::test::gpuTestRuns(gpu::useGpu() && !GMX_DOUBLE, "no GPU or double precision"))
    {
        return;
    }
    const auto selFile = fileManager().getTemporaryFilePath("water-dimer.dat");
    {
        std::ofstream sel(selFile);
        sel << "water#water|Train\n";
    }
    const Options common = {
        { "-v", "3" },
        { "-fc_inter", "1" },
        { "-noshell_keep", "" },
        { "-qcompound", "" },
        { "-charges", fileManager().getInputFilePath("molprop/water-stretched.xml") },
        { "-sensitivity", "1D" },
        { "-fit", "chi eta" }
    };
    const auto training = combine(common, {
        { "-seed", "219463979" },
        { "-optimizer", "MCMC" },
        { "-pop_size", "1" },
        { "-max_iter", "3" },
        { "-temp", "0.025" },
        { "-random_init", "" }
    });
    const auto trained = trainfftest::runTrainFF(&fileManager(), "compound", "water_hyperpol2.xml",
                                                 "booze-inter", training, "", selFile);
    ASSERT_EQ(0, trained.status);
    EXPECT_TRUE(logContains(trained.log, "GPU resident relaxation"));
    EXPECT_TRUE(logContains(trained.log, "The charges of compound water are those of the monomer in the charge file"));
    ASSERT_NE(std::string::npos, trained.forceField.find("</alexandria_chemistry>"));
    const auto again = combine(common, {
        { "-nooptimize", "" },
        { "-norandom_init", "" },
        { "-nogpu", "" }
    });
    const auto evaluated = trainfftest::runTrainFF(&fileManager(), "compound-again", "", "booze-inter", again,
                                                   "", selFile, fileManager().getTemporaryFilePath("compound-ff.xml"));
    ASSERT_EQ(0, evaluated.status);
    // The chi2 of the trained parameters, on the GPU after the training,
    // and on the processor, in single precision
    ASSERT_TRUE(trained.sensitivity.contains("sensitivity"));
    ASSERT_TRUE(evaluated.sensitivity.contains("sensitivity"));
    const double onGpu       = trained.sensitivity["sensitivity"]["chi2_0"].get<double>();
    const double onProcessor = evaluated.sensitivity["sensitivity"]["chi2_0"].get<double>();
    ASSERT_GT(onGpu, 0);
    EXPECT_NEAR(onGpu, onProcessor, 1e-4*onGpu);
}

} // namespace

} // namespace alexandria
