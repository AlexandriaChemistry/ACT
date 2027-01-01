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
/*! \internal \file
 * \brief
 * Tests of the alexandria minimize tool, in particular of the JSON output
 * that the Python interface and the graphical user interface read.
 *
 * \author David van der Spoel <david.vanderspoel@icm.uu.se>
 */
#include "actpre.h"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <gtest/gtest.h>
#include <map>
#include <nlohmann/json.hpp>
#include <regex>
#include <set>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include "act/alexandria/alex_modules.h"
#include "act/basics/msg_handler.h"
#include "act/forcefield/forcefield.h"
#include "act/forcefield/forcefield_xml.h"
#include "act/forces/forcecomputer.h"
#include "act/properties/minimize.h"
#include "act/testutils/output_checks.h"
#include "act/topology/actmol.h"
#include "gromacs/utility/exceptions.h"
#include "gromacs/utility/real.h"
#include "testutils/cmdlinetest.h"
#include "testutils/refdata.h"
#include "testutils/testfilemanager.h"

namespace alexandria
{

namespace
{

//! Change the working directory for the lifetime of the object
class ScopedDirectory
{
public:
    /*! \brief Change to a directory
     * \param[in] dir The directory to go to
     */
    explicit ScopedDirectory(const std::string &dir)
        : old_(std::filesystem::current_path())
    {
        std::filesystem::current_path(dir);
    }
    //! Go back to the original directory
    ~ScopedDirectory()
    {
        std::filesystem::current_path(old_);
    }
private:
    //! The original directory
    std::filesystem::path old_;
};

class MinimizeTest : public gmx::test::CommandLineTestBase
{
protected:
    //! \return path to an input file in src/act/testdata
    std::string alexandriaFile(const std::string &name)
    {
        return fileManager().getInputFilePath(name);
    }

    /*! \brief Run the minimize tool in the temporary directory of the tests
     * \param[in]  molFile  Molecule file in src/act/testdata/molecules, may be empty
     * \param[in]  ffFile   Force field file in src/act/testdata/forcefields
     * \param[in]  label    Unique label for the output files
     * \param[in]  extra    Extra command line options
     * \param[in]  jsonFile Name for the JSON file. If empty, the option
     *                      -json is not given.
     * \return The exit status of the tool
     */
    int runMinimize(const std::string              &molFile,
                    const std::string              &ffFile,
                    const std::string              &label,
                    const std::vector<std::string> &extra,
                    const std::string              &jsonFile)
    {
        gmx::test::CommandLine cmd;
        cmd.append("minimize");
        cmd.addOption("-ff", alexandriaFile("forcefields/" + ffFile));
        // No file for a molecule that is given in another way
        if (!molFile.empty())
        {
            cmd.addOption("-f", alexandriaFile("molecules/" + molFile));
        }
        cmd.addOption("-c", fileManager().getTemporaryFilePath(label + "-confout.pdb"));
        cmd.addOption("-g", fileManager().getTemporaryFilePath(label + ".log"));
        if (!jsonFile.empty())
        {
            cmd.addOption("-json", jsonFile);
        }
        for(const auto &e : extra)
        {
            cmd.append(e);
        }
        const ScopedDirectory cwd(fileManager().getOutputTempDirectory());
        return minimize(cmd.argc(), cmd.argv());
    }

    /*! \brief Run the minimize tool and read its JSON output
     * \param[in]  molFile Molecule file in src/act/testdata/molecules
     * \param[in]  ffFile  Force field file in src/act/testdata/forcefields
     * \param[in]  label   Unique label for the output files
     * \param[out] json    The content below the key minimize
     */
    void minimizeToJson(const std::string &molFile,
                        const std::string &ffFile,
                        const std::string &label,
                        nlohmann::json    *json)
    {
        const auto jsonFile = fileManager().getTemporaryFilePath(label + ".json");
        ASSERT_EQ(0, runMinimize(molFile, ffFile, label, {}, jsonFile));
        std::ifstream in(jsonFile);
        ASSERT_TRUE(in.good()) << "Cannot open " << jsonFile;
        const auto tree = nlohmann::json::parse(in, nullptr, false);
        ASSERT_TRUE(tree.is_object()) << jsonFile << " is not valid JSON";
        ASSERT_TRUE(tree.contains("minimize"));
        *json = tree["minimize"];
    }

    /*! \brief Run the minimize tool and compare what it finds and writes with the reference data
     *
     * These tests fix the results of the tool with the given options, such
     * that a change in how the options reach the minimization shows.
     * \param[in] molFile Molecule file in src/act/testdata/molecules
     * \param[in] ffFile  Force field file in src/act/testdata/forcefields
     * \param[in] label   Unique label for the output files
     * \param[in] extra   Extra command line options
     * \param[in] exitStatus What the tool returns, 1 if the minimization does not converge
     */
    void checkMinimization(const std::string              &molFile,
                           const std::string              &ffFile,
                           const std::string              &label,
                           const std::vector<std::string> &extra,
                           int                             exitStatus = 0)
    {
        const auto jsonFile = fileManager().getTemporaryFilePath(label + ".json");
        ASSERT_EQ(exitStatus, runMinimize(molFile, ffFile, label, extra, jsonFile));
        const auto tree = readJsonOutput(jsonFile);
        ASSERT_TRUE(tree.is_object() && tree.contains("minimize")) << jsonFile;
        const auto &min = tree["minimize"];
        gmx::test::TestReferenceChecker checker(this->rootChecker());
        checkJson(&checker, min["status"], "status");
        checkJson(&checker, min["converged"], "converged");
        // The structures in single precision differ by about 1e-5 nm
        checker.setDefaultTolerance(buildTolerance(2e-4, 2e-6, 1e-4));
        checkJson(&checker, min["rmsd"], "rmsd");
        // The energies are written with four decimals. In single precision
        // they differ by the precision of the largest term.
        double largest = 0;
        for (const auto &when : { "Energies before", "Energies after" })
        {
            for (const auto &term : min[when].items())
            {
                largest = std::max(largest, std::abs(term.value()["value"].get<double>()));
            }
        }
        checker.setDefaultTolerance(buildTolerance(1e-3 + 2e-6*largest, 2e-4 + 1e-8*largest, 1e-5));
        checkJson(&checker, min["Energies before"], "Energies before");
        checkJson(&checker, min["Energies after"], "Energies after");
        // The charges depend on the structure
        checker.setDefaultTolerance(buildTolerance(2e-4, 2e-6, 1e-5));
        checkJson(&checker, min["molecule"], "molecule");
        checker.setDefaultTolerance(buildTolerance(2e-4, 1e-5, 1e-5));
        checkJson(&checker, min["coordinates"], "coordinates");
        // The structure file, in Angstrom with three decimals, without
        // the superposition of the coordinates in the JSON output, so with
        // the small motion of the whole molecule in single precision
        checker.setDefaultTolerance(buildTolerance(2e-2, 2e-3, 0));
        checkTextFile(&checker, fileManager().getTemporaryFilePath(label + "-confout.pdb"), {}, "confout");
    }
};

//! \return the root mean square difference of two sets of coordinates, without fitting
double plainRmsd(const nlohmann::json &a, const nlohmann::json &b)
{
    double sum = 0;
    for(size_t i = 0; i < a.size(); i++)
    {
        for(int m = 0; m < 3; m++)
        {
            const double d = a[i][m].get<double>() - b[i][m].get<double>();
            sum += d*d;
        }
    }
    return a.empty() ? 0 : std::sqrt(sum/a.size());
}

TEST_F(MinimizeTest, JsonHasStatusRmsdAndEnergies)
{
    nlohmann::json js;
    minimizeToJson("acetone.sdf", "ACS-g1.xml", "status", &js);
    ASSERT_TRUE(js.is_object());

    ASSERT_TRUE(js.contains("status"));
    EXPECT_EQ("OK", js["status"].get<std::string>());
    ASSERT_TRUE(js.contains("converged"));
    ASSERT_TRUE(js["converged"].is_boolean());
    EXPECT_TRUE(js["converged"].get<bool>());

    ASSERT_TRUE(js.contains("rmsd"));
    ASSERT_TRUE(js["rmsd"]["value"].is_number());
    EXPECT_EQ("nm", js["rmsd"]["unit"].get<std::string>());
    // The structure changes, but an optimized input structure not by much
    EXPECT_GT(js["rmsd"]["value"].get<double>(), 0);
    EXPECT_LT(js["rmsd"]["value"].get<double>(), 0.1);

    ASSERT_TRUE(js.contains("Energies before"));
    ASSERT_TRUE(js.contains("Energies after"));
    const auto &before = js["Energies before"]["EPOT"];
    const auto &after  = js["Energies after"]["EPOT"];
    ASSERT_TRUE(before["value"].is_number());
    ASSERT_TRUE(after["value"].is_number());
    EXPECT_EQ("kJ/mol", after["unit"].get<std::string>());
    EXPECT_LT(after["value"].get<double>(), before["value"].get<double>());
}

// Test: The energies are written with five decimals in double precision,
// and with four in single precision, where a fifth has no meaning
TEST_F(MinimizeTest, EnergyDecimals)
{
#if GMX_DOUBLE
    EXPECT_EQ(5, energyDecimals());
#else
    EXPECT_EQ(4, energyDecimals());
#endif
    const auto jsonFile = fileManager().getTemporaryFilePath("decimals.json");
    ASSERT_EQ(0, runMinimize("acetone.sdf", "ACS-g1.xml", "decimals", {}, jsonFile));
    const std::ifstream in(jsonFile);
    ASSERT_TRUE(in.good()) << "Cannot open " << jsonFile;
    std::stringstream text;
    text << in.rdbuf();
    const std::string json = text.str();
    // The energy terms before the minimization. Zeros at the end of a
    // number are not written, hence no term has more decimals and at least
    // one has all of them.
    const auto begin = json.find("\"Energies before\"");
    const auto end   = json.find("\"status\"");
    ASSERT_NE(std::string::npos, begin);
    ASSERT_NE(std::string::npos, end);
    ASSERT_LT(begin, end);
    const std::string energies = json.substr(begin, end - begin);
    const std::regex  value("\"value\"\\s*:\\s*-?[0-9]+\\.([0-9]+)");
    int               count = 0;
    size_t            most  = 0;
    for (auto found = std::sregex_iterator(energies.begin(), energies.end(), value);
         found != std::sregex_iterator(); ++found)
    {
        const auto decimals = (*found)[1].str().size();
        EXPECT_LE(decimals, static_cast<size_t>(energyDecimals())) << found->str();
        most   = std::max(most, decimals);
        count += 1;
    }
    EXPECT_GT(count, 3);
    EXPECT_EQ(static_cast<size_t>(energyDecimals()), most);
}

TEST_F(MinimizeTest, JsonDescribesTheMolecule)
{
    nlohmann::json js;
    minimizeToJson("acetone.sdf", "ACS-g1.xml", "molecule", &js);
    ASSERT_TRUE(js.is_object());
    ASSERT_TRUE(js.contains("molecule"));
    const auto &mol = js["molecule"];
    // The name may be empty, since the file need not have one
    EXPECT_TRUE(mol["name"].is_string());
    EXPECT_EQ("C3H6O", mol.value("formula", ""));
    ASSERT_TRUE(mol["charge"].is_number_integer());
    EXPECT_EQ(0, mol["charge"].get<int>());
    ASSERT_TRUE(mol["mass"]["value"].is_number());
    EXPECT_NEAR(58.08, mol["mass"]["value"].get<double>(), 0.01);

    // Acetone has ten atoms and this force field has no shells
    ASSERT_TRUE(mol["particles"].is_array());
    ASSERT_EQ(10U, mol["particles"].size());
    double                     qtot = 0;
    std::map<std::string, int> elements;
    for (const auto &p : mol["particles"])
    {
        EXPECT_FALSE(p.value("name", "").empty());
        EXPECT_FALSE(p.value("type", "").empty());
        EXPECT_EQ("Atom", p.value("particletype", ""));
        ASSERT_TRUE(p["atomicnumber"].is_number_integer());
        ASSERT_TRUE(p["mass"].is_number());
        EXPECT_GT(p["mass"].get<double>(), 1.0);
        ASSERT_TRUE(p["charge"].is_number());
        qtot += p["charge"].get<double>();
        elements[p.value("element", "")] += 1;
    }
    EXPECT_NEAR(0.0, qtot, 1e-4);
    EXPECT_EQ(3, elements["C"]);
    EXPECT_EQ(6, elements["H"]);
    EXPECT_EQ(1, elements["O"]);

    // Nine bonds, of which one is a double bond between carbon and oxygen
    ASSERT_TRUE(mol["bonds"].is_array());
    ASSERT_EQ(9U, mol["bonds"].size());
    int ndouble = 0;
    for (const auto &b : mol["bonds"])
    {
        ASSERT_TRUE(b["atoms"].is_array());
        ASSERT_EQ(2U, b["atoms"].size());
        const int ai = b["atoms"][0].get<int>();
        const int aj = b["atoms"][1].get<int>();
        ASSERT_TRUE(ai >= 0 && ai < 10 && aj >= 0 && aj < 10 && ai != aj);
        ASSERT_TRUE(b["order"].is_number());
        if (b["order"].get<double>() == 2)
        {
            ndouble += 1;
            const std::set<std::string> co = { mol["particles"][ai].value("element", ""),
                                               mol["particles"][aj].value("element", "") };
            EXPECT_EQ(std::set<std::string>({ "C", "O" }), co);
        }
    }
    EXPECT_EQ(1, ndouble);
}

TEST_F(MinimizeTest, JsonHasCoordinatesBeforeAndAfter)
{
    nlohmann::json js;
    minimizeToJson("acetone.sdf", "ACS-g1.xml", "coordinates", &js);
    ASSERT_TRUE(js.is_object());
    ASSERT_TRUE(js.contains("coordinates"));
    const auto &x = js["coordinates"];
    EXPECT_EQ("nm", x.value("unit", ""));
    ASSERT_TRUE(x["before"].is_array());
    ASSERT_TRUE(x["after"].is_array());
    ASSERT_EQ(js["molecule"]["particles"].size(), x["before"].size());
    ASSERT_EQ(x["before"].size(), x["after"].size());
    for (const auto *xx : { &x["before"], &x["after"] })
    {
        for (const auto &xi : *xx)
        {
            ASSERT_TRUE(xi.is_array());
            ASSERT_EQ(3U, xi.size());
            ASSERT_TRUE(xi[0].is_number() && xi[1].is_number() && xi[2].is_number());
        }
    }
    // The first bond has a sensible length in both structures
    const auto &bond = js["molecule"]["bonds"][0]["atoms"];
    for (const auto *xx : { &x["before"], &x["after"] })
    {
        double d2 = 0;
        for(int m = 0; m < 3; m++)
        {
            const double d = (*xx)[bond[0].get<int>()][m].get<double>() - (*xx)[bond[1].get<int>()][m].get<double>();
            d2 += d*d;
        }
        EXPECT_GT(std::sqrt(d2), 0.09);
        EXPECT_LT(std::sqrt(d2), 0.16);
    }
    // The final structure is superimposed on the initial one, such that the
    // RMSD in the file is that of the coordinates as they are written.
    const double rmsd = js["rmsd"]["value"].get<double>();
    EXPECT_GT(rmsd, 0);
    EXPECT_NEAR(rmsd, plainRmsd(x["before"], x["after"]), 1e-5);
}

TEST_F(MinimizeTest, JsonOfPolarizableModelHasShells)
{
    nlohmann::json js;
    minimizeToJson("acetone.sdf", "ACS-pg1.xml", "shells", &js);
    ASSERT_TRUE(js.is_object());
    const auto &particles = js["molecule"]["particles"];
    ASSERT_TRUE(particles.is_array());
    int natom = 0, nshell = 0;
    for (size_t i = 0; i < particles.size(); i++)
    {
        const auto &p = particles[i];
        if (p.value("particletype", "") == "Atom")
        {
            natom += 1;
        }
        else if (p.value("particletype", "") == "Shell")
        {
            nshell += 1;
            // A shell knows the atom it belongs to
            ASSERT_TRUE(p["parents"].is_array());
            ASSERT_EQ(1U, p["parents"].size());
            const int parent = p["parents"][0].get<int>();
            ASSERT_TRUE(parent >= 0 && parent < static_cast<int>(particles.size()));
            EXPECT_EQ("Atom", particles[parent].value("particletype", ""));
        }
    }
    EXPECT_EQ(10, natom);
    EXPECT_EQ(10, nshell);
    EXPECT_EQ(particles.size(), js["coordinates"]["after"].size());
}

// Test: Of a dimer the JSON has the interaction energy after the minimization,
// the potential energy of the dimer less those of its two compounds, by term
TEST_F(MinimizeTest, JsonOfDimerHasInteractionEnergies)
{
    nlohmann::json json;
    minimizeToJson("water_dimer.pdb", "ACS-g1.xml", "dimer", &json);
    ASSERT_TRUE(json.contains("Interaction energies")) << json.dump();
    const auto &inter = json.at("Interaction energies");
    for (const auto *term : { "EPOT", "COULOMB", "DISPERSION", "EXCHANGE" })
    {
        ASSERT_TRUE(inter.contains(term)) << term;
        EXPECT_EQ("kJ/mol", inter.at(term).at("unit").get<std::string>());
    }
    // Bound, with this force field
    EXPECT_LT(inter.at("EPOT").at("value").get<double>(), 0);
    // Of a single compound there is none
    nlohmann::json single;
    minimizeToJson("dichloromethane.sdf", "ACS-g1.xml", "single", &single);
    EXPECT_FALSE(single.contains("Interaction energies"));
}

TEST_F(MinimizeTest, JsonIsNotWrittenWithoutTheOption)
{
    {
        const ScopedDirectory cwd(fileManager().getOutputTempDirectory());
        std::filesystem::remove("minimize.json");
    }
    ASSERT_EQ(0, runMinimize("acetone.sdf", "ACS-g1.xml", "nojson", {}, ""));
    const ScopedDirectory cwd(fileManager().getOutputTempDirectory());
    EXPECT_FALSE(std::filesystem::exists("minimize.json"));
}

TEST_F(MinimizeTest, MoleculeFromSmiles)
{
    // Acetone from its SMILES string instead of from a file
    const auto jsonFile = fileManager().getTemporaryFilePath("smiles.json");
    ASSERT_EQ(0, runMinimize("", "ACS-g1.xml", "smiles", { "-smiles", "CC(=O)C" }, jsonFile));
    std::ifstream in(jsonFile);
    ASSERT_TRUE(in.good());
    const auto js = nlohmann::json::parse(in, nullptr, false);
    ASSERT_TRUE(js.is_object());
    const auto &min = js["minimize"];
    EXPECT_EQ("C3H6O", min["molecule"].value("formula", ""));
    EXPECT_EQ(10U, min["molecule"]["particles"].size());
    EXPECT_EQ(9U, min["molecule"]["bonds"].size());
    EXPECT_TRUE(min["converged"].get<bool>());
    // The generated structure is close to a minimum of the force field
    EXPECT_LT(min["rmsd"]["value"].get<double>(), 0.1);

    // About the same energy as from the file. The minimum can be another
    // one, since the methyl groups can be rotated, which makes a
    // difference of about 1 kJ/mol.
    nlohmann::json fromFile;
    minimizeToJson("acetone.sdf", "ACS-g1.xml", "smilesref", &fromFile);
    ASSERT_TRUE(fromFile.is_object());
    EXPECT_NEAR(fromFile["Energies after"]["EPOT"]["value"].get<double>(),
                min["Energies after"]["EPOT"]["value"].get<double>(), 5.0);
}

// The results of the tool for several sets of options, as reference data

TEST_F(MinimizeTest, ResultsDefaults)
{
    checkMinimization("acetone.sdf", "ACS-g1.xml", "results-defaults", {});
}

TEST_F(MinimizeTest, ResultsPolarizable)
{
    // Water, which has one minimum. For acetone the build in single
    // precision with AVX2 does not find a lower minimum at the end, which
    // the other builds do.
    checkMinimization("water-3-oep.log.pdb", "ACS-pg1.xml", "results-polarizable", { "-toler", "0.0001" });
}

TEST_F(MinimizeTest, ResultsNewton)
{
    checkMinimization("acetone.sdf", "ACS-g1.xml", "results-newton",
                      { "-minalg", "Newton", "-toler", "1e-4" });
}

TEST_F(MinimizeTest, ResultsSteepestDescentLimited)
{
    // Does not converge in 5 steps, which the tool tells with its exit
    // status, and writes the structure with the lowest energy. After more
    // steps the path in single precision differs too much from that in
    // double precision.
    checkMinimization("acetone.sdf", "ACS-g1.xml", "results-steep",
                      { "-minalg", "Steep", "-maxiter", "5" }, 1);
}

TEST_F(MinimizeTest, ResultsConstrained)
{
    checkMinimization("acetone.sdf", "ACS-g1.xml", "results-constrained",
                      { "-constrain", "bonds" });
}

TEST_F(MinimizeTest, ResultsChargesOfTypes)
{
    checkMinimization("acetone.sdf", "ACS-g1.xml", "results-qnone",
                      { "-qalg", "None" });
}

// The minimization without a command line, as a program that uses ACT does it

TEST_F(MinimizeTest, WithoutCommandLineSameAsTheProgram)
{
    // The same options in both ways, the defaults and others
    const std::vector<std::pair<std::vector<std::string>, eMinimizeAlgorithm>> cases = {
        { {}, eMinimizeAlgorithm::LBFGS },
        { { "-minalg", "Newton", "-toler", "0.0001" }, eMinimizeAlgorithm::Newton },
        { { "-minalg", "Steep", "-maxiter", "5" }, eMinimizeAlgorithm::Steep }
    };
    int n = 0;
    for (const auto &c : cases)
    {
        const auto label    = "direct" + std::to_string(n++);
        const auto toolJson = fileManager().getTemporaryFilePath(label + "-tool.json");
        const int  status   = runMinimize("acetone.sdf", "ACS-g1.xml", label, c.first, toolJson);

        MinimizeOptions options;
        options.forceFieldFile = alexandriaFile("forcefields/ACS-g1.xml");
        options.compounds.setFileName(alexandriaFile("molecules/acetone.sdf"));
        options.jsonFile = fileManager().getTemporaryFilePath(label + "-direct.json");
        options.confout  = fileManager().getTemporaryFilePath(label + "-direct.pdb");
        options.simulation.setMinimizeAlgorithm(c.second);
        if (eMinimizeAlgorithm::Newton == c.second)
        {
            options.simulation.setForceTolerance(1e-4);
        }
        if (eMinimizeAlgorithm::Steep == c.second)
        {
            options.simulation.setMaxIter(5);
        }
        MsgHandler msghandler;
        msghandler.setPrintLevel(ACTStatus::Fatal);
        EXPECT_EQ(status, alexandria::runMinimize(&msghandler, options)) << label;
        auto tool   = readJsonOutput(toolJson);
        auto direct = readJsonOutput(options.jsonFile);
        ASSERT_TRUE(tool.is_object() && direct.is_object()) << label;
        // The same results, from the same files. The summary of the force
        // field depends on how much the messages tell.
        for (const auto &key : { "status", "converged", "rmsd", "Energies before", "Energies after",
                                 "molecule", "coordinates" })
        {
            // As text: gtest cannot print a JSON value
            EXPECT_EQ(tool["minimize"].value(key, nlohmann::json()).dump(),
                      direct["minimize"].value(key, nlohmann::json()).dump()) << label << " " << key;
        }
    }
}

TEST_F(MinimizeTest, WithoutCommandLineWrongOptions)
{
    // Each is refused before anything is read, with a message that says what is wrong
    const auto valid = [this]()
    {
        MinimizeOptions options;
        options.forceFieldFile = alexandriaFile("forcefields/ACS-g1.xml");
        options.compounds.setFileName(alexandriaFile("molecules/acetone.sdf"));
        return options;
    };
    std::vector<std::pair<MinimizeOptions, std::string>> wrong;
    {
        auto o = valid();
        o.forceFieldFile.clear();
        wrong.emplace_back(o, "-ff");
    }
    {
        MinimizeOptions o;
        o.forceFieldFile = alexandriaFile("forcefields/ACS-g1.xml");
        wrong.emplace_back(o, "-f");
    }
    {
        auto o = valid();
        o.shellTolerance = 0;
        wrong.emplace_back(o, "-shelltoler");
    }
    {
        auto o = valid();
        o.simulation.setForceTolerance(0);
        wrong.emplace_back(o, "-toler");
    }
    {
        auto o = valid();
        o.simulation.setMaxIter(-1);
        wrong.emplace_back(o, "-maxiter");
    }
    for (const auto &w : wrong)
    {
        MsgHandler msghandler;
        msghandler.setPrintLevel(ACTStatus::Fatal);
        try
        {
            alexandria::runMinimize(&msghandler, w.first);
            ADD_FAILURE() << "Accepted options with a wrong " << w.second;
        }
        catch (const gmx::InvalidInputError &ex)
        {
            EXPECT_NE(std::string::npos, std::string(ex.what()).find(w.second)) << ex.what();
        }
    }
    // The program says the same and stops
    const auto jsonFile = fileManager().getTemporaryFilePath("wrongtoler.json");
    EXPECT_EQ(1, runMinimize("acetone.sdf", "ACS-g1.xml", "wrongtoler", { "-toler", "0" }, jsonFile));
    EXPECT_FALSE(std::filesystem::exists(jsonFile));
}

TEST_F(MinimizeTest, SettingsAreCheckedWithoutFiles)
{
    // For a molecule in memory, as in Python: no files are needed, and
    // wrong settings are refused with the message of the program
    EXPECT_NO_THROW(MinimizeOptions().checkSettings());
    EXPECT_THROW(MinimizeOptions().check(), gmx::InvalidInputError);
    {
        MinimizeOptions o;
        o.shellTolerance = 0;
        try
        {
            o.checkSettings();
            ADD_FAILURE() << "Accepted a wrong -shelltoler";
        }
        catch (const gmx::InvalidInputError &ex)
        {
            EXPECT_NE(std::string::npos, std::string(ex.what()).find("-shelltoler")) << ex.what();
        }
    }
    {
        MinimizeOptions o;
        o.simulation.setForceTolerance(0);
        try
        {
            o.checkSettings();
            ADD_FAILURE() << "Accepted a wrong -toler";
        }
        catch (const gmx::InvalidInputError &ex)
        {
            EXPECT_NE(std::string::npos, std::string(ex.what()).find("-toler")) << ex.what();
        }
    }
    {
        MinimizeOptions o;
        o.simulation.setMaxIter(-1);
        try
        {
            o.checkSettings();
            ADD_FAILURE() << "Accepted a wrong -maxiter";
        }
        catch (const gmx::InvalidInputError &ex)
        {
            EXPECT_NE(std::string::npos, std::string(ex.what()).find("-maxiter")) << ex.what();
        }
    }
}

TEST_F(MinimizeTest, MinimizeStructureInMemory)
{
    // What the class Molecule of Python does: a molecule in memory, the
    // settings of the program, and the same results as the program
    MsgHandler msghandler;
    msghandler.setPrintLevel(ACTStatus::Fatal);
    ForceField pd;
    readForceField(alexandriaFile("forcefields/ACS-g1.xml"), &pd, &msghandler);
    const MinimizeOptions options;
    options.checkSettings();
    const auto   &sch = options.simulation;
    ForceComputer forceComp;
    forceComp.init(sch.shellTolerance(options.shellTolerance, nullptr), sch.shellMaxIter(), pd.epsilonr());
    auto reader = options.compounds;
    reader.setFileName(alexandriaFile("molecules/acetone.sdf"));
    std::vector<ACTMol> mols;
    reader.read(&msghandler, pd, &forceComp, &mols);
    ASSERT_EQ(1U, mols.size());
    auto       xmin  = mols[0].xOriginal();
    const auto found = minimizeStructure(&msghandler, &pd, &forceComp, sch, {}, &mols[0], &xmin);
    EXPECT_TRUE(found.usable);
    EXPECT_EQ(eMinimizeStatus::OK, found.status);
    ASSERT_EQ(1U, found.energiesBefore.count(InteractionType::EPOT));
    ASSERT_EQ(1U, found.energiesAfter.count(InteractionType::EPOT));
    EXPECT_LT(found.energiesAfter.at(InteractionType::EPOT), found.energiesBefore.at(InteractionType::EPOT));
    // One compound, no interaction energy
    EXPECT_TRUE(found.interactionEnergies.empty());

    nlohmann::json js;
    minimizeToJson("acetone.sdf", "ACS-g1.xml", "inmemory", &js);
    ASSERT_TRUE(js.is_object());
    EXPECT_NEAR(js["rmsd"]["value"].get<double>(), found.rmsd, 1e-6);
    // The program writes four decimals
    for (const auto &term : found.energiesAfter)
    {
        const auto name = interactionTypeToString(term.first);
        ASSERT_TRUE(js["Energies after"].contains(name)) << name;
        EXPECT_NEAR(std::stod(js["Energies after"][name]["value"].dump()), term.second, 1e-4) << name;
    }

    // Atoms that are not there are refused, before anything moves
    for (int atom : { -1, 10, 999 })
    {
        auto x = mols[0].xOriginal();
        EXPECT_THROW(minimizeStructure(&msghandler, &pd, &forceComp, sch, { atom }, &mols[0], &x),
                     gmx::InvalidInputError) << atom;
        // gmx::RVec compares as a pointer, so each value
        const auto &start = mols[0].xOriginal();
        ASSERT_EQ(start.size(), x.size());
        for (size_t i = 0; i < x.size(); i++)
        {
            for (int m = 0; m < DIM; m++)
            {
                EXPECT_EQ(start[i][m], x[i][m]) << atom << " " << i;
            }
        }
    }
}

//! \return whether a file has a text
bool fileHasText(const std::string &fileName, const std::string &text)
{
    const std::ifstream in(fileName);
    std::stringstream buffer;
    buffer << in.rdbuf();
    return buffer.str().find(text) != std::string::npos;
}

//! \return the distance in nm between two particles of coordinates in JSON
double jsonDistance(const nlohmann::json &x, int i, int j)
{
    double d2 = 0;
    for(int m = 0; m < 3; m++)
    {
        const double d = x[i][m].get<double>() - x[j][m].get<double>();
        d2 += d*d;
    }
    return std::sqrt(d2);
}

// Test: With -nconf the program gives the lowest minimum among the
// conformations of the compound, not the one next to the structure
TEST_F(MinimizeTest, LowestMinimumAmongConformations)
{
    // 1-butanol minimizes to the minimum next to its structure. One of
    // the conformations made by rotation around its three bonds, the
    // hydroxyl group included, is 0.76 kJ/mol lower, whatever the random
    // numbers: see SimulateBeadsTest.LowestMinimumFromConformations
    const auto run = [this](const std::string &label, const std::string &ff,
                            const std::vector<std::string> &extra, nlohmann::json *json)
    {
        const auto jsonFile = fileManager().getTemporaryFilePath(label + ".json");
        ASSERT_EQ(0, runMinimize("1-butanol.pdb", ff, label, extra, jsonFile));
        const auto tree = readJsonOutput(jsonFile);
        ASSERT_TRUE(tree.is_object() && tree.contains("minimize")) << jsonFile;
        *json = tree["minimize"];
    };
    nlohmann::json plain;
    run("conf-none", "ACS-g1.xml", {}, &plain);
    ASSERT_TRUE(plain.is_object());
    EXPECT_FALSE(plain.contains("conformations"));
    EXPECT_FALSE(fileHasText(fileManager().getTemporaryFilePath("conf-none.log"), "Search for the lowest minimum"));
    const double        first = plain["Energies after"]["EPOT"]["value"].get<double>();
    std::vector<double> lowest;
    for(int seed : { 1993, 7 })
    {
        const auto     label = "conf-" + std::to_string(seed);
        nlohmann::json js;
        run(label, "ACS-g1.xml", { "-nconf", "-1", "-seed", std::to_string(seed) }, &js);
        ASSERT_TRUE(js.is_object());
        ASSERT_TRUE(js.contains("conformations")) << js.dump();
        const auto &conf = js["conformations"];
        EXPECT_EQ(3, conf["bonds"].get<int>());
        EXPECT_EQ(0, conf["nitrogens"].get<int>());
        EXPECT_EQ(45, conf["number"].get<int>());
        EXPECT_GT(conf["minimized"].get<int>(), 0);
        EXPECT_LE(conf["minimized"].get<int>(), 6*45);
        EXPECT_GE(conf["starts"].get<int>(), 2);
        EXPECT_TRUE(conf["lower"].get<bool>());
        EXPECT_EQ("kJ/mol", conf["Energy gain"]["unit"].get<std::string>());
        EXPECT_NEAR(0.763, conf["Energy gain"]["value"].get<double>(), 0.01);
        EXPECT_NEAR(first, conf["Energy first minimum"]["value"].get<double>(), 0.002);
        // What is after the minimization is of the lowest minimum
        lowest.push_back(conf["Energy lowest minimum"]["value"].get<double>());
        EXPECT_NEAR(lowest.back(), js["Energies after"]["EPOT"]["value"].get<double>(), 0.002);
        EXPECT_GT(js["rmsd"]["value"].get<double>(), 5*plain["rmsd"]["value"].get<double>());
        // The contacts are those of the structures: the distance between the two particles
        const auto &after = js["coordinates"]["after"];
        for(const auto *name : { "Shortest contact lowest minimum", "Shortest contact without hydrogens lowest minimum" })
        {
            ASSERT_TRUE(conf.contains(name)) << conf.dump();
            const auto &contact = conf[name];
            EXPECT_EQ("nm", contact["distance"]["unit"].get<std::string>());
            ASSERT_EQ(2U, contact["particles"].size());
            const int ai = contact["particles"][0].get<int>();
            const int aj = contact["particles"][1].get<int>();
            ASSERT_TRUE(ai >= 0 && ai < aj && aj < static_cast<int>(after.size()));
            EXPECT_NEAR(jsonDistance(after, ai, aj), contact["distance"]["value"].get<double>(), 2e-4);
            EXPECT_GT(contact["distance"]["value"].get<double>(), 0.15);
        }
        // Without hydrogens the closest atoms are further apart, and not hydrogens
        EXPECT_GT(conf["Shortest contact without hydrogens lowest minimum"]["distance"]["value"].get<double>(),
                  conf["Shortest contact lowest minimum"]["distance"]["value"].get<double>());
        for(const auto &particle : conf["Shortest contact without hydrogens lowest minimum"]["particles"])
        {
            EXPECT_NE("H", js["molecule"]["particles"][particle.get<int>()].value("element", ""));
        }
        EXPECT_TRUE(conf.contains("Shortest contact first minimum"));
        EXPECT_TRUE(conf.contains("Shortest contact without hydrogens first minimum"));
        const auto log = fileManager().getTemporaryFilePath(label + ".log");
        EXPECT_TRUE(fileHasText(log, "rotation around 3 bonds and inversion of 0 nitrogens are minimized, 45 of a minimum."));
        EXPECT_TRUE(fileHasText(log, "minima were minimized"));
        EXPECT_TRUE(fileHasText(log, "The lowest minimum:"));
        EXPECT_TRUE(fileHasText(log, "The shortest distance between atoms without a bond or an angle between them:"));
    }
    ASSERT_EQ(2U, lowest.size());
    EXPECT_NEAR(lowest[0], lowest[1], 0.002);
    {
        // A number of conformations, and a new seed each time
        nlohmann::json js;
        run("conf-12", "ACS-g1.xml", { "-nconf", "12" }, &js);
        ASSERT_TRUE(js.is_object());
        EXPECT_EQ(12, js["conformations"]["number"].get<int>());
        EXPECT_LE(js["conformations"]["minimized"].get<int>(), 6*12);
        EXPECT_LE(js["conformations"]["Energy lowest minimum"]["value"].get<double>(),
                  js["conformations"]["Energy first minimum"]["value"].get<double>() + 1e-6);
    }
    {
        // With shells, which turn with their atoms: 3.6 kJ/mol lower with
        // this force field, and the contacts are between atoms
        nlohmann::json js;
        run("conf-shells", "ACS-pg1.xml", { "-nconf", "-1", "-seed", "1993" }, &js);
        ASSERT_TRUE(js.is_object());
        const auto &conf = js["conformations"];
        EXPECT_TRUE(conf["lower"].get<bool>());
        EXPECT_NEAR(3.595, conf["Energy gain"]["value"].get<double>(), 0.02);
        EXPECT_NEAR(conf["Energy lowest minimum"]["value"].get<double>(),
                    js["Energies after"]["EPOT"]["value"].get<double>(), 0.002);
        for(const auto &particle : conf["Shortest contact lowest minimum"]["particles"])
        {
            EXPECT_EQ("Atom", js["molecule"]["particles"][particle.get<int>()].value("particletype", ""));
        }
    }
}

// Test: Frozen atoms stay where they are in the search for the lowest minimum
TEST_F(MinimizeTest, ConformationsWithFrozenAtoms)
{
    // All atoms of 1-butanol but the two hydrogens of the last carbon and
    // the hydroxyl group: two bonds are left to turn around
    const auto index = fileManager().getTemporaryFilePath("frozen.ndx");
    {
        std::ofstream out(index);
        out << "[ frozen ]\n1 2 3 4 5 6 7 8 9 10 11\n";
    }
    const auto jsonFile = fileManager().getTemporaryFilePath("conf-frozen.json");
    ASSERT_EQ(0, runMinimize("1-butanol.pdb", "ACS-g1.xml", "conf-frozen",
                             { "-freeze", index, "-nconf", "-1", "-seed", "1993" }, jsonFile));
    const auto tree = readJsonOutput(jsonFile);
    ASSERT_TRUE(tree.is_object() && tree.contains("minimize")) << jsonFile;
    const auto &js = tree["minimize"];
    ASSERT_TRUE(js.contains("conformations")) << js.dump();
    const auto &conf = js["conformations"];
    EXPECT_EQ(2, conf["bonds"].get<int>());
    EXPECT_EQ(30, conf["number"].get<int>());
    EXPECT_GT(conf["minimized"].get<int>(), 0);
    EXPECT_LE(conf["Energy lowest minimum"]["value"].get<double>(),
              conf["Energy first minimum"]["value"].get<double>() + 1e-6);
    // The frozen atoms are where they were with respect to each other
    const auto &before = js["coordinates"]["before"];
    const auto &after  = js["coordinates"]["after"];
    for(int i = 0; i < 11; i++)
    {
        for(int j = i + 1; j < 11; j++)
        {
            EXPECT_NEAR(jsonDistance(before, i, j), jsonDistance(after, i, j), 5e-5) << i << " " << j;
        }
    }
    // The hydroxyl hydrogen is not
    EXPECT_GT(js["rmsd"]["value"].get<double>(), 0);
}

// Test: A compound without a bond to turn, and a complex
TEST_F(MinimizeTest, ConformationsNothingToTurn)
{
    {
        const auto jsonFile = fileManager().getTemporaryFilePath("conf-rigid.json");
        ASSERT_EQ(0, runMinimize("dichloromethane.sdf", "ACS-g1.xml", "conf-rigid", { "-nconf", "-1" }, jsonFile));
        const auto tree = readJsonOutput(jsonFile);
        ASSERT_TRUE(tree.is_object() && tree.contains("minimize")) << jsonFile;
        const auto &js = tree["minimize"];
        ASSERT_TRUE(js.contains("conformations")) << js.dump();
        const auto &conf = js["conformations"];
        EXPECT_EQ(0, conf["bonds"].get<int>());
        EXPECT_EQ(0, conf["number"].get<int>());
        EXPECT_EQ(0, conf["minimized"].get<int>());
        EXPECT_FALSE(conf["lower"].get<bool>());
        EXPECT_EQ(0.0, conf["Energy gain"]["value"].get<double>());
        EXPECT_NEAR(js["Energies after"]["EPOT"]["value"].get<double>(),
                    conf["Energy lowest minimum"]["value"].get<double>(), 0.002);
        // Each two of its five atoms have a bond or an angle between them
        EXPECT_EQ(0.0, conf["Shortest contact lowest minimum"]["distance"]["value"].get<double>());
        EXPECT_TRUE(fileHasText(fileManager().getTemporaryFilePath("conf-rigid.log"),
                                "No search for a lower minimum of the energy among conformations"));
    }
    {
        // The two compounds of a complex are not turned as one, and the
        // interaction energy is that of the structure that is written
        const auto jsonFile = fileManager().getTemporaryFilePath("conf-complex.json");
        ASSERT_EQ(0, runMinimize("methanol#water.pdb", "ACS-g1.xml", "conf-complex",
                                 { "-nconf", "-1", "-seed", "1993" }, jsonFile));
        const auto tree = readJsonOutput(jsonFile);
        ASSERT_TRUE(tree.is_object() && tree.contains("minimize")) << jsonFile;
        const auto &js = tree["minimize"];
        ASSERT_TRUE(js.contains("conformations")) << js.dump();
        const auto &conf = js["conformations"];
        EXPECT_NEAR(js["Energies after"]["EPOT"]["value"].get<double>(),
                    conf["Energy lowest minimum"]["value"].get<double>(), 0.002);
        EXPECT_TRUE(js.contains("Interaction energies"));
        // Methanol has no bond to turn. The shortest contact is between
        // the two compounds: the six particles of methanol come first
        EXPECT_EQ(0, conf["number"].get<int>());
        const auto &contact = conf["Shortest contact lowest minimum"];
        ASSERT_EQ(2U, contact["particles"].size());
        const int ai = contact["particles"][0].get<int>();
        const int aj = contact["particles"][1].get<int>();
        EXPECT_LT(ai, 6);
        EXPECT_GE(aj, 6);
        EXPECT_NEAR(jsonDistance(js["coordinates"]["after"], ai, aj), contact["distance"]["value"].get<double>(), 2e-4);
    }
}

// Test: A wrong number of conformations is refused, with and without a command line
TEST_F(MinimizeTest, ConformationsWrongNumber)
{
    const auto jsonFile = fileManager().getTemporaryFilePath("conf-wrong.json");
    EXPECT_EQ(1, runMinimize("acetone.sdf", "ACS-g1.xml", "conf-wrong", { "-nconf", "-2" }, jsonFile));
    EXPECT_FALSE(std::filesystem::exists(jsonFile));
    MinimizeOptions options;
    EXPECT_EQ(0, options.simulation.minimizeConformations());
    options.simulation.setMinimizeConformations(-1);
    EXPECT_NO_THROW(options.checkSettings());
    options.simulation.setMinimizeConformations(100001);
    try
    {
        options.checkSettings();
        ADD_FAILURE() << "Accepted a wrong number of conformations";
    }
    catch (const gmx::InvalidInputError &ex)
    {
        EXPECT_NE(std::string::npos, std::string(ex.what()).find("-nconf")) << ex.what();
    }
}

TEST_F(MinimizeTest, WrongSmilesFails)
{
    const auto jsonFile = fileManager().getTemporaryFilePath("wrongsmiles.json");
    EXPECT_EQ(1, runMinimize("", "ACS-g1.xml", "wrongsmiles", { "-smiles", "C(C" }, jsonFile));
}

TEST_F(MinimizeTest, SmilesAndFileTogetherFail)
{
    const auto jsonFile = fileManager().getTemporaryFilePath("both.json");
    EXPECT_EQ(1, runMinimize("acetone.sdf", "ACS-g1.xml", "both", { "-smiles", "CC(=O)C" }, jsonFile));
}

TEST_F(MinimizeTest, MissingMoleculeFileFails)
{
    const auto jsonFile = fileManager().getTemporaryFilePath("missing.json");
    EXPECT_EQ(1, runMinimize("does-not-exist.sdf", "ACS-g1.xml", "missing", {}, jsonFile));
}

} // namespace

} // namespace alexandria
