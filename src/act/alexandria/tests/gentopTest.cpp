/*
 * This source file is part of the Alexandria program.
 *
 * Copyright (C) 2023,2026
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
 * Tests of the gentop module, in particular the GROMACS topology it writes.
 */

#include "actpre.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <filesystem>
#include <fstream>
#include <gtest/gtest.h>
#include <map>
#include <nlohmann/json.hpp>
#include <set>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include "act/alexandria/alex_modules.h"
#include "act/alexandria/gentop.h"
#include "act/alexandria/gromacs_top.h"
#include "act/basics/chargemodel.h"
#include "act/basics/identifier.h"
#include "act/basics/interactiontype.h"
#include "act/basics/msg_handler.h"
#include "act/forcefield/forcefield.h"
#include "act/forcefield/forcefield_parameter.h"
#include "act/forcefield/forcefield_xml.h"
#include "act/forces/forcecomputer.h"
#include "act/import/import.h"
#include "act/molprop/experiment.h"
#include "act/molprop/molprop.h"
#include "act/molprop/molprop_xml.h"
#include "act/testutils/output_checks.h"
#include "act/topology/actmol.h"
#include "act/utility/units.h"
#include "gromacs/math/units.h"
#include "gromacs/math/vectypes.h"
#include "gromacs/utility/exceptions.h"
#include "gromacs/utility/stringutil.h"
#include "testutils/cmdlinetest.h"
#include "testutils/refdata.h"
#include "testutils/testasserts.h"
#include "testutils/testfilemanager.h"

namespace alexandria
{

namespace
{

//! A line of a section of a topology, without the comment
struct TopLine
{
    //! The fields
    std::vector<std::string> fields;
    //! The comment after the semicolon, without spaces around it
    std::string              comment;
};

//! The sections of a topology, in order, sections may occur more than once
using Topology = std::vector<std::pair<std::string, std::vector<TopLine>>>;

//! \return the topology in a file
Topology readTopology(const std::string &fileName)
{
    Topology      top;
    std::ifstream in(fileName);
    std::string   line;
    while (std::getline(in, line))
    {
        auto        semicolon = line.find(';');
        const std::string content   = line.substr(0, semicolon);
        const std::string comment   = semicolon == std::string::npos ? "" : line.substr(semicolon + 1);
        auto        open      = content.find('[');
        if (open != std::string::npos)
        {
            std::istringstream name(content.substr(open + 1, content.find(']') - open - 1));
            std::string        section;
            name >> section;
            top.push_back({ section, {} });
            continue;
        }
        std::istringstream words(content);
        TopLine            tl;
        for (std::string w; words >> w; )
        {
            tl.fields.push_back(w);
        }
        if (tl.fields.empty() || top.empty())
        {
            continue;
        }
        std::istringstream c(comment);
        c >> tl.comment;
        top.back().second.push_back(tl);
    }
    return top;
}

//! \return all lines of the sections with a name
std::vector<TopLine> section(const Topology &top, const std::string &name)
{
    std::vector<TopLine> lines;
    for (const auto &s : top)
    {
        if (s.first == name)
        {
            lines.insert(lines.end(), s.second.begin(), s.second.end());
        }
    }
    return lines;
}

//! \return the excluded pairs of particles, each with the lowest index first
std::set<std::pair<int, int>> exclusionPairs(const Topology &top)
{
    std::set<std::pair<int, int>> pairs;
    for (const auto &e : section(top, "exclusions"))
    {
        int i = std::stoi(e.fields[0]);
        for (size_t k = 1; k < e.fields.size(); k++)
        {
            int j = std::stoi(e.fields[k]);
            pairs.insert({ std::min(i, j), std::max(i, j) });
        }
    }
    return pairs;
}

/*! \brief The pairs that GROMACS excludes for nrexcl, extended to the shells
 * \return the pairs of particles at most nrexcl bonds apart, where a
 *         shell has the place of its core, each with the lowest index first
 */
std::set<std::pair<int, int>> expectedExclusionPairs(const Topology &top)
{
    int  nrexcl = std::stoi(section(top, "moleculetype")[0].fields[1]);
    auto natoms = section(top, "atoms").size();
    // The core of each particle, starting at 1 as in the topology
    std::vector<int> core(natoms + 1);
    for (size_t i = 0; i <= natoms; i++)
    {
        core[i] = i;
    }
    for (const auto &p : section(top, "polarization"))
    {
        core[std::stoi(p.fields[1])] = std::stoi(p.fields[0]);
    }
    std::vector<std::vector<int>> neighbors(natoms + 1);
    for (const auto &b : section(top, "bonds"))
    {
        int i = std::stoi(b.fields[0]);
        int j = std::stoi(b.fields[1]);
        neighbors[i].push_back(j);
        neighbors[j].push_back(i);
    }
    std::set<std::pair<int, int>> pairs;
    for (size_t i = 1; i <= natoms; i++)
    {
        // The particles at most nrexcl bonds from the core of i
        std::vector<int> distance(natoms + 1, -1);
        std::vector<int> front = { core[i] };
        distance[core[i]] = 0;
        for (int n = 1; n <= nrexcl; n++)
        {
            std::vector<int> next;
            for (const auto j : front)
            {
                for (const auto k : neighbors[j])
                {
                    if (distance[k] < 0)
                    {
                        distance[k] = n;
                        next.push_back(k);
                    }
                }
            }
            front = next;
        }
        for (size_t j = i + 1; j <= natoms; j++)
        {
            if (distance[core[j]] >= 0)
            {
                pairs.insert({ i, j });
            }
        }
    }
    return pairs;
}

//! \return the parameters of an identifier, given as text
const ForceFieldParameterMap &parameters(const ForceField &pd, InteractionType itype, const std::string &id)
{
    for (const auto &p : pd.findForcesConst(itype).parametersConst())
    {
        if (p.first.id() == id)
        {
            return p.second;
        }
    }
    GMX_THROW(gmx::InvalidInputError("No parameters for " + id));
}

//! A cube file, the lengths are in Bohr
struct Cube
{
    //! Origin of the grid
    double                           origin[3];
    //! Number of grid points in each direction
    int                              n[3];
    //! Spacing in each direction
    double                           space[3];
    //! Atomic number, charge and coordinates of each atom
    std::vector<std::array<double, 5>> atoms;
    //! The values on the grid, with z running fastest
    std::vector<double>              values;
};

//! \return the cube in a file
Cube readCube(const std::string &fileName)
{
    Cube          cube;
    std::ifstream in(fileName);
    std::string   line;
    // Title and type
    std::getline(in, line);
    std::getline(in, line);
    int natoms;
    in >> natoms >> cube.origin[0] >> cube.origin[1] >> cube.origin[2];
    for (int m = 0; m < 3; m++)
    {
        double zero;
        in >> cube.n[m];
        for (int k = 0; k < 3; k++)
        {
            in >> (k == m ? cube.space[m] : zero);
        }
    }
    cube.atoms.resize(natoms);
    for (auto &a : cube.atoms)
    {
        for (auto &f : a)
        {
            in >> f;
        }
    }
    for (double v; in >> v; )
    {
        cube.values.push_back(v);
    }
    return cube;
}

class GentopTest : public gmx::test::CommandLineTestBase
{
protected:
    /*! \brief Run gentop
     * \param[in] ffName   Force field in this directory
     * \param[in] molecule Structure in mols
     * \param[in] options  Output files and other options, the file names are
     *                     made temporary
     */
    void run(const std::string &ffName, const std::string &molecule,
             std::map<std::string, std::string> *files)
    {
        run(ffName, { { "-f", fileManager().getInputFilePath("molecules/" + molecule) } }, files);
    }

    /*! \brief Run gentop
     * \param[in] ffName  Force field in this directory
     * \param[in] input   Options that are passed as they are
     * \param[in] options Output files, the file names are made temporary
     */
    void run(const std::string &ffName, const std::vector<std::pair<std::string, std::string>> &input,
             std::map<std::string, std::string> *files)
    {
        ASSERT_EQ(0, status(ffName, input, files));
    }

    /*! \brief Run gentop
     * \param[in] ffName  Force field in this directory, or the absolute path of one
     * \param[in] input   Options that are passed as they are, those
     *                    without value are flags
     * \param[in] options Output files, the file names are made temporary
     * \return the exit status of gentop
     */
    int status(const std::string &ffName, const std::vector<std::pair<std::string, std::string>> &input,
               std::map<std::string, std::string> *files)
    {
        gmx::test::CommandLine cmd;
        cmd.append("gentop");
        // A force field made by a test has an absolute path
        cmd.addOption("-ff", ffName[0] == '/' ? ffName : fileManager().getInputFilePath(ffName));
        for (const auto &i : input)
        {
            if (i.second.empty())
            {
                // A flag
                cmd.append(i.first);
            }
            else
            {
                cmd.addOption(i.first.c_str(), i.second);
            }
        }
        cmd.addOption("-g", fileManager().getTemporaryFilePath("gentop.log"));
        for (auto &f : *files)
        {
            f.second = fileManager().getTemporaryFilePath(f.second);
            cmd.addOption(f.first.c_str(), f.second);
        }
        return gentop(cmd.argc(), cmd.argv());
    }

    /*! \brief Check the bonded sections of a topology
     * Each line has the atoms, the function type and the number of
     * parameters of that GROMACS function, and none is unsupported.
     * \param[in] top The topology
     */
    static void checkBondeds(const Topology &top)
    {
        // Number of atoms of each section and parameters of each function
        std::map<std::string, size_t> natoms = { { "bonds", 2 }, { "angles", 3 }, { "dihedrals", 4 } };
        std::map<std::pair<std::string, int>, size_t> nparams = {
            { { "bonds", 1 }, 2 }, { { "bonds", 3 }, 3 },
            { { "angles", 1 }, 2 }, { { "angles", 3 }, 3 }, { { "angles", 4 }, 4 },
            { { "angles", 5 }, 4 }, { { "angles", 6 }, 6 }, { { "angles", 9 }, 2 },
            { { "dihedrals", 1 }, 3 }, { { "dihedrals", 2 }, 2 }, { { "dihedrals", 3 }, 6 }
        };
        for (const auto &s : top)
        {
            if (natoms.count(s.first) == 0)
            {
                continue;
            }
            size_t na = natoms[s.first];
            for (const auto &l : s.second)
            {
                ASSERT_GT(l.fields.size(), na) << s.first;
                int  type = std::stoi(l.fields[na]);
                const auto np   = nparams.find({ s.first, type });
                ASSERT_TRUE(np != nparams.end()) << s.first << " function type " << type;
                EXPECT_EQ(na + 1 + np->second, l.fields.size()) << s.first << " " << l.comment;
            }
        }
    }
};

// Test: The topology of acetone with harmonic bonds and angles and proper
// dihedrals, the parameters are those of the force field in the units of
// GROMACS, as are the van der Waals parameters of the pairs of atom types.
// With GROMACS this gives the energies of ACT, apart from the constant
// bond energies.
TEST_F(GentopTest, GromacsTopology)
{
    std::map<std::string, std::string> files = { { "-p", "acetone.top" }, { "-c", "acetone.pdb" } };
    run("forcefields/ACS-g1.xml", "acetone.sdf", &files);
    const auto top = readTopology(files["-p"]);
    checkBondeds(top);
    for (const char *s : { "defaults", "atomtypes", "moleculetype", "atoms", "bonds", "angles", "dihedrals" })
    {
        EXPECT_FALSE(section(top, s).empty()) << s;
    }
    auto atoms = section(top, "atoms");
    ASSERT_EQ(10u, atoms.size());
    double qtot = 0;
    for (const auto &a : atoms)
    {
        qtot += std::stod(a.fields[6]);
    }
    // The charges have six significant digits
    EXPECT_NEAR(0, qtot, 1e-5);
    EXPECT_EQ(9u, section(top, "bonds").size());
    // The same exclusions as GROMACS generates from the bonds
    EXPECT_FALSE(exclusionPairs(top).empty());
    EXPECT_EQ(expectedExclusionPairs(top), exclusionPairs(top));
    ForceField pd;
    readForceField(fileManager().getInputFilePath("forcefields/ACS-g1.xml"), &pd);
    const auto angles = section(top, "angles");
    EXPECT_EQ(15u, angles.size());
    for (const auto &a : angles)
    {
        auto &p = parameters(pd, InteractionType::ANGLES, a.comment);
        EXPECT_NEAR(p.find("angle")->second.value(), std::stod(a.fields[4]), 1e-4) << a.comment;
        EXPECT_NEAR(p.find("kt")->second.value(), std::stod(a.fields[5]), 1e-4) << a.comment;
    }
    for (const auto &d : section(top, "dihedrals"))
    {
        if (std::stoi(d.fields[4]) != 1)
        {
            continue;
        }
        auto &p = parameters(pd, InteractionType::PROPER_DIHEDRALS, d.comment);
        EXPECT_NEAR(p.find("phi0")->second.value(), std::stod(d.fields[5]), 1e-4) << d.comment;
        EXPECT_NEAR(p.find("kp")->second.value(), std::stod(d.fields[6]), 1e-4) << d.comment;
        EXPECT_EQ(std::lround(p.find("mult")->second.value()), std::stol(d.fields[7])) << d.comment;
    }
    // Lennard-Jones with sigma and epsilon of the atom types, and those of
    // the pairs as computed by ACT
    auto defaults = section(top, "defaults");
    ASSERT_EQ(1u, defaults.size());
    const std::vector<std::string> expected = { "1", "3", "no", "1", "1" };
    EXPECT_EQ(expected, defaults[0].fields);
    for (const auto &a : section(top, "atomtypes"))
    {
        ASSERT_EQ(7u, a.fields.size()) << a.fields[0];
        EXPECT_TRUE(a.fields[4] == "A" || a.fields[4] == "S" || a.fields[4] == "V") << a.fields[0];
    }
    auto &vdw   = pd.findForcesConst(InteractionType::VDW);
    const auto pairs = section(top, "nonbond_params");
    EXPECT_FALSE(pairs.empty());
    for (const auto &np : pairs)
    {
        ASSERT_EQ(5u, np.fields.size());
        const auto vi = pd.findParticleType(np.fields[0])->interactionTypeToIdentifier(InteractionType::VDW);
        const auto vj = pd.findParticleType(np.fields[1])->interactionTypeToIdentifier(InteractionType::VDW);
        auto &p = vdw.findParameterMapConst(Identifier({ vi.id(), vj.id() }, { 1 }, CanSwap::Yes));
        EXPECT_NEAR(p.find("sigma")->second.internalValue(), std::stod(np.fields[3]), 1e-5) << np.fields[0] << " " << np.fields[1];
        EXPECT_NEAR(p.find("epsilon")->second.internalValue(), std::stod(np.fields[4]), 1e-5) << np.fields[0] << " " << np.fields[1];
    }
    // The coordinates of all atoms, with the names in the topology
    std::ifstream            pdb(files["-c"]);
    std::vector<std::string> names;
    for (std::string line; std::getline(pdb, line); )
    {
        if (line.rfind("ATOM", 0) == 0 || line.rfind("HETATM", 0) == 0)
        {
            std::istringstream name(line.substr(12, 4));
            names.emplace_back("");
            name >> names.back();
        }
    }
    ASSERT_EQ(10u, names.size());
    for (size_t i = 0; i < atoms.size(); i++)
    {
        EXPECT_EQ(names[i], atoms[i].fields[4]);
    }
}

// Test: The shells are excluded from their core and have the same
// exclusions as their core
// Test: The particles with their charges and coordinates in JSON format,
// for programs that show the molecule and its charge distribution
TEST_F(GentopTest, Json)
{
    std::map<std::string, std::string> files = { { "-json", "acetone.json" }, { "-c", "acetone.pdb" } };
    run("forcefields/ACS-pg1.xml", "acetone.sdf", &files);
    std::ifstream in(files["-json"]);
    ASSERT_TRUE(in.good()) << "Cannot open " << files["-json"];
    const auto doc = nlohmann::json::parse(in, nullptr, false);
    ASSERT_TRUE(doc.is_object());
    ASSERT_TRUE(doc.contains("gentop"));
    const auto &mols = doc["gentop"]["molecules"];
    ASSERT_TRUE(mols.is_array());
    ASSERT_EQ(1U, mols.size());
    const auto &mol = mols[0];
    EXPECT_EQ("C3H6O", mol["molecule"].value("formula", ""));
    const auto &particles = mol["molecule"]["particles"];
    // Ten atoms, each with a shell
    ASSERT_EQ(20U, particles.size());
    EXPECT_EQ(9U, mol["molecule"]["bonds"].size());
    EXPECT_EQ("nm", mol["coordinates"].value("unit", ""));
    const auto &x = mol["coordinates"]["positions"];
    ASSERT_TRUE(x.is_array());
    ASSERT_EQ(particles.size(), x.size());
    double qtot = 0;
    for (size_t i = 0; i < particles.size(); i++)
    {
        ASSERT_TRUE(particles[i]["charge"].is_number());
        qtot += particles[i]["charge"].get<double>();
        ASSERT_EQ(3U, x[i].size());
        if (particles[i].value("particletype", "") == "Shell")
        {
            // A shell is close to its atom
            const int parent = particles[i]["parents"][0].get<int>();
            double    d2     = 0;
            for (int m = 0; m < 3; m++)
            {
                d2 += std::pow(x[i][m].get<double>() - x[parent][m].get<double>(), 2);
            }
            EXPECT_LT(std::sqrt(d2), 0.05) << "shell " << i;
        }
    }
    EXPECT_NEAR(0.0, qtot, 1e-4);
    // The charges are those of the topology
    std::map<std::string, std::string> topFiles = { { "-p", "acetone.top" } };
    run("forcefields/ACS-pg1.xml", "acetone.sdf", &topFiles);
    const auto atoms = section(readTopology(topFiles["-p"]), "atoms");
    ASSERT_EQ(particles.size(), atoms.size());
    for (size_t i = 0; i < atoms.size(); i++)
    {
        // The charge is the seventh field of a line in the atoms section
        EXPECT_NEAR(std::stod(atoms[i].fields[6]), particles[i]["charge"].get<double>(), 1e-5) << "particle " << i;
    }
}

// Test: Without the option no JSON file is written
TEST_F(GentopTest, NoJsonByDefault)
{
    std::remove("gentop.json");
    std::map<std::string, std::string> files = { { "-c", "acetone.pdb" } };
    run("forcefields/ACS-g1.xml", "acetone.sdf", &files);
    EXPECT_FALSE(std::ifstream("gentop.json").good());
}

TEST_F(GentopTest, GromacsTopologyShells)
{
    std::map<std::string, std::string> files = { { "-p", "acetone.top" } };
    run("forcefields/ACS-pg1.xml", "acetone.sdf", &files);
    const auto top = readTopology(files["-p"]);
    ASSERT_EQ(20u, section(top, "atoms").size());
    ASSERT_EQ(10u, section(top, "polarization").size());
    EXPECT_EQ(expectedExclusionPairs(top), exclusionPairs(top));
}

//! \return the total charge of each atom with its shells, in the order of the atoms
static std::vector<double> atomCharges(const Topology &top)
{
    const auto atoms = section(top, "atoms");
    std::vector<int> core(atoms.size() + 1);
    for (size_t i = 0; i <= atoms.size(); i++)
    {
        core[i] = i;
    }
    for (const auto &p : section(top, "polarization"))
    {
        core[std::stoi(p.fields[1])] = std::stoi(p.fields[0]);
    }
    std::map<int, double> q;
    for (const auto &a : atoms)
    {
        q[core[std::stoi(a.fields[0])]] += std::stod(a.fields[6]);
    }
    std::vector<double> charges;
    for (const auto &qq : q)
    {
        charges.push_back(qq.second);
    }
    return charges;
}

// Test: The charges of quantum chemistry from the input, with and without
// shells, which take their charge from their core
TEST_F(GentopTest, ChargesRead)
{
    MsgHandler           msghandler;
    std::vector<MolProp> mps;
    auto molpropFile = fileManager().getInputFilePath("molprop/molprop.xml");
    MolPropRead(&msghandler, molpropFile.c_str(), &mps);
    std::vector<double> mulliken;
    for (const auto &mp : mps)
    {
        if (mp.getMolname() == "water")
        {
            for (const auto &ca : mp.findExperimentConst(JobType::OPT)->calcAtomConst())
            {
                EXPECT_TRUE(ca.hasCharge("qMulliken"));
                mulliken.push_back(ca.charge("qMulliken"));
            }
        }
    }
    ASSERT_EQ(3u, mulliken.size());
    for (const char *ffName : { "forcefields/ACS-g1.xml", "forcefields/ACS-pg1.xml" })
    {
        std::map<std::string, std::string> files = { { "-p", "water.top" } };
        run(ffName, { { "-charges", molpropFile }, { "-db", "water" }, { "-qqm", "qMulliken" } }, &files);
        auto charges = atomCharges(readTopology(files["-p"]));
        ASSERT_EQ(mulliken.size(), charges.size()) << ffName;
        for (size_t i = 0; i < charges.size(); i++)
        {
            EXPECT_NEAR(mulliken[i], charges[i], 1e-5) << ffName << " atom " << i;
        }
    }
}

// Test: Custom charges, of which there must be one for each particle.
// The space keeps the command line parser from taking the charges for an option.
TEST_F(GentopTest, ChargesCustom)
{
    auto molpropFile = fileManager().getInputFilePath("molprop/molprop.xml");
    std::map<std::string, std::string> files = { { "-p", "water.top" } };
    run("forcefields/ACS-g1.xml", { { "-charges", molpropFile }, { "-db", "water" }, { "-qcustom", " -0.8 0.4 0.4" } }, &files);
    std::vector<double> expected = { -0.8, 0.4, 0.4 };
    auto charges = atomCharges(readTopology(files["-p"]));
    ASSERT_EQ(expected.size(), charges.size());
    for (size_t i = 0; i < charges.size(); i++)
    {
        EXPECT_NEAR(expected[i], charges[i], 1e-6) << "atom " << i;
    }
    files = { { "-p", "water2.top" } };
    EXPECT_NE(0, status("forcefields/ACS-g1.xml", { { "-charges", molpropFile }, { "-db", "water" }, { "-qcustom", " -0.8 0.8" } }, &files));
}

// Test: The charges of the particle types in the force field
TEST_F(GentopTest, ChargesNone)
{
    std::map<std::string, std::string> files = { { "-p", "water.top" } };
    run("forcefields/SPCE.xml",
        { { "-f", fileManager().getInputFilePath("molecules/water_dimer.pdb") }, { "-qalg", "None" } }, &files);
    // The two molecules are the same and share a molecule type
    std::vector<double> expected = { -0.8476, 0.4238, 0.4238 };
    const auto top = readTopology(files["-p"]);
    auto charges = atomCharges(top);
    ASSERT_EQ(expected.size(), charges.size());
    for (size_t i = 0; i < charges.size(); i++)
    {
        EXPECT_NEAR(expected[i], charges[i], 1e-6) << "atom " << i;
    }
    const auto molecules = section(top, "molecules");
    ASSERT_EQ(1u, molecules.size());
    EXPECT_EQ("2", molecules[0].fields[1]);
}

//! A particle in a PDB file
struct PdbParticle
{
    //! The name
    std::string name;
    //! The position (nm)
    double      x[3];
};

//! \return the particles of a PDB file
std::vector<PdbParticle> readPdbParticles(const std::string &fileName)
{
    std::vector<PdbParticle> particles;
    std::ifstream            in(fileName);
    std::string              line;
    while (std::getline(in, line))
    {
        if (line.size() >= 54 && (line.compare(0, 4, "ATOM") == 0 || line.compare(0, 6, "HETATM") == 0))
        {
            PdbParticle p;
            std::istringstream name(line.substr(12, 4));
            name >> p.name;
            for (int m = 0; m < 3; m++)
            {
                p.x[m] = 0.1*std::stod(line.substr(30 + 8*m, 8));
            }
            particles.push_back(p);
        }
    }
    return particles;
}

//! A molecule type of a topology
struct MoleculeType
{
    //! The name
    std::string                                 name;
    //! The names of the particles
    std::vector<std::string>                    atoms;
    //! The lines of each section with virtual sites
    std::map<std::string, std::vector<TopLine>> vsites;
};

//! \return the molecule types of a topology
std::vector<MoleculeType> moleculeTypes(const Topology &top)
{
    std::vector<MoleculeType> types;
    for (const auto &s : top)
    {
        if (s.first == "moleculetype")
        {
            MoleculeType mt;
            if (!s.second.empty())
            {
                mt.name = s.second[0].fields[0];
            }
            types.push_back(mt);
        }
        else if (types.empty())
        {
            continue;
        }
        else if (s.first == "atoms")
        {
            for (const auto &a : s.second)
            {
                types.back().atoms.push_back(a.fields[4]);
            }
        }
        else if (s.first.compare(0, 13, "virtual_sites") == 0)
        {
            auto &lines = types.back().vsites[s.first];
            lines.insert(lines.end(), s.second.begin(), s.second.end());
        }
    }
    return types;
}

/*! \brief Construct a virtual site as GROMACS does
 *
 * The equations of the GROMACS reference manual for the virtual sites
 * on one, two and three atoms and for the center of weights.
 * \param[in]  directive The section of the topology
 * \param[in]  line      The line of the site
 * \param[in]  x         The particles of the molecule
 * \param[out] site      The index of the site in the molecule
 * \param[out] xs        The position (nm)
 * \return whether the line could be used
 */
bool constructGromacsSite(const std::string              &directive,
                          const TopLine                  &line,
                          const std::vector<PdbParticle> &x,
                          size_t                         *site,
                          double                          xs[3])
{
    const auto &f = line.fields;
    const auto atom = [&](size_t field) { return x[std::stoul(f[field]) - 1].x; };
    *site = std::stoul(f[0]) - 1;
    if (directive == "virtual_sitesn")
    {
        // The site, function 3 for the center of weights, pairs of atom and weight
        if (f.size() < 4 || f[1] != "3" || f.size() % 2 != 0)
        {
            return false;
        }
        double wsum = 0;
        xs[0] = xs[1] = xs[2] = 0;
        for (size_t k = 2; k < f.size(); k += 2)
        {
            double w = std::stod(f[k + 1]);
            wsum    += w;
            for (int m = 0; m < 3; m++)
            {
                xs[m] += w*atom(k)[m];
            }
        }
        for (int m = 0; m < 3; m++)
        {
            xs[m] /= wsum;
        }
        return true;
    }
    size_t nat = directive.back() - '0';
    if (nat < 1 || nat > 3 || f.size() < nat + 2)
    {
        return false;
    }
    int  func  = std::stoi(f[nat + 1]);
    std::vector<double> p;
    for (size_t k = nat + 2; k < f.size(); k++)
    {
        p.push_back(std::stod(f[k]));
    }
    const double *xi = atom(1);
    if (nat == 1 && func == 1)
    {
        for (int m = 0; m < 3; m++)
        {
            xs[m] = xi[m];
        }
        return true;
    }
    const double *xj = atom(2);
    double        rij[3];
    for (int m = 0; m < 3; m++)
    {
        rij[m] = xj[m] - xi[m];
    }
    if (nat == 2 && p.size() == 1)
    {
        // The second function has a distance from the first atom
        double scale = func == 1 ? p[0] : p[0]/std::sqrt(rij[0]*rij[0] + rij[1]*rij[1] + rij[2]*rij[2]);
        for (int m = 0; m < 3; m++)
        {
            xs[m] = xi[m] + scale*rij[m];
        }
        return func == 1 || func == 2;
    }
    if (nat != 3)
    {
        return false;
    }
    const double *xk = atom(3);
    double        rik[3], rjk[3];
    for (int m = 0; m < 3; m++)
    {
        rik[m] = xk[m] - xi[m];
        rjk[m] = xk[m] - xj[m];
    }
    if (func == 1 && p.size() == 2)
    {
        for (int m = 0; m < 3; m++)
        {
            xs[m] = xi[m] + p[0]*rij[m] + p[1]*rik[m];
        }
        return true;
    }
    if (func == 2 && p.size() == 2)
    {
        // At a distance from the first atom, towards a point between the other two
        double t[3], t2 = 0;
        for (int m = 0; m < 3; m++)
        {
            t[m] = rij[m] + p[0]*rjk[m];
            t2  += t[m]*t[m];
        }
        for (int m = 0; m < 3; m++)
        {
            xs[m] = xi[m] + p[1]*t[m]/std::sqrt(t2);
        }
        return true;
    }
    if (func == 4 && p.size() == 3)
    {
        // Out of the plane of the three atoms
        const double cross[3] = { rij[1]*rik[2] - rij[2]*rik[1],
                                  rij[2]*rik[0] - rij[0]*rik[2],
                                  rij[0]*rik[1] - rij[1]*rik[0] };
        for (int m = 0; m < 3; m++)
        {
            xs[m] = xi[m] + p[0]*rij[m] + p[1]*rik[m] + p[2]*cross[m];
        }
        return true;
    }
    return false;
}

/*! \brief Check the virtual sites of a topology against the structure of ACT
 *
 * Each site of each molecule is constructed as GROMACS does it, from the
 * atoms in the structure, and has to be where ACT put a site of that
 * molecule. Sites of the same type in a molecule may be numbered
 * differently in ACT.
 * \param[in] top The topology
 * \param[in] x   The particles of the structure, with the virtual sites
 * \return the number of sites of each section
 */
std::map<std::string, size_t> checkVirtualSites(const Topology                 &top,
                                                const std::vector<PdbParticle> &x)
{
    std::map<std::string, size_t> nsites;
    const auto types  = moleculeTypes(top);
    size_t     offset = 0;
    for (const auto &mol : section(top, "molecules"))
    {
        const MoleculeType *mt = nullptr;
        for (const auto &t : types)
        {
            if (t.name == mol.fields[0])
            {
                mt = &t;
            }
        }
        if (nullptr == mt)
        {
            ADD_FAILURE() << "No molecule type " << mol.fields[0];
            return nsites;
        }
        for (int n = 0; n < std::stoi(mol.fields[1]); n++)
        {
            if (offset + mt->atoms.size() > x.size())
            {
                ADD_FAILURE() << "More particles in the topology than in the structure";
                return nsites;
            }
            const std::vector<PdbParticle> xmol(x.begin() + offset, x.begin() + offset + mt->atoms.size());
            std::set<size_t>               used;
            for (const auto &vs : mt->vsites)
            {
                for (const auto &line : vs.second)
                {
                    size_t site;
                    double xs[3];
                    if (!constructGromacsSite(vs.first, line, xmol, &site, xs))
                    {
                        ADD_FAILURE() << "Site without function of GROMACS in " << vs.first << " of " << mt->name;
                        continue;
                    }
                    nsites[vs.first] += 1;
                    // The site of ACT with this name that is closest
                    double dmin  = 1e9;
                    size_t found = site;
                    for (size_t k = 0; k < xmol.size(); k++)
                    {
                        if (mt->atoms[k] != mt->atoms[site] || used.count(k) > 0)
                        {
                            continue;
                        }
                        double d2 = 0;
                        for (int m = 0; m < 3; m++)
                        {
                            d2 += (xmol[k].x[m] - xs[m])*(xmol[k].x[m] - xs[m]);
                        }
                        if (d2 < dmin)
                        {
                            dmin  = d2;
                            found = k;
                        }
                    }
                    used.insert(found);
                    // The structure has three decimals in Angstrom
                    EXPECT_LT(std::sqrt(dmin), 3e-4) << vs.first << " site " << site + 1 << " of " << mt->name;
                }
            }
            offset += mt->atoms.size();
        }
    }
    EXPECT_EQ(x.size(), offset);
    return nsites;
}

// Test: The virtual sites in the topology are where ACT has them, when
// constructed as GROMACS does it: out of the plane of water (TIP5P), on
// the bisector with a shell (SWM4-NDP), at a fixed distance from the
// oxygen atom, and on one and on two atoms of hydrogen halides. The
// names of the particles are those in the structure file.
TEST_F(GentopTest, GromacsTopologyVirtualSites)
{
    struct Case
    {
        //! Force field
        std::string                   ff;
        //! Structure
        std::string                   molecule;
        //! Without generating charges
        bool                          qalgNone;
        //! The number of sites of each section
        std::map<std::string, size_t> nsites;
    };
    const std::vector<Case> cases = {
        { "forcefields/TIP5P.xml", "water_dimer.pdb", true, { { "virtual_sites3", 4 } } },
        { "forcefields/SWM4-NDP.xml", "water_dimer.pdb", true, { { "virtual_sites3", 2 } } },
        { "forcefields/ACS-v3fds.xml", "water_dimer.pdb", false, { { "virtual_sites3", 2 } } },
        { "forcefields/HF-vsite2fd.xml", "hydrogen-fluoride#hydrogen-fluoride.pdb", true, { { "virtual_sites2", 2 } } },
        { "forcefields/hh-intra.xml", "hydrogen-bromide#hydrogen-fluoride.pdb", false,
          { { "virtual_sites1", 4 }, { "virtual_sites2", 2 } } }
    };
    for (const auto &c : cases)
    {
        std::map<std::string, std::string> files = { { "-p", "sites.top" }, { "-c", "sites.pdb" } };
        std::vector<std::pair<std::string, std::string>> input = {
            { "-f", fileManager().getInputFilePath("molecules/" + c.molecule) }, { "-ws", "" }
        };
        if (c.qalgNone)
        {
            input.emplace_back("-qalg", "None");
        }
        run(c.ff, input, &files);
        const auto top = readTopology(files["-p"]);
        const auto x   = readPdbParticles(files["-c"]);
        EXPECT_EQ(c.nsites, checkVirtualSites(top, x)) << c.ff;
        // The names, in the order of the particles
        size_t i = 0;
        const auto types = moleculeTypes(top);
        for (const auto &mol : section(top, "molecules"))
        {
            for (const auto &t : types)
            {
                for (int n = 0; t.name == mol.fields[0] && n < std::stoi(mol.fields[1]); n++)
                {
                    for (const auto &name : t.atoms)
                    {
                        ASSERT_LT(i, x.size()) << c.ff;
                        EXPECT_EQ(x[i].name, name) << c.ff << " particle " << i + 1;
                        EXPECT_LE(name.size(), 4u) << c.ff;
                        i++;
                    }
                }
            }
        }
        EXPECT_EQ(x.size(), i) << c.ff;
    }
}

// Test: The functions and parameters of the virtual sites. In ACT the
// site is the last particle and the central atom of three the second, in
// GROMACS the site is first, followed by the central atom.
TEST_F(GentopTest, GromacsTopologyVirtualSiteFunctions)
{
    {
        // Issue 297: a site at a fixed distance from the first of two
        // atoms is function 2
        std::map<std::string, std::string> files = { { "-p", "hf.top" } };
        run("forcefields/HF-vsite2fd.xml",
            { { "-f", fileManager().getInputFilePath("molecules/hydrogen-fluoride.sdf") }, { "-qalg", "None" } }, &files);
        const auto vs = section(readTopology(files["-p"]), "virtual_sites2");
        ASSERT_EQ(1u, vs.size());
        ASSERT_EQ(5u, vs[0].fields.size());
        // The site is the third particle, on H towards F
        EXPECT_EQ("3", vs[0].fields[0]);
        EXPECT_EQ("2", vs[0].fields[3]);
        EXPECT_NEAR(0.0808, std::stod(vs[0].fields[4]), 1e-9);
    }
    {
        // Out of the plane: function 4 with the oxygen atom first and both
        // signs of the last parameter
        std::map<std::string, std::string> files = { { "-p", "tip5p.top" } };
        run("forcefields/TIP5P.xml",
            { { "-f", fileManager().getInputFilePath("molecules/water.sdf") }, { "-qalg", "None" } }, &files);
        const auto top = readTopology(files["-p"]);
        const auto vs  = section(top, "virtual_sites3");
        ASSERT_EQ(2u, vs.size());
        const auto atoms = section(top, "atoms");
        double     csum  = 0;
        for (const auto &v : vs)
        {
            ASSERT_EQ(8u, v.fields.size());
            EXPECT_EQ("4", v.fields[4]);
            EXPECT_EQ("ow", atoms[std::stoi(v.fields[1]) - 1].fields[1]);
            EXPECT_EQ(v.fields[5], v.fields[6]);
            EXPECT_GT(std::abs(std::stod(v.fields[7])), 1);
            csum += std::stod(v.fields[7]);
        }
        EXPECT_NEAR(0, csum, 1e-9);
    }
}

// Test: A site on four atoms is the center of weights of GROMACS, which
// has no negative weights: with those the topology has the site without
// parameters, such that GROMACS does not accept it.
TEST_F(GentopTest, GromacsTopologyVirtualSiteFourAtoms)
{
    for (double a : { 0.2, -0.2 })
    {
        // Ammonia needs a bond and an angle that the force field lacks
        ForceField pd;
        readForceField(fileManager().getInputFilePath("forcefields/ACS-pg-vs3.xml"), &pd);
        const auto morse = [](double value)
        {
            return ForceFieldParameter(value == 101 ? "pm" : (value == 20 ? "1/nm" : "kJ/mol"), value, 0, 1,
                                       0, 2*value + 1, Mutability::Bounded, true, true);
        };
        auto *bonds = pd.findForces(InteractionType::BONDS);
        const Identifier nh({ "h_b", "n3_b" }, { 1 }, CanSwap::Yes);
        bonds->addParameter(nh, "D0", morse(0));
        bonds->addParameter(nh, "De", morse(400));
        bonds->addParameter(nh, "beta", morse(20));
        bonds->addParameter(nh, "bondlength", morse(101));
        auto *angles = pd.findForces(InteractionType::ANGLES);
        const Identifier hnh({ "h_b", "n3_b", "h_b" }, { 1, 1 }, CanSwap::Yes);
        angles->addParameter(hnh, "angle",
                             ForceFieldParameter("degree", 107, 0, 1, 90, 120, Mutability::Bounded, true, true));
        angles->addParameter(hnh, "kt",
                             ForceFieldParameter("kJ/mol/rad2", 300, 0, 1, 100, 500, Mutability::Bounded, true, true));
        auto *vs4 = pd.findForces(InteractionType::VSITE4S3);
        ASSERT_EQ(1u, vs4->parametersConst().size());
        const auto id = vs4->parametersConst().begin()->first;
        vs4->findParameterType(id, "vs4s3a")->setValue(a);
        const auto ffName = fileManager().getTemporaryFilePath(gmx::formatString("ammonia%d.xml", a > 0 ? 1 : 0));
        writeForceField(ffName, &pd);

        std::map<std::string, std::string> files = { { "-p", "ammonia.top" }, { "-c", "ammonia.pdb" } };
        run(ffName, { { "-f", fileManager().getInputFilePath("molecules/ammonia.sdf") }, { "-ws", "" } }, &files);
        const auto top = readTopology(files["-p"]);
        if (a > 0)
        {
            const auto vs = section(top, "virtual_sitesn");
            ASSERT_EQ(1u, vs.size());
            ASSERT_EQ(10u, vs[0].fields.size());
            // The central atom has what the three hydrogen atoms leave
            const auto atoms = section(top, "atoms");
            for (size_t k = 2; k < vs[0].fields.size(); k += 2)
            {
                bool nitrogen = atoms[std::stoi(vs[0].fields[k]) - 1].fields[4][0] == 'N';
                EXPECT_NEAR(nitrogen ? 1 - 3*a : a, std::stod(vs[0].fields[k + 1]), 1e-9);
            }
            const std::map<std::string, size_t> expected = { { "virtual_sitesn", 1 } };
            EXPECT_EQ(expected, checkVirtualSites(top, readPdbParticles(files["-c"])));
        }
        else
        {
            EXPECT_TRUE(section(top, "virtual_sitesn").empty());
            const auto vs = section(top, "virtual_sites3");
            ASSERT_EQ(1u, vs.size());
            EXPECT_EQ(1u, vs[0].fields.size());
        }
    }
}

// Test: The polarization of the shells: the polarizability of the force
// field in nm^3 for core and shell, and with a force constant for the
// anharmonic term the anharmonic polarization of GROMACS
TEST_F(GentopTest, GromacsTopologyPolarization)
{
    {
        std::map<std::string, std::string> files = { { "-p", "swm4.top" } };
        run("forcefields/SWM4-NDP.xml",
            { { "-f", fileManager().getInputFilePath("molecules/water.sdf") }, { "-qalg", "None" } }, &files);
        const auto top = readTopology(files["-p"]);
        const auto pol = section(top, "polarization");
        ASSERT_EQ(1u, pol.size());
        ASSERT_EQ(4u, pol[0].fields.size());
        EXPECT_EQ("1", pol[0].fields[2]);
        // 0.978253 A^3 in the force field
        EXPECT_NEAR(0.000978253, std::stod(pol[0].fields[3]), 1e-12);
        const auto atoms = section(top, "atoms");
        EXPECT_EQ('O', atoms[std::stoi(pol[0].fields[0]) - 1].fields[4][0]);
        // The shell has no mass
        EXPECT_EQ(0, std::stod(atoms[std::stoi(pol[0].fields[1]) - 1].fields[7]));
    }
    {
        std::map<std::string, std::string> files = { { "-p", "hyper.top" } };
        run("forcefields/water_hyperpol1.xml", "water.sdf", &files);
        const auto pol = section(readTopology(files["-p"]), "polarization");
        ASSERT_FALSE(pol.empty());
        for (const auto &p : pol)
        {
            ASSERT_EQ(6u, p.fields.size());
            EXPECT_EQ("2", p.fields[2]);
            EXPECT_GT(std::stod(p.fields[3]), 0);
            EXPECT_GT(std::stod(p.fields[5]), 0);
        }
    }
}

// Test: Each compound is a molecule: two compounds that differ get a
// molecule type each, named after the compounds, and compounds that are
// the same molecule with different charges as well.
TEST_F(GentopTest, GromacsTopologyCompounds)
{
    {
        std::map<std::string, std::string> files = { { "-p", "mixed.top" } };
        run("forcefields/hh-intra.xml",
            { { "-f", fileManager().getInputFilePath("molecules/hydrogen-bromide#hydrogen-fluoride.pdb") } }, &files);
        const auto top       = readTopology(files["-p"]);
        const auto types     = moleculeTypes(top);
        const auto molecules = section(top, "molecules");
        ASSERT_EQ(2u, types.size());
        ASSERT_EQ(2u, molecules.size());
        for (size_t i = 0; i < types.size(); i++)
        {
            EXPECT_EQ(types[i].name, molecules[i].fields[0]);
            EXPECT_EQ("1", molecules[i].fields[1]);
            EXPECT_EQ(5u, types[i].atoms.size());
        }
        EXPECT_NE(types[0].name, types[1].name);
        // The residues are numbered from one in each molecule type
        for (const auto &a : section(top, "atoms"))
        {
            EXPECT_EQ("1", a.fields[2]);
        }
    }
    {
        // The charges of the two molecules of a water dimer are not the
        // same in this force field
        std::map<std::string, std::string> files = { { "-p", "dimer.top" } };
        run("forcefields/ACS-g1.xml", "water_dimer.pdb", &files);
        const auto top       = readTopology(files["-p"]);
        const auto types     = moleculeTypes(top);
        const auto molecules = section(top, "molecules");
        ASSERT_EQ(2u, types.size());
        ASSERT_EQ(2u, molecules.size());
        EXPECT_NE(types[0].name, types[1].name);
        EXPECT_EQ(6u, section(top, "atoms").size());
    }
    {
        // An include topology has the molecule types only
        std::map<std::string, std::string> files = { { "-oi", "dimer.itp" } };
        run("forcefields/SPCE.xml",
            { { "-f", fileManager().getInputFilePath("molecules/water_dimer.pdb") }, { "-qalg", "None" } }, &files);
        const auto top = readTopology(files["-oi"]);
        EXPECT_EQ(1u, moleculeTypes(top).size());
        EXPECT_TRUE(section(top, "molecules").empty());
        EXPECT_TRUE(section(top, "defaults").empty());
    }
}

//! \return the comment lines at the top of a topology
std::string topologyHeader(const std::string &fileName)
{
    std::ifstream in(fileName);
    std::string   header, line;
    while (std::getline(in, line) && !line.empty() && line[0] == ';')
    {
        header += line + "\n";
    }
    return header;
}

// Test: The header says what GROMACS does not have of the force field, and
// a bond function that GROMACS lacks is written without parameters, such
// that GROMACS does not accept the topology
TEST_F(GentopTest, GromacsTopologySupport)
{
    {
        std::map<std::string, std::string> files = { { "-p", "spce.top" } };
        run("forcefields/SPCE.xml",
            { { "-f", fileManager().getInputFilePath("molecules/water.sdf") }, { "-qalg", "None" } }, &files);
        const auto header = topologyHeader(files["-p"]);
        EXPECT_EQ(std::string::npos, header.find("WARNING")) << header;
        EXPECT_NE(std::string::npos, header.find("GROMACS has all the interactions")) << header;
        checkBondeds(readTopology(files["-p"]));
    }
    {
        std::map<std::string, std::string> files = { { "-p", "hua.top" } };
        run("forcefields/hh-intra.xml", "hydrogen-fluoride.sdf", &files);
        const auto header = topologyHeader(files["-p"]);
        EXPECT_NE(std::string::npos, header.find("WARNING")) << header;
        for (const char *what : { "COULOMB_GAUSSIAN", "WANG_BUCKINGHAM", "HUA_BONDS" })
        {
            EXPECT_NE(std::string::npos, header.find(what)) << header;
        }
        const auto bonds = section(readTopology(files["-p"]), "bonds");
        ASSERT_EQ(1u, bonds.size());
        EXPECT_EQ(3u, bonds[0].fields.size());
    }
}

// Test: Morse bonds, Urey-Bradley angles and Fourier dihedrals, which are
// the Ryckaert-Bellemans dihedrals of GROMACS
TEST_F(GentopTest, OtherFunctions)
{
    std::map<std::string, std::string> files = { { "-p", "acetone.top" } };
    run("forcefields/ACS-g-dih.xml", "acetone.sdf", &files);
    const auto top = readTopology(files["-p"]);
    checkBondeds(top);
    for (const auto &b : section(top, "bonds"))
    {
        EXPECT_EQ("3", b.fields[2]);
    }
    for (const auto &a : section(top, "angles"))
    {
        EXPECT_EQ("5", a.fields[3]);
    }
    ForceField pd;
    readForceField(fileManager().getInputFilePath("forcefields/ACS-g-dih.xml"), &pd);
    int nfourier = 0;
    for (const auto &d : section(top, "dihedrals"))
    {
        if (std::stoi(d.fields[4]) != 3)
        {
            continue;
        }
        nfourier++;
        auto &p = parameters(pd, InteractionType::PROPER_DIHEDRALS, d.comment);
        for (int k = 0; k < 6; k++)
        {
            const auto c = p.find(gmx::formatString("c%d", k));
            ASSERT_TRUE(c != p.end());
            EXPECT_NEAR(c->second.value(), std::stod(d.fields[5+k]), 1e-4) << d.comment << " c" << k;
        }
    }
    EXPECT_GT(nfourier, 0);
}

//! A position or a vector in double precision, whatever the precision of the build
using DVec = std::array<double, 3>;

//! \return a - b
DVec operator-(const DVec &a, const DVec &b)
{
    return { a[0] - b[0], a[1] - b[1], a[2] - b[2] };
}

//! \return the inner product
double inner(const DVec &a, const DVec &b)
{
    return a[0]*b[0] + a[1]*b[1] + a[2]*b[2];
}

//! \return the outer product
DVec outer(const DVec &a, const DVec &b)
{
    return { a[1]*b[2] - a[2]*b[1], a[2]*b[0] - a[0]*b[2], a[0]*b[1] - a[1]*b[0] };
}

//! \return the length
double length(const DVec &a)
{
    return std::sqrt(inner(a, a));
}

//! \return the angle between two vectors in radians
double vectorAngle(const DVec &a, const DVec &b)
{
    return std::atan2(length(outer(a, b)), inner(a, b));
}

/*! \brief The dihedral angle of four positions in the convention of GROMACS
 * \return the angle between the planes i, j, k and j, k, l in radians, zero
 *         for cis, with the sign of the IUPAC convention
 */
double dihedralAngle(const DVec &xi, const DVec &xj, const DVec &xk, const DVec &xl)
{
    const DVec rij = xi - xj;
    const DVec rkj = xk - xj;
    const DVec rkl = xk - xl;
    const DVec m   = outer(rij, rkj);
    const DVec n   = outer(rkj, rkl);
    const auto phi = vectorAngle(m, n);
    return inner(rij, n) < 0 ? -phi : phi;
}

/*! \brief The energies of a molecule from a GROMACS topology
 *
 * The functions are those of the reference manual of GROMACS, with the
 * parameters in the order and the units of the topology:
 * - bonds 1: k (r - b)^2/2 with b, k
 * - bonds 3: D (1 - exp(-beta (r - b)))^2 with b, D, beta
 * - angles 1: k (theta - theta0)^2/2 with theta0, k
 * - angles 3: k (rij - r1)(rkj - r2) with r1, r2, k
 * - angles 4: k (rik - r3)(rij - r1 + rkj - r2) with r1, r2, r3, k
 * - angles 5: k (theta - theta0)^2/2 + kub (rik - r13)^2/2 with theta0, k, r13, kub
 * - angles 6: the sum of Cn (theta - theta0)^n with theta0, C0 to C4
 * - angles 9: k |xj - a xi - (1 - a) xk|^2/2 with a, k
 * - dihedrals 1: k (1 + cos(n phi - phis)) with phis, k, n
 * - dihedrals 2: k (xi - xi0)^2/2 with xi0, k
 * - dihedrals 3: the sum of Cn cos^n(phi - 180) with C0 to C5
 * - Lennard-Jones 4 epsilon ((sigma/r)^12 - (sigma/r)^6) with sigma and
 *   epsilon of nonbond_params and the Coulomb energy of the charges of
 *   the atoms, for all pairs that are not excluded by the exclusions and
 *   by the bonds, see expectedExclusionPairs.
 * Angles are in degrees in the topology.
 * \param[in]  top       The topology
 * \param[in]  x         The positions of all particles (nm)
 * \param[out] functions The sections and function numbers that are used, as "bonds 1"
 * \param[out] vdwRounding What the six digits of sigma and epsilon in the
 *                         topology can change in the van der Waals energy (kJ/mol)
 * \return the energy of each interaction type of ACT (kJ/mol)
 */
std::map<InteractionType, double> gromacsEnergies(const Topology          &top,
                                                  const std::vector<DVec> &x,
                                                  std::set<std::string>   *functions,
                                                  double                  *vdwRounding)
{
    *vdwRounding = 0;
    std::map<InteractionType, double> energies;
    const double                      deg2rad = M_PI/180;
    // The parameters of a line after the atoms and the function
    const auto params = [](const TopLine &line, size_t natoms, size_t nparams)
    {
        std::vector<double> p;
        EXPECT_EQ(natoms + 1 + nparams, line.fields.size()) << line.comment;
        for (size_t k = natoms + 1; k < line.fields.size(); k++)
        {
            p.push_back(std::stod(line.fields[k]));
        }
        p.resize(nparams, 0.0);
        return p;
    };
    // The positions of the first atoms of a line
    const auto positions = [&x](const TopLine &line, size_t natoms)
    {
        std::vector<DVec> xx;
        for (size_t k = 0; k < natoms; k++)
        {
            xx.push_back(x.at(std::stoi(line.fields.at(k)) - 1));
        }
        return xx;
    };
    for (const auto &b : section(top, "bonds"))
    {
        const auto   xx   = positions(b, 2);
        const double r    = length(xx[0] - xx[1]);
        const int    func = std::stoi(b.fields[2]);
        functions->insert("bonds " + b.fields[2]);
        if (1 == func)
        {
            const auto p = params(b, 2, 2);
            energies[InteractionType::BONDS] += 0.5*p[1]*(r - p[0])*(r - p[0]);
        }
        else if (3 == func)
        {
            const auto   p = params(b, 2, 3);
            const double e = 1 - std::exp(-p[2]*(r - p[0]));
            energies[InteractionType::BONDS] += p[1]*e*e;
        }
        else
        {
            ADD_FAILURE() << "No function for bonds " << func;
        }
    }
    for (const auto &a : section(top, "angles"))
    {
        const auto   xx    = positions(a, 3);
        const double rij   = length(xx[0] - xx[1]);
        const double rkj   = length(xx[2] - xx[1]);
        const double rik   = length(xx[0] - xx[2]);
        const double theta = vectorAngle(xx[0] - xx[1], xx[2] - xx[1]);
        const int    func  = std::stoi(a.fields[3]);
        functions->insert("angles " + a.fields[3]);
        if (1 == func)
        {
            const auto   p  = params(a, 3, 2);
            const double dt = theta - deg2rad*p[0];
            energies[InteractionType::ANGLES] += 0.5*p[1]*dt*dt;
        }
        else if (3 == func)
        {
            const auto p = params(a, 3, 3);
            energies[InteractionType::ANGLES] += p[2]*(rij - p[0])*(rkj - p[1]);
        }
        else if (4 == func)
        {
            const auto p = params(a, 3, 4);
            energies[InteractionType::ANGLES] += p[3]*(rik - p[2])*(rij - p[0] + rkj - p[1]);
        }
        else if (5 == func)
        {
            const auto   p  = params(a, 3, 4);
            const double dt = theta - deg2rad*p[0];
            energies[InteractionType::ANGLES] += 0.5*p[1]*dt*dt + 0.5*p[3]*(rik - p[2])*(rik - p[2]);
        }
        else if (6 == func)
        {
            const auto   p  = params(a, 3, 6);
            const double dt = theta - deg2rad*p[0];
            for (int n = 0; n < 5; n++)
            {
                energies[InteractionType::ANGLES] += p[1+n]*std::pow(dt, n);
            }
        }
        else if (9 == func)
        {
            const auto p = params(a, 3, 2);
            DVec       dr;
            for (int m = 0; m < 3; m++)
            {
                dr[m] = xx[1][m] - p[0]*xx[0][m] - (1 - p[0])*xx[2][m];
            }
            energies[InteractionType::LINEAR_ANGLES] += 0.5*p[1]*inner(dr, dr);
        }
        else
        {
            ADD_FAILURE() << "No function for angles " << func;
        }
    }
    for (const auto &d : section(top, "dihedrals"))
    {
        const auto   xx   = positions(d, 4);
        const double phi  = dihedralAngle(xx[0], xx[1], xx[2], xx[3]);
        const int    func = std::stoi(d.fields[4]);
        functions->insert("dihedrals " + d.fields[4]);
        if (1 == func)
        {
            const auto p = params(d, 4, 3);
            energies[InteractionType::PROPER_DIHEDRALS] += p[1]*(1 + std::cos(p[2]*phi - deg2rad*p[0]));
        }
        else if (2 == func)
        {
            const auto p  = params(d, 4, 2);
            double     dp = phi - deg2rad*p[0];
            // Between -180 and 180 degrees
            dp -= 2*M_PI*std::round(dp/(2*M_PI));
            energies[InteractionType::IMPROPER_DIHEDRALS] += 0.5*p[1]*dp*dp;
        }
        else if (3 == func)
        {
            const auto   p      = params(d, 4, 6);
            const double cospsi = std::cos(phi - M_PI);
            for (int n = 0; n < 6; n++)
            {
                energies[InteractionType::PROPER_DIHEDRALS] += p[n]*std::pow(cospsi, n);
            }
        }
        else
        {
            ADD_FAILURE() << "No function for dihedrals " << func;
        }
    }
    // The pairs that are not excluded
    const auto atoms = section(top, "atoms");
    EXPECT_EQ(x.size(), atoms.size());
    auto       excluded  = exclusionPairs(top);
    const auto generated = expectedExclusionPairs(top);
    excluded.insert(generated.begin(), generated.end());
    std::map<std::pair<std::string, std::string>, std::pair<double, double>> lj;
    for (const auto &np : section(top, "nonbond_params"))
    {
        const std::pair<double, double> sigmaEpsilon = { std::stod(np.fields[3]), std::stod(np.fields[4]) };
        lj[{ np.fields[0], np.fields[1] }] = sigmaEpsilon;
        lj[{ np.fields[1], np.fields[0] }] = sigmaEpsilon;
    }
    // The charge is the last but one field: the residue name can be empty
    const auto charge = [](const TopLine &atom)
    {
        return std::stod(atom.fields.at(atom.fields.size() - 2));
    };
    // The electric conversion factor of GROMACS (kJ nm/mol e^2)
    const double one4PiEps0 = 138.935458;
    for (size_t i = 0; i < atoms.size(); i++)
    {
        for (size_t j = i + 1; j < atoms.size(); j++)
        {
            if (excluded.count({ static_cast<int>(i + 1), static_cast<int>(j + 1) }) > 0)
            {
                continue;
            }
            const double r = length(x[i] - x[j]);
            energies[InteractionType::ELECTROSTATICS] += one4PiEps0*charge(atoms[i])*charge(atoms[j])/r;
            const auto pair = lj.find({ atoms[i].fields[1], atoms[j].fields[1] });
            if (pair != lj.end())
            {
                const double sr6 = std::pow(pair->second.first/r, 6);
                energies[InteractionType::VDW] += 4*pair->second.second*(sr6*sr6 - sr6);
                // A relative change of 5e-6 of sigma and of epsilon at most
                *vdwRounding += 5e-6*4*pair->second.second*(13*sr6*sr6 + 7*sr6);
            }
        }
    }
    return energies;
}

//! A molecule and a force field for the energies of GROMACS
struct GromacsEnergyCase
{
    //! The force field
    std::string           forceField;
    //! The structure
    std::string           molecule;
    //! The functions of GROMACS that the topology has to have, as "bonds 1"
    std::set<std::string> functions;
    //! Whether GROMACS has the charges and the van der Waals potential of the force field
    bool                  nonbonded;
};

// Test: The energy functions of GROMACS with the parameters of the topology
// give the energies of ACT for each interaction type, for a structure off
// the minimum of all interactions. That is, the function numbers, the order
// and the units of the parameters, the atoms and the exclusions in the
// topology are those of the force field. All functions for bonds, angles and
// dihedrals that ACT writes are covered, but for the quartic angle, of
// which QuarticTest has the energy and the forces from GROMACS itself. The
// constant energy of the bonds, which GROMACS does not have, is in a comment
// in the topology. With point charges and a Lennard-Jones potential the
// Coulomb and van der Waals energies are the same as well, within and
// between molecules, also with a virtual site.
TEST_F(GentopTest, GromacsFormulasGiveTheEnergiesOfACT)
{
    const std::vector<GromacsEnergyCase> cases = {
        { "ACS-g1.xml", "acetone.sdf", { "bonds 1", "angles 1", "dihedrals 1", "dihedrals 2" }, false },
        { "ACS-g1.xml", "acetonitrile.sdf", { "bonds 1", "angles 1", "angles 9" }, false },
        { "ACS-g1.xml", "cyanoacetylene.sdf", { "bonds 1", "angles 9" }, false },
        { "ACS-g-dih.xml", "acetone.sdf", { "bonds 3", "angles 5", "dihedrals 3", "dihedrals 2" }, false },
        { "TIP4P-Flex.xml", "water.sdf", { "bonds 3", "angles 3", "angles 4", "angles 5" }, true },
        { "TIP4P-Flex.xml", "water_dimer.sdf", { "bonds 3", "angles 3", "angles 4", "angles 5" }, true },
        { "lj-pc-trained.xml", "methanol-water.sdf", { "bonds 1", "angles 1", "dihedrals 3" }, true },
        { "lj-pc-trained.xml", "1-butanol.pdb", { "bonds 1", "angles 1", "dihedrals 3" }, true }
    };
    for (const auto &c : cases)
    {
        SCOPED_TRACE(c.forceField + " " + c.molecule);
        ForceField pd;
        readForceField(fileManager().getInputFilePath("forcefields/" + c.forceField), &pd);
        MsgHandler msghandler;
        msghandler.setPrintLevel(ACTStatus::Warning);
        std::vector<MolProp> molprops;
        double               qtot = 0;
        importFile(&msghandler, &pd, fileManager().getInputFilePath("molecules/" + c.molecule),
                   &molprops, "minimum", JobType::OPT, false, &qtot, true);
        ASSERT_TRUE(msghandler.ok());
        ASSERT_EQ(1u, molprops.size());
        ACTMol mol;
        mol.Merge(&molprops[0]);
        mol.GenerateTopology(&msghandler, &pd, missingParameters::Ignore);
        ASSERT_TRUE(msghandler.ok());
        auto                   x = mol.xOriginal();
        std::vector<gmx::RVec> forces(x.size());
        const ForceComputer    forceComp;
        mol.generateCharges(&msghandler, &pd, &forceComp, pd.chargeGenerationAlgorithm(), &x, &forces);
        ASSERT_TRUE(msghandler.ok());
        // Off the minimum of all interactions
        for (size_t i = 0; i < x.size(); i++)
        {
            for (int m = 0; m < DIM; m++)
            {
                x[i][m] += 0.004*std::sin(1.3*i + 2.1*m + 0.4);
            }
        }
        std::map<InteractionType, double> act;
        forces.assign(x.size(), { 0, 0, 0 });
        forceComp.compute(&msghandler, &pd, mol.topology(), &x, &forces, &act);
        ASSERT_TRUE(msghandler.ok());
        // The positions, with the virtual sites where ACT has put them
        std::vector<DVec> xd;
        for (const auto &xi : x)
        {
            xd.push_back({ xi[XX], xi[YY], xi[ZZ] });
        }
        const auto topName = fileManager().getTemporaryFilePath(c.molecule + ".top");
        {
            FILE *fp = fopen(topName.c_str(), "w");
            ASSERT_NE(nullptr, fp);
            print_top_header(&msghandler, fp, &pd, mol.topology(), {}, false);
            write_top(&msghandler, fp, "molecule", mol.topology(), &pd);
            fclose(fp);
        }
        const auto top = readTopology(topName);
        checkBondeds(top);
        std::set<std::string> functions;
        double                vdwRounding = 0;
        const auto            gromacs     = gromacsEnergies(top, xd, &functions, &vdwRounding);
        EXPECT_EQ(c.functions, functions);
        // The constant energy of the bonds is in a comment
        double            offset = 0;
        const std::string plus("in GROMACS plus ");
        std::ifstream     in(topName);
        for (std::string line; std::getline(in, line); )
        {
            const auto pos = line.find(plus);
            if (pos != std::string::npos)
            {
                offset = std::stod(line.substr(pos + plus.size()));
            }
        }
        // The energy of ACT, zero if it has none for an interaction type
        const auto energy = [&act](InteractionType itype)
        {
            const auto e = act.find(itype);
            return e == act.end() ? 0.0 : e->second;
        };
        // Nine digits of the parameters in the topology, of which the
        // differences with the structure count
        const double relative = gmx::test::precisionTolerance(3e-6, 5e-5);
        int          nbonded  = 0;
        for (auto itype : { InteractionType::BONDS, InteractionType::ANGLES, InteractionType::LINEAR_ANGLES,
                            InteractionType::PROPER_DIHEDRALS, InteractionType::IMPROPER_DIHEDRALS })
        {
            SCOPED_TRACE(interactionTypeToString(itype));
            const auto g = gromacs.find(itype);
            if (g == gromacs.end())
            {
                // No such interactions in GROMACS, then there are none in ACT
                EXPECT_EQ(0.0, energy(itype));
                EXPECT_TRUE(!mol.topology()->hasEntry(itype) || mol.topology()->entry(itype).empty());
                continue;
            }
            nbonded += 1;
            EXPECT_NE(0.0, g->second);
            double expected = g->second;
            if (InteractionType::BONDS == itype)
            {
                // The offset has nine digits as well
                expected += offset;
                EXPECT_NEAR(energy(itype), expected, relative*std::abs(g->second) + 1e-8*std::abs(offset));
            }
            else
            {
                EXPECT_NEAR(energy(itype), expected, relative*std::abs(g->second));
            }
        }
        EXPECT_GE(nbonded, 2);
        if (c.nonbonded)
        {
            ASSERT_EQ(ChargeDistributionType::Point, pd.chargeDistribution());
            ASSERT_EQ(Potential::LJ12_6, pd.findForcesConst(InteractionType::VDW).potential());
            const auto coulomb = gromacs.find(InteractionType::ELECTROSTATICS);
            const auto vdw     = gromacs.find(InteractionType::VDW);
            // All pairs are excluded in a small molecule
            const bool pairs   = coulomb != gromacs.end();
            EXPECT_EQ(c.molecule != "water.sdf", pairs);
            if (pairs)
            {
                ASSERT_TRUE(vdw != gromacs.end());
                EXPECT_NE(0.0, coulomb->second);
                EXPECT_NE(0.0, vdw->second);
                EXPECT_NEAR(energy(InteractionType::ELECTROSTATICS), coulomb->second,
                            gmx::test::precisionTolerance(1e-6, 1e-4)*std::abs(coulomb->second));
                // Six digits for sigma and epsilon
                const double actVdw = energy(InteractionType::DISPERSION) + energy(InteractionType::EXCHANGE);
                EXPECT_NEAR(actVdw, vdw->second,
                            vdwRounding + gmx::test::precisionTolerance(0, 5e-5)*std::abs(vdw->second));
            }
            else
            {
                EXPECT_EQ(0.0, energy(InteractionType::ELECTROSTATICS));
            }
        }
    }
}

// Test: An include topology has only the molecule
TEST_F(GentopTest, IncludeTopology)
{
    std::map<std::string, std::string> files = { { "-oi", "acetone.itp" } };
    run("forcefields/ACS-g1.xml", "acetone.sdf", &files);
    const auto top = readTopology(files["-oi"]);
    EXPECT_TRUE(section(top, "defaults").empty());
    EXPECT_TRUE(section(top, "atomtypes").empty());
    EXPECT_EQ(10u, section(top, "atoms").size());
    checkBondeds(top);
}

// Test: The potential and the density of the charges of water on a grid,
// the potential far from the atoms is that of point charges and the
// density integrates to the total charge. Reading the potential as the
// reference gives no difference.
TEST_F(GentopTest, Cubes)
{
    std::vector<std::pair<std::string, std::string>> water = {
        { "-charges", fileManager().getInputFilePath("molprop/molprop.xml") },
        { "-db", "water" }, { "-spacing", "0.01" }
    };
    std::map<std::string, std::string> files = {
        { "-c", "water.pdb" }, { "-pot", "pot.cub" }, { "-rho", "rho.cub" },
        { "-his", "his.xvg" }, { "-pc", "pc.xvg" }, { "-pdbdiff", "diff.pdb" }
    };
    run("forcefields/ACS-g1.xml", water, &files);
    auto pot = readCube(files["-pot"]);
    ASSERT_EQ(3u, pot.atoms.size());
    double qtot = 0;
    for (size_t i = 0; i < 3; i++)
    {
        EXPECT_EQ(i == 1 ? 8 : 1, pot.atoms[i][0]);
        qtot += pot.atoms[i][1];
    }
    EXPECT_NEAR(0, qtot, 1e-5);
    ASSERT_EQ(static_cast<size_t>(pot.n[0]*pot.n[1]*pot.n[2]), pot.values.size());
    // The first point is the origin, at least 0.2 nm from the atoms
    double V = 0;
    for (const auto &a : pot.atoms)
    {
        V += a[1]/std::hypot(a[2] - pot.origin[0], a[3] - pot.origin[1], a[4] - pot.origin[2]);
    }
    EXPECT_NEAR(V, pot.values[0], 0.01*std::abs(V));

    const auto rho = readCube(files["-rho"]);
    ASSERT_EQ(pot.values.size(), rho.values.size());
    double sum = 0, sumAbs = 0;
    for (auto r : rho.values)
    {
        sum    += r;
        sumAbs += std::abs(r);
    }
    double dV = rho.space[0]*rho.space[1]*rho.space[2];
    EXPECT_GT(sumAbs*dV, 0.1);
    EXPECT_NEAR(0, sum*dV, 1e-2*sumAbs*dV);

    for (const auto &f : { "-his", "-pc" })
    {
        EXPECT_GT(std::filesystem::file_size(files[f]), 0u) << f;
    }
    auto pdbdiff = std::filesystem::path(files["-pdbdiff"]);
    pdbdiff.replace_filename("0_" + pdbdiff.filename().string());
    EXPECT_GT(std::filesystem::file_size(pdbdiff), 0u);
    std::filesystem::remove(pdbdiff);

    water.emplace_back("-ref", files["-pot"]);
    std::map<std::string, std::string> diffFiles = {
        { "-c", "water2.pdb" }, { "-diff", "diff.cub" }, { "-diffhist", "diffhist.xvg" }
    };
    run("forcefields/ACS-g1.xml", water, &diffFiles);
    auto diff = readCube(diffFiles["-diff"]);
    ASSERT_EQ(pot.values.size(), diff.values.size());
    // The differences are due to the six digits of the values in the file
    // and of the origin and spacing of the grid
    double maxPot = 0, maxDiff = 0;
    for (size_t i = 0; i < diff.values.size(); i++)
    {
        maxPot  = std::max(maxPot, std::abs(pot.values[i]));
        maxDiff = std::max(maxDiff, std::abs(diff.values[i]));
    }
    EXPECT_LT(maxDiff, 1e-5*maxPot);
    const auto corr = std::filesystem::path(diffFiles["-diffhist"]).replace_extension().string() + "-corr.xvg";
    EXPECT_GT(std::filesystem::file_size(corr), 0u);
    std::filesystem::remove(corr);
}

//! \brief Read the file that gentop -esp wrote
//! \param[in] fileName The file
//! \return the array of molecules, null if the file is not what it should be
static nlohmann::json readPotentials(const std::string &fileName)
{
    std::ifstream in(fileName);
    const auto    doc = nlohmann::json::parse(in, nullptr, false);
    if (!doc.is_object() || !doc.contains("esp") || !doc["esp"].contains("molecules") ||
        !doc["esp"]["molecules"].is_array())
    {
        return nlohmann::json();
    }
    return doc["esp"]["molecules"];
}

// Test: The potential of the force field and of the quantum chemistry at
// the points of the quantum chemistry, in json format: the points and the
// reference are those of the molprop file, the potential of the force
// field is that of its charges, and the numbers are those of -pc.
TEST_F(GentopTest, EspJson)
{
    std::vector<std::pair<std::string, std::string>> water = {
        { "-charges", fileManager().getInputFilePath("molprop/molprop.xml") },
        { "-db", "water" }
    };
    // The comparison of -pc is written together with another file of the potential
    std::map<std::string, std::string> files = {
        { "-c", "water.pdb" }, { "-esp", "esp.json" }, { "-pc", "pc.xvg" }, { "-pdbdiff", "diff.pdb" }
    };
    run("forcefields/ACS-g1.xml", water, &files);
    auto pdbdiff = std::filesystem::path(files["-pdbdiff"]);
    pdbdiff.replace_filename("0_" + pdbdiff.filename().string());
    std::filesystem::remove(pdbdiff);

    const auto mols = readPotentials(files["-esp"]);
    ASSERT_TRUE(mols.is_array()) << files["-esp"];
    ASSERT_EQ(1U, mols.size());
    EXPECT_EQ("water", mols[0]["molecule"].value("name", ""));
    const auto &particles = mols[0]["molecule"]["particles"];
    ASSERT_EQ(3U, particles.size());
    const auto &calcs = mols[0]["calculations"];
    ASSERT_TRUE(calcs.is_array());
    ASSERT_EQ(1U, calcs.size());
    const auto &calc = calcs[0];
    EXPECT_EQ("B3LYP", calc.value("method", ""));
    EXPECT_EQ("aug-cc-pVTZ", calc.value("basisset", ""));
    EXPECT_NE(std::string::npos, calc.value("datafile", "").find("water-B3LYP-aug-cc-pVTZ.log"));

    // The atoms where the calculation has them, the first is a hydrogen
    EXPECT_EQ("nm", calc["coordinates"].value("unit", ""));
    const auto &x = calc["coordinates"]["positions"];
    ASSERT_EQ(particles.size(), x.size());
    const std::array<double, 3> hydrogen = { 0, 0.0763521, -0.0467968 };
    for (int m = 0; m < 3; m++)
    {
        EXPECT_NEAR(hydrogen[m], x[0][m].get<double>(), 1e-6);
    }

    // The points of the file without the three at the atoms
    const auto &points = calc["points"];
    EXPECT_EQ("nm", points.value("unit", ""));
    const auto &px = points["positions"];
    ASSERT_EQ(1874U, px.size());
    EXPECT_EQ(1874, points.value("count", 0));
    const std::array<double, 3> first = { 0.052951, 0.182692, 0.0719971 };
    for (int m = 0; m < 3; m++)
    {
        EXPECT_NEAR(first[m], px[0][m].get<double>(), 1e-6);
    }
    const auto &potential = calc["potential"];
    EXPECT_EQ("kJ/mol e", potential.value("unit", ""));
    const auto &qm  = potential["qm"];
    const auto &act = potential["act"];
    ASSERT_EQ(px.size(), qm.size());
    ASSERT_EQ(px.size(), act.size());
    const double hartree = convertToGromacs(1.0, "Hartree/e");
    EXPECT_NEAR(-0.000827*hartree, qm[0].get<double>(), 1e-5*hartree);

    // Away from the atoms the potential of the force field is that of
    // point charges, and the numbers of the comparison are those of the points
    double sum = 0, sum2 = 0;
    size_t nfar = 0;
    for (size_t i = 0; i < px.size(); i++)
    {
        double V = 0, scale = 0, nearest = 1e9;
        for (size_t j = 0; j < particles.size(); j++)
        {
            const double r = std::hypot(px[i][0].get<double>() - x[j][0].get<double>(),
                                        px[i][1].get<double>() - x[j][1].get<double>(),
                                        px[i][2].get<double>() - x[j][2].get<double>());
            const double q = particles[j]["charge"].get<double>();
            V       += ONE_4PI_EPS0*q/r;
            scale   += ONE_4PI_EPS0*std::abs(q)/r;
            nearest  = std::min(nearest, r);
        }
        EXPECT_GT(nearest, 0.1) << "point " << i;
        if (nearest > 0.2)
        {
            EXPECT_NEAR(V, act[i].get<double>(), 0.01*scale) << "point " << i;
            nfar++;
        }
        const double diff = act[i].get<double>() - qm[i].get<double>();
        sum  += diff;
        sum2 += diff*diff;
    }
    EXPECT_GT(nfar, 500U);
    EXPECT_EQ("kJ/mol e", calc["rmsd"].value("unit", ""));
    EXPECT_NEAR(std::sqrt(sum2/px.size()), calc["rmsd"]["value"].get<double>(), 1e-4);
    EXPECT_NEAR(sum/px.size(), calc["mse"]["value"].get<double>(), 1e-4);
    EXPECT_GT(calc["rmsd"]["value"].get<double>(), 0);

    // The same numbers as in the comparison in Hartree/e, with six digits
    std::ifstream pc(files["-pc"]);
    ASSERT_TRUE(pc.good()) << files["-pc"];
    std::string line;
    size_t      npair = 0;
    while (std::getline(pc, line))
    {
        if (line.empty() || line[0] == '#' || line[0] == '@' || line[0] == '&')
        {
            continue;
        }
        std::istringstream in(line);
        double             reference, forcefield;
        ASSERT_TRUE(static_cast<bool>(in >> reference >> forcefield)) << line;
        ASSERT_LT(npair, px.size());
        EXPECT_NEAR(reference*hartree, qm[npair].get<double>(), 2e-5*std::abs(reference*hartree) + 1e-4) << "point " << npair;
        EXPECT_NEAR(forcefield*hartree, act[npair].get<double>(), 2e-5*std::abs(forcefield*hartree) + 1e-4) << "point " << npair;
        npair++;
    }
    EXPECT_EQ(px.size(), npair);
}

// Test: With a polarizable force field the potential is that of the
// charges with the shells relaxed, which the file has the positions of
TEST_F(GentopTest, EspJsonShells)
{
    std::vector<std::pair<std::string, std::string>> acetone = {
        { "-charges", fileManager().getInputFilePath("molprop/molprop.xml") },
        { "-db", "acetone" }
    };
    std::map<std::string, std::string> files = { { "-c", "acetone.pdb" }, { "-esp", "esp.json" } };
    run("forcefields/ACS-pg1.xml", acetone, &files);
    const auto mols = readPotentials(files["-esp"]);
    ASSERT_TRUE(mols.is_array()) << files["-esp"];
    ASSERT_EQ(1U, mols.size());
    const auto &particles = mols[0]["molecule"]["particles"];
    // Ten atoms, each with a shell
    ASSERT_EQ(20U, particles.size());
    ASSERT_EQ(1U, mols[0]["calculations"].size());
    const auto &calc = mols[0]["calculations"][0];
    const auto &x    = calc["coordinates"]["positions"];
    ASSERT_EQ(particles.size(), x.size());
    size_t nshell = 0;
    for (size_t i = 0; i < particles.size(); i++)
    {
        if (particles[i].value("particletype", "") != "Shell")
        {
            continue;
        }
        nshell++;
        const int parent = particles[i]["parents"][0].get<int>();
        const double d   = std::hypot(x[i][0].get<double>() - x[parent][0].get<double>(),
                                      x[i][1].get<double>() - x[parent][1].get<double>(),
                                      x[i][2].get<double>() - x[parent][2].get<double>());
        // Moved from its atom by the field of the other charges, a little
        EXPECT_GT(d, 1e-5) << "shell " << i;
        EXPECT_LT(d, 0.02) << "shell " << i;
    }
    EXPECT_EQ(10U, nshell);
    const auto npoint = calc["points"]["positions"].size();
    EXPECT_EQ(3701U, npoint);
    ASSERT_EQ(npoint, calc["potential"]["act"].size());
    for (const auto &v : calc["potential"]["act"])
    {
        ASSERT_TRUE(v.is_number());
        EXPECT_TRUE(std::isfinite(v.get<double>()));
    }
    // The oxygen of acetone is the first atom: the points closest to it
    // have a negative potential in the quantum chemistry and in the force field
    size_t closest = 0;
    double best    = 1e9;
    const auto &px = calc["points"]["positions"];
    for (size_t i = 0; i < px.size(); i++)
    {
        const double d = std::hypot(px[i][0].get<double>() - x[0][0].get<double>(),
                                    px[i][1].get<double>() - x[0][1].get<double>(),
                                    px[i][2].get<double>() - x[0][2].get<double>());
        if (d < best)
        {
            best    = d;
            closest = i;
        }
    }
    EXPECT_EQ("O", particles[0].value("element", ""));
    EXPECT_LT(calc["potential"]["qm"][closest].get<double>(), -50);
    EXPECT_LT(calc["potential"]["act"][closest].get<double>(), -50);
}

// Test: A compound without potential from quantum chemistry, such as one
// from a structure file, is in the file without calculations
TEST_F(GentopTest, EspJsonWithoutPotential)
{
    std::map<std::string, std::string> files = { { "-c", "acetone.pdb" }, { "-esp", "esp.json" } };
    run("forcefields/ACS-g1.xml", "acetone.sdf", &files);
    const auto mols = readPotentials(files["-esp"]);
    ASSERT_TRUE(mols.is_array()) << files["-esp"];
    ASSERT_EQ(1U, mols.size());
    EXPECT_EQ(10U, mols[0]["molecule"]["particles"].size());
    ASSERT_TRUE(mols[0]["calculations"].is_array());
    EXPECT_TRUE(mols[0]["calculations"].empty());
}

// Test: Without the option no file with the potential is written
TEST_F(GentopTest, NoEspByDefault)
{
    std::remove("esp.json");
    std::vector<std::pair<std::string, std::string>> water = {
        { "-charges", fileManager().getInputFilePath("molprop/molprop.xml") },
        { "-db", "water" }
    };
    std::map<std::string, std::string> files = { { "-c", "water.pdb" } };
    run("forcefields/ACS-g1.xml", water, &files);
    EXPECT_FALSE(std::ifstream("esp.json").good());
}

//! Runs gentop with a force field from which parameters are removed
/*! \brief Run gentop and compare what it writes with the reference data
 *
 * These tests fix the results of the tool with the given options, such
 * that a change in how the options reach the work shows.
 */
class GentopResultsTest : public GentopTest
{
protected:
    /*! \brief Run gentop and check the files it writes
     * \param[in] ffName Force field file, relative to the test data
     * \param[in] input  Options that are passed as they are
     * \param[in] files  Output files by option, among -json, -p, -oi, -c and
     *                   -openmm; the names are made temporary
     */
    void check(const std::string                                      &ffName,
               const std::vector<std::pair<std::string, std::string>> &input,
               std::map<std::string, std::string>                      files)
    {
        run(ffName, input, &files);
        gmx::test::TestReferenceChecker checker(this->rootChecker());
        if (files.count("-json") > 0)
        {
            const auto tree = readJsonOutput(files["-json"]);
            ASSERT_TRUE(tree.is_object() && tree.contains("gentop")) << files["-json"];
            // The charges are generated, in single precision they differ in
            // the sixth decimal
            checker.setDefaultTolerance(buildTolerance(2e-5, 1e-8, 1e-5));
            checkJson(&checker, tree["gentop"], "gentop");
        }
        // Topologies with charges in five decimals, structures in Angstrom
        // with three, and OpenMM files with all digits
        const std::map<std::string, gmx::test::FloatingPointTolerance> tolerances = {
            { "-p", buildTolerance(3e-5, 2e-5, 1e-5) },
            { "-oi", buildTolerance(3e-5, 2e-5, 1e-5) },
            { "-c", buildTolerance(2e-3, 2e-3, 0) },
            { "-openmm", buildTolerance(1e-5, 1e-8, 1e-5) }
        };
        for (const auto &t : tolerances)
        {
            if (files.count(t.first) > 0)
            {
                checker.setDefaultTolerance(t.second);
                checkTextFile(&checker, files[t.first], {}, t.first.c_str());
            }
        }
    }
};

// The results of the tool for several sets of options, as reference data

TEST_F(GentopResultsTest, Defaults)
{
    check("forcefields/ACS-g1.xml",
          { { "-f", fileManager().getInputFilePath("molecules/acetone.sdf") } },
          { { "-json", "defaults.json" }, { "-p", "defaults.top" }, { "-c", "defaults.pdb" } });
}

TEST_F(GentopResultsTest, Polarizable)
{
    check("forcefields/ACS-pg1.xml",
          { { "-f", fileManager().getInputFilePath("molecules/acetone.sdf") } },
          { { "-json", "pol.json" }, { "-p", "pol.top" } });
}

TEST_F(GentopResultsTest, OpenMM)
{
    // With -openmm no GROMACS topology is written
    check("forcefields/ACS-pg1.xml",
          { { "-f", fileManager().getInputFilePath("molecules/acetone.sdf") } },
          { { "-openmm", "openmm.xml" }, { "-c", "openmm.pdb" } });
}

TEST_F(GentopResultsTest, OpenMMOptions)
{
    // The structure with the shells, a heavier shell, all parameters also
    // those that were not trained, and the types of the force field
    check("forcefields/ACS-pg1.xml",
          { { "-f", fileManager().getInputFilePath("molecules/acetone.sdf") },
            { "-mDrude", "0.4" }, { "-ntrain", "0" }, { "-numberAtypes", "no" }, { "-ws", "yes" } },
          { { "-openmm", "options-openmm.xml" }, { "-c", "options.pdb" } });
}

TEST_F(GentopResultsTest, Dimer)
{
    check("forcefields/ACS-g1.xml",
          { { "-f", fileManager().getInputFilePath("molecules/methanol#water.pdb") } },
          { { "-json", "dimer.json" }, { "-p", "dimer.top" }, { "-c", "dimer.pdb" } });
}

TEST_F(GentopResultsTest, DimerOpenMM)
{
    // A residue for each compound, in both files
    check("forcefields/ACS-g1.xml",
          { { "-f", fileManager().getInputFilePath("molecules/methanol#water.pdb") } },
          { { "-openmm", "dimer-openmm.xml" }, { "-c", "dimer-openmm.pdb" } });
}

TEST_F(GentopResultsTest, IncludeTopology)
{
    check("forcefields/ACS-g1.xml",
          { { "-f", fileManager().getInputFilePath("molecules/acetone.sdf") } },
          { { "-oi", "include.itp" } });
}

TEST_F(GentopResultsTest, ChargesOfTypes)
{
    check("forcefields/ACS-g1.xml",
          { { "-f", fileManager().getInputFilePath("molecules/acetone.sdf") }, { "-qalg", "None" } },
          { { "-json", "qnone.json" } });
}

TEST_F(GentopResultsTest, ChargesRead)
{
    check("forcefields/ACS-g1.xml",
          { { "-charges", fileManager().getInputFilePath("molprop/molprop.xml") }, { "-db", "water" },
            { "-qqm", "qMulliken" } },
          { { "-json", "qread.json" } });
}

TEST_F(GentopResultsTest, ChargesCustom)
{
    check("forcefields/ACS-g1.xml",
          // A leading space, such that the value is not taken for an option
          { { "-f", fileManager().getInputFilePath("molecules/water.pdb") }, { "-qcustom", " -0.8 0.4 0.4" } },
          { { "-json", "qcustom.json" } });
}

TEST_F(GentopResultsTest, TotalCharge)
{
    check("forcefields/ACS-g1.xml",
          { { "-f", fileManager().getInputFilePath("molecules/sodium#water.pdb") }, { "-qtot", "1" } },
          { { "-json", "qtot.json" } });
}

//! \return the contents of a file
static std::string fileContents(const std::string &fileName)
{
    const std::ifstream in(fileName);
    std::stringstream text;
    text << in.rdbuf();
    return text.str();
}

// Test: A topology is written only when it is asked for, also with an OpenMM file
TEST_F(GentopTest, TopologyOnlyWhenAskedFor)
{
    const auto acetone = fileManager().getInputFilePath("molecules/acetone.sdf");
    const auto dir     = std::filesystem::path(fileManager().getTemporaryFilePath("x")).parent_path();
    const auto old     = std::filesystem::current_path();
    // In a directory of its own, where the default name would be used
    const auto work    = dir / "topology-only-when-asked";
    std::filesystem::create_directories(work);
    std::filesystem::current_path(work);
    {
        std::map<std::string, std::string> files = { { "-c", "structure.pdb" } };
        run("forcefields/ACS-g1.xml", { { "-f", acetone } }, &files);
        EXPECT_TRUE(std::filesystem::exists(files["-c"]));
        EXPECT_TRUE(std::filesystem::is_empty(work));
    }
    {
        std::map<std::string, std::string> files = { { "-openmm", "both.xml" }, { "-p", "both.top" } };
        run("forcefields/ACS-g1.xml", { { "-f", acetone } }, &files);
        EXPECT_TRUE(std::filesystem::exists(files["-openmm"]));
        EXPECT_TRUE(std::filesystem::exists(files["-p"]));
        EXPECT_FALSE(section(readTopology(files["-p"]), "atoms").empty());
    }
    std::filesystem::current_path(old);
}

// The topologies without a command line, as a program that uses ACT makes them

TEST_F(GentopTest, WithoutCommandLineSameAsTheProgram)
{
    const auto acetone = fileManager().getInputFilePath("molecules/acetone.sdf");
    // A topology, a structure and the compounds in JSON
    {
        std::map<std::string, std::string> files = { { "-p", "tool.top" }, { "-c", "tool.pdb" },
                                                     { "-json", "tool.json" } };
        run("forcefields/ACS-g1.xml", { { "-f", acetone } }, &files);
        GentopOptions options;
        options.forceFieldFile = fileManager().getInputFilePath("forcefields/ACS-g1.xml");
        options.compounds.setFileName(acetone);
        options.topologyFile  = fileManager().getTemporaryFilePath("direct.top");
        options.structureFile = fileManager().getTemporaryFilePath("direct.pdb");
        options.jsonFile      = fileManager().getTemporaryFilePath("direct.json");
        MsgHandler msghandler;
        msghandler.setPrintLevel(ACTStatus::Fatal);
        EXPECT_EQ(0, alexandria::runGentop(&msghandler, options));
        EXPECT_EQ(fileContents(files["-p"]), fileContents(options.topologyFile));
        EXPECT_EQ(fileContents(files["-c"]), fileContents(options.structureFile));
        EXPECT_EQ(fileContents(files["-json"]), fileContents(options.jsonFile));
    }
    // OpenMM with other options, and a structure with the shells in another box
    {
        std::map<std::string, std::string> files = { { "-openmm", "tool-openmm.xml" }, { "-c", "tool-openmm.pdb" } };
        run("forcefields/ACS-pg1.xml", { { "-f", acetone }, { "-mDrude", "0.4" }, { "-ntrain", "0" },
                                         { "-numberAtypes", "no" }, { "-ws", "yes" } }, &files);
        GentopOptions options;
        options.forceFieldFile = fileManager().getInputFilePath("forcefields/ACS-pg1.xml");
        options.compounds.setFileName(acetone);
        options.openmmFile    = fileManager().getTemporaryFilePath("direct-openmm.xml");
        options.structureFile = fileManager().getTemporaryFilePath("direct-openmm.pdb");
        // As the program reads it, a real
        options.drudeMass     = static_cast<real>(0.4);
        options.minTraining   = 0;
        options.numberTypes   = false;
        options.writeShells   = true;
        MsgHandler msghandler;
        msghandler.setPrintLevel(ACTStatus::Fatal);
        EXPECT_EQ(0, alexandria::runGentop(&msghandler, options));
        EXPECT_EQ(fileContents(files["-openmm"]), fileContents(options.openmmFile));
        EXPECT_EQ(fileContents(files["-c"]), fileContents(options.structureFile));
        // The box of the structure file
        options.box = std::array<double, 3>{ 3, 4, 5 };
        EXPECT_EQ(0, alexandria::runGentop(&msghandler, options));
        EXPECT_NE(std::string::npos, fileContents(options.structureFile).find("CRYST1   30.000   40.000   50.000"));
    }
}

TEST_F(GentopTest, SettingsAreCheckedWithoutFiles)
{
    // For a molecule in memory, as in Python: no files are needed, and
    // wrong settings are refused with the message of the program
    EXPECT_NO_THROW(GentopOptions().checkSettings());
    EXPECT_THROW(GentopOptions().check(), gmx::InvalidInputError);
    {
        GentopOptions o;
        o.drudeMass = -0.1;
        try
        {
            o.checkSettings();
            ADD_FAILURE() << "Accepted a wrong -mDrude";
        }
        catch (const gmx::InvalidInputError &ex)
        {
            EXPECT_NE(std::string::npos, std::string(ex.what()).find("-mDrude")) << ex.what();
        }
    }
    {
        GentopOptions o;
        o.minTraining = -1;
        try
        {
            o.checkSettings();
            ADD_FAILURE() << "Accepted a wrong -ntrain";
        }
        catch (const gmx::InvalidInputError &ex)
        {
            EXPECT_NE(std::string::npos, std::string(ex.what()).find("-ntrain")) << ex.what();
        }
    }
    {
        GentopOptions o;
        o.spacing = 0;
        try
        {
            o.checkSettings();
            ADD_FAILURE() << "Accepted a wrong -spacing";
        }
        catch (const gmx::InvalidInputError &ex)
        {
            EXPECT_NE(std::string::npos, std::string(ex.what()).find("-spacing")) << ex.what();
        }
    }
}

TEST_F(GentopTest, WithoutCommandLineWrongOptions)
{
    const auto valid = [this]()
    {
        GentopOptions options;
        options.forceFieldFile = fileManager().getInputFilePath("forcefields/ACS-g1.xml");
        options.compounds.setFileName(fileManager().getInputFilePath("molecules/acetone.sdf"));
        return options;
    };
    std::vector<std::pair<GentopOptions, std::string>> wrong;
    {
        auto o = valid();
        o.forceFieldFile.clear();
        wrong.emplace_back(o, "-ff");
    }
    {
        GentopOptions o;
        o.forceFieldFile = fileManager().getInputFilePath("forcefields/ACS-g1.xml");
        wrong.emplace_back(o, "-f");
    }
    {
        auto o = valid();
        o.drudeMass = -0.1;
        wrong.emplace_back(o, "-mDrude");
    }
    {
        auto o = valid();
        o.minTraining = -1;
        wrong.emplace_back(o, "-ntrain");
    }
    {
        auto o = valid();
        o.spacing = 0;
        wrong.emplace_back(o, "-spacing");
    }
    {
        auto o = valid();
        o.box = std::array<double, 3>{ 3, -1, 3 };
        wrong.emplace_back(o, "-box");
    }
    for (const auto &w : wrong)
    {
        MsgHandler msghandler;
        msghandler.setPrintLevel(ACTStatus::Fatal);
        try
        {
            alexandria::runGentop(&msghandler, w.first);
            ADD_FAILURE() << "Accepted options with a wrong " << w.second;
        }
        catch (const gmx::InvalidInputError &ex)
        {
            EXPECT_NE(std::string::npos, std::string(ex.what()).find(w.second)) << ex.what();
        }
    }
    // The program says the same and stops
    std::map<std::string, std::string> files = { { "-p", "wrong.top" } };
    EXPECT_EQ(1, status("forcefields/ACS-g1.xml",
                        { { "-f", fileManager().getInputFilePath("molecules/acetone.sdf") }, { "-ntrain", "-2" } },
                        &files));
    EXPECT_FALSE(std::filesystem::exists(files["-p"]));
}

class GentopMissingTest : public GentopTest
{
protected:
    /*! \brief Run gentop for acetone with a force field from which a
     * torsion or one of its parameters is removed
     * \param[in]  id        Identifier of the torsion
     * \param[in]  parameter The parameter to remove, all if empty
     * \param[out] status    The exit status of gentop
     * \return the number of messages about missing parameters of each
     *         torsion, and of the other ones as "other"
     */
    std::map<std::string, int> missing(const std::string &id, const std::string &parameter,
                                       int *status)
    {
        ForceField pd;
        readForceField(fileManager().getInputFilePath("forcefields/ACS-pg1.xml"), &pd);
        auto propers = pd.findForces(InteractionType::PROPER_DIHEDRALS)->parameters();
        for (auto p = propers->begin(); p != propers->end(); ++p)
        {
            if (p->first.id() == id)
            {
                if (parameter.empty())
                {
                    propers->erase(p);
                }
                else
                {
                    p->second.erase(parameter);
                }
                break;
            }
        }
        const auto ffName = fileManager().getTemporaryFilePath("missing.xml");
        writeForceField(ffName, &pd, false);

        const auto logName = fileManager().getTemporaryFilePath("missing.log");
        gmx::test::CommandLine cmd;
        cmd.append("gentop");
        cmd.addOption("-ff", ffName);
        cmd.addOption("-f", fileManager().getInputFilePath("molecules/acetone.sdf"));
        cmd.addOption("-c", fileManager().getTemporaryFilePath("missing.pdb"));
        cmd.addOption("-g", logName);
        *status = gentop(cmd.argc(), cmd.argv());
        std::ifstream              in(logName);
        std::map<std::string, int> torsions;
        for (std::string line; std::getline(in, line); )
        {
            const std::string key("Missing parameter in force field: FOURIER_DIHEDRALS ");
            auto        pos = line.find(key);
            if (pos != std::string::npos)
            {
                std::istringstream iss(line.substr(pos + key.size()));
                std::string        name;
                iss >> name;
                torsions[name] += 1;
            }
            else if (line.find("Missing parameter") != std::string::npos)
            {
                torsions["other"] += 1;
            }
        }
        return torsions;
    }
};

// Test: Each of the six torsions without parameters is reported, and not
// the torsions after them, which have all their parameters, gentop fails
TEST_F(GentopMissingTest, Torsion)
{
    int status;
    EXPECT_EQ((std::map<std::string, int>{ { "h_b~c3_b~c2_b=o2_b", 6 } }),
              missing("h_b~c3_b~c2_b=o2_b", "", &status));
    EXPECT_NE(0, status);
}

// Test: A parameter that is missing from a torsion is zero, with a
// warning about that torsion only
TEST_F(GentopMissingTest, Parameter)
{
    int  status;
    auto torsions = missing("h_b~c3_b~c2_b=o2_b", "c5", &status);
    ASSERT_EQ(1u, torsions.size());
    EXPECT_EQ("h_b~c3_b~c2_b=o2_b", torsions.begin()->first);
    EXPECT_EQ(0, status);
}


/* Test: Without bond charge corrections for all bonds of water, SQE gives
 * no charges, and gentop, simulate and b2 leave water out and fail.
 */
TEST_F(GentopMissingTest, BondCorrection)
{
    ForceField pd;
    readForceField(fileManager().getInputFilePath("forcefields/ACS-g1.xml"), &pd);
    ASSERT_EQ(ChargeGenerationAlgorithm::SQE, pd.chargeGenerationAlgorithm());
    auto   *bcc     = pd.findForces(InteractionType::BONDCORRECTIONS)->parameters();
    size_t  nerased = 0;
    for (auto b = bcc->begin(); b != bcc->end(); )
    {
        if (b->first.id() == "h_z~o3_z" || b->first.id() == "o3_z~h_z")
        {
            b = bcc->erase(b);
            nerased++;
        }
        else
        {
            ++b;
        }
    }
    ASSERT_GT(nerased, 0u);
    const auto ffName = fileManager().getTemporaryFilePath("nobcc.xml");
    writeForceField(ffName, &pd, false);

    std::vector<std::pair<std::string, int (*)(int, char *[])>> programs = {
        { "gentop", gentop }, { "simulate", simulate }, { "b2", b2 }
    };
    for (const auto &program : programs)
    {
        const auto logName = fileManager().getTemporaryFilePath(program.first + ".log");
        gmx::test::CommandLine cmd;
        cmd.append(program.first.c_str());
        cmd.addOption("-ff", ffName);
        cmd.addOption("-charges", fileManager().getInputFilePath("molprop/molprop.xml"));
        cmd.addOption("-db", "water");
        cmd.addOption("-g", logName);
        if (program.first == "gentop")
        {
            cmd.addOption("-p", fileManager().getTemporaryFilePath("water.top"));
        }
        else if (program.first == "simulate")
        {
            cmd.append("-sp");
            cmd.addOption("-c", fileManager().getTemporaryFilePath("water.pdb"));
        }
        EXPECT_NE(0, program.second(cmd.argc(), cmd.argv())) << program.first;
        const std::ifstream in(logName);
        std::stringstream log;
        log << in.rdbuf();
        EXPECT_NE(std::string::npos, log.str().find("Parameters for charge generation missing: water")) << program.first;
    }
}
} // namespace

} // namespace alexandria
