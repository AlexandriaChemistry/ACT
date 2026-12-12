/*
 * This source file is part of the Alexandria program.
 *
 * Copyright (C) 2022-2026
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
#include <array>
#include <cmath>
#include <cstddef>
#include <filesystem>
#include <fstream>
#include <gtest/gtest.h>
#include <limits>
#include <map>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include "act/alexandria/alex_modules.h"
#include "act/basics/msg_handler.h"
#include "act/forces/simd_information.h"
#include "act/properties/b2data.h"
#include "act/properties/dimergenerator.h"
#include "act/properties/secondvirial.h"
#include "act/qgen/qgen_resp.h"
#include "act/testutils/output_checks.h"
#include "act/utility/communicationrecord.h"
#include "gromacs/fileio/oenv.h"
#include "gromacs/math/functions.h"
#include "gromacs/math/units.h"
#include "gromacs/math/vectypes.h"
#include "gromacs/utility/exceptions.h"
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

class SecondVirialTest : public gmx::test::CommandLineTestBase
{
protected:
    gmx::test::TestReferenceChecker checker_;
    
    SecondVirialTest () : checker_(this->rootChecker())
    {
        const auto tolerance = gmx::test::relativeToleranceAsFloatingPoint(1.0, GMX_DOUBLE ? 1e-10 : 5e-2);
        checker_.setDefaultTolerance(tolerance);
    }
    
    // Static initiation, only run once every test.
    static void SetUpTestCase()
    {
        //ForceField *mypd     = getForceField("ACM-g");
    }
    
    void testB2(bool LJ,
                double sig, double eps, double mass, 
                const std::vector<double> &Temperature)
    {
        gmx_output_env_t       *oenv    = nullptr;
        const std::vector<gmx::RVec> inertia = { { 0, 0, 0 }, { 0, 0, 0 } };
        
        output_env_init_default(&oenv);
 
        // First data point at this distance
        double x0    = 0.1;
        double bw    = 0.0001;
        double rmax  = 10;
        // We will add data points until rmax+x0
        int    irmax = (x0+rmax)/bw;
        int    i0    = std::round(x0/bw);
        // The bins start at x0, as for the dimers of b2, below the Mayer
        // function is -1.
        B2Data b2data(irmax - i0, Temperature);
        for(int i = i0; i < irmax; i++)
        {
            if (LJ)
            {
                double x = bw*i;
                double y = 4*eps*(std::pow(sig/x, 12) - std::pow(sig/x, 6));
                double f = 4*(eps/sig)*(12*std::pow(sig/x, 13) - 6*std::pow(sig/x, 7));
                const gmx::RVec ttt = { 0,0,0 };
                for(size_t iTemp = 0; iTemp < Temperature.size(); iTemp++)
                {
                    double beta  = 1.0/(BOLTZ*Temperature[iTemp]);
                    double g0_12 = std::exp(-beta*y);
                    b2data.addData(iTemp, i - i0, x, g0_12-1,
                                   g0_12*f*f, g0_12*f*f, ttt, ttt);
                }
            }
        }
        MsgHandler msghandler;
        if (LJ)
        {
            const std::vector<double> m2 = { mass, mass };
            std::map<b2Type, std::vector<double>> b2t = {
                { b2Type::Classical, {} },
                { b2Type::Force, {} },
                { b2Type::Torque1, {} },
                { b2Type::Torque2, {} },
                { b2Type::Total, {} }
            };
            // Conversion to regular units cm^3/mol.
            double fac  = AVOGADRO*1e-21;
            for(size_t iTemp = 0; iTemp < Temperature.size(); iTemp++)
            {
                double Bclass, BqmForce, BqmTorque1, BqmTorque2;
                double beta = 1.0/(BOLTZ*Temperature[iTemp]);
                b2data.integrate(&msghandler,
                                 iTemp, beta, m2, inertia,
                                 &Bclass, &BqmForce,
                                 &BqmTorque1, &BqmTorque2);
                b2t[b2Type::Classical].push_back(Bclass*fac);
                b2t[b2Type::Force].push_back(BqmForce*fac);
                b2t[b2Type::Torque1].push_back(BqmTorque1*fac);
                b2t[b2Type::Torque2].push_back(BqmTorque2*fac);
                b2t[b2Type::Total].push_back((Bclass+BqmForce+0.5*(BqmTorque1+BqmTorque2))*fac);
            };
            
            for(const auto &b2 : b2Type2str)
            {
                checker_.checkSequence(b2t[b2.first].begin(),
                                       b2t[b2.first].end(),
                                       b2.second.c_str());
            }
        }
    }
    
    static void TearDownTestCase()
    {
    }
};

TEST_F (SecondVirialTest, LennardJonesArgon) 
{
    double                        Targon  = 119.8;
    const std::vector<double>    &Temperature = { 80, 90, 100, 110, Targon };
    double                        mass = 39.948; // Argon
    // Numbers from Hirschfelder, Curtiss & Bird
    double sig = 0.3405;
    double eps = Targon*BOLTZ;
    testB2(true, sig, eps, mass, Temperature);
}

TEST_F (SecondVirialTest, LennardJonesXenon) 
{
    double                        Txenon  = 221;
    const std::vector<double>    &Temperature = { 298.2, 348.2, 373.2, 498.2, 548.3, 573.3 };
    double                        mass = 131.293; // Xenon
    // Numbers from Hirschfelder, Curtiss & Bird
    double sig = 0.41;
    double eps = Txenon*BOLTZ;
    // Results tabulated are for each of the temperatures (p. 167)
    // -128.4, -94,5, -81.5, -38.9, -28.0, -23.4
    // Those numbers were computed manually but our values are very close indeed.
    // In addition, the tabulated values did not include quantum corrections.
    testB2(true, sig, eps, mass, Temperature);
}

//! Results of the B2Data integration
struct B2Result
{
    //! Classical second virial (nm^3)
    double classical = 0;
    //! Translational quantum correction (nm^3)
    double force     = 0;
    //! Rotational quantum correction for molecule 1 (nm^3)
    double torque1   = 0;
    //! Rotational quantum correction for molecule 2 (nm^3)
    double torque2   = 0;
};

/*! \brief Integrate synthetic data that is constant up to rmax
 * \param[in] mayer   Mayer function value for r < sigma, zero beyond
 * \param[in] sigma   Range of the Mayer function (nm)
 * \param[in] F2      Weighted square force on each molecule
 * \param[in] tau2    Weighted square torque on each molecule
 * \param[in] mass    Mass of each molecule
 * \param[in] inertia Moments of inertia of each molecule
 * \param[in] beta    1/kT
 * \return The integrated components
 */
B2Result integrateSynthetic(double                        mayer,
                            double                        sigma,
                            const double                  F2[2],
                            const gmx::RVec               tau2[2],
                            const std::vector<double>    &mass,
                            const std::vector<gmx::RVec> &inertia,
                            double                        beta)
{
    // Bins of 1 pm up to 1 nm
    int    nbins = 1001;
    double bw    = 0.001;
    B2Data b2data(nbins, { 1.0/(BOLTZ*beta) });
    for(int i = 0; i < nbins; i++)
    {
        double r = i*bw;
        b2data.addData(0, i, r, r < sigma ? mayer : 0, F2[0], F2[1], tau2[0], tau2[1]);
    }
    MsgHandler msghandler;
    B2Result   res;
    b2data.integrate(&msghandler, 0, beta, mass, inertia,
                     &res.classical, &res.force, &res.torque1, &res.torque2);
    EXPECT_TRUE(msghandler.ok());
    return res;
}

//! \return the prefactor of the quantum corrections, beta^3 hbar^2/24
double hbarFactor(double beta)
{
    return beta*gmx::square(beta*PLANCK/(2*M_PI))/24;
}

//! \return 4 pi R^3/3 for R = 1 nm, the integral of a constant over the grid
double sphereVolume()
{
    return 4*M_PI/3;
}

//! Relative tolerance for the numerical integration of a constant
const double integrationTolerance = 1e-5;

// Test: The classical second virial of hard spheres is 2 pi sigma^3/3
// The second virial without a command line, as a program that uses ACT computes it

//! Runs b2 from the command line and without, for the water dimer
class SecondVirialWithoutCommandLineTest : public gmx::test::CommandLineTestBase
{
protected:
    /*! \brief The options of a short calculation
     * \param[in] label For the names of the files
     * \return The options
     */
    B2Options shortCalculation(const std::string &label)
    {
        B2Options options;
        options.forceFieldFile = fileManager().getInputFilePath("forcefields/SPCE.xml");
        options.compounds.setFileName(fileManager().getInputFilePath("molecules/water_dimer.pdb"));
        options.maxDimers = 64;
        options.rerun.setTemperatures(400, 500, 100);
        options.rerun.setOutputFiles(fileManager().getTemporaryFilePath(label + "-mayer.xvg"),
                                     fileManager().getTemporaryFilePath(label + "-B2T.xvg"));
        options.rerun.gendimers()->setDistances(0.1, 1.2, 111);
        options.rerun.gendimers()->finishSettings();
        options.jsonFile = fileManager().getTemporaryFilePath(label + ".json");
        return options;
    }
};

TEST_F(SecondVirialWithoutCommandLineTest, SameAsTheProgram)
{
    gmx::test::CommandLine cmd;
    cmd.append("b2");
    cmd.addOption("-ff", fileManager().getInputFilePath("forcefields/SPCE.xml"));
    cmd.addOption("-f", fileManager().getInputFilePath("molecules/water_dimer.pdb"));
    cmd.addOption("-mindist", 0.1);
    cmd.addOption("-maxdist", 1.2);
    cmd.addOption("-ndist", 111);
    cmd.addOption("-maxdimer", 64);
    cmd.addOption("-T1", 400.0);
    cmd.addOption("-T2", 500.0);
    cmd.addOption("-dT", 100.0);
    const auto toolJson = fileManager().getTemporaryFilePath("tool.json");
    const auto toolB2   = fileManager().getTemporaryFilePath("tool-B2T.xvg");
    cmd.addOption("-json", toolJson);
    cmd.addOption("-b2", toolB2);
    cmd.addOption("-eh", fileManager().getTemporaryFilePath("tool-mayer.xvg"));
    cmd.addOption("-g", fileManager().getTemporaryFilePath("tool.log"));
    ASSERT_EQ(0, b2(cmd.argc(), cmd.argv()));

    const auto          options = shortCalculation("direct");
    CommunicationRecord cr;
    cr.init(cr.size());
    MsgHandler          msghandler;
    msghandler.setPrintLevel(ACTStatus::Fatal);
    // A copy of the options, without an output environment
    const auto &copy = options;
    EXPECT_EQ(0, runSecondVirial(&cr, &msghandler, copy));
    const auto tool   = readJsonOutput(toolJson);
    const auto direct = readJsonOutput(options.jsonFile);
    const std::string key("Second virial coefficients");
    ASSERT_TRUE(tool.contains("SecondVirialCoefficient") && direct.contains("SecondVirialCoefficient"));
    ASSERT_TRUE(tool["SecondVirialCoefficient"].contains(key));
    // As text: gtest cannot print a JSON value
    EXPECT_EQ(tool["SecondVirialCoefficient"][key].dump(), direct["SecondVirialCoefficient"][key].dump());
    EXPECT_EQ(textWithoutComments(toolB2), textWithoutComments(fileManager().getTemporaryFilePath("direct-B2T.xvg")));
}

TEST_F(SecondVirialWithoutCommandLineTest, NoB2FileWithoutTheOption)
{
    // Run in an empty directory, where B2T.xvg would be written by default
    const std::filesystem::path dir(fileManager().getTemporaryFilePath("withoutB2"));
    std::filesystem::remove_all(dir);
    std::filesystem::create_directories(dir);
    const auto here = std::filesystem::current_path();
    std::filesystem::current_path(dir);
    gmx::test::CommandLine cmd;
    cmd.append("b2");
    cmd.addOption("-ff", fileManager().getInputFilePath("forcefields/SPCE.xml"));
    cmd.addOption("-f", fileManager().getInputFilePath("molecules/water_dimer.pdb"));
    cmd.addOption("-mindist", 0.1);
    cmd.addOption("-maxdist", 1.2);
    cmd.addOption("-ndist", 11);
    cmd.addOption("-maxdimer", 8);
    cmd.addOption("-T1", 400.0);
    cmd.addOption("-T2", 500.0);
    cmd.addOption("-dT", 100.0);
    cmd.addOption("-g", (dir / "b2.log").string());
    const int status = b2(cmd.argc(), cmd.argv());
    std::filesystem::current_path(here);
    ASSERT_EQ(0, status);
    // The second virial is in the log, and no file was asked for
    EXPECT_TRUE(std::filesystem::exists(dir / "b2.log"));
    EXPECT_FALSE(std::filesystem::exists(dir / "B2T.xvg"));
    EXPECT_FALSE(std::filesystem::exists(dir / "mayer.xvg"));
    EXPECT_FALSE(std::filesystem::exists(dir / "pmf.xvg"));
    EXPECT_FALSE(std::filesystem::exists(dir / "b2.json"));
}

TEST_F(SecondVirialWithoutCommandLineTest, WrongOptions)
{
    std::vector<std::pair<B2Options, std::string>> wrong;
    {
        auto o = shortCalculation("w1");
        o.forceFieldFile.clear();
        wrong.emplace_back(o, "-ff");
    }
    {
        auto o = shortCalculation("w2");
        o.compounds = CompoundReader();
        wrong.emplace_back(o, "-f");
    }
    {
        auto o = shortCalculation("w3");
        o.maxDimers = 0;
        wrong.emplace_back(o, "-maxdimer");
    }
    {
        auto o = shortCalculation("w4");
        o.shellMaxIter = 0;
        wrong.emplace_back(o, "-shellMaxIter");
    }
    {
        auto o = shortCalculation("w5");
        o.rerun.setTemperatures(400, 300, 10);
        wrong.emplace_back(o, "-T2");
    }
    {
        auto o = shortCalculation("w6");
        o.rerun.setTemperatures(0, 400, 100);
        wrong.emplace_back(o, "-T1");
    }
    {
        auto o = shortCalculation("w7");
        o.rerun.setBlockSize(-1);
        wrong.emplace_back(o, "-block");
    }
    {
        auto o = shortCalculation("w8");
        o.rerun.setBeads(-1);
        wrong.emplace_back(o, "-nbeads");
    }
    {
        auto o = shortCalculation("w9");
        o.rerun.setRingPolymers(2, 0, 0.00025, 0.05, 10, 10);
        wrong.emplace_back(o, "-npolymers");
    }
    {
        auto o = shortCalculation("w10");
        o.rerun.setRingPolymers(2, 10, 0, 0.05, 10, 10);
        wrong.emplace_back(o, "-pidt");
    }
    {
        auto o = shortCalculation("w11");
        o.rerun.setRingPolymers(2, 10, 0.00025, 0, 10, 10);
        wrong.emplace_back(o, "-pitau");
    }
    {
        auto o = shortCalculation("w12");
        o.rerun.setRingPolymers(2, 10, 0.00025, 0.05, -1, 10);
        wrong.emplace_back(o, "-piequil");
    }
    {
        auto o = shortCalculation("w13");
        o.rerun.setRingPolymers(2, 10, 0.00025, 0.05, 10, -1);
        wrong.emplace_back(o, "-pistride");
    }
    {
        // Flexible monomers are not read from a trajectory
        auto o = shortCalculation("w14");
        o.rerun.setBeads(1);
        o.rerun.gendimers()->setTrajectory("dimers.pdb");
        wrong.emplace_back(o, "-traj");
    }
    {
        // The time step is too large for the springs between many beads
        auto o = shortCalculation("w15");
        o.rerun.setRingPolymers(64, 10, 0.002, 0.05, 10, 10);
        wrong.emplace_back(o, "time step");
    }
    CommunicationRecord cr;
    cr.init(cr.size());
    for (const auto &w : wrong)
    {
        MsgHandler msghandler;
        msghandler.setPrintLevel(ACTStatus::Fatal);
        try
        {
            runSecondVirial(&cr, &msghandler, w.first);
            ADD_FAILURE() << "Accepted options with a wrong " << w.second;
        }
        catch (const gmx::InvalidInputError &ex)
        {
            EXPECT_NE(std::string::npos, std::string(ex.what()).find(w.second)) << ex.what();
        }
        EXPECT_FALSE(std::filesystem::exists(w.first.jsonFile)) << w.second;
    }
    // The program says the same and stops
    gmx::test::CommandLine cmd;
    cmd.append("b2");
    cmd.addOption("-ff", fileManager().getInputFilePath("forcefields/SPCE.xml"));
    cmd.addOption("-f", fileManager().getInputFilePath("molecules/water_dimer.pdb"));
    cmd.addOption("-T1", -10.0);
    cmd.addOption("-g", fileManager().getTemporaryFilePath("wrong.log"));
    EXPECT_EQ(1, b2(cmd.argc(), cmd.argv()));
}

/*! \brief The second virial and its derivatives at each temperature, from the json file of b2
 * \param[in] file The json file
 * \return For each temperature key the total, its first and its second derivative
 */
static std::map<std::string, std::array<double, 3>> totalsWithDerivatives(const std::string &file)
{
    std::map<std::string, std::array<double, 3>> totals;
    const auto json = readJsonOutput(file);
    const auto &b2  = json["SecondVirialCoefficient"]["Second virial coefficients"];
    const std::string total("B2(Total)");
    for (auto it = b2.begin(); it != b2.end(); ++it)
    {
        if (it.value().is_object() && it.value().contains(total))
        {
            const auto &t = it.value();
            totals[it.key()] = { t[total].get<double>(),
                                 t.contains("dB2/dT") ? t["dB2/dT"][total].get<double>() : 0.0,
                                 t.contains("d2B2/dT2") ? t["d2B2/dT2"][total].get<double>() : 0.0 };
        }
    }
    return totals;
}

// Test: The temperature derivatives of the second virial of the water
// dimer, with its quantum corrections, are those of the second virial at
// neighbouring temperatures, which comes from the same dimers. The second
// virial itself does not change with -dbdt.
TEST_F(SecondVirialWithoutCommandLineTest, TemperatureDerivatives)
{
    CommunicationRecord cr;
    cr.init(cr.size());
    auto with    = shortCalculation("with");
    auto without = shortCalculation("without");
    const double h = 1;
    for (auto *o : { &with, &without })
    {
        o->rerun.setTemperatures(400 - h, 400 + h, h);
    }
    const auto db2 = fileManager().getTemporaryFilePath("with-dB2dT.xvg");
    with.rerun.setDerivatives(true, db2);
    for (const auto *o : { &with, &without })
    {
        MsgHandler msghandler;
        msghandler.setPrintLevel(ACTStatus::Fatal);
        ASSERT_EQ(0, runSecondVirial(&cr, &msghandler, *o));
    }
    const auto b2  = totalsWithDerivatives(with.jsonFile);
    const auto b2o = totalsWithDerivatives(without.jsonFile);
    ASSERT_EQ(3U, b2.size());
    for (const auto &t : b2)
    {
        ASSERT_TRUE(b2o.find(t.first) != b2o.end()) << t.first;
        EXPECT_EQ(t.second[0], b2o.at(t.first)[0]) << t.first;
    }
    const auto &lo  = b2.at("T = 399 K");
    const auto &mid = b2.at("T = 400 K");
    const auto &hi  = b2.at("T = 401 K");
    const double d1 = (hi[0] - lo[0])/(2*h);
    const double d2 = (hi[0] - 2*mid[0] + lo[0])/(h*h);
    EXPECT_NE(0, mid[1]);
    EXPECT_NEAR(d1, mid[1], 1e-3*std::abs(d1));
    EXPECT_NEAR(d2, mid[2], 1e-3*std::abs(d2));
    // The plot has the total and the four components of both derivatives
    const auto rows = textWithoutComments(db2);
    std::istringstream in(rows);
    std::string        line;
    int                nrow = 0;
    while (std::getline(in, line))
    {
        if (line.empty() || line[0] == '@')
        {
            continue;
        }
        std::istringstream words(line);
        std::vector<double> v;
        double              x;
        while (words >> x)
        {
            v.push_back(x);
        }
        EXPECT_EQ(11U, v.size()) << line;
        nrow += 1;
    }
    EXPECT_EQ(3, nrow);
}

//! The second virial with flexible monomers
class SecondVirialFlexibleTest : public SecondVirialWithoutCommandLineTest
{
protected:
    /*! \brief The options of a short calculation
     * \param[in] label      For the names of the files
     * \param[in] forceField The force field in src/act/testdata/forcefields
     * \param[in] ndimer     The number of orientations
     * \return The options
     */
    B2Options options(const std::string &label, const std::string &forceField, int ndimer)
    {
        auto o = shortCalculation(label);
        o.forceFieldFile = fileManager().getInputFilePath("forcefields/" + forceField);
        o.maxDimers      = ndimer;
        o.rerun.setOutputFiles("", "");
        o.rerun.gendimers()->setDistances(0.2, 1.2, 51);
        o.rerun.gendimers()->finishSettings();
        return o;
    }

    /*! \brief Compute the second virial
     * \param[in] options What to compute
     * \return the content of the JSON file below the second virial coefficients
     */
    nlohmann::json run(const B2Options &options)
    {
        CommunicationRecord cr;
        cr.init(cr.size());
        MsgHandler          msghandler;
        msghandler.setPrintLevel(ACTStatus::Fatal);
        EXPECT_EQ(0, runSecondVirial(&cr, &msghandler, options));
        const auto tree = readJsonOutput(options.jsonFile);
        const std::string key("Second virial coefficients");
        if (!tree.contains("SecondVirialCoefficient") || !tree["SecondVirialCoefficient"].contains(key))
        {
            ADD_FAILURE() << "No second virial in " << options.jsonFile;
            return {};
        }
        return tree["SecondVirialCoefficient"][key];
    }

    /*! \brief Check that monomers that do not move give the classical second virial of rigid ones
     * \param[in] forceField The force field in src/act/testdata/forcefields
     * \param[in] nbeads     The number of beads
     */
    void frozenSameAsRigid(const std::string &forceField, int nbeads)
    {
        const auto label  = forceField + std::to_string(nbeads);
        auto       r      = options("rigid" + label, forceField, 24);
        r.rerun.setDerivatives(true);
        const auto rigid  = run(r);
        auto       o      = options("frozen" + label, forceField, 24);
        // No dynamics: all beads of all structures are the minimized monomer
        o.rerun.setRingPolymers(nbeads, 3, 0.00025, 0.05, 0, 0);
        o.rerun.setDerivatives(true);
        const auto frozen = run(o);
        for(const auto &T : { "T = 400 K", "T = 500 K" })
        {
            ASSERT_TRUE(rigid.contains(T) && frozen.contains(T));
            // The quantum corrections of rigid monomers are not there
            EXPECT_FALSE(frozen[T].contains("B2(Classical)"));
            EXPECT_TRUE(frozen[T].contains("Standard error"));
            double classical = jsonNumber(rigid[T]["B2(Classical)"]);
            double total     = jsonNumber(frozen[T]["B2(Total)"]);
            EXPECT_NEAR(classical, total, std::abs(classical)*(GMX_DOUBLE ? 1e-9 : 2e-3)) << forceField << " " << T;
            // The structures do not change with the temperature either
            ASSERT_TRUE(rigid[T].contains("dB2/dT") && frozen[T].contains("dB2/dT"));
            double dclassical = jsonNumber(rigid[T]["dB2/dT"]["B2(Classical)"]);
            double dtotal     = jsonNumber(frozen[T]["dB2/dT"]);
            EXPECT_NEAR(dclassical, dtotal, std::abs(dclassical)*(GMX_DOUBLE ? 1e-9 : 2e-3)) << forceField << " " << T;
            EXPECT_TRUE(frozen[T].contains("Standard error of dB2/dT"));
            double d2classical = jsonNumber(rigid[T]["d2B2/dT2"]["B2(Classical)"]);
            double d2total     = jsonNumber(frozen[T]["d2B2/dT2"]);
            EXPECT_NEAR(d2classical, d2total, std::abs(d2classical)*(GMX_DOUBLE ? 1e-9 : 2e-3)) << forceField << " " << T;
        }
        EXPECT_EQ(nbeads, static_cast<int>(jsonNumber(frozen["Beads"])));
    }

    /*! \brief A number of the JSON output, which may be written as text
     * \param[in] value The value
     * \return the number
     */
    static double jsonNumber(const nlohmann::json &value)
    {
        return value.is_string() ? std::stod(value.get<std::string>()) : value.get<double>();
    }
};

TEST_F(SecondVirialFlexibleTest, FrozenMonomersSameAsRigid)
{
    frozenSameAsRigid("SPCE.xml", 1);
    frozenSameAsRigid("SPCE.xml", 3);
}

TEST_F(SecondVirialFlexibleTest, FrozenMonomersSameAsRigidVirtualSites)
{
    frozenSameAsRigid("TIP5P.xml", 2);
}

TEST_F(SecondVirialFlexibleTest, FrozenMonomersSameAsRigidShells)
{
    frozenSameAsRigid("SWM4-NDP.xml", 2);
}

// Test: The second virial of a dimer of two different compounds does not
// depend on which one comes first: the classical part and the correction
// of the forces are the same, and the corrections of the torques, each
// with the moments of inertia of its own compound, change places. On the
// grid of orientations the first compound is not rotated about the line
// between the compounds, the results of both orders agree within 1e-6
// cm^3/mol nevertheless.
TEST_F(SecondVirialFlexibleTest, HeteroDimerSwapped)
{
    // Water first instead of methanol
    const std::string swapped = fileManager().getTemporaryFilePath("water#methanol.pdb");
    {
        std::ifstream            in(fileManager().getInputFilePath("molecules/methanol#water.pdb"));
        std::vector<std::string> methanol, water;
        for (std::string line; std::getline(in, line); )
        {
            if (line.rfind("HETATM", 0) == 0)
            {
                (line.find("HOH") != std::string::npos ? water : methanol).push_back(line);
            }
        }
        ASSERT_EQ(6u, methanol.size());
        ASSERT_EQ(3u, water.size());
        std::ofstream out(swapped);
        out << "COMPND    water_methanol\n";
        int serial = 1;
        for (const auto *lines : { &water, &methanol })
        {
            for (auto line : *lines)
            {
                out << line.replace(6, 5, gmx::formatString("%5d", serial++)) << "\n";
            }
        }
        out << "CONECT    1    2    3\nCONECT    4    5    6\nCONECT    6    4    7    8    9\nEND\n";
    }
    std::map<std::string, nlohmann::json> result;
    for (const std::string order : { "methanol-water", "water-methanol" })
    {
        auto o = options(order, "ACS-g1.xml", 7776);
        o.compounds.setFileName(order == "methanol-water" ?
                                fileManager().getInputFilePath("molecules/methanol#water.pdb") : swapped);
        o.rerun.gendimers()->setGaussGrid(6, 6, 6);
        o.rerun.gendimers()->setDistances(0.15, 1.2, 43);
        o.rerun.gendimers()->finishSettings();
        result[order] = run(o);
    }
    for (const std::string T : { "T = 400 K", "T = 500 K" })
    {
        SCOPED_TRACE(T);
        ASSERT_TRUE(result["methanol-water"].contains(T) && result["water-methanol"].contains(T));
        const auto &mw = result["methanol-water"][T];
        const auto &wm = result["water-methanol"][T];
        const auto value = [](const nlohmann::json &js, const char *key) { return jsonNumber(js[key]); };
        // In cm^3/mol, the classical part is of the order of one with this force field
        const double toler = gmx::test::precisionTolerance(1e-4, 1e-3);
        for (const char *key : { "B2(Classical)", "B2(Force)", "B2(Total)" })
        {
            EXPECT_NEAR(value(mw, key), value(wm, key), toler) << key;
        }
        EXPECT_NEAR(value(mw, "B2(Torque1)"), value(wm, "B2(Torque2)"), toler);
        EXPECT_NEAR(value(mw, "B2(Torque2)"), value(wm, "B2(Torque1)"), toler);
        // Water has the smaller moments of inertia and the larger correction
        EXPECT_GT(value(mw, "B2(Torque1)"), 0.02);
        EXPECT_GT(value(mw, "B2(Torque2)"), 1.5*value(mw, "B2(Torque1)"));
        EXPECT_GT(value(mw, "B2(Force)"), 0.05);
        for (const auto *js : { &mw, &wm })
        {
            EXPECT_NEAR(value(*js, "B2(Classical)") + value(*js, "B2(Force)") +
                        0.5*(value(*js, "B2(Torque1)") + value(*js, "B2(Torque2)")),
                        value(*js, "B2(Total)"), 1e-4);
        }
    }
}

TEST_F(SecondVirialFlexibleTest, SameSeedSameResult)
{
    std::vector<double> b2;
    for(int i = 0; i < 3; i++)
    {
        auto o = options("seed" + std::to_string(i), "SPCE.xml", 32);
        o.rerun.setRingPolymers(4, 16, 0.00025, 0.05, 100, 20);
        o.rerun.gendimers()->setSeed(i < 2 ? 11 : 12);
        const auto res = run(o);
        ASSERT_TRUE(res.contains("T = 400 K"));
        b2.push_back(jsonNumber(res["T = 400 K"]["B2(Total)"]));
        EXPECT_TRUE(std::isfinite(b2.back()));
        EXPECT_GT(jsonNumber(res["T = 400 K"]["Standard error"]), 0);
    }
    EXPECT_EQ(b2[0], b2[1]);
    EXPECT_NE(b2[0], b2[2]);
}

TEST_F(SecondVirialFlexibleTest, ClassicalFlexibleWater)
{
    // Classical flexible monomers are bound more strongly than rigid ones,
    // since they adapt to each other. The difference is clear at 600 K,
    // where the second virial converges fast with the number of orientations.
    auto rigid = options("rigid600", "SPCE.xml", 16384);
    rigid.rerun.setTemperatures(600, 600, 100);
    auto flex  = rigid;
    flex.jsonFile = fileManager().getTemporaryFilePath("flex600.json");
    flex.rerun.setRingPolymers(1, 2000, 0.00025, 0.02, 2000, 40);
    const auto r = run(rigid);
    const auto f = run(flex);
    const std::string T("T = 600 K");
    ASSERT_TRUE(r.contains(T) && f.contains(T));
    double classical = jsonNumber(r[T]["B2(Classical)"]);
    double flexible  = jsonNumber(f[T]["B2(Total)"]);
    double error     = jsonNumber(f[T]["Standard error"]);
    // An independent calculation with distances up to 2 nm gives -204.3
    // and -231.6 +/- 1.5 cm^3/mol, of which 8 are from beyond the 1.2 nm
    // used here. The structures of the monomers depend on the random
    // numbers of the standard library, the standard error is about 7.
    EXPECT_NEAR(-196.5, classical, 4);
    EXPECT_NEAR(-224, flexible, 25);
    EXPECT_LT(flexible, classical - 8);
    EXPECT_GT(error, 0);
    EXPECT_LT(error, 25);
}

TEST_F(SecondVirialFlexibleTest, QuantumArgon)
{
    // An atom has no structure to sample, so its second virial tests the
    // quantum mechanical part only: the ring polymers of two free atoms.
    // The numbers are from an independent calculation for the buffered 14-7
    // potential of this force field at 80 K, between 0.25 and 1.5 nm: the
    // classical integral is -642.412 cm^3/mol, the first term of the
    // Wigner-Kirkwood series 6.856, the second -0.109, and a path integral
    // with 16 beads, in which the ring polymer of the distance vector is
    // drawn from its normal distribution, gives -635.720 +/- 0.016.
    auto rigid = options("argon-rigid", "noble-halgren14-7.xml", 8);
    rigid.compounds.setFileName(fileManager().getInputFilePath("molecules/argon#argon.pdb"));
    rigid.rerun.setTemperatures(80, 80, 10);
    rigid.rerun.gendimers()->setDistances(0.25, 1.5, 251);
    rigid.rerun.gendimers()->finishSettings();
    auto one     = rigid;
    one.jsonFile = fileManager().getTemporaryFilePath("argon-one.json");
    one.rerun.setRingPolymers(1, 8, 0.00025, 0.05, 100, 10);
    auto beads     = rigid;
    beads.jsonFile = fileManager().getTemporaryFilePath("argon-beads.json");
    beads.maxDimers = 2048;
    beads.rerun.setRingPolymers(16, 2000, 0.00025, 0.05, 2000, 100);
    const auto r = run(rigid);
    const auto o = run(one);
    const auto b = run(beads);
    const std::string T("T = 80 K");
    ASSERT_TRUE(r.contains(T) && o.contains(T) && b.contains(T));
    double classical = jsonNumber(r[T]["B2(Classical)"]);
    double force     = jsonNumber(r[T]["B2(Force)"]);
    double oneBead   = jsonNumber(o[T]["B2(Total)"]);
    double quantum   = jsonNumber(b[T]["B2(Total)"]);
    double error     = jsonNumber(b[T]["Standard error"]);
    EXPECT_NEAR(-642.412, classical, 0.05);
    EXPECT_NEAR(6.856, force, 0.01);
    // One bead of an atom does not move
    EXPECT_NEAR(classical, oneBead, std::abs(classical)*(GMX_DOUBLE ? 1e-9 : 2e-3));
    // The ring polymers depend on the random numbers of the standard
    // library, the standard error is about 0.1.
    EXPECT_NEAR(-635.72, quantum, 1.0);
    // At this temperature the series converges, and the beads agree with it
    EXPECT_NEAR(force - 0.109, quantum - classical, 1.0);
    EXPECT_GT(error, 0);
    EXPECT_LT(error, 0.5);
}

/*! \brief Read the rows of numbers of an xvg file
 * \param[in] fileName The file
 * \return the numbers of each row, without the comments and the legends
 */
static std::vector<std::vector<double>> xvgRows(const std::string &fileName)
{
    std::vector<std::vector<double>> rows;
    std::ifstream                    in(fileName);
    EXPECT_TRUE(in.good()) << "Cannot open " << fileName;
    for (std::string line; std::getline(in, line); )
    {
        if (line.empty() || '#' == line[0] || '@' == line[0])
        {
            continue;
        }
        std::istringstream  iss(line);
        std::vector<double> row;
        for (double value; iss >> value; )
        {
            row.push_back(value);
        }
        rows.push_back(row);
    }
    return rows;
}

TEST_F(SecondVirialFlexibleTest, QuantumArgonDerivative)
{
    // The temperature derivative of the path integral includes the change of
    // the ring polymers with the temperature. For argon at 80 K the
    // Wigner-Kirkwood series converges, see QuantumArgon: the derivatives of
    // the classical second virial and of its first quantum correction of
    // rigid monomers give it, apart from 0.006 cm^3/(mol K) of the second
    // correction. The quantum part is -0.34 cm^3/(mol K), and the standard
    // error of the path integral about 0.004.
    auto rigid = options("argon-rigid-d", "noble-halgren14-7.xml", 8);
    rigid.compounds.setFileName(fileManager().getInputFilePath("molecules/argon#argon.pdb"));
    rigid.rerun.setTemperatures(80, 80, 10);
    rigid.rerun.gendimers()->setDistances(0.25, 1.5, 251);
    rigid.rerun.gendimers()->finishSettings();
    rigid.rerun.setDerivatives(true);
    auto beads      = rigid;
    beads.jsonFile  = fileManager().getTemporaryFilePath("argon-beads-d.json");
    beads.maxDimers = 2048;
    beads.rerun.setRingPolymers(16, 2000, 0.00025, 0.05, 2000, 100);
    const auto db2File = fileManager().getTemporaryFilePath("argon-beads-d.xvg");
    beads.rerun.setDerivatives(true, db2File);
    const auto r = run(rigid);
    const auto b = run(beads);
    const std::string T("T = 80 K");
    ASSERT_TRUE(r.contains(T) && b.contains(T));
    ASSERT_TRUE(r[T].contains("dB2/dT") && b[T].contains("dB2/dT"));
    double classical = jsonNumber(r[T]["dB2/dT"]["B2(Classical)"]);
    double force     = jsonNumber(r[T]["dB2/dT"]["B2(Force)"]);
    double quantum   = jsonNumber(b[T]["dB2/dT"]);
    double error     = jsonNumber(b[T]["Standard error of dB2/dT"]);
    EXPECT_NEAR(17.923, classical, 0.01);
    EXPECT_NEAR(-0.337, force, 0.005);
    EXPECT_NEAR(classical + force + 0.006, quantum, 0.05);
    // The second derivative: -0.8538 + 0.0234 from the classical part and
    // the first correction, the second correction is about -0.0006, the
    // standard error about 0.0004
    double classical2 = jsonNumber(r[T]["d2B2/dT2"]["B2(Classical)"]);
    double force2     = jsonNumber(r[T]["d2B2/dT2"]["B2(Force)"]);
    double quantum2   = jsonNumber(b[T]["d2B2/dT2"]);
    double error2     = jsonNumber(b[T]["Standard error of d2B2/dT2"]);
    EXPECT_NEAR(-0.8538, classical2, 0.001);
    EXPECT_NEAR(0.0234, force2, 0.001);
    EXPECT_NEAR(classical2 + force2 - 0.0006, quantum2, 0.003);
    EXPECT_GT(error2, 0);
    EXPECT_LT(error2, 0.002);
    EXPECT_GT(error, 0);
    EXPECT_LT(error, 0.03);
    // The derivative of the total and its standard error
    const auto rows = xvgRows(db2File);
    ASSERT_EQ(1, rows.size());
    ASSERT_EQ(5, rows[0].size());
    EXPECT_EQ(80, rows[0][0]);
    EXPECT_NEAR(quantum, rows[0][1], 1e-4*std::abs(quantum));
    EXPECT_NEAR(error, rows[0][2], 1e-3*error);
    EXPECT_NEAR(quantum2, rows[0][3], 1e-4*std::abs(quantum2));
    EXPECT_NEAR(error2, rows[0][4], 1e-3*error2);
}

TEST_F(SecondVirialFlexibleTest, QuantumWaterDerivative)
{
    // For flexible water the intramolecular forces of the dimer and of the
    // monomers cancel in the derivative. The integral of the derivatives
    // from 550 to 650 K, with Simpson's rule, should be the change of the
    // second virial, within their standard errors. With more sampling,
    // 131072 orientations and 48000 structures of each compound, the
    // derivatives are 1.906, 1.196 and 0.817 cm^3/(mol K) with standard
    // errors of 0.02, and the change of the second virial 124.0 +/- 2.7
    // cm^3/mol, the integral 125.1. The second derivatives are -0.01897,
    // -0.01023 and -0.005885 cm^3/(mol K^2) with standard errors of 0.0006,
    // 0.0003 and 0.0001, their integral is -1.096 and the change of the
    // first derivative -1.089 +/- 0.024.
    auto o = options("water-beads-d", "SPCE.xml", 16384);
    o.rerun.setTemperatures(550, 650, 50);
    o.rerun.gendimers()->setDistances(0.2, 1.5, 66);
    o.rerun.gendimers()->finishSettings();
    o.rerun.setRingPolymers(8, 2000, 0.00025, 0.05, 2000, 50);
    o.rerun.setDerivatives(true);
    const auto res = run(o);
    double       b2[3], b2err[3], db2[3], db2err[3], d2b2[3], d2b2err[3];
    const double reference[3]  = { 1.906, 1.196, 0.817 };
    const double reference2[3] = { -0.01897, -0.01023, -0.005885 };
    int    i = 0;
    for(const auto &T : { "T = 550 K", "T = 600 K", "T = 650 K" })
    {
        ASSERT_TRUE(res.contains(T) && res[T].contains("dB2/dT"));
        b2[i]     = jsonNumber(res[T]["B2(Total)"]);
        b2err[i]  = jsonNumber(res[T]["Standard error"]);
        db2[i]    = jsonNumber(res[T]["dB2/dT"]);
        db2err[i] = jsonNumber(res[T]["Standard error of dB2/dT"]);
        EXPECT_GT(db2err[i], 0) << T;
        EXPECT_LT(db2err[i], 0.3) << T;
        // The structures depend on the random numbers of the standard
        // library, the standard errors here are about 0.05 to 0.15
        EXPECT_NEAR(reference[i], db2[i], 4*db2err[i] + 0.02) << T;
        d2b2[i]    = jsonNumber(res[T]["d2B2/dT2"]);
        d2b2err[i] = jsonNumber(res[T]["Standard error of d2B2/dT2"]);
        EXPECT_GT(d2b2err[i], 0) << T;
        EXPECT_LT(d2b2err[i], 0.004) << T;
        EXPECT_NEAR(reference2[i], d2b2[i], 4*d2b2err[i] + 2e-4) << T;
        i++;
    }
    // B2 increases with the temperature, less and less
    EXPECT_GT(db2[0], db2[1]);
    EXPECT_GT(db2[1], db2[2]);
    EXPECT_GT(db2[2], 0);
    double h        = 100.0/6;
    double integral = h*(db2[0] + 4*db2[1] + db2[2]);
    double change   = b2[2] - b2[0];
    double error    = std::sqrt(gmx::square(b2err[0]) + gmx::square(b2err[2]) +
                                gmx::square(h)*(gmx::square(db2err[0]) + 16*gmx::square(db2err[1]) +
                                                gmx::square(db2err[2])));
    // Four standard errors, about 12 cm^3/mol
    EXPECT_NEAR(change, integral, 4*error);
    EXPECT_NEAR(124.0, integral, 4*error + 3);
    // The same for the second derivative and the change of the first
    double integral2 = h*(d2b2[0] + 4*d2b2[1] + d2b2[2]);
    double change2   = db2[2] - db2[0];
    double error2    = std::sqrt(gmx::square(db2err[0]) + gmx::square(db2err[2]) +
                                 gmx::square(h)*(gmx::square(d2b2err[0]) + 16*gmx::square(d2b2err[1]) +
                                                 gmx::square(d2b2err[2])));
    EXPECT_NEAR(change2, integral2, 4*error2);
}

TEST_F(SecondVirialFlexibleTest, PotentialOfMeanForceArgon)
{
    // For two atoms the classical potential of mean force along their
    // distance is the potential itself, at any temperature. With beads it
    // is higher where the potential is curved upwards. The numbers are
    // from an independent calculation for the buffered 14-7 potential of
    // this force field: the potential, and with 16 beads at 80 K a path
    // integral in which the ring polymer of the distance vector is drawn
    // from its normal distribution, with errors below 1e-4 kJ/mol.
    const std::vector<double> distance  = { 0.36, 0.40, 0.415, 0.5, 0.7 };
    const std::vector<double> potential = { 0.47630, -1.56358, -1.57610, -0.72170, -0.07974 };
    const std::vector<double> beads16   = { 0.53805, -1.54974, -1.56899, -0.72238, -0.07983 };
    auto rigid = options("argon-pmf", "noble-halgren14-7.xml", 8);
    rigid.compounds.setFileName(fileManager().getInputFilePath("molecules/argon#argon.pdb"));
    rigid.rerun.setTemperatures(80, 100, 20);
    rigid.rerun.gendimers()->setDistances(0.25, 1.5, 251);
    rigid.rerun.gendimers()->finishSettings();
    const auto rigidFile = fileManager().getTemporaryFilePath("argon-pmf-rigid.xvg");
    rigid.rerun.setPmfFile(rigidFile);
    auto beads      = rigid;
    beads.jsonFile  = fileManager().getTemporaryFilePath("argon-pmf-beads.json");
    beads.maxDimers = 2048;
    beads.rerun.setTemperatures(80, 80, 10);
    beads.rerun.setRingPolymers(16, 2000, 0.00025, 0.05, 2000, 100);
    const auto beadsFile = fileManager().getTemporaryFilePath("argon-pmf-beads.xvg");
    beads.rerun.setPmfFile(beadsFile);
    (void) run(rigid);
    (void) run(beads);
    const auto find = [](const std::vector<std::vector<double>> &rows, double r)
    {
        for(const auto &row : rows)
        {
            if (std::abs(row[0] - r) < 1e-6)
            {
                return row;
            }
        }
        ADD_FAILURE() << "No distance " << r;
        return std::vector<double>(3, 0.0);
    };
    // The potential at 80 and at 100 K
    const auto rrows = xvgRows(rigidFile);
    ASSERT_GT(rrows.size(), 200U);
    for(size_t i = 0; i < distance.size(); i++)
    {
        const auto row = find(rrows, distance[i]);
        ASSERT_EQ(3U, row.size());
        EXPECT_NEAR(potential[i], row[1], GMX_DOUBLE ? 2e-5 : 1e-3) << distance[i];
        EXPECT_NEAR(potential[i], row[2], GMX_DOUBLE ? 2e-5 : 1e-3) << distance[i];
    }
    // Where the atoms overlap, with more than 27 kT, there are no values
    EXPECT_GT(rrows[0][0], 0.25);
    EXPECT_LT(rrows[0][0], 0.33);
    EXPECT_LT(rrows[0][1], 27*BOLTZ*80);
    EXPECT_GT(rrows[0][1], 15*BOLTZ*80);
    EXPECT_NEAR(1.5, rrows.back()[0], 1e-6);
    // With beads there is a standard error as well, of about 0.001 kJ/mol
    // at the shortest of these distances and less beyond
    const auto brows = xvgRows(beadsFile);
    ASSERT_GT(brows.size(), 200U);
    for(size_t i = 0; i < distance.size(); i++)
    {
        const auto row = find(brows, distance[i]);
        ASSERT_EQ(3U, row.size());
        EXPECT_NEAR(beads16[i], row[1], 0.012) << distance[i];
        EXPECT_GT(row[2], 0.0) << distance[i];
        EXPECT_LT(row[2], 0.01) << distance[i];
    }
    // The beads raise the potential of mean force on the repulsive side
    EXPECT_GT(find(brows, 0.36)[1], potential[0] + 0.04);
}

TEST_F(SecondVirialFlexibleTest, CommandLine)
{
    const auto common = [this](gmx::test::CommandLine *cmd, const std::string &label)
    {
        cmd->append("b2");
        cmd->addOption("-ff", fileManager().getInputFilePath("forcefields/SPCE.xml"));
        cmd->addOption("-f", fileManager().getInputFilePath("molecules/water_dimer.pdb"));
        cmd->addOption("-mindist", 0.2);
        cmd->addOption("-maxdist", 1.2);
        cmd->addOption("-ndist", 51);
        cmd->addOption("-maxdimer", 16);
        cmd->addOption("-T1", 500.0);
        cmd->addOption("-T2", 500.0);
        cmd->addOption("-dT", 100.0);
        cmd->addOption("-npolymers", 8);
        cmd->addOption("-piequil", 50);
        cmd->addOption("-pistride", 10);
        cmd->addOption("-json", fileManager().getTemporaryFilePath(label + ".json"));
        cmd->addOption("-b2", fileManager().getTemporaryFilePath(label + "-B2T.xvg"));
        cmd->addOption("-eh", fileManager().getTemporaryFilePath(label + "-mayer.xvg"));
        cmd->addOption("-pmf", fileManager().getTemporaryFilePath(label + "-pmf.xvg"));
        cmd->addOption("-g", fileManager().getTemporaryFilePath(label + ".log"));
    };
    const auto total = [this](const std::string &label)
    {
        const auto tree = readJsonOutput(fileManager().getTemporaryFilePath(label + ".json"));
        return jsonNumber(tree["SecondVirialCoefficient"]["Second virial coefficients"]["T = 500 K"]["B2(Total)"]);
    };
    // -flex is one bead
    gmx::test::CommandLine flex, one, four;
    common(&flex, "flex");
    flex.append("-flex");
    ASSERT_EQ(0, b2(flex.argc(), flex.argv()));
    common(&one, "one");
    one.addOption("-nbeads", 1);
    ASSERT_EQ(0, b2(one.argc(), one.argv()));
    EXPECT_EQ(total("flex"), total("one"));
    common(&four, "four");
    four.addOption("-nbeads", 4);
    ASSERT_EQ(0, b2(four.argc(), four.argv()));
    EXPECT_NE(total("four"), total("one"));
    // The files with the total, its error, the Mayer function and the
    // potential of mean force
    for(const auto &file : { "four-B2T.xvg", "four-mayer.xvg", "four-pmf.xvg" })
    {
        const auto text = textWithoutComments(fileManager().getTemporaryFilePath(file));
        EXPECT_FALSE(text.empty()) << file;
    }
    // A wrong number of beads stops the program
    gmx::test::CommandLine wrong;
    common(&wrong, "wrongbeads");
    wrong.addOption("-nbeads", -2);
    EXPECT_EQ(1, b2(wrong.argc(), wrong.argv()));
}

TEST(B2DataTest, AddOtherData)
{
    // The sums of two sets of dimers are those of all of them
    const std::vector<double> T = { 300, 400 };
    B2Data all(4, T), first(4, T), second(4, T);
    const std::vector<size_t>    index  = { 0, 1, 2, 3 };
    const std::vector<double>    dist   = { 0.3, 0.4, 0.5, 0.6 };
    const std::vector<double>    weight = { 1, 1, 1, 1 };
    const std::vector<double>    force2[2] = { { 1, 2, 3, 4 }, { 4, 3, 2, 1 } };
    const std::vector<gmx::RVec> torque[2] = { std::vector<gmx::RVec>(4, { 1, 2, 3 }),
                                               std::vector<gmx::RVec>(4, { 3, 2, 1 }) };
    const std::vector<double>    e1 = { 5, -3, -1, -0.2 }, e2 = { 8, -4, -1.5, -0.1 };
    all.addOrientation(index, dist, e1, force2, torque, weight);
    all.addOrientation(index, dist, e2, force2, torque, weight);
    first.addOrientation(index, dist, e1, force2, torque, weight);
    second.addOrientation(index, dist, e2, force2, torque, weight);
    // The distances are set, the first set has no dimers of its own process
    B2Data sum(4, T);
    sum.setDistances(dist);
    sum.add(&first);
    sum.add(&second);
    EXPECT_EQ(all.nDimer(), sum.nDimer());
    MsgHandler msghandler;
    const std::vector<double>    mass    = { 18, 18 };
    const std::vector<gmx::RVec> inertia = { { 1, 2, 3 }, { 1, 2, 3 } };
    for(size_t iTemp = 0; iTemp < T.size(); iTemp++)
    {
        double beta = 1.0/(BOLTZ*T[iTemp]);
        double b[2][4];
        all.integrate(&msghandler, iTemp, beta, mass, inertia, &b[0][0], &b[0][1], &b[0][2], &b[0][3]);
        sum.integrate(&msghandler, iTemp, beta, mass, inertia, &b[1][0], &b[1][1], &b[1][2], &b[1][3]);
        for(int k = 0; k < 4; k++)
        {
            EXPECT_DOUBLE_EQ(b[0][k], b[1][k]);
        }
        EXPECT_EQ(all.mayer(iTemp), sum.mayer(iTemp));
    }
    EXPECT_EQ(dist, sum.distances());
    // Other distances or temperatures cannot be added
    B2Data other(5, T), otherT(4, { 300, 500 });
    EXPECT_THROW(sum.add(&other), gmx::InternalError);
    EXPECT_THROW(sum.add(&otherT), gmx::InternalError);
    EXPECT_THROW(sum.setDistances({ 1, 2 }), gmx::InternalError);
}

TEST(B2DataTest, HardSpheres)
{
    double    F2[2]      = { 0, 0 };
    gmx::RVec tau2[2]    = { { 0, 0, 0 }, { 0, 0, 0 } };
    double    sigma      = 0.3;
    const auto res        = integrateSynthetic(-1, sigma, F2, tau2, { 18, 18 },
                                               { { 1, 1, 1 }, { 1, 1, 1 } }, 1.0/(BOLTZ*300));
    EXPECT_NEAR(2*M_PI*std::pow(sigma, 3)/3, res.classical, 1e-2*2*M_PI*std::pow(sigma, 3)/3);
    EXPECT_EQ(0, res.force);
    EXPECT_EQ(0, res.torque1);
    EXPECT_EQ(0, res.torque2);
}

// Test: The translational quantum correction, Schenter Eqn. 9
TEST(B2DataTest, ForceCorrection)
{
    double    beta    = 1.0/(BOLTZ*300);
    double    F2[2]   = { 100, 300 };
    gmx::RVec tau2[2] = { { 0, 0, 0 }, { 0, 0, 0 } };
    std::vector<double> mass = { 18, 36 };
    const auto res      = integrateSynthetic(0, 0, F2, tau2, mass,
                                             { { 1, 1, 1 }, { 1, 1, 1 } }, beta);
    double expect = 0.5*hbarFactor(beta)*sphereVolume()*(F2[0]/mass[0] + F2[1]/mass[1]);
    EXPECT_NEAR(expect, res.force, integrationTolerance*expect);
}

// Test: The rotational quantum corrections, Gray and Gubbins Eqn. 3.282
TEST(B2DataTest, TorqueCorrection)
{
    double    beta    = 1.0/(BOLTZ*300);
    double    F2[2]   = { 0, 0 };
    gmx::RVec tau2    = { 50, 70, 90 };
    gmx::RVec tau[2]  = { tau2, tau2 };
    gmx::RVec I       = { 0.006, 0.012, 0.018 };
    // Identical molecules give identical torque corrections
    const auto res     = integrateSynthetic(0, 0, F2, tau, { 18, 18 }, { I, I }, beta);
    double expect = hbarFactor(beta)*sphereVolume()*(tau2[XX]/I[XX] + tau2[YY]/I[YY] + tau2[ZZ]/I[ZZ]);
    EXPECT_NEAR(expect, res.torque1, integrationTolerance*expect);
    EXPECT_DOUBLE_EQ(res.torque1, res.torque2);
    // Doubling the moments of inertia of molecule 2 halves its correction
    const gmx::RVec I2  = { 2*I[XX], 2*I[YY], 2*I[ZZ] };
    const auto res2     = integrateSynthetic(0, 0, F2, tau, { 18, 18 }, { I, I2 }, beta);
    EXPECT_DOUBLE_EQ(res.torque1, res2.torque1);
    EXPECT_NEAR(0.5*res.torque2, res2.torque2, 1e-12*res.torque2);
}

/*! \brief Integral over x from zero to infinity of exp(-a x^-12) x^-s
 * \param[in] a The prefactor in the exponent, positive
 * \param[in] s The power, larger than one
 * \return Gamma((s-1)/12) a^((1-s)/12) / 12
 */
double repulsionIntegral(double a, double s)
{
    return std::tgamma((s-1)/12)*std::pow(a, (1-s)/12)/12;
}

/* Test: The second virial coefficient of the Lennard-Jones potential
 * 4 eps ((sigma/r)^12 - (sigma/r)^6) is known as a series in the reduced
 * temperature T* = kT/eps (Hirschfelder, Curtiss and Bird, Molecular
 * theory of gases and liquids, 1954, Eqn. 3.6-3),
 * B2 = -(2 pi sigma^3/3) sum_j 2^(j+1/2)/(4 j!) Gamma((2j-1)/4) T*^(-(2j+1)/4)
 * and so is the first quantum correction, which is
 * 2 pi hbar^2 beta^3/(12 m) times the integral of exp(-beta u) u'^2 r^2.
 * With exp(4 x^-6/T*) as a series, both are sums of integrals of
 * exp(-4 x^-12/T*) times a power of x = r/sigma. The grid ends at a finite
 * distance, beyond which the Mayer function is -beta u within 1e-9.
 */
TEST(B2DataTest, LennardJonesSeries)
{
    // Argon, numbers from Hirschfelder, Curtiss & Bird
    const double sigma = 0.3405;
    const double eps   = 119.8*BOLTZ;
    const double mass  = 39.948;
    // From below the critical temperature to far above the Boyle
    // temperature, T* = 3.418, where B2 changes sign.
    const std::vector<double> Tstar = { 0.7, 1.0, 1.5, 2.5, 3.3, 3.5, 5, 10, 30, 100 };
    std::vector<double>       Temperature;
    for (const auto ts : Tstar)
    {
        Temperature.push_back(ts*eps/BOLTZ);
    }
    // As the dimers of b2: the grid starts at a distance where the Mayer function is -1
    const double x0    = 0.1;
    const double bw    = 0.0001;
    const int    nbins = 100001;
    const double rmax  = x0 + (nbins-1)*bw;
    B2Data       b2data(nbins, Temperature);
    const gmx::RVec zero = { 0, 0, 0 };
    for (int i = 0; i < nbins; i++)
    {
        double r  = x0 + i*bw;
        double s6 = std::pow(sigma/r, 6);
        double u  = 4*eps*(s6*s6 - s6);
        double f  = 4*eps*(12*s6*s6 - 6*s6)/r;
        for (size_t iTemp = 0; iTemp < Temperature.size(); iTemp++)
        {
            double boltzmann = std::exp(-u/(BOLTZ*Temperature[iTemp]));
            b2data.addData(iTemp, i, r, boltzmann-1, boltzmann*f*f, boltzmann*f*f, zero, zero);
        }
    }
    const double b0       = 2*M_PI*std::pow(sigma, 3)/3;
    double       previous = 0;
    for (size_t iTemp = 0; iTemp < Temperature.size(); iTemp++)
    {
        SCOPED_TRACE(gmx::formatString("T* = %g", Tstar[iTemp]));
        const double beta = 1.0/(BOLTZ*Temperature[iTemp]);
        // The classical series
        double series = 0, jfac = 1;
        for (int j = 0; j < 200; j++)
        {
            if (j > 0)
            {
                jfac *= j;
            }
            series -= std::pow(2.0, j+0.5)/(4*jfac)*std::tgamma((2*j-1)/4.0)*std::pow(Tstar[iTemp], -(2*j+1)/4.0);
        }
        // The Mayer function beyond the grid is 4 beta eps (sigma/r)^6
        const double tail = 2*M_PI*4*beta*eps*std::pow(sigma, 6)/(3*std::pow(rmax, 3));
        // The integral of exp(-beta u) u'^2 r^2
        const double a = 4/Tstar[iTemp];
        double       integral = 0, aj = 1;
        jfac = 1;
        for (int j = 0; j < 200; j++)
        {
            if (j > 0)
            {
                jfac *= j;
                aj   *= a;
            }
            integral += (aj/jfac)*(144*repulsionIntegral(a, 24+6*j) - 144*repulsionIntegral(a, 18+6*j) +
                                   36*repulsionIntegral(a, 12+6*j));
        }
        integral *= 16*eps*eps*sigma;
        const double quantum = 2*M_PI*gmx::square(PLANCK/(2*M_PI))*std::pow(beta, 3)/(12*mass)*integral;

        MsgHandler msghandler;
        double     Bclass, BqmForce, BqmTorque1, BqmTorque2;
        b2data.integrate(&msghandler, iTemp, beta, { mass, mass }, { zero, zero },
                         &Bclass, &BqmForce, &BqmTorque1, &BqmTorque2);
        EXPECT_TRUE(msghandler.ok());
        EXPECT_NEAR(b0*series + tail, Bclass, 1e-7*b0);
        EXPECT_NEAR(quantum, BqmForce, 1e-7*quantum);
        EXPECT_EQ(0, BqmTorque1);
        EXPECT_EQ(0, BqmTorque2);
        // The correction is positive and small for argon, 3.6 % of
        // 2 pi sigma^3/3 at the lowest temperature
        EXPECT_GT(BqmForce, 0);
        EXPECT_LT(BqmForce, 0.05*b0);
        // B2 rises with the temperature here: the maximum is at T* = 25
        if (iTemp > 0 && Tstar[iTemp] < 25)
        {
            EXPECT_GT(Bclass, previous);
        }
        previous = Bclass;
        // Negative below the Boyle temperature, positive above
        EXPECT_EQ(Tstar[iTemp] > 3.418, Bclass > 0);
        if (Tstar[iTemp] == 1.0)
        {
            // The tabulated value, B2/b0 = -2.5381
            EXPECT_NEAR(-2.5381, (Bclass-tail)/b0, 5e-5);
        }
    }
}

// Test: Axes with zero moment of inertia (linear molecules) do not contribute
TEST(B2DataTest, LinearMolecule)
{
    double    beta    = 1.0/(BOLTZ*300);
    double    F2[2]   = { 0, 0 };
    gmx::RVec tau2    = { 50, 70, 90 };
    gmx::RVec tau[2]  = { tau2, tau2 };
    gmx::RVec I       = { 0, 0.012, 0.012 };
    const auto res      = integrateSynthetic(0, 0, F2, tau, { 44, 44 }, { I, I }, beta);
    double expect = hbarFactor(beta)*sphereVolume()*(tau2[YY] + tau2[ZZ])/I[YY];
    EXPECT_TRUE(std::isfinite(res.torque1));
    EXPECT_NEAR(expect, res.torque1, integrationTolerance*expect);
}


// Test: Data points count with their weight, as for a grid of orientations
TEST(B2DataTest, WeightedAverage)
{
    double    beta    = 1.0/(BOLTZ*300);
    const gmx::RVec tau2    = { 50, 70, 90 };
    const gmx::RVec I       = { 0.006, 0.012, 0.018 };
    const std::vector<double> mass    = { 18, 18 };
    const std::vector<gmx::RVec> inertia = { I, I };
    // A Mayer function of -1 with weight 3 and of 0 with weight 1 below
    // 0.3 nm, the same as -0.75 with weight one.
    int    nbins = 1001;
    double bw    = 0.001;
    B2Data weighted(nbins, { 300 }), single(nbins, { 300 });
    const gmx::RVec zero = { 0, 0, 0 };
    for(int i = 0; i < nbins; i++)
    {
        double r = i*bw;
        weighted.addData(0, i, r, r < 0.3 ? -1 : 0, 10, 10, tau2, tau2, 3);
        weighted.addData(0, i, r, 0, 2, 2, zero, zero, 1);
        single.addData(0, i, r, r < 0.3 ? -0.75 : 0, 8, 8, { 37.5, 52.5, 67.5 }, { 37.5, 52.5, 67.5 });
    }
    MsgHandler msghandler;
    B2Result   rw, rs;
    weighted.integrate(&msghandler, 0, beta, mass, inertia, &rw.classical, &rw.force, &rw.torque1, &rw.torque2);
    single.integrate(&msghandler, 0, beta, mass, inertia, &rs.classical, &rs.force, &rs.torque1, &rs.torque2);
    EXPECT_TRUE(msghandler.ok());
    EXPECT_NEAR(rs.classical, rw.classical, 1e-12*std::abs(rs.classical));
    EXPECT_NEAR(rs.force, rw.force, 1e-12*rs.force);
    EXPECT_NEAR(rs.torque1, rw.torque1, 1e-12*rs.torque1);
    EXPECT_NEAR(rs.torque2, rw.torque2, 1e-12*rs.torque2);
}

/*! \brief Compare adding the dimers of orientations at once with adding them one by one
 * \param[in] inOrder Whether the dimers are in the order of their distances
 */
static void testAddOrientation(bool inOrder)
{
    std::vector<double>    temperatures = { 250, 400, 600 };
    const std::vector<double> mass         = { 18, 18 };
    const gmx::RVec        I            = { 0.006, 0.012, 0.018 };
    const std::vector<gmx::RVec> inertia      = { I, I };
    int    nbins = 501;
    double bw    = 0.002;
    B2Data byDimer(nbins, temperatures), byOrientation(nbins, temperatures);
    for(int orient = 0; orient < 2; orient++)
    {
        std::vector<size_t>    index;
        std::vector<double>    dist, energy, weight;
        std::vector<double>    force2[2];
        std::vector<gmx::RVec> torque[2];
        for(int ii = 0; ii < nbins; ii++)
        {
            // Lennard-Jones like energies, with a hard core where the
            // Boltzmann factor is zero, forces and torques that depend
            // on the orientation.
            int    i  = inOrder ? ii : nbins-1-ii;
            double r  = 0.1 + i*bw;
            double sr = 0.3/r;
            index.push_back(i);
            dist.push_back(r);
            energy.push_back(4*(1+orient)*(std::pow(sr, 12) - std::pow(sr, 6)));
            weight.push_back(1 + 2*orient);
            for(int kk = 0; kk < 2; kk++)
            {
                force2[kk].push_back((1 + kk + orient)*std::pow(sr, 14));
                torque[kk].emplace_back(static_cast<real>((1.0+kk)*sr), static_cast<real>(-0.5*sr*sr), static_cast<real>(orient*sr));
            }
        }
        byOrientation.addOrientation(index, dist, energy, force2, torque, weight);
        for(size_t iTemp = 0; iTemp < temperatures.size(); iTemp++)
        {
            double beta = 1.0/(BOLTZ*temperatures[iTemp]);
            for(size_t ii = 0; ii < index.size(); ii++)
            {
                double    yb = energy[ii]*beta;
                double    g  = yb < 700 ? std::exp(-yb) : 0;
                gmx::RVec tau[2];
                for(int kk = 0; kk < 2; kk++)
                {
                    for(int m = 0; m < DIM; m++)
                    {
                        tau[kk][m] = g*torque[kk][ii][m]*torque[kk][ii][m];
                    }
                }
                byDimer.addData(iTemp, index[ii], dist[ii], g-1, g*force2[0][ii], g*force2[1][ii],
                                tau[0], tau[1], weight[ii]);
            }
        }
    }
    MsgHandler msghandler;
    for(size_t iTemp = 0; iTemp < temperatures.size(); iTemp++)
    {
        double   beta = 1.0/(BOLTZ*temperatures[iTemp]);
        B2Result rd, ro;
        byDimer.integrate(&msghandler, iTemp, beta, mass, inertia, &rd.classical, &rd.force, &rd.torque1, &rd.torque2);
        byOrientation.integrate(&msghandler, iTemp, beta, mass, inertia, &ro.classical, &ro.force, &ro.torque1, &ro.torque2);
        EXPECT_TRUE(msghandler.ok());
        // The exponential may be vectorized, which can change the last digit
        EXPECT_NEAR(rd.classical, ro.classical, 1e-12*std::abs(rd.classical));
        EXPECT_NEAR(rd.force, ro.force, 1e-12*std::abs(rd.force));
        EXPECT_NEAR(rd.torque1, ro.torque1, gmx::test::precisionTolerance(1e-12, 1e-5)*std::abs(rd.torque1));
        EXPECT_NEAR(rd.torque2, ro.torque2, gmx::test::precisionTolerance(1e-12, 1e-5)*std::abs(rd.torque2));
        EXPECT_NE(0, rd.torque1);
    }
}

// Test: Adding all dimers of an orientation gives the same B2 as adding them one by one
TEST(B2DataTest, AddOrientation)
{
    testAddOrientation(true);
}

// Test: The same with the dimers in another order than their distances
TEST(B2DataTest, AddOrientationPermuted)
{
    testAddOrientation(false);
}

// Test: The Mayer function at the shortest distance, which has to be -1
// since it is taken as -1 below that distance
TEST(B2DataTest, MayerAtShortestDistance)
{
    double    beta = 1.0/(BOLTZ*300);
    const gmx::RVec zero = { 0, 0, 0 };
    const std::vector<double> mass    = { 18, 18 };
    const std::vector<gmx::RVec> inertia = { { 1, 1, 1 }, { 1, 1, 1 } };
    int    nbins = 11;
    B2Data hard(nbins, { 300 }), soft(nbins, { 300 });
    EXPECT_EQ(-1, hard.mayerAtShortestDistance(0));
    for(int i = 0; i < nbins; i++)
    {
        double r = 0.2 + 0.01*i;
        hard.addData(0, i, r, i < 5 ? -1 : 0, 0, 0, zero, zero);
        soft.addData(0, i, r, i < 5 ? -0.5 : 0, 0, 0, zero, zero);
    }
    MsgHandler msghandler;
    double     b[4];
    hard.integrate(&msghandler, 0, beta, mass, inertia, &b[0], &b[1], &b[2], &b[3]);
    soft.integrate(&msghandler, 0, beta, mass, inertia, &b[0], &b[1], &b[2], &b[3]);
    EXPECT_EQ(-1, hard.mayerAtShortestDistance(0));
    EXPECT_EQ(-0.5, soft.mayerAtShortestDistance(0));
    // Not computed for other temperatures
    EXPECT_EQ(-1, soft.mayerAtShortestDistance(1));
}

// Test: Many orientations, which B2Data keeps and adds in blocks, give
// exactly the same sums as adding each orientation when it is given. Some
// are permuted, which are added at once, some have fewer dimers, some
// dimers are below eMin or have large Boltzmann factors, and a copy made
// halfway, with orientations kept, gets the same results. Future optimizations of the sums
// should not change the results.
TEST(B2DataTest, ManyOrientations)
{
    std::vector<double>    temperatures = { 250, 400, 600 };
    const std::vector<double> mass         = { 18, 18 };
    const gmx::RVec        I            = { 0.006, 0.012, 0.018 };
    const std::vector<gmx::RVec> inertia      = { I, I };
    int    nbins = 101;
    double bw    = 0.01;
    double eMin  = -40;
    B2Data blocks(nbins, temperatures, eMin), each(nbins, temperatures, eMin);
    B2Data byDimer(nbins, temperatures, eMin);
    B2Data copy(1, temperatures, eMin), copyEach(1, temperatures, eMin);
    unsigned int seed = 1993;
    const auto random = [&seed]()
    {
        seed = 1103515245*seed + 12345;
        return ((seed >> 8) % 2001)/1000.0 - 1.0;
    };
    const int norient = 70;
    for(int orient = 0; orient < norient; orient++)
    {
        bool permuted = (orient % 7 == 3);
        int  ndimer   = (orient % 5 == 1) ? nbins - 17 : nbins;
        std::vector<size_t>    index;
        std::vector<double>    dist, energy, weight;
        std::vector<double>    force2[2];
        std::vector<gmx::RVec> torque[2];
        for(int ii = 0; ii < ndimer; ii++)
        {
            int    i  = permuted ? ndimer-1-ii : ii;
            double r  = 0.2 + i*bw;
            double sr = 0.3/r;
            index.push_back(i);
            dist.push_back(r);
            double e = 4*(1 + 0.3*random())*(std::pow(sr, 12) - std::pow(sr, 6));
            // Some below eMin, some with a large Boltzmann factor
            if (ii % 31 == 7)
            {
                e = 2*eMin;
            }
            else if (ii % 37 == 11)
            {
                e = -0.9*std::abs(eMin);
            }
            energy.push_back(e);
            weight.push_back(1 + 0.5*random());
            for(int kk = 0; kk < 2; kk++)
            {
                force2[kk].push_back((1 + kk + random())*std::pow(sr, 14));
                torque[kk].emplace_back(static_cast<real>((1.0+kk)*sr*random()), static_cast<real>(-0.5*sr*sr), static_cast<real>(sr*random()));
            }
        }
        blocks.addOrientation(index, dist, energy, force2, torque, weight);
        // Without a message handler, dump only adds the kept orientations
        each.addOrientation(index, dist, energy, force2, torque, weight);
        each.dump(nullptr);
        if (orient == norient/2)
        {
            copy     = blocks;
            copyEach = each;
        }
        else if (orient > norient/2)
        {
            copy.addOrientation(index, dist, energy, force2, torque, weight);
            copyEach.addOrientation(index, dist, energy, force2, torque, weight);
            copyEach.dump(nullptr);
        }
        for(size_t iTemp = 0; iTemp < temperatures.size(); iTemp++)
        {
            double beta = 1.0/(BOLTZ*temperatures[iTemp]);
            for(size_t ii = 0; ii < index.size(); ii++)
            {
                double    yb = energy[ii]*beta;
                double    g  = (energy[ii] >= eMin && yb < 700) ? std::exp(-yb) : 0;
                gmx::RVec tau[2];
                for(int kk = 0; kk < 2; kk++)
                {
                    for(int m = 0; m < DIM; m++)
                    {
                        tau[kk][m] = g*torque[kk][ii][m]*torque[kk][ii][m];
                    }
                }
                byDimer.addData(iTemp, index[ii], dist[ii], g-1, g*force2[0][ii], g*force2[1][ii],
                                tau[0], tau[1], weight[ii]);
            }
        }
    }
    EXPECT_EQ(each.nDimer(), blocks.nDimer());
    EXPECT_EQ(each.nOverlap(), blocks.nOverlap());
    EXPECT_GT(blocks.nOverlap(), 0);
    MsgHandler msghandler;
    for(size_t iTemp = 0; iTemp < temperatures.size(); iTemp++)
    {
        SCOPED_TRACE(gmx::formatString("T = %g", temperatures[iTemp]));
        double   beta = 1.0/(BOLTZ*temperatures[iTemp]);
        B2Result rb, re, rd, rc, rce;
        blocks.integrate(&msghandler, iTemp, beta, mass, inertia, &rb.classical, &rb.force, &rb.torque1, &rb.torque2);
        each.integrate(&msghandler, iTemp, beta, mass, inertia, &re.classical, &re.force, &re.torque1, &re.torque2);
        byDimer.integrate(&msghandler, iTemp, beta, mass, inertia, &rd.classical, &rd.force, &rd.torque1, &rd.torque2);
        copy.integrate(&msghandler, iTemp, beta, mass, inertia, &rc.classical, &rc.force, &rc.torque1, &rc.torque2);
        copyEach.integrate(&msghandler, iTemp, beta, mass, inertia, &rce.classical, &rce.force, &rce.torque1, &rce.torque2);
        EXPECT_TRUE(msghandler.ok());
        // The same operations in the same order
        EXPECT_EQ(re.classical, rb.classical);
        EXPECT_EQ(re.force, rb.force);
        EXPECT_EQ(re.torque1, rb.torque1);
        EXPECT_EQ(re.torque2, rb.torque2);
        EXPECT_EQ(each.mayerAtShortestDistance(iTemp), blocks.mayerAtShortestDistance(iTemp));
        EXPECT_EQ(rce.classical, rc.classical);
        EXPECT_EQ(rce.force, rc.force);
        EXPECT_EQ(rce.torque1, rc.torque1);
        EXPECT_EQ(rce.torque2, rc.torque2);
        // The copy, made with orientations kept, got the same ones after it
        EXPECT_EQ(rb.classical, rc.classical);
        EXPECT_EQ(rb.force, rc.force);
        EXPECT_EQ(rb.torque1, rc.torque1);
        EXPECT_EQ(rb.torque2, rc.torque2);
        // Independently computed, the compiler may contract operations differently
        EXPECT_NEAR(rd.classical, rb.classical, 1e-12*std::abs(rd.classical));
        EXPECT_NEAR(rd.force, rb.force, 1e-12*std::abs(rd.force));
        EXPECT_NEAR(rd.torque1, rb.torque1, gmx::test::precisionTolerance(1e-12, 1e-5)*std::abs(rd.torque1));
        EXPECT_NEAR(rd.torque2, rb.torque2, gmx::test::precisionTolerance(1e-12, 1e-5)*std::abs(rd.torque2));
    }
}

// Test: The sums of the second virial added with explicit SIMD are those of
// the scalar code, also with a number of temperatures that is not a multiple
// of the SIMD width, a temperature of zero that gets no terms, overlapping
// atoms, and an infinite force, for which the scalar code is used.
TEST(B2DataTest, ExplicitSimdSameAsScalar)
{
    std::vector<double>    temperatures = { 250, 0, 300, 400, 500, 600, 700 };
    const std::vector<double> mass         = { 18, 18 };
    const gmx::RVec        I            = { 0.006, 0.012, 0.018 };
    const std::vector<gmx::RVec> inertia      = { I, I };
    int    nbins = 53;
    double eMin  = -40;
    B2Data scalar(nbins, temperatures, eMin), simd(nbins, temperatures, eMin);
    unsigned int seed = 2026;
    const auto random = [&seed]()
    {
        seed = 1103515245*seed + 12345;
        return ((seed >> 8) % 2001)/1000.0 - 1.0;
    };
    bool explicitSimd = setUseExplicitSimd(true);
    for(int orient = 0; orient < 40; orient++)
    {
        std::vector<size_t>    index;
        std::vector<double>    dist, energy, weight;
        std::vector<double>    force2[2];
        std::vector<gmx::RVec> torque[2];
        for(int i = 0; i < nbins; i++)
        {
            double r  = 0.2 + i*0.01;
            double sr = 0.3/r;
            index.push_back(i);
            dist.push_back(r);
            double e = 4*(1 + 0.3*random())*(std::pow(sr, 12) - std::pow(sr, 6));
            energy.push_back((i % 17 == 5) ? 2*eMin : e);
            weight.push_back(1 + 0.5*random());
            for(int kk = 0; kk < 2; kk++)
            {
                force2[kk].push_back((1 + kk + random())*std::pow(sr, 14));
                torque[kk].emplace_back(static_cast<real>((1.0+kk)*sr*random()), static_cast<real>(-0.5*sr*sr), static_cast<real>(sr*random()));
            }
        }
        // Overlapping atoms with an infinite force add no force term
        force2[0][5] = std::numeric_limits<double>::infinity();
        for(auto use : { false, true })
        {
            setUseExplicitSimd(use);
            (use ? simd : scalar).addOrientation(index, dist, energy, force2, torque, weight);
        }
    }
    setUseExplicitSimd(explicitSimd);
    MsgHandler msghandler;
    for(size_t iTemp = 0; iTemp < temperatures.size(); iTemp++)
    {
        if (temperatures[iTemp] == 0)
        {
            continue;
        }
        SCOPED_TRACE(gmx::formatString("T = %g", temperatures[iTemp]));
        double   beta = 1.0/(BOLTZ*temperatures[iTemp]);
        B2Result rs, rv;
        scalar.integrate(&msghandler, iTemp, beta, mass, inertia, &rs.classical, &rs.force, &rs.torque1, &rs.torque2);
        simd.integrate(&msghandler, iTemp, beta, mass, inertia, &rv.classical, &rv.force, &rv.torque1, &rv.torque2);
        EXPECT_TRUE(msghandler.ok());
        EXPECT_TRUE(std::isfinite(rs.force));
        // The exponential of the explicit SIMD can differ in the last bits
        EXPECT_NEAR(rs.classical, rv.classical, 1e-12*std::abs(rs.classical));
        EXPECT_NEAR(rs.force, rv.force, 1e-12*std::abs(rs.force));
        EXPECT_NEAR(rs.torque1, rv.torque1, 1e-12*std::abs(rs.torque1));
        EXPECT_NEAR(rs.torque2, rv.torque2, 1e-12*std::abs(rs.torque2));
        EXPECT_EQ(scalar.mayerAtShortestDistance(iTemp), simd.mayerAtShortestDistance(iTemp));
    }
}

// Test: The temperature derivatives of the terms of the second virial,
// classical and quantum corrections, are those of the terms at
// neighbouring temperatures from the same dimers, with and without the
// explicit SIMD, and keeping them does not change the terms themselves.
TEST(B2DataTest, TemperatureDerivatives)
{
    const std::vector<double>    mass    = { 18, 18 };
    const gmx::RVec              I       = { 0.006, 0.012, 0.018 };
    const std::vector<gmx::RVec> inertia = { I, I };
    const int                    nbins   = 53;
    const double                 eMin    = -40;
    // Three temperatures around each, close enough for the central differences
    const std::vector<double>    centers = { 100, 300, 700 };
    std::vector<double>          temperatures;
    for (auto T : centers)
    {
        for (int k = -1; k <= 1; k++)
        {
            temperatures.push_back(T*(1 + k*1e-4));
        }
    }
    const auto terms = [](const B2Data::Terms &t)
    {
        return std::array<double, 4>{ t.classical, t.force, t.torque1, t.torque2 };
    };
    std::vector<std::array<double, 4>> firstOf[2], secondOf[2];
    bool explicitSimd = setUseExplicitSimd(true);
    for (int useSimd = 0; useSimd < 2; useSimd++)
    {
        SCOPED_TRACE(useSimd ? "explicit SIMD" : "scalar");
        setUseExplicitSimd(useSimd == 1);
        B2Data       with(nbins, temperatures, eMin, true), without(nbins, temperatures, eMin);
        EXPECT_TRUE(with.derivatives());
        EXPECT_FALSE(without.derivatives());
        unsigned int seed   = 2027;
        const auto   random = [&seed]()
        {
            seed = 1103515245*seed + 12345;
            return ((seed >> 8) % 2001)/1000.0 - 1.0;
        };
        for (int orient = 0; orient < 40; orient++)
        {
            std::vector<size_t>    index;
            std::vector<double>    dist, energy, weight;
            std::vector<double>    force2[2];
            std::vector<gmx::RVec> torque[2];
            for (int i = 0; i < nbins; i++)
            {
                double r  = 0.2 + i*0.01;
                double sr = 0.3/r;
                index.push_back(i);
                dist.push_back(r);
                double e = 4*(1 + 0.3*random())*(std::pow(sr, 12) - std::pow(sr, 6));
                energy.push_back((i % 17 == 5) ? 2*eMin : e);
                weight.push_back(1 + 0.5*random());
                for (int kk = 0; kk < 2; kk++)
                {
                    force2[kk].push_back((1 + kk + random())*std::pow(sr, 14));
                    torque[kk].emplace_back(static_cast<real>((1.0+kk)*sr*random()), static_cast<real>(-0.5*sr*sr), static_cast<real>(sr*random()));
                }
            }
            with.addOrientation(index, dist, energy, force2, torque, weight);
            without.addOrientation(index, dist, energy, force2, torque, weight);
        }
        MsgHandler msghandler;
        for (size_t c = 0; c < centers.size(); c++)
        {
            SCOPED_TRACE(gmx::formatString("T = %g", centers[c]));
            std::array<double, 4> value[3];
            for (int k = 0; k < 3; k++)
            {
                size_t   iTemp = 3*c + k;
                double   beta  = 1.0/(BOLTZ*temperatures[iTemp]);
                B2Result r, ro;
                with.integrate(&msghandler, iTemp, beta, mass, inertia, &r.classical, &r.force, &r.torque1, &r.torque2);
                without.integrate(&msghandler, iTemp, beta, mass, inertia, &ro.classical, &ro.force, &ro.torque1, &ro.torque2);
                value[k] = { r.classical, r.force, r.torque1, r.torque2 };
                EXPECT_EQ(r.classical, ro.classical);
                EXPECT_EQ(r.force, ro.force);
                EXPECT_EQ(r.torque1, ro.torque1);
                EXPECT_EQ(r.torque2, ro.torque2);
            }
            B2Data::Terms first, second;
            with.integrateDerivatives(&msghandler, 3*c + 1, mass, inertia, &first, &second);
            EXPECT_TRUE(msghandler.ok());
            const double h  = temperatures[3*c + 2] - temperatures[3*c + 1];
            const double hl = temperatures[3*c + 1] - temperatures[3*c];
            const auto   d1 = terms(first);
            const auto   d2 = terms(second);
            firstOf[useSimd].push_back(d1);
            secondOf[useSimd].push_back(d2);
            const char *names[4] = { "classical", "force", "torque1", "torque2" };
            for (int q = 0; q < 4; q++)
            {
                double fd1 = (value[2][q] - value[0][q])/(h + hl);
                double fd2 = 2*((value[2][q] - value[1][q])/h - (value[1][q] - value[0][q])/hl)/(h + hl);
                EXPECT_NE(0, d1[q]) << names[q];
                EXPECT_NEAR(fd1, d1[q], 1e-5*std::abs(fd1)) << names[q];
                EXPECT_NEAR(fd2, d2[q], 1e-3*std::abs(fd2)) << names[q];
            }
        }
    }
    setUseExplicitSimd(explicitSimd);
    // The exponential of the explicit SIMD can differ in the last bits
    for (size_t c = 0; c < centers.size(); c++)
    {
        for (int q = 0; q < 4; q++)
        {
            EXPECT_NEAR(firstOf[0][c][q], firstOf[1][c][q], 1e-12*std::abs(firstOf[0][c][q]));
            EXPECT_NEAR(secondOf[0][c][q], secondOf[1][c][q], 1e-12*std::abs(secondOf[0][c][q]));
        }
    }
    // Without the sums of the derivatives there are none
    B2Data none(nbins, temperatures);
    MsgHandler msghandler;
    B2Data::Terms first, second;
    EXPECT_THROW(none.integrateDerivatives(&msghandler, 0, mass, inertia, &first, &second), gmx::InternalError);
}

// Test: A dimer with an energy far below any physical one, as when a charge
// sits on an opposite charge in TIP5P, would make the Boltzmann factor
// overflow. Below eMin it is treated as overlapping atoms, the same as a
// dimer with a strong repulsion.
TEST(B2DataTest, EnergyFluctuationsNeedDerivatives)
{
    const std::vector<size_t>    index  = { 0 };
    const std::vector<double>    dist   = { 0.5 };
    const std::vector<double>    energy = { -1 };
    const std::vector<double>    weight = { 1 };
    const std::vector<double>    force2[2] = { { 0 }, { 0 } };
    const std::vector<gmx::RVec> torque[2] = { { { 0, 0, 0 } }, { { 0, 0, 0 } } };
    StructureDerivatives         structure;
    structure.efluct = { 2 };
    structure.ubeta  = { 0.5 };
    B2Data without(1, { 300 });
    EXPECT_THROW(without.addOrientation(index, dist, energy, force2, torque, weight, &structure),
                 gmx::InternalError);
    B2Data with(1, { 300 }, -1000, true);
    EXPECT_NO_THROW(with.addOrientation(index, dist, energy, force2, torque, weight, &structure));
    // Each term of each dimer, the second derivative terms together
    auto wrong = structure;
    wrong.efluct = { 1, 2 };
    EXPECT_THROW(with.addOrientation(index, dist, energy, force2, torque, weight, &wrong),
                 gmx::InternalError);
    wrong = structure;
    wrong.phi2 = { 1 };
    EXPECT_THROW(with.addOrientation(index, dist, energy, force2, torque, weight, &wrong),
                 gmx::InternalError);
    wrong.chi = { 1 };
    EXPECT_NO_THROW(with.addOrientation(index, dist, energy, force2, torque, weight, &wrong));
}

TEST(B2DataTest, EnergyBelowEMin)
{
    double    T    = 300;
    double    beta = 1.0/(BOLTZ*T);
    const std::vector<double> mass    = { 18, 18 };
    const std::vector<gmx::RVec> inertia = { { 1, 1, 1 }, { 1, 1, 1 } };
    size_t nbins = 11;
    std::vector<size_t>    index(nbins);
    std::vector<double>    dist(nbins), weight(nbins, 1);
    std::vector<double>    force2[2] = { std::vector<double>(nbins, 1), std::vector<double>(nbins, 1) };
    std::vector<gmx::RVec> torque[2] = { std::vector<gmx::RVec>(nbins, { 1, 1, 1 }),
                                         std::vector<gmx::RVec>(nbins, { 1, 1, 1 }) };
    for (size_t i = 0; i < nbins; i++)
    {
        index[i] = i;
        dist[i]  = 0.2 + 0.01*i;
    }
    // Two orientations, the first one has an extreme energy at the
    // shortest distance
    const auto add = [&](B2Data *b2data, double e0)
    {
        std::vector<double> energy(nbins, -1);
        b2data->addOrientation(index, dist, energy, force2, torque, weight);
        energy[0] = e0;
        b2data->addOrientation(index, dist, energy, force2, torque, weight);
    };
    B2Data plain(nbins, { T }), cut(nbins, { T }, -1000), repulsive(nbins, { T }, -1000);
    add(&plain, -1e4);
    add(&cut, -1e4);
    add(&repulsive, 1e4);
    MsgHandler msghandler;
    double     bp[4], bc[4], br[4];
    plain.integrate(&msghandler, 0, beta, mass, inertia, &bp[0], &bp[1], &bp[2], &bp[3]);
    cut.integrate(&msghandler, 0, beta, mass, inertia, &bc[0], &bc[1], &bc[2], &bc[3]);
    repulsive.integrate(&msghandler, 0, beta, mass, inertia, &br[0], &br[1], &br[2], &br[3]);
    // Without a limit the second virial is infinite
    EXPECT_TRUE(std::isinf(plain.mayerAtShortestDistance(0)));
    EXPECT_FALSE(std::isfinite(bp[0]));
    // With it the dimer counts as overlapping
    EXPECT_EQ(2*nbins, cut.nDimer());
    EXPECT_EQ(1, cut.nOverlap());
    EXPECT_EQ(0, repulsive.nOverlap());
    EXPECT_DOUBLE_EQ((-1 + (std::exp(beta) - 1))/2, cut.mayerAtShortestDistance(0));
    for (int k = 0; k < 4; k++)
    {
        EXPECT_TRUE(std::isfinite(bc[k])) << k;
        EXPECT_DOUBLE_EQ(br[k], bc[k]) << k;
    }
}

// Test: The grid of orientations as in the program Orient. Gauss-Legendre
// integration over cos(beta) with n points is exact for polynomials up
// to order 2n-1, and the equally spaced angles average cosines to zero.
TEST(GaussGridTest, Orientations)
{
    int nalpha = 3, nbeta = 4, ngamma = 2;
    DimerGenerator gendimers;
    gendimers.setGaussGrid(nalpha, nbeta, ngamma);
    EXPECT_EQ(RandAlg::Gauss, gendimers.randAlg());
    int nori = nalpha*nbeta*nbeta*ngamma*ngamma;
    EXPECT_EQ(nori, gendimers.numberOfOrientations(1024));
    gendimers.generateRandomNumbers(1024);
    const auto &q = gendimers.allRandom();
    ASSERT_EQ(static_cast<size_t>(nori), q.size());
    double wsum = 0, c2 = 0, c4 = 0, c22 = 0, cg1 = 0, ca2 = 0;
    for(const auto &qq : q)
    {
        ASSERT_EQ(7u, qq.size());
        for(int j = 0; j < 6; j++)
        {
            EXPECT_GE(qq[j], 0);
            EXPECT_LT(qq[j], 1);
        }
        // Rotating both molecules about the line between them does not
        // change the dimer, alpha of the first molecule is zero
        EXPECT_EQ(0, qq[0]);
        double w  = qq[6];
        double b1 = 2*qq[1] - 1;
        double b2 = 2*qq[4] - 1;
        wsum += w;
        c2   += w*b1*b1;
        c4   += w*b2*b2*b2*b2;
        c22  += w*b1*b1*b2*b2;
        cg1  += w*std::cos(2*M_PI*qq[2]);
        ca2  += w*std::cos(2*M_PI*qq[3]);
    }
    // The Gauss-Legendre weights add up to two for each molecule
    EXPECT_NEAR(4.0*nalpha*ngamma*ngamma, wsum, 1e-12*wsum);
    EXPECT_NEAR(1.0/3, c2/wsum, 1e-12);
    EXPECT_NEAR(1.0/5, c4/wsum, 1e-12);
    EXPECT_NEAR(1.0/9, c22/wsum, 1e-12);
    EXPECT_NEAR(0, cg1/wsum, 1e-12);
    EXPECT_NEAR(0, ca2/wsum, 1e-12);
}

}

} // namespace
