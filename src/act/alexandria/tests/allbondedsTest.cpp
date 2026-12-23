/*
 * This source file is part of the Alexandria program.
 *
 * Copyright (C) 2021-2023,2026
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
#include <cstdio>
#include <gtest/gtest.h>
#include <iterator>
#include <map>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#include "act/alexandria/allbondeds.h"
#include "act/alexandria/molselect.h"
#include "act/basics/act_particle.h"
#include "act/basics/identifier.h"
#include "act/basics/interactiontype.h"
#include "act/basics/msg_handler.h"
#include "act/forcefield/forcefield_parameter.h"
#include "act/forcefield/forcefield_xml.h"
#include "act/forcefield/potential.h"
#include "act/import/import.h"
#include "act/molprop/experiment.h"
#include "act/molprop/molprop.h"
#include "act/molprop/molprop_xml.h"
#include "act/statistics/statistics.h"
#include "act/testutils/forcefield_utils.h"
#include "act/topology/actmol.h"
#include "gromacs/math/vectypes.h"
#include "gromacs/utility/exceptions.h"
#include "gromacs/utility/real.h"
#include "gromacs/utility/stringstream.h"
#include "gromacs/utility/textwriter.h"
#include "testutils/cmdlinetest.h"
#include "testutils/refdata.h"
#include "testutils/testasserts.h"
#include "testutils/testfilemanager.h"

namespace alexandria
{

namespace
{

class AllBondedsTest : public gmx::test::CommandLineTestBase
{
    protected:
        gmx::test::TestReferenceChecker checker_;
 
        AllBondedsTest () : checker_(this->rootChecker())
        {
            const auto tolerance = gmx::test::relativeToleranceAsFloatingPoint(1.0, GMX_DOUBLE ? 1e-10 : 5e-2);
            checker_.setDefaultTolerance(tolerance);
        }

        // Static initiation, only run once every test.
        static void SetUpTestCase()
        {
            //ForceField *mypd     = getForceField("ACM-g");
        }

        void runOBstats(const std::vector<double> &xx)
        {
            const Identifier atom("h");
            OneBonded ob(atom);
            for(const auto &x : xx)
            {
                ob.addPoint(x);
            }
            real   average, sigma;
            size_t N;
            eStats ok = ob.getAverageSigmaN(&average, &sigma, &N);
            if (eStats::OK == ok)
            {
                checker_.checkReal(average, "average");
                checker_.checkReal(sigma, "sigma");
                checker_.checkInteger(static_cast<int>(N), "N");
            }
            else
            {
                checker_.checkString(gmx_stats_message(ok), "Error");
            }
            
        }
        static void TearDownTestCase()
        {
        }

};

TEST_F (AllBondedsTest, OneBondedStats){
    const std::vector<double> xx = { 103, 104, 105, 106.5, 107, 109, 106, 104, 107 };
    runOBstats(xx);
}

TEST_F (AllBondedsTest, OneBondedStatsEmpty){
    const std::vector<double> xx;
    runOBstats(xx);
}

//! Average and standard deviation of values, with a period if that is not zero
static std::pair<double, double> averageSigma(const std::vector<double> &xx, double period)
{
    OneBonded ob(Identifier("h"));
    for (const auto &x : xx)
    {
        ob.addPoint(x);
    }
    real   average = 0, sigma = 0;
    size_t N       = 0;
    EXPECT_EQ(eStats::OK, ob.getAverageSigmaN(&average, &sigma, &N, period));
    EXPECT_EQ(xx.size(), N);
    return { average, sigma };
}

// Test: the average of periodic values, such as the dihedral angles that
// geometry_ff collects in [0, 360), is that of the values shifted to within
// half a period of their circular average. The arithmetic mean of angles
// on both sides of 0/360 is near 180, on the other side of the circle.
TEST(OneBondedPeriodicTest, AverageAcrossThePeriod)
{
    const double tol = GMX_DOUBLE ? 1e-10 : 1e-4;
    // By hand: -1, 1, -2, 2 and 0.5 have average 0.1
    const auto across = averageSigma({ 359, 1, 358, 2, 0.5 }, 360);
    const auto plain  = averageSigma({ -1, 1, -2, 2, 0.5 }, 0);
    EXPECT_NEAR(0.1, across.first, tol);
    EXPECT_NEAR(0.1, plain.first, tol);
    EXPECT_NEAR(plain.second, across.second, tol);
    // Without the period the average is that of the numbers, 144.1
    EXPECT_NEAR(144.1, averageSigma({ 359, 1, 358, 2, 0.5 }, 0).first, tol);
    // An average just below zero is returned just below the period
    EXPECT_NEAR(359.5, averageSigma({ 359, 359.5, 0 }, 360).first, tol);
    EXPECT_NEAR(5, averageSigma({ 350, 20 }, 360).first, tol);
    // Values that do not cross the period give what they gave without it
    for (const std::vector<double> &xx : { std::vector<double>{ 170, 190, 185 },
                                           std::vector<double>{ 55, 62, 60, 71 },
                                           std::vector<double>{ 60, 180, 180, 300, 175 } })
    {
        const auto periodic = averageSigma(xx, 360);
        const auto numbers  = averageSigma(xx, 0);
        EXPECT_NEAR(numbers.first, periodic.first, tol);
        EXPECT_NEAR(numbers.second, periodic.second, tol);
    }
    // More gauche than trans: the average is between the gauche angles, by
    // hand (50*60 + 10*180 - 40*60)/100 = 24, and not the arithmetic 168
    std::vector<double> gauche;
    gauche.insert(gauche.end(), 50, 60.0);
    gauche.insert(gauche.end(), 10, 180.0);
    gauche.insert(gauche.end(), 40, 300.0);
    EXPECT_NEAR(24, averageSigma(gauche, 360).first, tol);
    EXPECT_NEAR(168, averageSigma(gauche, 0).first, tol);
    // Values without a direction are used as they are
    EXPECT_NEAR(120, averageSigma({ 0, 120, 240 }, 360).first, tol);
    // Another period, radians
    EXPECT_NEAR(0.05, averageSigma({ 0.1, 2*M_PI - 0.1, 0.15 }, 2*M_PI).first, tol);
}

// Test: the starting values of geometry_ff are rounded to the nearest
// multiple of the resolution, not truncated, and the standard deviation is
// multiplied by 1.5 first.
TEST(RoundAverageSigmaTest, NearestMultiple)
{
    const double tol = GMX_DOUBLE ? 1e-12 : 1e-5;
    const std::vector<std::tuple<double, double, int, double, double>> cases = {
        // average, sigma, power10, rounded average, rounded sigma
        { 109.47, 0.04, 10, 109.5, 0.1 },
        { 109.44, 0.42, 10, 109.4, 0.6 },
        { 153.96, 1.29, 10, 154.0, 1.9 },
        // Truncation moved negative numbers towards zero
        { -3.27, 0.2, 10, -3.3, 0.3 },
        { 109.476, 0.044, 100, 109.48, 0.07 },
        { 0.04, 0.01, 10, 0.0, 0.0 }
    };
    for (const auto &c : cases)
    {
        real av  = std::get<0>(c);
        real sig = std::get<1>(c);
        roundAverageSigma(&av, &sig, std::get<2>(c));
        EXPECT_NEAR(std::get<3>(c), av, tol*(1 + std::abs(std::get<3>(c)))) << "average " << std::get<0>(c);
        EXPECT_NEAR(std::get<4>(c), sig, tol) << "sigma " << std::get<1>(c);
    }
}

/* Test: The geometries are extracted as in geometry_ff for molecules with
 * virtual sites. The topologies are made without parameters, such that
 * the positions of the virtual sites cannot be constructed, see
 * https://github.com/AlexandriaChemistry/ACT/issues/506
 */
TEST(AllBondedsVsiteTest, ExtractGeometries)
{
    MsgHandler msghandler;
    msghandler.setPrintLevel(ACTStatus::Warning);
    gmx::test::TestFileManager fileManager;
    ForceField pd;
    readForceField(fileManager.getInputFilePath("forcefields/ACS-pg-vs3.xml"), &pd);
    // As in geometry_ff, such that there are no bonds to shells
    pd.setPolarizable(false);
    std::vector<MolProp> mps;
    MolPropRead(&msghandler, fileManager.getInputFilePath("molprop/molprop.xml").c_str(), &mps);
    const auto selName = fileManager.getTemporaryFilePath("selection.dat");
    FILE *fp      = fopen(selName.c_str(), "w");
    for(const char *mol : { "1-butanol", "acetone", "water" })
    {
        fprintf(fp, "%s|Train\n", mol);
    }
    fclose(fp);
    MolSelect gms;
    gms.read(selName.c_str());

    AllBondeds          bondeds;
    std::vector<ACTMol> actmols;
    EXPECT_NO_THROW(bondeds.extractGeometries(&msghandler, &mps, &actmols, &pd, gms));
    EXPECT_TRUE(msghandler.ok());
    ASSERT_EQ(3u, actmols.size());
    // The molecules have virtual sites without parameters
    size_t nvsite = 0;
    for(auto &mol : actmols)
    {
        size_t molvsite = 0;
        for(const auto &entry : mol.topology()->entries())
        {
            if (isVsite(entry.first))
            {
                for(const auto &vs : entry.second)
                {
                    EXPECT_TRUE(vs->params().empty());
                    molvsite += 1;
                }
            }
        }
        nvsite += molvsite;
        // Their positions cannot be constructed, without them the atoms
        // are at their positions in the experiment.
        auto xexp = mol.experimentConst()[0].getCoordinates();
        if (molvsite > 0)
        {
            EXPECT_THROW(mol.experCoords(xexp), gmx::InternalError) << mol.getMolname();
        }
        std::vector<gmx::RVec> x;
        EXPECT_NO_THROW(x = mol.experCoords(xexp, false)) << mol.getMolname();
        size_t j = 0;
        for(size_t i = 0; i < x.size(); i++)
        {
            if (ActParticle::Atom == mol.topology()->atoms()[i].pType())
            {
                for(int m = 0; m < DIM; m++)
                {
                    EXPECT_EQ(xexp[j][m], x[i][m]);
                }
                j += 1;
            }
        }
        EXPECT_EQ(xexp.size(), j);
    }
    EXPECT_GT(nvsite, 0u);
    // Bonds and angles were found
    gmx::StringOutputStream stream;
    gmx::TextWriter         tw(&stream);
    bondeds.writeSummary(&tw);
    const auto summary = stream.toString();
    EXPECT_NE(std::string::npos, summary.find("BONDS")) << summary;
    EXPECT_NE(std::string::npos, summary.find("ANGLES")) << summary;
}

/*! \brief Make new bonded parameters from the compounds of molprop.xml
 * \param[in]  ffName        Force field in this directory
 * \param[in]  bondFunction  Bond function to use instead of that of the force field
 * \param[in]  structures    Structure files in mols with more compounds
 * \param[out] pd            The force field with the new parameters
 * \param[in]  angleFunction Angle function to use instead of that of the force field
 * \param[in]  fitEnergies   Whether to fit the energies of the bonds to the
 *                           energies in molprop.xml, which are no
 *                           atomization energies
 */
void updateBondeds(const std::string              &ffName,
                   const char                     *bondFunction,
                   const std::vector<std::string> &structures,
                   ForceField                     *pd,
                   const char                     *angleFunction = nullptr,
                   bool                            fitEnergies   = false)
{
    MsgHandler msghandler;
    msghandler.setPrintLevel(ACTStatus::Warning);
    gmx::test::TestFileManager fileManager;
    readForceField(fileManager.getInputFilePath(ffName), pd);
    if (bondFunction)
    {
        pd->findForces(InteractionType::BONDS)->setFunction(bondFunction);
    }
    if (angleFunction)
    {
        pd->findForces(InteractionType::ANGLES)->setFunction(angleFunction);
    }
    std::vector<MolProp> mps;
    MolPropRead(&msghandler, fileManager.getInputFilePath("molprop/molprop.xml").c_str(), &mps);
    for (const auto &s : structures)
    {
        double qtot = 0;
        importFile(&msghandler, pd, fileManager.getInputFilePath("molecules/" + s), &mps, "",
                   JobType::OPT, false, &qtot, false);
        ASSERT_TRUE(msghandler.ok()) << s;
        // The compound is named after its file
        mps.back().SetMolname(s.substr(0, s.find('.')));
    }
    const auto selName = fileManager.getTemporaryFilePath("selection.dat");
    FILE *fp      = fopen(selName.c_str(), "w");
    for (const auto &mp : mps)
    {
        fprintf(fp, "%s|Train\n", mp.getMolname().c_str());
    }
    fclose(fp);
    MolSelect gms;
    gms.read(selName.c_str());

    AllBondeds          bondeds;
    bondeds.setFitBondEnergies(fitEnergies);
    std::vector<ACTMol> actmols;
    bondeds.extractGeometries(&msghandler, &mps, &actmols, pd, gms);
    ASSERT_TRUE(msghandler.ok());
    ASSERT_EQ(mps.size(), actmols.size());
    gmx::StringOutputStream stream;
    gmx::TextWriter         tw(&stream);
    bondeds.updateForceField(&tw, pd);
}

//! \return The value of a parameter
double value(const ForceFieldParameterMap &params, const std::string &name)
{
    const auto p = params.find(name);
    if (p == params.end())
    {
        ADD_FAILURE() << "No parameter " << name;
        return 0;
    }
    return p->second.value();
}

/* Test: Bond parameters for all bond functions. The lengths are the averages
 * of the compounds, the other parameters are the defaults. Interactions that
 * are not in the compounds are removed.
 */
TEST(AllBondedsUpdateTest, BondFunctions)
{
    std::map<std::string, std::map<std::string, double>> defaults = {
        { "MORSE_BONDS",    { { "De", 400 }, { "beta", 20 }, { "D0", 0 } } },
        { "HUA_BONDS",      { { "De", 400 }, { "b", 20 }, { "c", 0 } } },
        { "HARMONIC_BONDS", { { "kb", 300000 }, { "bondenergy", -200 } } },
        { "CUBIC_BONDS",    { { "kb", 300000 }, { "De", 400 } } }
    };
    for (const auto &fn : defaults)
    {
        ForceField pd;
        updateBondeds("forcefields/ACS-g1.xml", fn.first.c_str(), {}, &pd);
        auto &bonds = pd.findForcesConst(InteractionType::BONDS);
        EXPECT_EQ(fn.first, potentialToString(bonds.potential()));
        ASSERT_FALSE(bonds.parametersConst().empty()) << fn.first;
        for (const auto &b : bonds.parametersConst())
        {
            auto &length = b.second.find("bondlength")->second;
            EXPECT_GT(length.ntrain(), 0u) << b.first.id();
            EXPECT_LT(80, length.value()) << b.first.id();
            EXPECT_GT(160, length.value()) << b.first.id();
            for (const auto &d : fn.second)
            {
                EXPECT_EQ(d.second, value(b.second, d.first)) << fn.first << " " << b.first.id() << " " << d.first;
            }
            if (fn.first == "CUBIC_BONDS")
            {
                // The parameters are stored with the precision of real
                EXPECT_NEAR(3*length.value(), value(b.second, "rmax"),
                            gmx::test::precisionTolerance(1e-6, 1e-7*3*length.value())) << b.first.id();
            }
            EXPECT_EQ(potentialToParameterName(bonds.potential()).size(), b.second.size()) << fn.first;
        }
        // None of the compounds is linear, the linear angles of the force field are removed
        EXPECT_TRUE(pd.findForcesConst(InteractionType::LINEAR_ANGLES).parametersConst().empty()) << fn.first;
    }
}

/* Test: A quartic bond starts as the expansion of a Morse potential with
 * the default force constant and steepness: half the force constant for
 * the quadratic term, that times -beta for the cubic and times
 * 7 beta^2/12 for the quartic term. There is no linear term, and the
 * constant is the bond energy of the harmonic bond.
 */
TEST(AllBondedsUpdateTest, QuarticBonds)
{
    ForceField pd, harmonic;
    updateBondeds("forcefields/ACS-g1.xml", "QUARTIC_BONDS", {}, &pd);
    updateBondeds("forcefields/ACS-g1.xml", "HARMONIC_BONDS", {}, &harmonic);
    auto &bonds  = pd.findForcesConst(InteractionType::BONDS);
    auto &hbonds = harmonic.findForcesConst(InteractionType::BONDS);
    ASSERT_EQ(Potential::QUARTIC_BONDS, bonds.potential());
    ASSERT_FALSE(bonds.parametersConst().empty());
    EXPECT_EQ(hbonds.parametersConst().size(), bonds.parametersConst().size());
    const double kb = 300000, beta = 20;
    for (const auto &b : bonds.parametersConst())
    {
        EXPECT_EQ(6u, b.second.size()) << b.first.id();
        ASSERT_TRUE(hbonds.parameterExists(b.first)) << b.first.id();
        EXPECT_EQ(hbonds.findParameterTypeConst(b.first, "bondlength").value(), value(b.second, "bondlength")) << b.first.id();
        EXPECT_EQ(hbonds.findParameterTypeConst(b.first, "bondenergy").value(), value(b.second, "cb0")) << b.first.id();
        const std::vector<std::pair<const char *, std::pair<const char *, double>>> expected = {
            { "cb1", { "kJ/mol/nm", 0 } },
            { "cb2", { "kJ/mol/nm2", kb/2 } },
            { "cb3", { "kJ/mol/nm3", -beta*kb/2 } },
            { "cb4", { "kJ/mol/nm4", 7*beta*beta*kb/24 } }
        };
        for (const auto &e : expected)
        {
            const auto &c = b.second.find(e.first)->second;
            EXPECT_EQ(e.second.first, c.unit()) << b.first.id() << " " << e.first;
            EXPECT_NEAR(e.second.second, c.value(), 1e-9*std::abs(e.second.second)) << b.first.id() << " " << e.first;
            EXPECT_LE(c.minimum(), c.value()) << b.first.id() << " " << e.first;
            EXPECT_GE(c.maximum(), c.value()) << b.first.id() << " " << e.first;
        }
        // The linear term would move the minimum: it is not trained
        EXPECT_EQ(Mutability::Fixed, b.second.find("cb1")->second.mutability()) << b.first.id();
        // The cubic coefficient stays negative, the quartic one positive
        EXPECT_LT(b.second.find("cb3")->second.maximum(), 0) << b.first.id();
        EXPECT_GT(b.second.find("cb4")->second.minimum(), 0) << b.first.id();
        EXPECT_LT(b.second.find("cb2")->second.minimum(), b.second.find("cb2")->second.maximum()) << b.first.id();
    }
}

/* Test: The energies of the bonds have bounds that are wide enough for
 * all kinds of bonds, from a weak single bond to a triple bond, for each
 * of the bond functions: De of Morse, Hua and cubic bonds, and with a
 * negative sign the energy at the minimum of harmonic and quartic bonds.
 * The D0 of a Morse bond starts at zero and can go down that far as well.
 */
TEST(AllBondedsUpdateTest, BondEnergyBounds)
{
    struct Bounds
    {
        const char *name;
        double      minimum;
        double      maximum;
    };
    const std::vector<std::pair<const char *, std::vector<Bounds>>> functions = {
        { "HARMONIC_BONDS", { { "bondenergy", -1200, -40 } } },
        { "QUARTIC_BONDS",  { { "cb0", -1200, -40 } } },
        { "MORSE_BONDS",    { { "De", 40, 1200 }, { "D0", -1200, 0 } } },
        { "HUA_BONDS",      { { "De", 40, 1200 } } },
        { "CUBIC_BONDS",    { { "De", 40, 1200 } } }
    };
    for (const auto &fn : functions)
    {
        ForceField pd;
        updateBondeds("forcefields/ACS-g1.xml", fn.first, {}, &pd);
        auto &bonds = pd.findForcesConst(InteractionType::BONDS);
        ASSERT_FALSE(bonds.parametersConst().empty()) << fn.first;
        for (const auto &b : bonds.parametersConst())
        {
            for (const auto &bounds : fn.second)
            {
                const auto found = b.second.find(bounds.name);
                ASSERT_NE(b.second.end(), found) << fn.first << " " << bounds.name;
                const auto &energy = found->second;
                EXPECT_EQ(Mutability::Bounded, energy.mutability()) << fn.first << " " << b.first.id();
                EXPECT_EQ(bounds.minimum, energy.minimum()) << fn.first << " " << b.first.id() << " " << bounds.name;
                EXPECT_EQ(bounds.maximum, energy.maximum()) << fn.first << " " << b.first.id() << " " << bounds.name;
                EXPECT_LE(energy.minimum(), energy.value()) << fn.first << " " << b.first.id() << " " << bounds.name;
                EXPECT_GE(energy.maximum(), energy.value()) << fn.first << " " << b.first.id() << " " << bounds.name;
            }
        }
    }
}

/* Test: With atomization energies that determine them, the energies of the
 * bonds are those that add up to the atomization energy of each compound,
 * whatever the starting energy.
 */
TEST(BondEnergyFitTest, Determined)
{
    // Methane, ethane and water with bond types C-H, C-C and O-H
    const double ch = 410, cc = 350, oh = 460;
    const std::vector<std::map<size_t, int>> bonds = {
        { { 0, 4 } }, { { 0, 6 }, { 1, 1 } }, { { 2, 2 } }
    };
    const std::vector<double> atomization = { 4*ch, 6*ch + cc, 2*oh };
    for (const double start : { 400.0, 200.0, 1000.0 })
    {
        const auto fit = fitBondEnergies(bonds, atomization, 3, start, 40, 1200);
        ASSERT_EQ(3u, fit.energy.size());
        EXPECT_NEAR(ch, fit.energy[0], 1e-8) << start;
        EXPECT_NEAR(cc, fit.energy[1], 1e-8) << start;
        EXPECT_NEAR(oh, fit.energy[2], 1e-8) << start;
        EXPECT_EQ(0, fit.undetermined);
        EXPECT_EQ(0, fit.atMinimum);
        EXPECT_EQ(0, fit.atMaximum);
        EXPECT_EQ(std::vector<int>({ 2, 1, 1 }), fit.compounds);
        EXPECT_NEAR(0, fit.rmsdFit, 1e-8);
        // The deviation with the starting energy for all bonds
        const double d0 = 4*(start - ch), d1 = 6*(start - ch) + start - cc, d2 = 2*(start - oh);
        EXPECT_NEAR(std::sqrt((d0*d0 + d1*d1 + d2*d2)/3), fit.rmsdStart, 1e-8);
    }
}

/* Test: More compounds than bond types give the least squares energies:
 * the average for one bond type in compounds with one bond each.
 */
TEST(BondEnergyFitTest, LeastSquares)
{
    const std::vector<std::map<size_t, int>> bonds = { { { 0, 1 } }, { { 0, 1 } }, { { 0, 1 } } };
    const auto fit = fitBondEnergies(bonds, { 390, 410, 430 }, 1, 400, 40, 1200);
    EXPECT_NEAR(410, fit.energy[0], 1e-8);
    EXPECT_NEAR(std::sqrt(800.0/3), fit.rmsdFit, 1e-8);
    EXPECT_EQ(3, fit.compounds[0]);
}

/* Test: What the compounds do not determine stays close to the starting
 * energy. A bond type that is in no compound keeps it, and two bond types
 * that only occur together share the change of their sum, in proportion
 * to their numbers.
 */
TEST(BondEnergyFitTest, Undetermined)
{
    {
        const std::vector<std::map<size_t, int>> bonds = { { { 0, 1 }, { 1, 1 } } };
        const auto fit = fitBondEnergies(bonds, { 900 }, 3, 400, 40, 1200);
        EXPECT_NEAR(450, fit.energy[0], 1e-8);
        EXPECT_NEAR(450, fit.energy[1], 1e-8);
        EXPECT_EQ(400, fit.energy[2]);
        EXPECT_EQ(1, fit.undetermined);
        EXPECT_EQ(0, fit.compounds[2]);
        EXPECT_NEAR(0, fit.rmsdFit, 1e-8);
    }
    {
        // Two bonds of one type and one of the other: the changes are 2:1
        const std::vector<std::map<size_t, int>> bonds = { { { 0, 2 }, { 1, 1 } } };
        const auto fit = fitBondEnergies(bonds, { 1250 }, 2, 400, 40, 1200);
        EXPECT_NEAR(420, fit.energy[0], 1e-8);
        EXPECT_NEAR(410, fit.energy[1], 1e-8);
        EXPECT_EQ(1, fit.undetermined);
    }
    {
        // Nothing to fit to
        const auto fit = fitBondEnergies({}, {}, 2, 400, 40, 1200);
        EXPECT_EQ(std::vector<double>({ 400, 400 }), fit.energy);
        EXPECT_EQ(0, fit.rmsdStart);
        EXPECT_EQ(0, fit.rmsdFit);
    }
}

/* Test: An energy outside the bounds is set to the bound, and the other
 * bond types are fitted again with it.
 */
TEST(BondEnergyFitTest, Bounds)
{
    {
        // Without bounds the energies would be 30 and 470
        const std::vector<std::map<size_t, int>> bonds = { { { 0, 1 } }, { { 0, 1 }, { 1, 1 } } };
        const auto fit = fitBondEnergies(bonds, { 30, 500 }, 2, 400, 40, 1200);
        EXPECT_EQ(40, fit.energy[0]);
        EXPECT_NEAR(460, fit.energy[1], 1e-8);
        EXPECT_EQ(1, fit.atMinimum);
        EXPECT_EQ(0, fit.atMaximum);
        // The first compound is 10 off, the second fits
        EXPECT_NEAR(std::sqrt(100.0/2), fit.rmsdFit, 1e-8);
    }
    {
        // Without bounds the energies would be 1500 and 300
        const std::vector<std::map<size_t, int>> bonds = { { { 0, 1 } }, { { 0, 1 }, { 1, 2 } } };
        const auto fit = fitBondEnergies(bonds, { 1500, 2100 }, 2, 400, 40, 1200);
        EXPECT_EQ(1200, fit.energy[0]);
        EXPECT_NEAR(450, fit.energy[1], 1e-8);
        EXPECT_EQ(0, fit.atMinimum);
        EXPECT_EQ(1, fit.atMaximum);
    }
    {
        // Energies that are no atomization energies: all bonds at the minimum
        const std::vector<std::map<size_t, int>> bonds = { { { 0, 4 } }, { { 0, 6 }, { 1, 1 } } };
        const auto fit = fitBondEnergies(bonds, { 20, 12 }, 2, 400, 40, 1200);
        EXPECT_EQ(std::vector<double>({ 40, 40 }), fit.energy);
        EXPECT_EQ(2, fit.atMinimum);
    }
}

/* Test: The fitted energies are stored as the well depth De of Morse, Hua
 * and cubic bonds and with a negative sign as the energy at the minimum of
 * harmonic and quartic bonds. The energies in molprop.xml are much smaller
 * than atomization energies, so all bonds end at the smallest energy,
 * and without the fit they have the starting energy.
 */
TEST(AllBondedsUpdateTest, FittedBondEnergies)
{
    struct Energy
    {
        const char *name;
        double      fitted;
        double      start;
    };
    const std::vector<std::pair<const char *, Energy>> functions = {
        { "HARMONIC_BONDS", { "bondenergy", -40, -200 } },
        { "QUARTIC_BONDS",  { "cb0", -40, -200 } },
        { "MORSE_BONDS",    { "De", 40, 400 } },
        { "HUA_BONDS",      { "De", 40, 400 } },
        { "CUBIC_BONDS",    { "De", 40, 400 } }
    };
    for (const auto &fn : functions)
    {
        for (const bool fit : { true, false })
        {
            ForceField pd;
            updateBondeds("forcefields/ACS-g1.xml", fn.first, {}, &pd, nullptr, fit);
            auto &bonds = pd.findForcesConst(InteractionType::BONDS);
            ASSERT_FALSE(bonds.parametersConst().empty()) << fn.first;
            for (const auto &b : bonds.parametersConst())
            {
                EXPECT_EQ(fit ? fn.second.fitted : fn.second.start, value(b.second, fn.second.name))
                    << fn.first << " " << b.first.id() << " fit " << fit;
                if (std::string("MORSE_BONDS") == fn.first)
                {
                    // The offset of the Morse potential is not used for the fit
                    EXPECT_EQ(0, value(b.second, "D0")) << b.first.id();
                }
            }
        }
    }
}

/* Test: The largest c of a Hua bond puts the pole of the potential, at
 * bondlength + ln(c)/b, at distance zero for the largest b and bond length:
 * the values of HF, H2 and CO in the paper of Hua, with x0 = c exp(b re) of
 * 0.753, 0.563 and 0.532, are allowed by their own b and bond length.
 */
TEST(AllBondedsUpdateTest, HuaMaximumC)
{
    EXPECT_DOUBLE_EQ(std::exp(-3.0), huaMaximumC(30, 0.1));
    EXPECT_DOUBLE_EQ(std::exp(-8.0), huaMaximumC(40, 0.2));
    // No pole to avoid without steepness or length
    EXPECT_EQ(1, huaMaximumC(0, 0.1));
    EXPECT_EQ(1, huaMaximumC(30, 0));
    EXPECT_EQ(1, huaMaximumC(-5, 0.1));
    struct Diatomic
    {
        const char *name;
        double      c, x0, length;
    };
    // c and x0 of Table II, the bond length (nm) of Table IV
    for (const auto &d : { Diatomic{ "HF", 0.127772, 0.753235, 0.091681 },
                           Diatomic{ "H2", 0.170066, 0.563034, 0.0741599 },
                           Diatomic{ "CO", 0.0446246, 0.532232, 0.112832 } })
    {
        const double b    = std::log(d.x0/d.c)/d.length;
        const double cMax = huaMaximumC(b, d.length);
        EXPECT_LT(d.c, cMax) << d.name;
        EXPECT_NEAR(d.x0, d.c/cMax, 1e-12) << d.name;
        // The pole of the largest c is at distance zero
        EXPECT_NEAR(0, d.length + std::log(cMax)/b, 1e-12) << d.name;
    }
}

/* Test: The parameters that geometry_ff makes for Hua bonds cannot give a
 * pole at a distance above zero, for no values within their bounds: b can
 * reach 30/nm, not the 40/nm that the factor for the bounds gives, and the
 * maximum of c is exp(-b bondlength) of the largest b and bond length of
 * each bond, which is less for longer bonds. The minimum of c, a negative
 * c has no pole, and the starting values did not change.
 */
TEST(AllBondedsUpdateTest, HuaPoleBounds)
{
    ForceField pd;
    updateBondeds("forcefields/ACS-g1.xml", "HUA_BONDS", {}, &pd);
    auto &bonds = pd.findForcesConst(InteractionType::BONDS);
    ASSERT_FALSE(bonds.parametersConst().empty());
    std::map<double, double> cMaxOfLength;
    for (const auto &bond : bonds.parametersConst())
    {
        const auto &id     = bond.first.id();
        const auto &b      = bond.second.find("b")->second;
        const auto &c      = bond.second.find("c")->second;
        const auto &length = bond.second.find("bondlength")->second;
        EXPECT_EQ(20, b.value()) << id;
        EXPECT_EQ(10, b.minimum()) << id;
        EXPECT_EQ(30, b.maximum()) << id;
        EXPECT_EQ(0, c.value()) << id;
        EXPECT_EQ(-1, c.minimum()) << id;
        EXPECT_EQ(Mutability::Bounded, c.mutability()) << id;
        // The bond lengths are in pm, b in 1/nm
        const double x0 = c.maximum()*std::exp(b.maximum()*0.001*length.maximum());
        EXPECT_NEAR(1, x0, 1e-6) << id;
        EXPECT_LT(0, c.maximum()) << id;
        EXPECT_GT(0.1, c.maximum()) << id;
        cMaxOfLength[length.maximum()] = c.maximum();
    }
    // The longer the bond, the less room for a positive c
    ASSERT_LT(1u, cMaxOfLength.size());
    for (auto next = std::next(cMaxOfLength.begin()); next != cMaxOfLength.end(); ++next)
    {
        EXPECT_GT(std::prev(next)->second, next->second) << next->first;
    }
}

/* Test: A quartic angle starts as the harmonic angle: the same angle, half
 * the force constant for the quadratic term and no other terms. The cubic
 * coefficient can become negative, the quartic one cannot.
 */
TEST(AllBondedsUpdateTest, QuarticAngles)
{
    ForceField pd, harmonic;
    updateBondeds("forcefields/ACS-g1.xml", nullptr, {}, &pd, "QUARTIC_ANGLES");
    updateBondeds("forcefields/ACS-g1.xml", nullptr, {}, &harmonic);
    auto &angles = pd.findForcesConst(InteractionType::ANGLES);
    auto &hangle = harmonic.findForcesConst(InteractionType::ANGLES);
    ASSERT_EQ(Potential::QUARTIC_ANGLES, angles.potential());
    ASSERT_EQ(Potential::HARMONIC_ANGLES, hangle.potential());
    ASSERT_FALSE(angles.parametersConst().empty());
    EXPECT_EQ(hangle.parametersConst().size(), angles.parametersConst().size());
    for (const auto &a : angles.parametersConst())
    {
        EXPECT_EQ(6u, a.second.size()) << a.first.id();
        ASSERT_TRUE(hangle.parameterExists(a.first)) << a.first.id();
        const auto &angle = a.second.find("angle")->second;
        EXPECT_EQ("degree", angle.unit()) << a.first.id();
        EXPECT_EQ(hangle.findParameterTypeConst(a.first, "angle").value(), angle.value()) << a.first.id();
        EXPECT_GT(angle.ntrain(), 0u) << a.first.id();
        const double kt = hangle.findParameterTypeConst(a.first, "kt").value();
        EXPECT_EQ(300, kt) << a.first.id();
        const std::vector<std::pair<const char *, std::pair<const char *, double>>> expected = {
            { "ct0", { "kJ/mol", 0 } },
            { "ct1", { "kJ/mol/rad", 0 } },
            { "ct2", { "kJ/mol/rad2", kt/2 } },
            { "ct3", { "kJ/mol/rad3", 0 } },
            { "ct4", { "kJ/mol/rad4", 0 } }
        };
        for (const auto &e : expected)
        {
            const auto &c = a.second.find(e.first)->second;
            EXPECT_EQ(e.second.first, c.unit()) << a.first.id() << " " << e.first;
            EXPECT_EQ(e.second.second, c.value()) << a.first.id() << " " << e.first;
        }
        EXPECT_EQ(Mutability::Fixed, a.second.find("ct0")->second.mutability()) << a.first.id();
        EXPECT_EQ(Mutability::Fixed, a.second.find("ct1")->second.mutability()) << a.first.id();
        const auto &ct2 = a.second.find("ct2")->second;
        EXPECT_LT(ct2.minimum(), ct2.value()) << a.first.id();
        EXPECT_GT(ct2.maximum(), ct2.value()) << a.first.id();
        const auto &ct3 = a.second.find("ct3")->second;
        EXPECT_EQ(Mutability::Bounded, ct3.mutability()) << a.first.id();
        EXPECT_LT(ct3.minimum(), 0) << a.first.id();
        EXPECT_GT(ct3.maximum(), 0) << a.first.id();
        const auto &ct4 = a.second.find("ct4")->second;
        EXPECT_EQ(Mutability::Bounded, ct4.mutability()) << a.first.id();
        EXPECT_EQ(0, ct4.minimum()) << a.first.id();
        EXPECT_GT(ct4.maximum(), 0) << a.first.id();
    }
}

/* Test: The cross terms of an angle get the lengths of the two bonds, the
 * distance between the outer atoms at the average angle, which is that of
 * the harmonic angle, and the default force constants, of which that of
 * the bond-angle cross term is negative.
 */
TEST(AllBondedsUpdateTest, CrossBondAngles)
{
    ForceField pd, harmonic;
    updateBondeds("forcefields/ACS-g1.xml", nullptr, {}, &pd, "CROSS_BOND_ANGLES");
    updateBondeds("forcefields/ACS-g1.xml", nullptr, {}, &harmonic);
    auto &bonds  = pd.findForcesConst(InteractionType::BONDS);
    auto &angles = pd.findForcesConst(InteractionType::ANGLES);
    auto &hangle = harmonic.findForcesConst(InteractionType::ANGLES);
    ASSERT_EQ(Potential::CROSS_BOND_ANGLES, angles.potential());
    ASSERT_EQ(Potential::HARMONIC_ANGLES, hangle.potential());
    ASSERT_FALSE(angles.parametersConst().empty());
    EXPECT_EQ(hangle.parametersConst().size(), angles.parametersConst().size());
    for (const auto &a : angles.parametersConst())
    {
        EXPECT_EQ(6u, a.second.size()) << a.first.id();
        auto atoms = a.first.atoms();
        auto bo    = a.first.bondOrders();
        const Identifier bij({ atoms[0], atoms[1] }, { bo[0] }, CanSwap::Yes);
        const Identifier bkj({ atoms[2], atoms[1] }, { bo[1] }, CanSwap::Yes);
        double r12   = bonds.findParameterTypeConst(bij, "bondlength").value();
        double r23   = bonds.findParameterTypeConst(bkj, "bondlength").value();
        ASSERT_TRUE(hangle.parameterExists(a.first)) << a.first.id();
        double theta = hangle.findParameterTypeConst(a.first, "angle").value()*M_PI/180;
        double r13   = std::sqrt(r12*r12 + r23*r23 - 2*r12*r23*std::cos(theta));
        EXPECT_NEAR(r12, value(a.second, "r1e"), 1e-5*r12) << a.first.id();
        EXPECT_NEAR(r23, value(a.second, "r2e"), 1e-5*r23) << a.first.id();
        EXPECT_NEAR(r13, value(a.second, "r3e"), 1e-5*r13) << a.first.id();
        const auto &krt = a.second.find("krt")->second;
        EXPECT_EQ("kJ/mol/nm2", krt.unit()) << a.first.id();
        EXPECT_EQ(-80000, krt.value()) << a.first.id();
        EXPECT_LT(krt.minimum(), krt.value()) << a.first.id();
        EXPECT_GT(krt.maximum(), krt.value()) << a.first.id();
        EXPECT_LT(krt.maximum(), 0) << a.first.id();
        for (const auto &kk : std::vector<std::pair<const char *, double>>{ { "krr", 50000 }, { "kub", 30000 } })
        {
            const auto &k = a.second.find(kk.first)->second;
            EXPECT_EQ("kJ/mol/nm2", k.unit()) << a.first.id();
            EXPECT_EQ(kk.second, k.value()) << a.first.id() << " " << kk.first;
            EXPECT_LT(k.minimum(), k.value()) << a.first.id() << " " << kk.first;
            EXPECT_GT(k.maximum(), k.value()) << a.first.id() << " " << kk.first;
        }
        for (const auto *name : { "r1e", "r2e", "r3e" })
        {
            const auto &len = a.second.find(name)->second;
            EXPECT_EQ("pm", len.unit()) << a.first.id();
            EXPECT_LT(len.minimum(), len.value()) << a.first.id();
            EXPECT_GT(len.maximum(), len.value()) << a.first.id();
        }
    }
}

/* Test: The Urey-Bradley distance is the 1-3 distance from the new bond
 * lengths and the angle, and the Fourier dihedral parameters are one.
 */
TEST(AllBondedsUpdateTest, UreyBradleyFourier)
{
    ForceField pd;
    updateBondeds("forcefields/ACS-g-dih.xml", nullptr, {}, &pd);
    auto &bonds  = pd.findForcesConst(InteractionType::BONDS);
    auto &angles = pd.findForcesConst(InteractionType::ANGLES);
    ASSERT_EQ(Potential::UREY_BRADLEY_ANGLES, angles.potential());
    ASSERT_FALSE(angles.parametersConst().empty());
    for (const auto &a : angles.parametersConst())
    {
        auto atoms = a.first.atoms();
        auto bo    = a.first.bondOrders();
        const Identifier bij({ atoms[0], atoms[1] }, { bo[0] }, CanSwap::Yes);
        const Identifier bkj({ atoms[2], atoms[1] }, { bo[1] }, CanSwap::Yes);
        double r12   = bonds.findParameterTypeConst(bij, "bondlength").value();
        double r23   = bonds.findParameterTypeConst(bkj, "bondlength").value();
        double theta = value(a.second, "ub_angle")*M_PI/180;
        double r13   = std::sqrt(r12*r12 + r23*r23 - 2*r12*r23*std::cos(theta));
        EXPECT_NEAR(r13, value(a.second, "r13"), 1e-3*r13) << a.first.id();
        EXPECT_EQ(30000, value(a.second, "kub")) << a.first.id();
        EXPECT_EQ(300, value(a.second, "kt")) << a.first.id();
    }
    auto &dihs = pd.findForcesConst(InteractionType::PROPER_DIHEDRALS);
    ASSERT_EQ(Potential::FOURIER_DIHEDRALS, dihs.potential());
    ASSERT_FALSE(dihs.parametersConst().empty());
    for (const auto &d : dihs.parametersConst())
    {
        EXPECT_EQ(potentialToParameterName(dihs.potential()).size(), d.second.size()) << d.first.id();
        for (const auto &p : d.second)
        {
            EXPECT_EQ(1, p.second.value()) << d.first.id() << " " << p.first;
        }
    }
}


/* Test: The linear angle of acetonitrile, of which the parameter a puts
 * the middle atom between the outer atoms according to the bond lengths.
 */
TEST(AllBondedsUpdateTest, LinearAngles)
{
    ForceField pd;
    updateBondeds("forcefields/ACS-g1.xml", nullptr, { "acetonitrile.sdf" }, &pd);
    auto &bonds = pd.findForcesConst(InteractionType::BONDS);
    auto &lin   = pd.findForcesConst(InteractionType::LINEAR_ANGLES);
    ASSERT_EQ(1u, lin.parametersConst().size());
    for (const auto &a : lin.parametersConst())
    {
        auto atoms = a.first.atoms();
        auto bo    = a.first.bondOrders();
        const Identifier bij({ atoms[0], atoms[1] }, { bo[0] }, CanSwap::Yes);
        const Identifier bjk({ atoms[1], atoms[2] }, { bo[1] }, CanSwap::Yes);
        double rij = bonds.findParameterTypeConst(bij, "bondlength").value();
        double rjk = bonds.findParameterTypeConst(bjk, "bondlength").value();
        EXPECT_NEAR(rjk/(rij+rjk), value(a.second, "a"), 1e-6) << a.first.id();
        EXPECT_EQ(20000, value(a.second, "klin")) << a.first.id();
        EXPECT_EQ(2u, a.second.size()) << a.first.id();
        auto &alin = a.second.find("a")->second;
        EXPECT_EQ(1u, alin.ntrain()) << a.first.id();
        EXPECT_LE(alin.minimum(), alin.value()) << a.first.id();
        EXPECT_GE(alin.maximum(), alin.value()) << a.first.id();
    }
}

}

} // namespace
