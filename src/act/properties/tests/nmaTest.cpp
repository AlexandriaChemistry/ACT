/*
 * This source file is part of the Alexandria Chemistry Toolkit.
 *
 * Copyright (C) 2026
 *
 * Developers:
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
 * Tests for the alexandria nma tool and the thermochemistry.
 * \author David van der Spoel <david.vanderspoel@icm.uu.se>
 */
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <gtest/gtest.h>
#include <map>
#include <nlohmann/json.hpp>
#include <nlohmann/json_fwd.hpp>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include "act/alexandria/alex_modules.h"
#include "act/basics/atomization_energy.h"
#include "act/basics/msg_handler.h"
#include "act/import/import.h"
#include "act/molprop/molprop.h"
#include "act/molprop/molprop_xml.h"
#include "act/properties/normalmodes.h"
#include "act/properties/thermochemistry.h"
#include "act/testutils/forcefield_utils.h"
#include "act/testutils/output_checks.h"
#include "act/topology/actmol.h"
#include "act/topology/actmol_low.h"
#include "act/utility/units.h"
#include "gromacs/math/units.h"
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

// Physical constants (CODATA 2018), independent of the ACT/GROMACS ones.
//! Gas constant (J/mol K)
const double cR      = 8.314462618;
//! Second radiation constant h c / k (cm K)
const double cC2     = 1.438776877;
//! Energy of one wavenumber (kJ/mol per cm^-1)
const double cWaveKJ = 0.01196265663;
//! Boltzmann constant (J/K)
const double cKB     = 1.380649e-23;
//! Planck constant (J s)
const double cH      = 6.62607015e-34;
//! Atomic mass unit (kg)
const double cAmu    = 1.66053906660e-27;
//! Room temperature used by the nma tool (K)
const double cRoomT  = 298.15;

//! Atomic masses (Dalton) by element
const std::map<std::string, double> elementMass = {
    { "H", 1.008 }, { "C", 12.011 }, { "N", 14.007 },
    { "O", 15.999 }, { "S", 32.06 }, { "Cl", 35.45 }
};

/*! Enthalpy of formation of the gaseous atoms at 0 K (kJ/mol) by element,
 * from the JANAF tables.
 */
const std::map<std::string, double> atomDHform0 = {
    { "H", 216.035 }, { "C", 711.185 }, { "N", 470.820 },
    { "O", 246.790 }, { "S", 274.735 }, { "Cl", 119.621 }
};

/*! Enthalpy that the elements in their standard states gain from 0 K to
 * 298.15 K (kJ/mol) per atom, from the JANAF tables.
 */
const std::map<std::string, double> elementH298 = {
    { "H", 4.2335 }, { "C", 1.051 }, { "N", 4.335 },
    { "O", 4.3415 }, { "S", 4.412 }, { "Cl", 4.5905 }
};

//! An atom from a pdb file
struct PdbAtom
{
    //! Element
    std::string element;
    //! Coordinates (Angstrom)
    double      x[3];
};

//! Read atoms from a pdb file
std::vector<PdbAtom> readPdb(const std::string &filename)
{
    std::vector<PdbAtom> atoms;
    std::ifstream        in(filename);
    EXPECT_TRUE(in.good()) << "Cannot open " << filename;
    std::string          line;
    while (std::getline(in, line))
    {
        if (line.compare(0, 4, "ATOM") == 0 || line.compare(0, 6, "HETATM") == 0)
        {
            PdbAtom atom;
            for(int m = 0; m < 3; m++)
            {
                atom.x[m] = std::stod(line.substr(30+8*m, 8));
            }
            std::string elem = line.size() >= 78 ? line.substr(76, 2) : "";
            elem.erase(0, elem.find_first_not_of(' '));
            atom.element = elem;
            atoms.push_back(atom);
        }
    }
    return atoms;
}

//! \return the value of a JSON element written by JsonTree::addValueUnit
double jsonValue(const nlohmann::json &obj)
{
    EXPECT_TRUE(obj.at("value").is_number()) << obj.dump();
    return obj.at("value").is_number() ? obj.at("value").get<double>() : 0.0;
}

//! \return the values of an object with keys "1", "2", ... in numerical order
std::vector<double> jsonSeries(const nlohmann::json &obj)
{
    std::vector<double> vals(obj.size());
    for(const auto &item : obj.items())
    {
        size_t k = std::stoul(item.key());
        EXPECT_TRUE(k >= 1 && k <= vals.size()) << item.key();
        if (k >= 1 && k <= vals.size())
        {
            vals[k-1] = jsonValue(item.value());
        }
    }
    return vals;
}

//! Harmonic oscillator thermochemistry for frequencies in cm^-1
struct Vibration
{
    //! Internal energy (kJ/mol)
    double E  = 0;
    //! Heat capacity (J/mol K)
    double cv = 0;
    //! Entropy (J/mol K)
    double S  = 0;
};

//! \return the vibrational contributions at temperature T
Vibration harmonic(const std::vector<double> &freq, double T)
{
    Vibration vib;
    for(auto nu : freq)
    {
        if (nu <= 0)
        {
            continue;
        }
        double theta = cC2*nu;
        double x     = theta/T;
        double em1   = std::expm1(x);
        vib.E  += cR*theta*(0.5 + 1/em1)/1000;
        vib.cv += cR*x*x*std::exp(x)/(em1*em1);
        vib.S  += cR*(x/em1 - std::log1p(-std::exp(-x)));
    }
    return vib;
}

//! \return the translational entropy (J/mol K) at 1 bar
double sackurTetrode(double massDalton, double T)
{
    double m  = massDalton*cAmu;
    double kT = cKB*T;
    double qt = std::pow(2*M_PI*m*kT/(cH*cH), 1.5)*kT/1e5;
    return cR*(std::log(qt) + 2.5);
}

//! \return the rotational entropy (J/mol K) for a rigid rotor
double rigidRotor(const std::vector<PdbAtom> &atoms, bool linear, double sigma, double T)
{
    // Center of mass
    double mtot   = 0;
    double xcm[3] = { 0, 0, 0 };
    for(const auto &a : atoms)
    {
        double m = elementMass.at(a.element);
        mtot += m;
        for(int d = 0; d < 3; d++)
        {
            xcm[d] += m*a.x[d];
        }
    }
    for(int d = 0; d < 3; d++)
    {
        xcm[d] /= mtot;
    }
    // Inertia tensor (Dalton Angstrom^2)
    double I[3][3] = { { 0 } };
    for(const auto &a : atoms)
    {
        double m = elementMass.at(a.element);
        double r[3], r2 = 0;
        for(int d = 0; d < 3; d++)
        {
            r[d] = a.x[d] - xcm[d];
            r2  += r[d]*r[d];
        }
        for(int d = 0; d < 3; d++)
        {
            for(int e = 0; e < 3; e++)
            {
                I[d][e] += m*((d == e ? r2 : 0) - r[d]*r[e]);
            }
        }
    }
    // Principal moments are the eigenvalues of the symmetric 3x3 tensor
    double p1 = I[0][1]*I[0][1] + I[0][2]*I[0][2] + I[1][2]*I[1][2];
    double q  = (I[0][0] + I[1][1] + I[2][2])/3;
    double p2 = (I[0][0]-q)*(I[0][0]-q) + (I[1][1]-q)*(I[1][1]-q) + (I[2][2]-q)*(I[2][2]-q) + 2*p1;
    double p  = std::sqrt(p2/6);
    double B[3][3];
    for(int d = 0; d < 3; d++)
    {
        for(int e = 0; e < 3; e++)
        {
            B[d][e] = (I[d][e] - (d == e ? q : 0))/p;
        }
    }
    double detB = (B[0][0]*(B[1][1]*B[2][2]-B[1][2]*B[2][1]) -
                   B[0][1]*(B[1][0]*B[2][2]-B[1][2]*B[2][0]) +
                   B[0][2]*(B[1][0]*B[2][1]-B[1][1]*B[2][0]));
    double phi  = std::acos(std::max(-1.0, std::min(1.0, detB/2)))/3;
    double eig[3];
    eig[0] = q + 2*p*std::cos(phi);
    eig[2] = q + 2*p*std::cos(phi + 2*M_PI/3);
    eig[1] = 3*q - eig[0] - eig[2];
    // Rotational temperatures (K), inertia in kg m^2
    double factor = cH*cH/(8*M_PI*M_PI*cKB);
    double toSI   = cAmu*1e-20;
    if (linear)
    {
        double Imax = std::max(eig[0], std::max(eig[1], eig[2]))*toSI;
        return cR*(1 + std::log(T*Imax/(sigma*factor)));
    }
    double thetaProd = 1;
    for(int d = 0; d < 3; d++)
    {
        thetaProd *= factor/(eig[d]*toSI);
    }
    return cR*(1.5 + std::log(std::sqrt(M_PI*T*T*T/thetaProd)/sigma));
}

//! Description of a test molecule
struct NmaMolecule
{
    //! File in src/act/testdata/molecules
    std::string file;
    //! Number of normal modes, 3N-6 or 3N-5
    size_t      nModes;
    //! Whether the molecule is linear
    bool        linear;
    //! Rotational symmetry number
    double      sigma;
};

//! Changes the working directory and changes it back at the end of the scope
class ScopedWorkingDirectory
{
private:
    std::filesystem::path previous_;
public:
    explicit ScopedWorkingDirectory(const std::string &dir) : previous_(std::filesystem::current_path())
    {
        std::filesystem::current_path(dir);
    }
    ~ScopedWorkingDirectory() { std::filesystem::current_path(previous_); }
};

//! Output of one nma run
struct NmaOutput
{
    //! The JSON output (empty if not produced)
    nlohmann::json json;
    //! Minimized structure
    std::string    confout;
    //! Infrared spectrum
    std::string    spectrum;
};

class NmaTest : public gmx::test::CommandLineTestBase
{
protected:
    //! \return path to an input file in src/act/testdata
    std::string alexandriaFile(const std::string &name)
    {
        return fileManager().getInputFilePath(name);
    }

    /*! \brief Run the nma tool
     * \param[in]  molFile Molecule file in src/act/testdata/molecules,
     *                     empty if extra gives the molecule, e.g. with -smiles
     * \param[in]  label   Unique label for the output files
     * \param[in]  extra   Extra command line options
     * \param[out] output  The output
     * \return The exit status of the tool
     */
    int runNma(const std::string              &molFile,
               const std::string              &label,
               const std::vector<std::string> &extra,
               NmaOutput                      *output)
    {
        gmx::test::CommandLine cmd;
        cmd.append("nma");
        cmd.addOption("-ff", alexandriaFile("forcefields/" + ffFile_));
        if (!molFile.empty())
        {
            cmd.addOption("-f", alexandriaFile("molecules/" + molFile));
        }
        output->confout  = fileManager().getTemporaryFilePath(label + "-confout.pdb");
        output->spectrum = fileManager().getTemporaryFilePath(label + "-ir.xvg");
        cmd.addOption("-c", output->confout);
        cmd.addOption("-ir", output->spectrum);
        cmd.addOption("-g", fileManager().getTemporaryFilePath(label + ".log"));
        // The tool writes the results to the file given with -json
        const auto jsonFile = fileManager().getTemporaryFilePath(label + ".json");
        cmd.addOption("-json", jsonFile);
        for(const auto &e : extra)
        {
            cmd.append(e);
        }
        int status;
        {
            const ScopedWorkingDirectory cwd(fileManager().getOutputTempDirectory());
            std::filesystem::remove(jsonFile);
            status = nma(cmd.argc(), cmd.argv());
            std::ifstream in(jsonFile);
            if (in.good())
            {
                output->json = nlohmann::json::parse(in);
            }
        }
        return status;
    }

    /*! rief Run the nma tool with another force field
     * \param[in]  molFile Molecule file in src/act/testdata/molecules
     * \param[in]  ffFile  Force field file in src/act/testdata/forcefields
     * \param[in]  label   Unique label for the output files
     * \param[out] output  The output
     * 
eturn The exit status of the tool
     */
    int runNmaFF(const std::string &molFile,
                 const std::string &ffFile,
                 const std::string &label,
                 NmaOutput         *output)
    {
        const std::string previous = ffFile_;
        ffFile_ = ffFile;
        const int status = runNma(molFile, label, {}, output);
        ffFile_ = previous;
        return status;
    }

    //! Force field file in src/act/testdata/forcefields
    std::string ffFile_ = "ACS-g1.xml";

    //! Check the thermochemistry against textbook formulas
    void checkThermochemistry(const NmaMolecule          &mol,
                              const nlohmann::json       &thermo,
                              const std::vector<double>  &freq,
                              const std::vector<PdbAtom> &atoms)
    {
        // The JSON has three decimals for values between 1 and 100, otherwise
        // six significant digits (see gmx_ftoa).
        const auto relTol = [](double ref, double tol) { return std::abs(ref)*tol + 6e-4; };
        double mass   = 0;
        for(const auto &a : atoms)
        {
            mass += elementMass.at(a.element);
        }
        // Zero point energy, the same at all temperatures
        double zpe = 0;
        for(auto nu : freq)
        {
            zpe += 0.5*cWaveKJ*nu;
        }
        const auto &rt = thermo.at(gmx::formatString("T=%g", cRoomT));
        const auto &t0 = thermo.at("T=0");
        EXPECT_NEAR(zpe, jsonValue(rt.at("Zero point energy")), relTol(zpe, 1e-5));
        EXPECT_NEAR(zpe, jsonValue(t0.at("Zero point energy")), relTol(zpe, 1e-5));

        // Room temperature
        const auto vib    = harmonic(freq, cRoomT);
        double cvRot  = mol.linear ? cR : 1.5*cR;
        double ERot   = cvRot*cRoomT/1000;
        double STrans = sackurTetrode(mass, cRoomT);
        double SRot   = rigidRotor(atoms, mol.linear, mol.sigma, cRoomT);
        const auto S   = rt.at("Standard entropy");
        const auto cv  = rt.at("Heat capacity cV");
        const auto E   = rt.at("Internal energy");
        EXPECT_NEAR(STrans, jsonValue(S.at("Translation")), relTol(STrans, 1e-4));
        EXPECT_NEAR(SRot, jsonValue(S.at("Rotation")), relTol(SRot, 2e-3));
        EXPECT_NEAR(vib.S, jsonValue(S.at("Vibration")), relTol(vib.S, 1e-4));
        EXPECT_NEAR(1.5*cR, jsonValue(cv.at("Translation")), relTol(cR, 1e-5));
        EXPECT_NEAR(cvRot, jsonValue(cv.at("Rotation")), relTol(cR, 1e-5));
        EXPECT_NEAR(vib.cv, jsonValue(cv.at("Vibration")), relTol(vib.cv, 1e-4));
        EXPECT_NEAR(1.5*cR*cRoomT/1000, jsonValue(E.at("Translation")), relTol(cR, 1e-5));
        EXPECT_NEAR(ERot, jsonValue(E.at("Rotation")), relTol(ERot, 1e-5));
        EXPECT_NEAR(vib.E, jsonValue(E.at("Vibration")), relTol(vib.E, 1e-4));
        // Totals are the sum of the components
        for(const auto *prop : { &S, &cv, &E })
        {
            double sum = 0;
            for(const auto *comp : { "Translation", "Rotation", "Vibration", "Conformation" })
            {
                sum += jsonValue(prop->at(comp));
            }
            // The conformations have an entropy only
            EXPECT_EQ(0, jsonValue(cv.at("Conformation")));
            EXPECT_EQ(0, jsonValue(E.at("Conformation")));
            // Each of the numbers is rounded in the JSON
            EXPECT_NEAR(sum, jsonValue(prop->at("Total")), relTol(sum, 1e-5) + 1.8e-3);
        }
        // At T = 0 the internal energy is the zero point energy and there
        // is no entropy or heat capacity.
        EXPECT_EQ(0, jsonValue(t0.at("Internal energy").at("Translation")));
        EXPECT_EQ(0, jsonValue(t0.at("Internal energy").at("Rotation")));
        EXPECT_NEAR(zpe, jsonValue(t0.at("Internal energy").at("Vibration")), relTol(zpe, 1e-5));
        EXPECT_NEAR(zpe, jsonValue(t0.at("Internal energy").at("Total")), relTol(zpe, 1e-5));
        for(const auto *comp : { "Translation", "Rotation", "Vibration", "Conformation", "Total" })
        {
            EXPECT_EQ(0, jsonValue(t0.at("Standard entropy").at(comp))) << comp;
            EXPECT_EQ(0, jsonValue(t0.at("Heat capacity cV").at(comp))) << comp;
        }
        // The enthalpy of formation (Ochterski, Thermochemistry in Gaussian,
        // 2000): at 0 K that of the atoms minus the atomization energy, at
        // room temperature what the compound gains in enthalpy minus what
        // the elements gain is added.
        double dhfAtoms = 0, dhElements = 0;
        for(const auto &a : atoms)
        {
            dhfAtoms   += atomDHform0.at(a.element);
            dhElements += elementH298.at(a.element);
        }
        double dhf0     = dhfAtoms + jsonValue(thermo.at("Epot")) + zpe;
        double thermal  = (1.5*cR + cvRot + cR)*cRoomT/1000 + vib.E - zpe;
        // The terms are rounded in the JSON
        double dhfToler = relTol(dhfAtoms, 2e-5) + 2e-3;
        EXPECT_NEAR(dhf0, jsonValue(t0.at("Delta H formation")), dhfToler);
        EXPECT_NEAR(dhf0 + thermal - dhElements, jsonValue(rt.at("Delta H formation")), dhfToler);
    }

    //! Run the nma and check everything for one molecule
    void testNma(const NmaMolecule &mol, const std::vector<std::string> &extra = {})
    {
        NmaOutput out;
        ASSERT_EQ(0, runNma(mol.file, "nma", extra, &out));
        ASSERT_FALSE(out.json.empty());
        const auto  sim  = out.json.at("nma");
        auto        freq = jsonSeries(sim.at("Frequencies").at("Alexandria"));
        auto        inte = jsonSeries(sim.at("Intensities").at("Alexandria"));
        EXPECT_EQ(mol.nModes, freq.size());
        EXPECT_EQ(freq.size(), inte.size());
        for(size_t i = 0; i < freq.size(); i++)
        {
            // A minimized structure has no imaginary modes
            EXPECT_GT(freq[i], 0) << "mode " << i+1;
            EXPECT_GE(inte[i], 0) << "mode " << i+1;
            if (i > 0)
            {
                EXPECT_GE(freq[i], freq[i-1]) << "modes should be sorted";
            }
        }
        const auto atoms = readPdb(out.confout);
        ASSERT_FALSE(atoms.empty());
        const auto thermo = sim.at("Thermochemistry").at("Alexandria");
        EXPECT_EQ(mol.sigma, thermo.at("Symmetry number").get<int>());
        checkThermochemistry(mol, thermo, freq, atoms);

        // Reference data
        gmx::test::TestReferenceChecker checker(this->rootChecker());
        // The JSON contains about six significant digits
        auto defaultTolerance = gmx::test::relativeToleranceAsFloatingPoint(1.0, 1e-5);
        checker.setDefaultTolerance(defaultTolerance);
        /* In single precision the Hessian, from differences of the forces,
         * has errors that change the squares of all frequencies by up to
         * about the same amount, about 1 cm^-2, such that the soft modes
         * have the largest relative errors. The minimized structure, of
         * which the differences of the coordinates are rounded to floats,
         * see coordinate.h, changes them by up to about 5 cm^-2 more. The
         * tolerances of the other properties follow from those of the
         * frequencies. In double precision they are zero.
         */
        const double        dnu2 = 6; // cm^-2
        std::vector<double> dnu(freq.size(), 0.0);
        double              sumDnu = 0, sumRelDnu = 0;
        for(size_t i = 0; i < freq.size() && !GMX_DOUBLE; i++)
        {
            dnu[i]     = dnu2/(2*freq[i]);
            sumDnu    += dnu[i];
            sumRelDnu += dnu[i]/freq[i];
        }
        auto singleTolerance = [&defaultTolerance](double absolute, double relative)
        {
            return GMX_DOUBLE ? defaultTolerance :
                gmx::test::FloatingPointTolerance(absolute, absolute, relative, relative,
                                                  UINT64_MAX, UINT64_MAX, false);
        };
        {
            auto fchecker = checker.checkSequenceCompound("Frequencies", freq.size());
            for(size_t i = 0; i < freq.size(); i++)
            {
                fchecker.setDefaultTolerance(singleTolerance(dnu[i], 1e-4));
                fchecker.checkValue(freq[i], nullptr);
            }
            // Soft modes that are almost degenerate mix, and the intensities
            // are differences of the dipoles, with errors relative to the
            // largest intensity
            double imax = 0;
            for(auto in : inte)
            {
                imax = std::max(imax, std::abs(in));
            }
            auto ichecker = checker.checkSequenceCompound("Intensities", inte.size());
            for(size_t i = 0; i < inte.size(); i++)
            {
                ichecker.setDefaultTolerance(singleTolerance(2e-4*imax, std::max(2e-3, 10*dnu[i]/freq[i])));
                ichecker.checkValue(inte[i], nullptr);
            }
        }
        checker.checkDouble(jsonValue(thermo.at("Epot")), "Epot");
        // The vibrational entropy and heat capacity change by at most R
        // times the relative change of each frequency, the energies by at
        // most N_A h c times the change of each frequency
        const double hc = PLANCK*SPEED_OF_LIGHT*1e-7; // kJ/mol cm
        const auto   thermoTolerance = [&](const char *prop)
        {
            if (std::string("Internal energy") == prop || std::string("Zero point energy") == prop ||
                std::string("Delta H formation") == prop)
            {
                return singleTolerance(hc*sumDnu, 1e-4);
            }
            return singleTolerance(RGAS*sumRelDnu, 1e-4);
        };
        for(const auto *temp : { "T=0", "T=298.15" })
        {
            const auto &tt = thermo.at(temp);
            auto tchecker  = checker.checkCompound("Thermochemistry", temp);
            for(const auto *prop : { "Zero point energy", "Delta H formation" })
            {
                tchecker.setDefaultTolerance(thermoTolerance(prop));
                tchecker.checkDouble(jsonValue(tt.at(prop)), prop);
            }
            for(const auto *prop : { "Standard entropy", "Heat capacity cV", "Internal energy" })
            {
                tchecker.setDefaultTolerance(thermoTolerance(prop));
                for(const auto *comp : { "Translation", "Rotation", "Vibration", "Total" })
                {
                    tchecker.checkDouble(jsonValue(tt.at(prop).at(comp)),
                                         gmx::formatString("%s %s", prop, comp).c_str());
                }
            }
        }
    }

    //! Read the infrared spectrum
    static std::vector<std::pair<double, double>> readSpectrum(const std::string &filename)
    {
        std::vector<std::pair<double, double>> spec;
        std::ifstream in(filename);
        EXPECT_TRUE(in.good()) << "Cannot open " << filename;
        std::string   line;
        while (std::getline(in, line))
        {
            if (line.empty() || line[0] == '#' || line[0] == '@' || line[0] == '&')
            {
                continue;
            }
            std::istringstream iss(line);
            double f, a;
            if (iss >> f >> a)
            {
                spec.emplace_back(f, a);
            }
        }
        return spec;
    }
};

TEST_F(NmaTest, Water)
{
    testNma({ "water-3-oep.log.pdb", 3, false, 2 });
}

TEST_F(NmaTest, CarbonDioxide)
{
    testNma({ "carbon-dioxide.sdf", 4, true, 2 });
}

TEST_F(NmaTest, HydrogenChloride)
{
    testNma({ "hydrogen-chloride.sdf", 1, true, 1 });
}

TEST_F(NmaTest, Methanethiol)
{
    testNma({ "methanethiol.sdf", 12, false, 1 });
}

TEST_F(NmaTest, Acetone)
{
    testNma({ "acetone.sdf", 24, false, 2 });
}

TEST_F(NmaTest, Uracil)
{
    testNma({ "uracil.sdf", 30, false, 1 });
}

TEST_F(NmaTest, WaterDimer)
{
    testNma({ "water_dimer.pdb", 12, false, 1 });
}

// Test: The symmetry number is computed from the structure and the
// rotational entropy includes it.
TEST_F(NmaTest, SymmetryNumber)
{
    for(const auto &mol : { NmaMolecule({ "water-3-oep.log.pdb", 3, false, 2 }),
                            NmaMolecule({ "carbon-dioxide.sdf", 4, true, 2 }),
                            NmaMolecule({ "ammonia.sdf", 6, false, 3 }),
                            NmaMolecule({ "chloroform.sdf", 9, false, 3 }),
                            NmaMolecule({ "dichloromethane.sdf", 9, false, 2 }),
                            NmaMolecule({ "1,3,5-triazine.sdf", 21, false, 6 }) })
    {
        SCOPED_TRACE(mol.file);
        NmaOutput out;
        ASSERT_EQ(0, runNma(mol.file, "sigma", {}, &out));
        const auto atoms = readPdb(out.confout);
        double SRot = rigidRotor(atoms, mol.linear, mol.sigma, cRoomT);
        const auto thermo = out.json.at("nma").at("Thermochemistry").at("Alexandria");
        EXPECT_EQ(mol.sigma, thermo.at("Symmetry number").get<int>());
        const auto S = thermo.at(gmx::formatString("T=%g", cRoomT)).at("Standard entropy");
        EXPECT_NEAR(SRot, jsonValue(S.at("Rotation")), 2e-3*SRot + 6e-4);
    }
}

// Test: The standard entropy has the gas constant for each rotatable
// bond, for the conformations that the normal modes do not know.
TEST_F(NmaTest, ConformationalEntropy)
{
    struct Flexible
    {
        //! The file of the compound
        std::string file;
        //! Its number of rotatable bonds
        int         nrot;
    };
    // The bonds to the methyl and hydroxyl groups do not count
    for(const auto &mol : { Flexible({ "1-butanol.pdb", 2 }),
                            Flexible({ "methanethiol.sdf", 0 }),
                            Flexible({ "acetone.sdf", 0 }) })
    {
        SCOPED_TRACE(mol.file);
        std::map<bool, double> total;
        for(bool sconf : { true, false })
        {
            NmaOutput out;
            std::vector<std::string> extra;
            if (!sconf)
            {
                extra.emplace_back("-nosconf");
            }
            ASSERT_EQ(0, runNma(mol.file, sconf ? "sconf" : "nosconf", extra, &out));
            const auto thermo = out.json.at("nma").at("Thermochemistry").at("Alexandria");
            // The number is there with and without the entropy
            EXPECT_EQ(mol.nrot, thermo.at("Rotatable bonds").get<int>());
            const auto S = thermo.at(gmx::formatString("T=%g", cRoomT)).at("Standard entropy");
            EXPECT_NEAR(sconf ? mol.nrot*cR : 0.0, jsonValue(S.at("Conformation")), 1e-3);
            double sum = 0;
            for(const auto *comp : { "Translation", "Rotation", "Vibration", "Conformation" })
            {
                sum += jsonValue(S.at(comp));
            }
            EXPECT_NEAR(sum, jsonValue(S.at("Total")), 3e-3);
            total[sconf] = jsonValue(S.at("Total"));
            // There are no conformations at zero temperature
            EXPECT_EQ(0, jsonValue(thermo.at("T=0").at("Standard entropy").at("Conformation")));
            // The energy and the heat capacity do not have this term
            for(const auto *prop : { "Heat capacity cV", "Internal energy" })
            {
                EXPECT_EQ(0, jsonValue(thermo.at(gmx::formatString("T=%g", cRoomT)).at(prop).at("Conformation")));
            }
        }
        EXPECT_NEAR(mol.nrot*cR, total[true] - total[false], 2e-3);
    }
}

// Test: The title of the infrared spectrum says which molecule it is of,
// with the formula for a molecule without a name
TEST_F(NmaTest, InfraredSpectrumTitle)
{
    NmaOutput out;
    ASSERT_EQ(0, runNma("acetone.sdf", "irtitle", {}, &out));
    const auto        molecule = out.json.at("nma").at("molecule");
    const std::string formula  = molecule.at("formula").get<std::string>();
    ASSERT_FALSE(formula.empty());
    // The test molecule has no name in its file
    ASSERT_TRUE(molecule.at("name").get<std::string>().empty());
    std::ifstream in(out.spectrum);
    ASSERT_TRUE(in.good());
    std::string   line;
    std::string   title;
    while (std::getline(in, line))
    {
        if (line.find("title") != std::string::npos)
        {
            title = line;
            break;
        }
    }
    EXPECT_NE(std::string::npos, title.find("Infrared spectrum for " + formula)) << title;
}

// Test: The infrared spectrum has its peak at the most intense mode
TEST_F(NmaTest, InfraredSpectrum)
{
    for(const auto *molFile : { "water-3-oep.log.pdb", "acetone.sdf" })
    {
        SCOPED_TRACE(molFile);
        std::map<double, double> maxIntensity;
        for(double linewidth : { 24.0, 6.0 })
        {
            NmaOutput out;
            ASSERT_EQ(0, runNma(molFile, gmx::formatString("ir%g", linewidth),
                                { "-linewidth", gmx::formatString("%g", linewidth) }, &out));
            const auto  sim  = out.json.at("nma");
            auto        freq = jsonSeries(sim.at("Frequencies").at("Alexandria"));
            auto        inte = jsonSeries(sim.at("Intensities").at("Alexandria"));
            auto        spec = readSpectrum(out.spectrum);
            ASSERT_FALSE(spec.empty());
            // The spectrum covers all modes
            EXPECT_LE(spec.front().first, freq.front());
            EXPECT_GE(spec.back().first, freq.back());
            // The peak is close to a mode with a significant intensity
            const auto peak    = std::max_element(spec.begin(), spec.end(),
                                                  [](const auto &a, const auto &b) { return a.second < b.second; });
            double imax    = *std::max_element(inte.begin(), inte.end());
            bool   nearby  = false;
            for(size_t i = 0; i < freq.size(); i++)
            {
                if (inte[i] > 0.1*imax && std::abs(peak->first - freq[i]) <= linewidth)
                {
                    nearby = true;
                }
            }
            EXPECT_TRUE(nearby) << "Peak at " << peak->first;
            maxIntensity[linewidth] = peak->second;
        }
        // A narrower line gives a higher peak
        EXPECT_GT(maxIntensity[6.0], maxIntensity[24.0]);
    }
}

// Test: The minimized structure is written and differs from the input
TEST_F(NmaTest, ConfOut)
{
    const std::string molFile("water-3-oep.log.pdb");
    NmaOutput   out;
    ASSERT_EQ(0, runNma(molFile, "confout", {}, &out));
    auto xin  = readPdb(alexandriaFile("molecules/" + molFile));
    auto xout = readPdb(out.confout);
    ASSERT_EQ(xin.size(), xout.size());
    double maxMove = 0;
    for(size_t i = 0; i < xin.size(); i++)
    {
        for(int m = 0; m < 3; m++)
        {
            maxMove = std::max(maxMove, std::abs(xin[i].x[m] - xout[i].x[m]));
        }
    }
    EXPECT_GT(maxMove, 1e-3);
}

// Test: The normal mode analysis can be run without minimization
// The results of the tool with options other than the defaults, as
// reference data, such that a change in how the options reach the work shows

TEST_F(NmaTest, ResultsPolarizable)
{
    ffFile_ = "ACS-pg1.xml";
    testNma({ "acetone.sdf", 24, false, 2 });
}

TEST_F(NmaTest, ResultsChargesOfTypes)
{
    testNma({ "acetone.sdf", 24, false, 2 }, { "-qalg", "None" });
}

TEST_F(NmaTest, ResultsSpectrum)
{
    // A diatomic molecule: the normalized spectrum depends only on the
    // frequency and the line width
    NmaOutput out;
    ASSERT_EQ(0, runNma("hydrogen-chloride.sdf", "spectrum", { "-linewidth", "6" }, &out));
    gmx::test::TestReferenceChecker checker(this->rootChecker());
    checker.setDefaultTolerance(buildTolerance(1e-7, 1e-9, 5e-3));
    checkTextFile(&checker, out.spectrum, { "#" }, "spectrum");
}

TEST_F(NmaTest, ResultsNoMinimize)
{
    // The structure of a quantum chemistry program, which is not a minimum
    // of the force field, with stiff modes only
    NmaOutput out;
    ASSERT_EQ(0, runNma("water-3-oep.log.pdb", "resultsnomin", { "-nominimize" }, &out));
    ASSERT_FALSE(out.json.empty());
    const auto &js = out.json.at("nma");
    gmx::test::TestReferenceChecker checker(this->rootChecker());
    checker.setDefaultTolerance(buildTolerance(0.05, 1e-3, 1e-5));
    checkJson(&checker, js.at("Frequencies"), "Frequencies");
    checker.setDefaultTolerance(buildTolerance(1e-7, 1e-10, 2e-3));
    checkJson(&checker, js.at("Intensities"), "Intensities");
    // The structure is that of the file
    checker.setDefaultTolerance(buildTolerance(1e-6, 1e-8, 1e-6));
    checkJson(&checker, js.at("coordinates"), "coordinates");
}

// The normal modes without a command line, as a program that uses ACT computes them

TEST_F(NmaTest, WithoutCommandLineSameAsTheProgram)
{
    // The defaults, with the spectrum, and without minimization
    const std::vector<std::pair<std::string, std::vector<std::string>>> cases = {
        { "acetone.sdf", { "-linewidth", "6" } },
        { "water-3-oep.log.pdb", { "-nominimize" } }
    };
    int n = 0;
    for (const auto &c : cases)
    {
        const auto label = "direct" + std::to_string(n++);
        NmaOutput  tool;
        const int  status = runNma(c.first, label + "-tool", c.second, &tool);

        NmaOptions options;
        options.forceFieldFile = alexandriaFile("forcefields/" + ffFile_);
        options.compounds.setFileName(alexandriaFile("molecules/" + c.first));
        options.jsonFile     = fileManager().getTemporaryFilePath(label + "-direct.json");
        options.spectrumFile = fileManager().getTemporaryFilePath(label + "-direct-ir.xvg");
        options.confout      = fileManager().getTemporaryFilePath(label + "-direct.pdb");
        if (c.second[0] == "-linewidth")
        {
            options.lineWidth = 6;
        }
        else
        {
            options.simulation.setMinimize(false);
        }
        MsgHandler msghandler;
        msghandler.setPrintLevel(ACTStatus::Fatal);
        // Without an output environment for the spectrum
        EXPECT_EQ(status, alexandria::runNma(&msghandler, options)) << label;
        const auto direct = readJsonOutput(options.jsonFile);
        ASSERT_TRUE(tool.json.is_object() && direct.is_object()) << label;
        for (const auto &key : { "status", "converged", "rmsd", "Energies", "Frequencies", "Intensities",
                                 "modes", "Thermochemistry", "molecule", "coordinates" })
        {
            // As text: gtest cannot print a JSON value
            EXPECT_EQ(tool.json["nma"].value(key, nlohmann::json()).dump(),
                      direct["nma"].value(key, nlohmann::json()).dump()) << label << " " << key;
        }
        EXPECT_EQ(textWithoutComments(tool.spectrum), textWithoutComments(options.spectrumFile)) << label;
    }
}

TEST_F(NmaTest, SettingsAreCheckedWithoutFiles)
{
    // For a molecule in memory, as in Python: no files are needed, and
    // wrong settings are refused with the message of the program
    EXPECT_NO_THROW(NmaOptions().checkSettings());
    EXPECT_THROW(NmaOptions().check(), gmx::InvalidInputError);
    {
        NmaOptions o;
        o.lineWidth = 0;
        try
        {
            o.checkSettings();
            ADD_FAILURE() << "Accepted a wrong -linewidth";
        }
        catch (const gmx::InvalidInputError &ex)
        {
            EXPECT_NE(std::string::npos, std::string(ex.what()).find("-linewidth")) << ex.what();
        }
    }
    {
        NmaOptions o;
        o.shellTolerance = -1;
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
        NmaOptions o;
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
}

TEST_F(NmaTest, WithoutCommandLineWrongOptions)
{
    const auto valid = [this]()
    {
        NmaOptions options;
        options.forceFieldFile = alexandriaFile("forcefields/" + ffFile_);
        options.compounds.setFileName(alexandriaFile("molecules/acetone.sdf"));
        return options;
    };
    std::vector<std::pair<NmaOptions, std::string>> wrong;
    {
        auto o = valid();
        o.forceFieldFile.clear();
        wrong.emplace_back(o, "-ff");
    }
    {
        NmaOptions o;
        o.forceFieldFile = alexandriaFile("forcefields/" + ffFile_);
        wrong.emplace_back(o, "-f");
    }
    {
        auto o = valid();
        o.lineWidth = 0;
        wrong.emplace_back(o, "-linewidth");
    }
    {
        auto o = valid();
        o.shellTolerance = -1;
        wrong.emplace_back(o, "-shelltoler");
    }
    {
        auto o = valid();
        o.simulation.setForceTolerance(0);
        wrong.emplace_back(o, "-toler");
    }
    for (const auto &w : wrong)
    {
        MsgHandler msghandler;
        msghandler.setPrintLevel(ACTStatus::Fatal);
        try
        {
            alexandria::runNma(&msghandler, w.first);
            ADD_FAILURE() << "Accepted options with a wrong " << w.second;
        }
        catch (const gmx::InvalidInputError &ex)
        {
            EXPECT_NE(std::string::npos, std::string(ex.what()).find(w.second)) << ex.what();
        }
    }
    // The program says the same and stops
    NmaOutput out;
    EXPECT_EQ(1, runNma("acetone.sdf", "wronglinewidth", { "-linewidth", "-3" }, &out));
    EXPECT_TRUE(out.json.empty());
}

TEST_F(NmaTest, NoMinimize)
{
    NmaOutput out;
    EXPECT_EQ(0, runNma("water-3-oep.log.pdb", "nomin", { "-nominimize" }, &out));
    ASSERT_FALSE(out.json.empty());
    const auto freq = jsonSeries(out.json.at("nma").at("Frequencies").at("Alexandria"));
    EXPECT_EQ(3u, freq.size());
}

// Test: With -nconf the normal modes and the thermochemistry are those of
// the lowest minimum among the conformations of the compound
TEST_F(NmaTest, LowestMinimumAmongConformations)
{
    // 1-butanol has a minimum that is 0.76 kJ/mol below the one next to its
    // structure, see MinimizeTest.LowestMinimumAmongConformations
    NmaOutput plain;
    ASSERT_EQ(0, runNma("1-butanol.pdb", "conf-none", {}, &plain));
    ASSERT_FALSE(plain.json.empty());
    EXPECT_FALSE(plain.json.at("nma").contains("conformations"));
    NmaOutput low;
    ASSERT_EQ(0, runNma("1-butanol.pdb", "conf", { "-nconf", "-1", "-seed", "1993" }, &low));
    ASSERT_FALSE(low.json.empty());
    const auto &js = low.json.at("nma");
    ASSERT_TRUE(js.contains("conformations")) << js.dump();
    const auto &conf = js.at("conformations");
    EXPECT_EQ(3, conf.at("bonds").get<int>());
    EXPECT_EQ(45, conf.at("number").get<int>());
    EXPECT_TRUE(conf.at("lower").get<bool>());
    EXPECT_NEAR(0.763, jsonValue(conf.at("Energy gain")), 0.01);
    const double first  = jsonValue(plain.json.at("nma").at("Energies").at("EPOT"));
    const double lowest = jsonValue(js.at("Energies").at("EPOT"));
    EXPECT_NEAR(first, jsonValue(conf.at("Energy first minimum")), 0.002);
    EXPECT_NEAR(lowest, jsonValue(conf.at("Energy lowest minimum")), 0.002);
    EXPECT_NEAR(-0.763, lowest - first, 0.01);
    // A minimum: all vibrations have a frequency, and not those of the other minimum
    const auto freqFirst  = jsonSeries(plain.json.at("nma").at("Frequencies").at("Alexandria"));
    const auto freqLowest = jsonSeries(js.at("Frequencies").at("Alexandria"));
    ASSERT_EQ(39U, freqLowest.size());
    ASSERT_EQ(freqFirst.size(), freqLowest.size());
    double largest = 0;
    for(size_t i = 0; i < freqLowest.size(); i++)
    {
        EXPECT_GT(freqLowest[i], 0) << i;
        largest = std::max(largest, std::abs(freqLowest[i] - freqFirst[i]));
    }
    EXPECT_GT(largest, 1.0);
    // The coordinates are those of the lowest minimum
    EXPECT_EQ(js.at("molecule").at("particles").size(), js.at("coordinates").at("minimized").size());
    // Without a minimization there is no search, and a wrong number is refused
    NmaOutput nomin;
    EXPECT_EQ(0, runNma("water-3-oep.log.pdb", "conf-nomin", { "-nominimize", "-nconf", "-1" }, &nomin));
    ASSERT_FALSE(nomin.json.empty());
    EXPECT_FALSE(nomin.json.at("nma").contains("conformations"));
    NmaOutput wrong;
    EXPECT_EQ(1, runNma("water-3-oep.log.pdb", "conf-wrong", { "-nconf", "-2" }, &wrong));
}

//! The normal modes in the JSON output of nma with what is needed to check them
struct JsonModes
{
    //! Mass of each particle
    std::vector<double>                             mass;
    //! Whether each particle is an atom
    std::vector<bool>                               isAtom;
    //! Displacement of each particle in each mode
    std::vector<std::vector<std::array<double, 3>>> disp;
    //! Reduced mass of each mode
    std::vector<double>                             reducedMass;
    //! Frequency of each mode
    std::vector<double>                             frequency;
};

/*! \brief Extract the normal modes from the output of nma
 * \param[in]  nmaJson The content below the key nma
 * \param[out] modes   The modes
 */
void readModes(const nlohmann::json &nmaJson, JsonModes *modes)
{
    ASSERT_TRUE(nmaJson.contains("molecule"));
    ASSERT_TRUE(nmaJson.contains("modes"));
    for (const auto &p : nmaJson["molecule"]["particles"])
    {
        modes->mass.push_back(p["mass"].get<double>());
        modes->isAtom.push_back(p["particletype"].get<std::string>() == "Atom");
    }
    ASSERT_TRUE(nmaJson["modes"].is_array());
    for (const auto &m : nmaJson["modes"])
    {
        ASSERT_TRUE(m["frequency"]["value"].is_number());
        ASSERT_TRUE(m["intensity"]["value"].is_number());
        ASSERT_TRUE(m["reduced_mass"]["value"].is_number());
        EXPECT_EQ("g/mol", m["reduced_mass"]["unit"].get<std::string>());
        modes->frequency.push_back(m["frequency"]["value"].get<double>());
        modes->reducedMass.push_back(m["reduced_mass"]["value"].get<double>());
        ASSERT_TRUE(m["displacements"].is_array());
        ASSERT_EQ(modes->mass.size(), m["displacements"].size());
        std::vector<std::array<double, 3>> disp;
        for (const auto &d : m["displacements"])
        {
            ASSERT_EQ(3U, d.size());
            disp.push_back({ d[0].get<double>(), d[1].get<double>(), d[2].get<double>() });
        }
        modes->disp.push_back(disp);
    }
}

// Test: The JSON file has the root key nma, not simulate as it used to
TEST_F(NmaTest, JsonRootKey)
{
    NmaOutput out;
    ASSERT_EQ(0, runNma("water-3-oep.log.pdb", "rootkey", {}, &out));
    ASSERT_FALSE(out.json.empty());
    EXPECT_TRUE(out.json.contains("nma"));
    EXPECT_FALSE(out.json.contains("simulate"));
    EXPECT_EQ("OK", out.json["nma"].value("status", ""));
    EXPECT_TRUE(out.json["nma"]["converged"].get<bool>());
    EXPECT_TRUE(out.json["nma"]["rmsd"]["value"].is_number());
}

// Test: A minimum that ACT wrote to a PDB file, of which the CONECT records
// have no bond orders, is read as the same molecule, minimized again and
// analysed, with shells. Before, the carbonyl oxygen of acetone was read
// as a hydroxyl, and nma failed with "Minimization failed".
TEST_F(NmaTest, StructureWrittenByAct)
{
    NmaOutput out;
    ASSERT_EQ(0, runNmaFF("acetone-act.pdb", "ACS-pg1.xml", "written", &out));
    ASSERT_FALSE(out.json.empty());
    const auto &js = out.json.at("nma");
    EXPECT_EQ("OK", js.value("status", ""));
    EXPECT_TRUE(js["converged"].get<bool>());
    std::vector<std::string> types;
    for (const auto &particle : js.at("molecule").at("particles"))
    {
        types.push_back(particle.value("type", ""));
    }
    EXPECT_EQ(1, std::count(types.begin(), types.end(), "o2")) << nlohmann::json(types).dump();
    EXPECT_EQ(0, std::count(types.begin(), types.end(), "o3")) << nlohmann::json(types).dump();
    // Acetone has 10 atoms, 3N - 6 = 24 vibrations
    EXPECT_EQ(24u, js.at("modes").size());
}

// Test: L-BFGS minimizes naphthalene from SMILES with a polarizable force
// field. In single precision the line search failed, as the energy that it
// saw at a point depended on the order of the evaluations before.
TEST_F(NmaTest, MinimizeNaphthaleneWithShells)
{
    NmaOutput out;
    ffFile_ = "ACS-pg1.xml";
    ASSERT_EQ(0, runNma("", "naphthalene", { "-smiles", "c1ccc2ccccc2c1" }, &out));
    ASSERT_FALSE(out.json.empty());
    const auto &js = out.json.at("nma");
    EXPECT_EQ("OK", js.value("status", ""));
    EXPECT_TRUE(js["converged"].get<bool>());
    // Naphthalene has 18 atoms, 3N - 6 = 48 vibrations
    EXPECT_EQ(48u, js.at("modes").size());
}

// Test: A chlorine atom gets its virtual site with ACS-pg-vs2, which lacked
// the particle type of it
TEST_F(NmaTest, ChlorineVirtualSite)
{
    NmaOutput out;
    ASSERT_EQ(0, runNmaFF("chloroform.sdf", "ACS-pg-vs2.xml", "chloroform", &out));
    ASSERT_FALSE(out.json.empty());
    const auto &js = out.json.at("nma");
    EXPECT_EQ("OK", js.value("status", ""));
    std::vector<std::string> types;
    for (const auto &particle : js.at("molecule").at("particles"))
    {
        types.push_back(particle.value("type", ""));
    }
    EXPECT_EQ(3, std::count(types.begin(), types.end(), "v2cl1")) << nlohmann::json(types).dump();
    // Chloroform has 5 atoms, 3N - 6 = 9 vibrations
    EXPECT_EQ(9u, js.at("modes").size());
}

// Test: The motion of the atoms in each normal mode is in the JSON file
TEST_F(NmaTest, ModesInJson)
{
    NmaOutput out;
    ASSERT_EQ(0, runNma("acetone.sdf", "modes", {}, &out));
    ASSERT_FALSE(out.json.empty());
    const auto &js = out.json.at("nma");
    JsonModes   modes;
    readModes(js, &modes);
    if (HasFatalFailure())
    {
        return;
    }
    // Acetone has 10 atoms and is not linear
    const size_t natom = 10;
    ASSERT_EQ(natom, modes.mass.size());
    ASSERT_EQ(3*natom-6, modes.disp.size());
    // The modes are in the order of the frequencies elsewhere in the file
    const auto freq = jsonSeries(js.at("Frequencies").at("Alexandria"));
    ASSERT_EQ(freq.size(), modes.frequency.size());
    for (size_t k = 0; k < freq.size(); k++)
    {
        EXPECT_DOUBLE_EQ(freq[k], modes.frequency[k]) << "mode " << k;
    }
    // The coordinates the displacements belong to
    ASSERT_TRUE(js.contains("coordinates"));
    EXPECT_EQ("nm", js["coordinates"].value("unit", ""));
    ASSERT_EQ(natom, js["coordinates"]["minimized"].size());

    const double toler = 2e-4;
    for (size_t k = 0; k < modes.disp.size(); k++)
    {
        // The displacements have length one
        double                norm = 0;
        // A vibration does not move the center of mass
        std::array<double, 3> momentum = { 0, 0, 0 };
        // The sum of the squares of the mass weighted displacements
        double                massWeighted = 0;
        for (size_t i = 0; i < natom; i++)
        {
            for (int m = 0; m < 3; m++)
            {
                norm        += modes.disp[k][i][m]*modes.disp[k][i][m];
                momentum[m] += modes.mass[i]*modes.disp[k][i][m];
            }
        }
        EXPECT_NEAR(1.0, norm, toler) << "mode " << k;
        for (int m = 0; m < 3; m++)
        {
            EXPECT_NEAR(0.0, momentum[m], 20*toler) << "mode " << k;
        }
        // Mass weighted modes are orthogonal
        for (size_t l = 0; l < k; l++)
        {
            double overlap = 0;
            for (size_t i = 0; i < natom; i++)
            {
                for (int m = 0; m < 3; m++)
                {
                    overlap += modes.mass[i]*modes.disp[k][i][m]*modes.disp[l][i][m];
                }
            }
            EXPECT_NEAR(0.0, overlap/std::sqrt(modes.reducedMass[k]*modes.reducedMass[l]), 50*toler)
            << "modes " << l << " and " << k;
        }
        // mu = 1/sum_i (l_i^2/m_i) with l the normalized mass weighted
        // vector, and d_i = sqrt(mu) l_i/sqrt(m_i), so sum_i m_i d_i^2 = mu
        for (size_t i = 0; i < natom; i++)
        {
            for (int m = 0; m < 3; m++)
            {
                massWeighted += modes.mass[i]*modes.disp[k][i][m]*modes.disp[k][i][m];
            }
        }
        EXPECT_NEAR(modes.reducedMass[k], massWeighted, 50*toler*modes.reducedMass[k]) << "mode " << k;
        EXPECT_GT(modes.reducedMass[k], 1.0);
        EXPECT_LT(modes.reducedMass[k], 16.0);
    }
}

// Test: The reduced mass of the single mode of a diatomic molecule
TEST_F(NmaTest, ReducedMassDiatomic)
{
    NmaOutput out;
    ASSERT_EQ(0, runNma("hydrogen-chloride.sdf", "redmass", {}, &out));
    ASSERT_FALSE(out.json.empty());
    JsonModes modes;
    readModes(out.json.at("nma"), &modes);
    if (HasFatalFailure())
    {
        return;
    }
    ASSERT_EQ(2U, modes.mass.size());
    ASSERT_EQ(1U, modes.disp.size());
    const double m1 = modes.mass[0];
    const double m2 = modes.mass[1];
    // The convention of quantum chemistry programs, for which the
    // displacements are normalized: (m1+m2) m1 m2/(m1^2+m2^2). Note that
    // this is not m1 m2/(m1+m2).
    EXPECT_NEAR((m1+m2)*m1*m2/(m1*m1+m2*m2), modes.reducedMass[0], 1e-4);
    // The atoms move along the bond in opposite directions, the light
    // atom the most: m1 d1 = -m2 d2
    for (int m = 0; m < 3; m++)
    {
        EXPECT_NEAR(0.0, m1*modes.disp[0][0][m] + m2*modes.disp[0][1][m], 1e-3);
    }
}

// Test: Shells move with their atoms in the normal modes
TEST_F(NmaTest, ModesOfPolarizableModel)
{
    NmaOutput out;
    ASSERT_EQ(0, runNmaFF("acetone.sdf", "ACS-pg1.xml", "polmodes", &out));
    ASSERT_FALSE(out.json.empty());
    const auto &js = out.json.at("nma");
    JsonModes   modes;
    readModes(js, &modes);
    if (HasFatalFailure())
    {
        return;
    }
    ASSERT_EQ(20U, modes.mass.size());
    ASSERT_EQ(24U, modes.disp.size());
    const auto &particles = js["molecule"]["particles"];
    for (size_t k = 0; k < modes.disp.size(); k++)
    {
        double norm = 0;
        for (size_t i = 0; i < particles.size(); i++)
        {
            if (modes.isAtom[i])
            {
                for (int m = 0; m < 3; m++)
                {
                    norm += modes.disp[k][i][m]*modes.disp[k][i][m];
                }
            }
            else
            {
                const int parent = particles[i]["parents"][0].get<int>();
                for (int m = 0; m < 3; m++)
                {
                    EXPECT_DOUBLE_EQ(modes.disp[k][parent][m], modes.disp[k][i][m]);
                }
            }
        }
        // The length is that of the displacements of the atoms
        EXPECT_NEAR(1.0, norm, 2e-4) << "mode " << k;
    }
}

// Test: A molecule file that does not exist
TEST_F(NmaTest, MissingMolecule)
{
    NmaOutput out;
    EXPECT_EQ(1, runNma("does-not-exist.sdf", "missing", {}, &out));
    EXPECT_TRUE(out.json.empty());
}

// Test fixture for the ThermoChemistry class
class ThermoChemistryTest : public gmx::test::CommandLineTestBase
{
protected:
    MsgHandler        msghandler_;
    ACTMol            water_;
    AtomizationEnergy atomenergy_;

    void SetUp() override
    {
        auto pd = getForceField("ACS-g2");
        std::vector<MolProp> mps;
        MolPropRead(&msghandler_, fileManager().getInputFilePath("molprop/molprop.xml").c_str(), &mps);
        for(auto &mp : mps)
        {
            if (mp.getMolname() == "water")
            {
                water_.Merge(&mp);
            }
        }
        water_.GenerateTopology(&msghandler_, pd, missingParameters::Ignore);
        ASSERT_TRUE(msghandler_.ok());
        atomenergy_.read(&msghandler_);
    }

    //! \return the thermochemistry for frequencies in cm^-1
    ThermoChemistry thermo(const std::vector<double> &freqCm,
                           double                     T,
                           double                     P     = 1,
                           double                     scale = 1)
    {
        std::vector<double> freq;
        for(auto f : freqCm)
        {
            freq.push_back(convertToGromacs(f, "cm^-1"));
        }
        return ThermoChemistry(&msghandler_, &water_, water_.xOriginal(), atomenergy_,
                               freq, 0.0, T, P, scale);
    }
};

// Test: The zero point energy scales with the frequency scale factor
TEST_F(ThermoChemistryTest, ScaleFactor)
{
    const std::vector<double> freq = { 1600, 3700, 3800 };
    const auto tc1 = thermo(freq, cRoomT);
    const auto tc2 = thermo(freq, cRoomT, 1, 0.95);
    EXPECT_NEAR(0.5*cWaveKJ*(1600+3700+3800), tc1.ZPE(), 1e-3);
    EXPECT_NEAR(0.95*tc1.ZPE(), tc2.ZPE(), 1e-6*tc1.ZPE());
    // Scaled frequencies give the vibrational properties of the scaled frequencies
    const auto tc3 = thermo({ 0.95*1600, 0.95*3700, 0.95*3800 }, cRoomT);
    EXPECT_NEAR(tc3.S0(TCComponent::Vibration), tc2.S0(TCComponent::Vibration), 1e-6);
    EXPECT_NEAR(tc3.cv(TCComponent::Vibration), tc2.cv(TCComponent::Vibration), 1e-6);
}

// Test: Modes with zero or imaginary (negative) frequencies do not contribute
TEST_F(ThermoChemistryTest, NonPositiveFrequencies)
{
    const auto tc1 = thermo({ 1600, 3700, 3800 }, cRoomT);
    const auto tc2 = thermo({ -200, 0, 1600, 3700, 3800 }, cRoomT);
    for(const auto tcc : { TCComponent::Vibration, TCComponent::Total })
    {
        EXPECT_DOUBLE_EQ(tc1.S0(tcc), tc2.S0(tcc));
        EXPECT_DOUBLE_EQ(tc1.cv(tcc), tc2.cv(tcc));
        EXPECT_DOUBLE_EQ(tc1.Einternal(tcc), tc2.Einternal(tcc));
    }
}

// Test: Imaginary (negative) frequencies do not contribute to the zero point energy
TEST_F(ThermoChemistryTest, ZeroPointEnergyNonPositiveFrequencies)
{
    const auto tc1 = thermo({ 1600, 3700, 3800 }, cRoomT);
    const auto tc2 = thermo({ -200, 0, 1600, 3700, 3800 }, cRoomT);
    EXPECT_DOUBLE_EQ(tc1.ZPE(), tc2.ZPE());
}

// Test: At high temperature each mode contributes R to the heat capacity
TEST_F(ThermoChemistryTest, ClassicalLimit)
{
    const auto tc = thermo({ 100, 200, 300 }, 1e5);
    EXPECT_NEAR(3*cR, tc.cv(TCComponent::Vibration), 1e-3*cR);
}

// Test: The translational entropy decreases with R ln(P)
TEST_F(ThermoChemistryTest, Pressure)
{
    const std::vector<double> freq = { 1600, 3700, 3800 };
    const auto tc1  = thermo(freq, cRoomT, 1);
    const auto tc10 = thermo(freq, cRoomT, 10);
    EXPECT_NEAR(tc1.S0(TCComponent::Translation) - cR*std::log(10.0),
                tc10.S0(TCComponent::Translation), 1e-6);
    // Other components do not depend on pressure
    EXPECT_DOUBLE_EQ(tc1.S0(TCComponent::Rotation), tc10.S0(TCComponent::Rotation));
    EXPECT_DOUBLE_EQ(tc1.S0(TCComponent::Vibration), tc10.S0(TCComponent::Vibration));
}

// Test: At zero temperature the internal energy is the zero point energy
// and there is no entropy or heat capacity
TEST_F(ThermoChemistryTest, ZeroTemperature)
{
    const auto tc = thermo({ 1600, 3700, 3800 }, 0);
    EXPECT_GT(tc.ZPE(), 50);
    EXPECT_EQ(0, tc.Einternal(TCComponent::Translation));
    EXPECT_EQ(0, tc.Einternal(TCComponent::Rotation));
    EXPECT_DOUBLE_EQ(tc.ZPE(), tc.Einternal(TCComponent::Vibration));
    EXPECT_DOUBLE_EQ(tc.ZPE(), tc.Einternal(TCComponent::Total));
    for(const auto &tcc : tccmap())
    {
        EXPECT_EQ(0, tc.S0(tcc.first)) << tcc.second;
        EXPECT_EQ(0, tc.cv(tcc.first)) << tcc.second;
    }
}

// Test: The zero point energy is part of the internal energy at low
// temperature as well, where the vibrations are not excited
TEST_F(ThermoChemistryTest, LowTemperature)
{
    // The lowest vibrational temperature is 2300 K
    for(double T : { 1.0, 10.0, 30.0 })
    {
        const auto tc = thermo({ 1600, 3700, 3800 }, T);
        EXPECT_NEAR(tc.ZPE(), tc.Einternal(TCComponent::Vibration), 1e-9) << "T = " << T;
        EXPECT_NEAR(tc.ZPE() + 3*cR*T/1000, tc.Einternal(TCComponent::Total), 1e-9) << "T = " << T;
        EXPECT_NEAR(0, tc.cv(TCComponent::Vibration), 1e-9) << "T = " << T;
        EXPECT_NEAR(0, tc.S0(TCComponent::Vibration), 1e-9) << "T = " << T;
    }
}

// Test: The enthalpy of formation at zero K is that of the atoms minus the
// atomization energy, here with a potential energy of zero
TEST_F(ThermoChemistryTest, EnthalpyOfFormationZeroK)
{
    const auto tc = thermo({ 1600, 3700, 3800 }, 0);
    EXPECT_NEAR(2*atomDHform0.at("H") + atomDHform0.at("O") + tc.ZPE(), tc.DHform(), 1e-6);
}

// Test: The change of the enthalpy of formation with temperature
TEST_F(ThermoChemistryTest, EnthalpyOfFormationRoomTemperature)
{
    // Fundamental frequencies of water
    const std::vector<double> freq = { 1595, 3657, 3756 };
    const auto tc0  = thermo(freq, 0);
    const auto tcRT = thermo(freq, cRoomT);
    double     RT   = cR*cRoomT/1000;
    // The compound gains the thermal energy and kT, the elements what is
    // in the tables. The zero point energy counts once.
    double thermal  = tcRT.Einternal(TCComponent::Total) - tcRT.ZPE() + RT;
    EXPECT_NEAR(4*RT, thermal, 0.01);
    EXPECT_NEAR(thermal - 2*elementH298.at("H") - elementH298.at("O"),
                tcRT.DHform() - tc0.DHform(), 1e-6);
    // Experiment (JANAF): -241.826 kJ/mol at 298.15 K, -238.921 kJ/mol at 0 K
    EXPECT_NEAR(-241.826 + 238.921, tcRT.DHform() - tc0.DHform(), 0.05);
}

// Test: An atom has neither rotations nor vibrations, also if it has a
// shell, and the enthalpy of formation of a noble gas is zero
TEST_F(ThermoChemistryTest, Atom)
{
    for(const auto *ff : { "ACM-g2", "ACM-pg2" })
    {
        auto                 pd = getForceField(ff);
        std::vector<MolProp> mps;
        double               qtot = 0;
        importFile(&msghandler_, pd, fileManager().getInputFilePath("molecules/helium-4.sdf"),
                   &mps, "minimum", JobType::OPT, false, &qtot, false);
        ASSERT_TRUE(msghandler_.ok()) << ff;
        ASSERT_EQ(1u, mps.size()) << ff;
        ACTMol helium;
        helium.Merge(&mps[0]);
        helium.GenerateTopology(&msghandler_, pd, missingParameters::Ignore);
        ASSERT_TRUE(msghandler_.ok()) << ff;
        const ThermoChemistry tc(&msghandler_, &helium, helium.xOriginal(), atomenergy_,
                                 {}, 0.0, cRoomT, 1, 1);
        EXPECT_EQ(1, tc.symmetryNumber()) << ff;
        for(const auto tcc : { TCComponent::Rotation, TCComponent::Vibration })
        {
            EXPECT_EQ(0, tc.Einternal(tcc)) << ff;
            EXPECT_EQ(0, tc.cv(tcc)) << ff;
            EXPECT_EQ(0, tc.S0(tcc)) << ff;
        }
        EXPECT_NEAR(1.5*cR, tc.cv(TCComponent::Total), 1e-6) << ff;
        EXPECT_NEAR(1.5*cR*cRoomT/1000, tc.Einternal(TCComponent::Total), 1e-6) << ff;
        EXPECT_NEAR(sackurTetrode(4.002602, cRoomT), tc.S0(TCComponent::Total), 1e-3) << ff;
        // Experiment (JANAF) at 298.15 K and 1 bar
        EXPECT_NEAR(126.15, tc.S0(TCComponent::Total), 0.01) << ff;
        // The gas gains 2.5 RT, which is what the table has for the element
        EXPECT_NEAR(0, tc.DHform(), 1e-3) << ff;
    }
}

// Test: Without frequencies there are no vibrational contributions
TEST_F(ThermoChemistryTest, NoFrequencies)
{
    const auto tc = thermo({}, cRoomT);
    EXPECT_EQ(0, tc.ZPE());
    EXPECT_EQ(0, tc.S0(TCComponent::Vibration));
    EXPECT_EQ(0, tc.cv(TCComponent::Vibration));
    EXPECT_EQ(0, tc.Einternal(TCComponent::Vibration));
}

} // namespace

} // namespace alexandria
