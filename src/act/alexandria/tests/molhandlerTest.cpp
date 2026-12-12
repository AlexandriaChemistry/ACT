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

#include "actpre.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <gtest/gtest.h>
#include <map>
#include <string>
#include <utility>
#include <vector>

#include "act/alexandria/confighandler.h"
#include "act/alexandria/molhandler.h"
#include "act/basics/act_particle.h"
#include "act/basics/atomization_energy.h"
#include "act/basics/interactiontype.h"
#include "act/basics/msg_handler.h"
#include "act/forcefield/forcefield.h"
#include "act/forcefield/forcefield_xml.h"
#include "act/forces/forcecomputer.h"
#include "act/import/import.h"
#include "act/molprop/experiment.h"
#include "act/molprop/molprop.h"
#include "act/molprop/molpropobservable.h"
#include "act/properties/thermochemistry.h"
#include "act/properties/velocityhandler.h"
#include "act/qgen/qgen_acm.h"
#include "act/testutils/forcefield_utils.h"
#include "act/topology/actmol.h"
#include "act/topology/actmol_low.h"
#include "act/utility/regression.h"
#include "act/utility/units.h"
#include "gromacs/math/functions.h"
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

//! \brief Add energies to a checker
static void add_energies(gmx::test::TestReferenceChecker         *checker,
                         const std::map<InteractionType, double> &energies,
                         const char                              *label)
{
    for(auto &imf : energies)
    {
        const std::string fname   = interactionTypeToString(imf.first);
        const std::string mylabel = gmx::formatString("%s %s", fname.c_str(), label);

        checker->checkReal(imf.second, mylabel.c_str());
    }
}

class MolHandlerTest : public gmx::test::CommandLineTestBase
{
protected:
    void test(const char *molname, const char *forcefield, bool nma, double ftoler=1e-15)
    {
        gmx::test::TestReferenceChecker checker_(this->rootChecker());
        const auto tolerance = gmx::test::relativeToleranceAsFloatingPoint(1.0, 5e-2);
        checker_.setDefaultTolerance(tolerance);
        const char                      *conf     = (char *)"minimum";
        std::string                      dataName;
        std::vector<alexandria::MolProp> molprops;
        
        // Get forcefield
        auto pd         = getForceField(forcefield);
        std::string moldir("molecules/");
        moldir += molname;
        dataName        = gmx::test::TestFileManager::getInputFilePath(moldir);
        double qtot     = 0;
        bool   userqtot = false;
        MsgHandler msghandler;
        msghandler.setPrintLevel(ACTStatus::Warning);
        importFile(&msghandler, pd, dataName, &molprops,
                   conf, JobType::OPT, userqtot, &qtot, true);
        EXPECT_TRUE(msghandler.ok());
        std::vector<ACTMol> mps;
        // Needed for GenerateCharges
        auto alg = pd->chargeGenerationAlgorithm();
        double shellTolerance = ftoler;
        int    shellMaxIter   = 100;
        double epsilonr = 1;
        if (!ffOption(*pd, InteractionType::ELECTROSTATICS, 
                      "epsilonr", &epsilonr))
        {
            epsilonr = 1;
        }
        auto forceComp = new ForceComputer(shellTolerance, shellMaxIter, epsilonr);
        const std::vector<double> qcustom;
        for(auto &molprop: molprops)
        {
            ACTMol mm;
            mm.Merge(&molprop);
            // Generate charges and topology
            mm.GenerateTopology(&msghandler, pd,
                                missingParameters::Ignore);
            EXPECT_TRUE(msghandler.ok());
            if (!msghandler.ok())
            {
                return;
            }
            std::vector<gmx::RVec> forces(mm.atomsConst().size());
            std::vector<gmx::RVec> coords = mm.xOriginal();
            mm.generateCharges(&msghandler, pd, forceComp, alg, &coords, &forces);
            if (msghandler.ok())
            {
                mps.push_back(std::move(mm));
            }
        }
        
        for(auto &mp : mps)
        {
            std::vector<gmx::RVec> forces(mp.atomsConst().size());
            std::vector<gmx::RVec> coords = mp.xOriginal();
            std::map<InteractionType, double> eBefore;
            forceComp->compute(&msghandler, pd, mp.topology(), &coords, &forces, &eBefore);
            add_energies(&checker_, eBefore, "before");
            
            const MolHandler mh;
            
            std::vector<gmx::RVec> xmin = coords;
            double rmsd = mh.coordinateRmsd(mp.atomsConst(), coords, &xmin);
            checker_.checkReal(rmsd, "Coordinate RMSD before minimizing");
            // Reset coordinates, this should not be necessary though.
            xmin = coords;
            // Infinite number of shell iterations, i.e. until convergence.
            std::map<InteractionType, double> eAfter;
            SimulationConfigHandler simConfig;
            simConfig.setForceTolerance(ftoler);
            // Change nullptr to stdout for debugging.
            auto eMin = mh.minimizeCoordinates(&msghandler, pd, mp.topology(),
                                               forceComp,
                                               simConfig, &xmin, &eAfter, {});
            EXPECT_TRUE(eMinimizeStatus::OK == eMin);
            if (eMinimizeStatus::OK != eMin)
            {
                continue;
            }
            // Let's see which algorithm we ended up using.
            checker_.checkString(eMinimizeAlgorithmToString(simConfig.minAlg()), "algorithm");
            rmsd = mh.coordinateRmsd(mp.atomsConst(), coords, &xmin);
            checker_.checkReal(rmsd, "Coordinate RMSD after minimizing");
            add_energies(&checker_, eAfter, "after");
            
            // Verify that the energy has gone down, not up.
            EXPECT_TRUE(eAfter[InteractionType::EPOT] <= eBefore[InteractionType::EPOT]);
            
            if (nma && eMinimizeStatus::OK == eMin)
            {
                // First, test calculation of the Hessian
                std::vector<double> forceZero;
                std::map<InteractionType, double> energyZero;
                std::vector<int> atomIndex;
                auto &atoms = mp.atomsConst();
                for(size_t atom = 0; atom < atoms.size(); atom++)
                {
                    if (atoms[atom].pType() == ActParticle::Atom)
                    {
                        atomIndex.push_back(atom);
                    }
                }
                const int     matrixSide = DIM*atomIndex.size();
                {
                    MatrixWrapper hessian(matrixSide, matrixSide);
                    mh.computeHessian(pd, mp.topology(), forceComp, &xmin, atomIndex,
                                      &hessian, &forceZero, &energyZero);
                    double msf2 = 0;
                    for(const auto f : forceZero)
                    {
                        msf2 += f*f;
                    }
                    checker_.checkReal(std::sqrt(msf2/forceZero.size()), "RMS force");
                    // In single precision the forces at the minimum are the
                    // rounding errors of the forces, after relaxing the
                    // shells to within them, of about 0.1 kJ/mol/nm
                    double feq = gmx::test::precisionTolerance(5e-2, 0.2);
                    checker_.setDefaultTolerance(gmx::test::FloatingPointTolerance(feq, feq, 5e-2, 5e-2,
                                                                                    UINT64_MAX, UINT64_MAX, false));
                    checker_.checkSequence(forceZero.begin(), forceZero.end(), "Equilibrium force");
                    checker_.setDefaultTolerance(tolerance);
                    // The Hessian of a free molecule does not determine the
                    // displacements along its translations and rotations,
                    // six in number or five for a linear molecule. The
                    // solver reports how many unknowns are not determined:
                    // not more than six, and fewer if the rounding errors
                    // of the numerical second derivatives hide them.
                    std::vector<double> deltaX(DIM*atomIndex.size(), 0.0);
                    int result = hessian.solve(forceZero, &deltaX);
                    EXPECT_GE(result, 0);
                    EXPECT_LE(result, 6);
                    for (double dx : deltaX)
                    {
                        EXPECT_TRUE(std::isfinite(dx));
                    }
                    // checker_.checkSequence(deltaX.begin(), deltaX.end(), "DeltaX");
                    
                }
                std::vector<double> freq, freq_extern, inten, inten_extern;
                mh.nma(pd, &mp, forceComp, &xmin, &freq, &inten, nullptr);
                auto mpo = MolPropObservable::FREQUENCY;
                const char *unit = mpo_unit2(mpo);
                for(auto f = freq.begin(); f < freq.end(); ++f)
                {
                    freq_extern.push_back(convertFromGromacs(*f, unit));
                }
                auto mpoi = MolPropObservable::INTENSITY;
                const char *uniti = mpo_unit2(mpoi);
                for(auto f = inten.begin(); f < inten.end(); ++f)
                {
                    inten_extern.push_back(convertFromGromacs(*f, uniti));
                }
                checker_.checkSequence(freq_extern.begin(), freq_extern.end(), "Frequencies");
                {
                    /* In single precision the derivatives of the dipole
                     * have errors that are the same for all modes, such
                     * that the intensities of modes that hardly change the
                     * dipole have an error relative to the largest
                     * intensity, up to 0.04 km/mol for 36 km/mol.
                     */
                    double imax = 0;
                    for (auto in : inten_extern)
                    {
                        imax = std::max(imax, in);
                    }
                    const double absolute = std::max(5e-2, 1e-2*imax);
                    auto ichecker = checker_.checkSequenceCompound("Intensities", inten_extern.size());
                    if (!GMX_DOUBLE)
                    {
                        ichecker.setDefaultTolerance(gmx::test::FloatingPointTolerance(absolute, absolute, 5e-2, 5e-2,
                                                                                       UINT64_MAX, UINT64_MAX, false));
                    }
                    for (auto in : inten_extern)
                    {
                        ichecker.checkValue(in, nullptr);
                    }
                }
                
                double scale_factor = 1;
                AtomizationEnergy atomenergy;
                atomenergy.read();
                const ThermoChemistry tc(nullptr, &mp, coords, atomenergy, freq, eAfter[InteractionType::EPOT],
                                         298.15, 1, scale_factor);
                checker_.checkReal(tc.ZPE(),  "Zero point energy (kJ/mol)");
                checker_.checkReal(tc.DHform(), "Delta H form (kJ/mol)");
                for(const auto &tcc : tccmap())
                {
                    checker_.checkReal(tc.S0(tcc.first), gmx::formatString("Standard entropy - %11s  (J/mol K)",
                                                                           tcc.second.c_str()).c_str());
                }
                for(const auto &tcc : tccmap())
                {
                    checker_.checkReal(tc.cv(tcc.first), gmx::formatString("Heat capacity cV - %11s (J/mol K)", 
                                                                           tcc.second.c_str()).c_str());
                }
                for(const auto &tcc : tccmap())
                {
                    checker_.checkReal(tc.Einternal(tcc.first), gmx::formatString("Internal energy  - %11s (kJ/mol)",
                                                                                  tcc.second.c_str()).c_str());
                }
            }
        }
    }
};

/*! \brief A molecule with its topology and charges
 * \param[in]  pd       The force field
 * \param[in]  file     The structure in mols
 * \param[in]  fc       The force computer for the charges
 * \param[out] mol      The molecule
 * \param[out] x        Its coordinates
 */
static void prepareMolecule(ForceField *pd, const char *file, const ForceComputer &fc,
                            ACTMol *mol, std::vector<gmx::RVec> *x)
{
    MsgHandler msghandler;
    msghandler.setPrintLevel(ACTStatus::Warning);
    std::vector<alexandria::MolProp> molprops;
    double qtot = 0;
    importFile(&msghandler, pd, gmx::test::TestFileManager::getInputFilePath(std::string("molecules/") + file),
               &molprops, "minimum", JobType::OPT, false, &qtot, true);
    ASSERT_TRUE(msghandler.ok());
    ASSERT_EQ(1u, molprops.size());
    mol->Merge(&molprops[0]);
    mol->GenerateTopology(&msghandler, pd, missingParameters::Ignore);
    ASSERT_TRUE(msghandler.ok());
    *x = mol->xOriginal();
    std::vector<gmx::RVec> forces(x->size());
    mol->generateCharges(&msghandler, pd, &fc, pd->chargeGenerationAlgorithm(), x, &forces);
    ASSERT_TRUE(msghandler.ok());
}

// Test: All minimizers reach the same minimum of acetone with a tolerance on
// the mean square force that they can reach
TEST_F (MolHandlerTest, MinimizersAgree)
{
    auto pd = getForceField("ACS-g1");
    MsgHandler msghandler;
    msghandler.setPrintLevel(ACTStatus::Warning);
    const ForceComputer    forceComp(1e-10, 100, 1);
    ACTMol                 mol;
    std::vector<gmx::RVec> x0;
    prepareMolecule(pd, "acetone.sdf", forceComp, &mol, &x0);
    const MolHandler    mh;
    std::vector<double> epot;
    for (auto alg : { eMinimizeAlgorithm::LBFGS, eMinimizeAlgorithm::Newton, eMinimizeAlgorithm::Steep })
    {
        SCOPED_TRACE(eMinimizeAlgorithmToString(alg));
        SimulationConfigHandler simConfig;
        simConfig.setMinimizeAlgorithm(alg);
        simConfig.setForceTolerance(1e-6);
        simConfig.setMaxIter(20000);
        std::vector<gmx::RVec>            x = x0;
        std::map<InteractionType, double> energies;
        EXPECT_EQ(eMinimizeStatus::OK, mh.minimizeCoordinates(&msghandler, pd, mol.topology(), &forceComp,
                                                              simConfig, &x, &energies, {}));
        epot.push_back(energies[InteractionType::EPOT]);
        EXPECT_LT(epot.back(), epot.front() + 1e-3);
    }
    EXPECT_NEAR(epot[0], epot[1], 1e-3);
    EXPECT_NEAR(epot[1], epot[2], 1e-3);
}

/* Test: Newton and steepest descent converge for a water dimer with shells
 * to a tolerance on the mean square force that single precision allows.
 * This needs a step of the finite difference Hessian that is not too small
 * for the precision, and energy changes from the forces close to the minimum.
 */
TEST_F (MolHandlerTest, MinimizersConvergeWithShells)
{
    auto pd = getForceField("ACS-pg1");
    MsgHandler msghandler;
    msghandler.setPrintLevel(ACTStatus::Warning);
    // The shells converge within the precision of the forces
    const ForceComputer    forceComp(gmx::test::precisionTolerance(1e-10, 1e-6), 100, 1);
    ACTMol                 mol;
    std::vector<gmx::RVec> x0;
    prepareMolecule(pd, "water_dimer.pdb", forceComp, &mol, &x0);
    const MolHandler mh;
    for (auto alg : { eMinimizeAlgorithm::Newton, eMinimizeAlgorithm::Steep })
    {
        SCOPED_TRACE(eMinimizeAlgorithmToString(alg));
        SimulationConfigHandler simConfig;
        simConfig.setMinimizeAlgorithm(alg);
        simConfig.setForceTolerance(1e-4);
        simConfig.setMaxIter(20000);
        std::vector<gmx::RVec>            x = x0;
        std::map<InteractionType, double> energies;
        EXPECT_EQ(eMinimizeStatus::OK, mh.minimizeCoordinates(&msghandler, pd, mol.topology(), &forceComp,
                                                              simConfig, &x, &energies, {}));
    }
}

/*! \brief The vibrations at a minimum are 3N - 6, or 3N - 5 for a linear
 * molecule, without the translations and rotations, independent of the
 * orientation and position of the molecule
 */
static void testNormalModes(const char *file, size_t nvibration, std::vector<double> *frequencies = nullptr)
{
    SCOPED_TRACE(file);
    auto pd = getForceField("ACS-g1");
    MsgHandler msghandler;
    msghandler.setPrintLevel(ACTStatus::Warning);
    const ForceComputer    forceComp(1e-12, 100, 1);
    ACTMol                 mol;
    std::vector<gmx::RVec> x;
    prepareMolecule(pd, file, forceComp, &mol, &x);
    const MolHandler        mh;
    SimulationConfigHandler simConfig;
    simConfig.setForceTolerance(1e-10);
    std::map<InteractionType, double> energies;
    ASSERT_EQ(eMinimizeStatus::OK, mh.minimizeCoordinates(&msghandler, pd, mol.topology(), &forceComp,
                                                          simConfig, &x, &energies, {}));
    std::vector<double> freq, intens;
    mh.nma(pd, &mol, &forceComp, &x, &freq, &intens, nullptr, false);
    ASSERT_EQ(nvibration, freq.size());
    for (auto f : freq)
    {
        EXPECT_GT(f, 1) << "a translation or rotation";
    }
    if (frequencies)
    {
        *frequencies = freq;
    }
    // Rotated and moved
    double c = std::cos(0.7), sn = std::sin(0.7);
    const auto r   = [](double v) { return static_cast<real>(v); };
    matrix rot = { { r(c), r(-sn), 0 }, { r(sn*0.6), r(c*0.6), r(0.8) }, { r(-sn*0.8), r(-c*0.8), r(0.6) } };
    std::vector<gmx::RVec> xr(x.size());
    for (size_t i = 0; i < x.size(); i++)
    {
        mvmul(rot, x[i], xr[i]);
        rvec shift = { 0.3, -1.2, 2.5 };
        rvec_inc(xr[i], shift);
    }
    std::vector<double> freqr, intensr;
    mh.nma(pd, &mol, &forceComp, &xr, &freqr, &intensr, nullptr, false);
    ASSERT_EQ(freq.size(), freqr.size());
    for (size_t k = 0; k < freq.size(); k++)
    {
        EXPECT_NEAR(freq[k], freqr[k], 1e-3*freq[k]) << "mode " << k;
    }
}

// Test: The normal modes of acetone and of linear carbon dioxide
TEST_F (MolHandlerTest, NormalModesWithoutRigidBody)
{
    testNormalModes("acetone.sdf", 24);
    testNormalModes("carbon-dioxide.sdf", 4);
}

// Test: Linear molecules of three to five atoms have 3N - 5 vibrations:
// N - 1 stretching vibrations and N - 2 bending vibrations that each come
// twice, in the two directions perpendicular to the molecule
TEST_F (MolHandlerTest, NormalModesOfLinearMolecules)
{
    const std::vector<std::pair<const char *, size_t>> linear = {
        { "hydrogen-cyanide.sdf", 3 }, { "acetylene.sdf", 4 },
        { "oxalonitrile.sdf", 4 }, { "cyanoacetylene.sdf", 5 }
    };
    for (const auto &lin : linear)
    {
        SCOPED_TRACE(lin.first);
        size_t              natom = lin.second;
        std::vector<double> freq;
        testNormalModes(lin.first, 3*natom - 5, &freq);
        ASSERT_EQ(3*natom - 5, freq.size());
        std::sort(freq.begin(), freq.end());
        size_t npair = 0;
        for (size_t k = 0; k + 1 < freq.size(); k++)
        {
            if (freq[k+1] - freq[k] < 1e-3*freq[k])
            {
                npair += 1;
                k     += 1;
            }
        }
        EXPECT_EQ(natom - 2, npair);
    }
}

/*! \brief The infrared intensity in km/mol of a squared dipole derivative of one e^2/Da
 * The integrated absorption coefficient of a mode in the double harmonic
 * approximation is N_A (dmu/dQ)^2/(12 epsilon_0 c^2), here from the SI
 * values of the constants: with one Da = 1e-3/N_A kg this is in m/mol
 * 1e3 N_A^2 e^2/(12 epsilon_0 c^2).
 */
static double kmPerMolPerE2PerDa()
{
    const double avogadro = 6.02214076e23;   // 1/mol
    const double echarge  = 1.602176634e-19; // C
    const double epsilon0 = 8.8541878128e-12;// C^2/(J m)
    const double clight   = 299792458;       // m/s
    return avogadro*avogadro*echarge*echarge/(12*epsilon0*clight*clight);
}

/*! \brief The vibrations of a molecule without shells at its minimum
 * \param[in]  file        The structure
 * \param[in]  charges     The charges of the atoms, those of the force
 *                         field if empty
 * \param[out] mol         The molecule with charges
 * \param[out] frequencies The frequencies
 * \param[out] intensities The intensities in km/mol
 * \param[out] modes       The modes
 */
static void vibrationsAtMinimum(const char                *file,
                                const std::vector<double> &charges,
                                ACTMol                    *mol,
                                std::vector<double>       *frequencies,
                                std::vector<double>       *intensities,
                                std::vector<NormalMode>   *modes)
{
    auto pd = getForceField("ACS-g1");
    MsgHandler msghandler;
    msghandler.setPrintLevel(ACTStatus::Warning);
    const ForceComputer    forceComp(1e-12, 100, 1);
    std::vector<gmx::RVec> x;
    prepareMolecule(pd, file, forceComp, mol, &x);
    if (!charges.empty())
    {
        auto atoms = mol->atoms();
        ASSERT_EQ(charges.size(), atoms->size());
        for (size_t i = 0; i < charges.size(); i++)
        {
            (*atoms)[i].setCharge(charges[i]);
        }
    }
    const MolHandler        mh;
    SimulationConfigHandler simConfig;
    simConfig.setForceTolerance(1e-10);
    std::map<InteractionType, double> energies;
    ASSERT_EQ(eMinimizeStatus::OK, mh.minimizeCoordinates(&msghandler, pd, mol->topology(), &forceComp,
                                                          simConfig, &x, &energies, {}));
    std::vector<double> internal;
    mh.nma(pd, mol, &forceComp, &x, frequencies, &internal, nullptr, false, modes);
    const char *unit = mpo_unit2(MolPropObservable::INTENSITY);
    ASSERT_STREQ("km/mol", unit);
    intensities->clear();
    for (auto i : internal)
    {
        intensities->push_back(convertFromGromacs(i, unit));
    }
}

// Test: The factor from the squared dipole derivative to the intensity is
// the known 42.2561 km/mol for one (D/Angstrom)^2/Da, that is 974.88 km/mol
// for one e^2/Da
TEST (InfraredIntensityTest, Factor)
{
    const double factor = kmPerMolPerE2PerDa();
    EXPECT_NEAR(974.88, factor, 0.01);
    const double debyePerAngstrom = convertToGromacs(1.0, "D")/convertToGromacs(1.0, "Angstrom");
    EXPECT_NEAR(42.2561, factor*debyePerAngstrom*debyePerAngstrom, 1e-3);
}

/* Test: The intensity of the vibration of a diatomic molecule with fixed
 * charges q and -q. The dipole is q times the bond length and the normal
 * coordinate the bond length times the square root of the reduced mass mu,
 * so the squared dipole derivative is q^2/mu and the intensity
 * 974.88 q^2/mu km/mol.
 */
TEST_F (MolHandlerTest, InfraredIntensityDiatomic)
{
    ACTMol                  mol;
    std::vector<double>     freq, intens;
    std::vector<NormalMode> modes;
    vibrationsAtMinimum("hydrogen-chloride.sdf", {}, &mol, &freq, &intens, &modes);
    if (HasFatalFailure())
    {
        return;
    }
    const auto &atoms = mol.topology()->atoms();
    ASSERT_EQ(2u, atoms.size());
    ASSERT_EQ(1u, intens.size());
    const double q = atoms[0].totalCharge();
    EXPECT_GT(std::abs(q), 0.01);
    EXPECT_NEAR(-q, atoms[1].totalCharge(), 1e-6);
    const double mu = atoms[0].mass()*atoms[1].mass()/(atoms[0].mass() + atoms[1].mass());
    const double expected = kmPerMolPerE2PerDa()*q*q/mu;
    EXPECT_NEAR(expected, intens[0], gmx::test::precisionTolerance(1e-6, 1e-5)*expected);
}

/* Test: The intensities of carbon dioxide with fixed charges, which are set
 * here since the force field has none for this molecule. The symmetric
 * stretch does not change the dipole and has no intensity. In the two bends
 * and the asymmetric stretch the carbon moves against the two oxygens along
 * one axis, with the same masses and charges, so the three have the same
 * intensity, 974.88 q_C^2 (2 m_O + m_C)/(2 m_O m_C) km/mol.
 */
TEST_F (MolHandlerTest, InfraredIntensityCarbonDioxide)
{
    ACTMol                  mol;
    std::vector<double>     freq, intens;
    std::vector<NormalMode> modes;
    // The carbon is the second atom
    vibrationsAtMinimum("carbon-dioxide.sdf", { -0.35, 0.7, -0.35 }, &mol, &freq, &intens, &modes);
    if (HasFatalFailure())
    {
        return;
    }
    const auto &atoms = mol.topology()->atoms();
    ASSERT_EQ(3u, atoms.size());
    ASSERT_EQ(4u, intens.size());
    const size_t carbon = 1, oxygen = 0;
    ASSERT_EQ("C", atoms[carbon].element());
    ASSERT_EQ("O", atoms[oxygen].element());
    const double qC = atoms[carbon].totalCharge();
    const double mC = atoms[carbon].mass();
    const double mO = atoms[oxygen].mass();
    EXPECT_NEAR(0.7, qC, 1e-6);
    // Two bends, the symmetric stretch and the asymmetric stretch
    const double toler = gmx::test::precisionTolerance(1e-6, 1e-5);
    EXPECT_NEAR(freq[0], freq[1], toler*freq[1]);
    EXPECT_LT(freq[1], freq[2]);
    EXPECT_LT(freq[2], freq[3]);
    const double expected = kmPerMolPerE2PerDa()*qC*qC*(2*mO + mC)/(2*mO*mC);
    for (size_t mode : { 0, 1, 3 })
    {
        EXPECT_NEAR(expected, intens[mode], toler*expected) << "mode " << mode;
    }
    EXPECT_LT(intens[2], toler*expected);
}

//! \return the indices of the real atoms of a molecule, without shells and virtual sites
static std::vector<int> realAtoms(const ACTMol &mol)
{
    std::vector<int> atomIndex;
    const auto      &atoms = mol.topology()->atoms();
    for (size_t i = 0; i < atoms.size(); i++)
    {
        if (ActParticle::Atom == atoms[i].pType())
        {
            atomIndex.push_back(i);
        }
    }
    return atomIndex;
}

/* Test: The Hessian is symmetric, since the order of the two derivatives
 * of the energy does not matter, although it is computed here as the
 * derivative of the forces to one coordinate at a time. The sum over the
 * atoms of the elements for one direction is zero, since moving the whole
 * molecule does not change the forces. Both hold away from the minimum as
 * well, and with shells, which follow the atoms.
 */
TEST_F (MolHandlerTest, HessianSymmetryAndSumRule)
{
    struct Case
    {
        const char *model;
        const char *file;
    };
    for (const auto &c : { Case{ "ACS-g1", "water.sdf" }, Case{ "ACS-g1", "acetone.sdf" },
                           Case{ "ACS-pg1", "water.sdf" }, Case{ "ACS-pg1", "acetone.sdf" } })
    {
        for (bool minimize : { false, true })
        {
            SCOPED_TRACE(gmx::formatString("%s %s%s", c.model, c.file, minimize ? " at the minimum" : ""));
            auto pd = getForceField(c.model);
            MsgHandler msghandler;
            msghandler.setPrintLevel(ACTStatus::Warning);
            const ForceComputer    forceComp(1e-12, 100, 1);
            ACTMol                 mol;
            std::vector<gmx::RVec> x;
            prepareMolecule(pd, c.file, forceComp, &mol, &x);
            ASSERT_FALSE(HasFatalFailure());
            const MolHandler                  mh;
            std::map<InteractionType, double> energies;
            if (minimize)
            {
                SimulationConfigHandler simConfig;
                simConfig.setForceTolerance(gmx::test::precisionTolerance(1e-10, 1e-4));
                ASSERT_EQ(eMinimizeStatus::OK, mh.minimizeCoordinates(&msghandler, pd, mol.topology(), &forceComp,
                                                                      simConfig, &x, &energies, {}));
            }
            const auto          atomIndex = realAtoms(mol);
            const int           side      = DIM*atomIndex.size();
            MatrixWrapper       hessian(side, side);
            std::vector<double> f0;
            mh.computeHessian(pd, mol.topology(), &forceComp, &x, atomIndex, &hessian, &f0, &energies);
            double hmax = 0;
            for (int i = 0; i < side; i++)
            {
                for (int j = 0; j < side; j++)
                {
                    hmax = std::max(hmax, std::abs(hessian.get(i, j)));
                }
            }
            // Bonds have force constants of 1e5 kJ/mol nm^2 and more
            EXPECT_GT(hmax, 1e5);
            const double toler = gmx::test::precisionTolerance(1e-6, 1e-3)*hmax;
            for (int i = 0; i < side; i++)
            {
                for (int j = i + 1; j < side; j++)
                {
                    EXPECT_NEAR(hessian.get(i, j), hessian.get(j, i), toler) << i << " " << j;
                }
                for (int d = 0; d < DIM; d++)
                {
                    double sum = 0, other = 0;
                    for (size_t a = 0; a < atomIndex.size(); a++)
                    {
                        sum   += hessian.get(i, a*DIM + d);
                        other += hessian.get(a*DIM + d, i);
                    }
                    EXPECT_NEAR(0, sum, toler) << i << " direction " << d;
                    EXPECT_NEAR(0, other, toler) << i << " direction " << d;
                }
            }
        }
    }
}

/* Test: Along a normal mode the energy is that of a harmonic oscillator.
 * With the atoms displaced by s times the vector d of the mode, the force
 * along the mode, sum_i F_i d_i, changes by -c s, and the frequency is
 * sqrt(c/M)/(2 pi) with M = sum_i m_i d_i^2, whatever the length of d.
 * The derivative is of fourth order in s. With shells too, which relax.
 */
TEST_F (MolHandlerTest, CurvatureAlongNormalModes)
{
    struct Case
    {
        const char *model;
        const char *file;
        size_t      nmode;
    };
    for (const auto &c : { Case{ "ACS-g1", "water.sdf", 3 }, Case{ "ACS-g1", "acetone.sdf", 24 },
                           Case{ "ACS-pg1", "water.sdf", 3 } })
    {
        SCOPED_TRACE(gmx::formatString("%s %s", c.model, c.file));
        auto pd = getForceField(c.model);
        MsgHandler msghandler;
        msghandler.setPrintLevel(ACTStatus::Warning);
        const ForceComputer    forceComp(gmx::test::precisionTolerance(1e-14, 1e-8), 200, 1);
        ACTMol                 mol;
        std::vector<gmx::RVec> x;
        prepareMolecule(pd, c.file, forceComp, &mol, &x);
        ASSERT_FALSE(HasFatalFailure());
        const MolHandler                  mh;
        std::map<InteractionType, double> energies;
        SimulationConfigHandler           simConfig;
        simConfig.setForceTolerance(gmx::test::precisionTolerance(1e-10, 1e-4));
        ASSERT_EQ(eMinimizeStatus::OK, mh.minimizeCoordinates(&msghandler, pd, mol.topology(), &forceComp,
                                                              simConfig, &x, &energies, {}));
        std::vector<double>     freq, intens;
        std::vector<NormalMode> modes;
        mh.nma(pd, &mol, &forceComp, &x, &freq, &intens, nullptr, false, &modes);
        ASSERT_EQ(c.nmode, freq.size());
        ASSERT_EQ(c.nmode, modes.size());
        const auto &atoms = mol.topology()->atoms();
        for (size_t k = 0; k < modes.size(); k++)
        {
            const auto &d = modes[k].displacement;
            ASSERT_EQ(atoms.size(), d.size());
            double mass = 0, dmax = 0;
            for (size_t i = 0; i < atoms.size(); i++)
            {
                if (ActParticle::Atom == atoms[i].pType())
                {
                    const double d2 = d[i][XX]*d[i][XX] + d[i][YY]*d[i][YY] + d[i][ZZ]*d[i][ZZ];
                    mass += atoms[i].mass()*d2;
                    dmax  = std::max(dmax, std::sqrt(d2));
                }
            }
            ASSERT_GT(dmax, 0);
            // The atom that moves most is displaced by this distance in nm and twice as much
            const double step = gmx::test::precisionTolerance(5e-4, 2e-3)/dmax;
            double       g[4];
            const int    offsets[4] = { -2, -1, 1, 2 };
            for (int o = 0; o < 4; o++)
            {
                auto xs = x;
                for (size_t i = 0; i < atoms.size(); i++)
                {
                    for (int m = 0; m < DIM; m++)
                    {
                        xs[i][m] += offsets[o]*step*d[i][m];
                    }
                }
                std::vector<gmx::RVec> forces(xs.size());
                forceComp.compute(&msghandler, pd, mol.topology(), &xs, &forces, &energies);
                g[o] = 0;
                for (size_t i = 0; i < atoms.size(); i++)
                {
                    if (ActParticle::Atom == atoms[i].pType())
                    {
                        // The displacement that was made, in single precision
                        for (int m = 0; m < DIM; m++)
                        {
                            g[o] += forces[i][m]*d[i][m];
                        }
                    }
                }
            }
            const double curvature = -(8*(g[2] - g[1]) - (g[3] - g[0]))/(12*step);
            ASSERT_GT(curvature, 0) << "mode " << k;
            const double frequency = std::sqrt(curvature/mass)/(2*M_PI);
            EXPECT_NEAR(freq[k], frequency, gmx::test::precisionTolerance(1e-5, 1e-2)*freq[k]) << "mode " << k;
        }
        // Stretches of bonds with hydrogen are faster than 80 THz, 2700 cm^-1
        EXPECT_GT(freq.back(), 80);
    }
}

/*! \brief Molecular dynamics of a molecule without files
 * \param[in]  model       The force field
 * \param[in]  file        The structure
 * \param[in]  nsteps      The number of steps
 * \param[in]  deltat      The time step in ps
 * \param[in]  temperature The temperature of the initial velocities in K
 * \param[in]  stretch     Factor for the coordinates of the minimum, from which the simulation starts
 * \param[out] mol         The molecule
 * \param[out] frequencies The frequencies at the minimum in 1/ps, may be nullptr
 * \param[out] etot        The total energy of each step in kJ/mol
 * \param[out] traj        The coordinates of each step
 */
static void runDynamics(const char                          *model,
                        const char                          *file,
                        int                                  nsteps,
                        double                               deltat,
                        double                               temperature,
                        double                               stretch,
                        ACTMol                              *mol,
                        std::vector<double>                 *frequencies,
                        std::vector<double>                 *etot,
                        std::vector<std::vector<gmx::RVec>> *traj)
{
    auto pd = getForceField(model);
    MsgHandler msghandler;
    msghandler.setPrintLevel(ACTStatus::Warning);
    const ForceComputer    forceComp(1e-12, 100, 1);
    std::vector<gmx::RVec> x;
    prepareMolecule(pd, file, forceComp, mol, &x);
    ASSERT_FALSE(::testing::Test::HasFatalFailure());
    const MolHandler                  mh;
    std::map<InteractionType, double> energies;
    SimulationConfigHandler           simConfig;
    simConfig.setForceTolerance(gmx::test::precisionTolerance(1e-10, 1e-4));
    ASSERT_EQ(eMinimizeStatus::OK, mh.minimizeCoordinates(&msghandler, pd, mol->topology(), &forceComp,
                                                          simConfig, &x, &energies, {}));
    if (frequencies)
    {
        std::vector<double> intens;
        mh.nma(pd, mol, &forceComp, &x, frequencies, &intens, nullptr, false);
    }
    for (auto &xi : x)
    {
        for (int m = 0; m < DIM; m++)
        {
            xi[m] *= stretch;
        }
    }
    // Nothing is taken from the velocities, to see what the integrator conserves
    simConfig.setSimulation(nsteps, deltat, temperature, 1993, 1, 1);
    simConfig.setCommRemoval(COMMRemoval::None);
    SimulationObserver observer;
    observer.energies = [etot](int, double, double, double ekin, const std::map<InteractionType, double> &e)
    {
        etot->push_back(ekin + e.at(InteractionType::EPOT));
        return true;
    };
    observer.coordinates = [traj](int, double, const std::vector<gmx::RVec> &xt)
    {
        traj->push_back(xt);
        return true;
    };
    mh.simulate(&msghandler, pd, mol, x, &forceComp, simConfig, nullptr, nullptr, nullptr, nullptr, &observer);
    ASSERT_EQ(static_cast<size_t>(nsteps), etot->size());
    ASSERT_EQ(static_cast<size_t>(nsteps), traj->size());
}

/* Test: The integrator conserves the momentum and the angular momentum.
 * With the velocity between two steps, the displacement divided by the
 * time step, these are sum m v and sum m x cross v with the positions of
 * either step, and they do not change at all, apart from rounding, since
 * the forces add up to zero and have no torque.
 */
TEST_F (MolHandlerTest, MDConservesMomentumAndAngularMomentum)
{
    ACTMol                              mol;
    std::vector<double>                 etot;
    std::vector<std::vector<gmx::RVec>> traj;
    const double                        deltat = 0.0002;
    runDynamics("ACS-g1", "acetone.sdf", 500, deltat, 300, 1, &mol, nullptr, &etot, &traj);
    ASSERT_FALSE(HasFatalFailure());
    const auto            &atoms = mol.topology()->atoms();
    std::vector<gmx::DVec> p, L;
    double                 scale = 0;
    for (size_t n = 0; n + 1 < traj.size(); n++)
    {
        gmx::DVec pn = { 0, 0, 0 }, Ln = { 0, 0, 0 };
        for (size_t i = 0; i < atoms.size(); i++)
        {
            double xx[DIM], vv[DIM];
            for (int m = 0; m < DIM; m++)
            {
                xx[m]  = traj[n][i][m];
                vv[m]  = (static_cast<double>(traj[n+1][i][m]) - traj[n][i][m])/deltat;
                pn[m] += atoms[i].mass()*vv[m];
                if (0 == n)
                {
                    scale += atoms[i].mass()*std::abs(vv[m]);
                }
            }
            Ln[XX] += atoms[i].mass()*(xx[YY]*vv[ZZ] - xx[ZZ]*vv[YY]);
            Ln[YY] += atoms[i].mass()*(xx[ZZ]*vv[XX] - xx[XX]*vv[ZZ]);
            Ln[ZZ] += atoms[i].mass()*(xx[XX]*vv[YY] - xx[YY]*vv[XX]);
        }
        p.push_back(pn);
        L.push_back(Ln);
    }
    // The molecule moves and turns
    EXPECT_GT(p[0].norm(), 0.01*scale);
    EXPECT_GT(L[0].norm(), 0.001*scale);
    // In single precision the positions that come out are rounded
    const double toler = gmx::test::precisionTolerance(1e-9, 2e-3)*scale;
    for (size_t n = 1; n < p.size(); n++)
    {
        for (int m = 0; m < DIM; m++)
        {
            EXPECT_NEAR(p[0][m], p[n][m], toler) << "step " << n;
            // The atoms are within 0.3 nm from the origin
            EXPECT_NEAR(L[0][m], L[n][m], 0.3*toler) << "step " << n;
        }
    }
}

/* Test: The error of the total energy is of second order in the time
 * step: over the same time with half the time step it fluctuates four
 * times less.
 */
TEST_F (MolHandlerTest, MDEnergyErrorIsSecondOrder)
{
    std::vector<double> fluctuation;
    for (int factor : { 1, 2, 4 })
    {
        ACTMol                              mol;
        std::vector<double>                 etot;
        std::vector<std::vector<gmx::RVec>> traj;
        runDynamics("ACS-g1", "acetone.sdf", 250*factor, 0.0004/factor, 300, 1, &mol, nullptr, &etot, &traj);
        ASSERT_FALSE(HasFatalFailure());
        double mean = 0;
        for (double e : etot)
        {
            mean += e/etot.size();
        }
        double msd = 0;
        for (double e : etot)
        {
            msd += (e - mean)*(e - mean)/etot.size();
        }
        fluctuation.push_back(std::sqrt(msd));
    }
    // With the largest time step the fluctuation is visible, but small
    // compared to the kinetic energy of 37 kJ/mol
    EXPECT_GT(fluctuation[0], 1e-3);
    EXPECT_LT(fluctuation[0], 0.5);
    EXPECT_NEAR(4, fluctuation[0]/fluctuation[1], 0.2);
    EXPECT_NEAR(4, fluctuation[1]/fluctuation[2], 0.2);
}

/* Test: Hydrogen chloride that starts with a slightly stretched bond and
 * without velocities vibrates with the frequency nu of the normal mode
 * analysis. The integrator makes a harmonic oscillator a little faster,
 * the bond length repeats after pi deltat/asin(pi nu deltat).
 */
TEST_F (MolHandlerTest, MDPeriodOfDiatomic)
{
    ACTMol                              mol;
    std::vector<double>                 frequencies, etot;
    std::vector<std::vector<gmx::RVec>> traj;
    const double                        deltat = 0.0001;
    runDynamics("ACS-g1", "hydrogen-chloride.sdf", 2500, deltat, 0, 1.002, &mol, &frequencies, &etot, &traj);
    ASSERT_FALSE(HasFatalFailure());
    ASSERT_EQ(1u, frequencies.size());
    const double nu = frequencies[0];
    // Between 2000 and 3500 cm^-1
    EXPECT_GT(nu, 60);
    EXPECT_LT(nu, 105);
    std::vector<double> bond;
    for (const auto &xt : traj)
    {
        ASSERT_EQ(2u, xt.size());
        double r2 = 0;
        for (int m = 0; m < DIM; m++)
        {
            r2 += gmx::square(static_cast<double>(xt[0][m]) - xt[1][m]);
        }
        bond.push_back(std::sqrt(r2));
    }
    // The bond starts stretched by 0.2% and passes the length of the
    // minimum, with a small amplitude the middle of the vibration
    const double        r0 = bond[0]/1.002;
    std::vector<double> crossing;
    for (size_t n = 0; n + 1 < bond.size(); n++)
    {
        if (bond[n] > r0 && bond[n+1] <= r0)
        {
            crossing.push_back(deltat*(n + (bond[n] - r0)/(bond[n] - bond[n+1])));
        }
    }
    // 0.25 ps is more than 15 periods
    ASSERT_GT(crossing.size(), 15u);
    const double period   = (crossing.back() - crossing.front())/(crossing.size() - 1);
    const double expected = M_PI*deltat/std::asin(M_PI*nu*deltat);
    EXPECT_NEAR(expected, period, gmx::test::precisionTolerance(1e-5, 1e-4)*expected);
    // The time step changes the period by less than that
    EXPECT_NEAR(1/nu, expected, 5e-4/nu);
    // The amplitude stays the same, the bond comes back to its first length
    double longest = 0;
    for (size_t n = bond.size() - 150; n < bond.size(); n++)
    {
        longest = std::max(longest, bond[n]);
    }
    EXPECT_NEAR(bond[0], longest, 0.02*(bond[0] - r0));
}

TEST_F (MolHandlerTest, MethaneThiolNoFreq)
{
    test("methanethiol.sdf", "ACS-g1", false, 1e-13);
}

TEST_F (MolHandlerTest, CarbonDioxideNoFreq)
{
    test("carbon-dioxide.sdf", "ACS-g1", false, 1e-6);
}

TEST_F (MolHandlerTest, HydrogenChlorideNoFreq)
{
    test("hydrogen-chloride.sdf", "ACS-g1", false);
}

TEST_F (MolHandlerTest, WaterNoFreq)
{
    test("water-3-oep.log.pdb", "ACS-g1", false);
}

TEST_F (MolHandlerTest, AcetoneNoFreq)
{
    test("acetone-3-oep.log.pdb", "ACS-g1", false);
}

TEST_F (MolHandlerTest, UracilNoFreq)
{
    test("uracil.sdf", "ACS-g1", false, 1e-14);
}

TEST_F (MolHandlerTest, CarbonDioxideNoFreqPol)
{
    test("carbon-dioxide.sdf", "ACS-pg1", false, 1e-8);
}

TEST_F (MolHandlerTest, HydrogenChlorideNoFreqPol)
{

    test("hydrogen-chloride.sdf", "ACS-pg1", false, 1e-8);
}

TEST_F (MolHandlerTest, WaterNoFreqPol)
{

    test("water-3-oep.log.pdb", "ACS-pg1", false, 1e-8);
}

TEST_F (MolHandlerTest, AcetoneNoFreqPol)
{
    test("acetone-3-oep.log.pdb", "ACS-pg1", false, 1e-12);
}

TEST_F (MolHandlerTest, UracilNoFreqPol)
{
    // In single precision the minimization of polarizable uracil reaches
    // forces within the rounding of the energies on a plateau, from where
    // it either finds the minimum or another one, depending on that
    // rounding. The result is not reproducible, see the integer
    // coordinates in coordinate.h.
    if (!GMX_DOUBLE)
    {
        return;
    }
    test("uracil.sdf", "ACS-pg1", false, 1e-12);
}

TEST_F (MolHandlerTest, CarbonDioxide)
{
    test("carbon-dioxide.sdf", "ACS-g1", true, 1e-8);
}

TEST_F (MolHandlerTest, HydrogenChloride)
{

    test("hydrogen-chloride.sdf", "ACS-g1", true);
}

TEST_F (MolHandlerTest, Water)
{

    test("water-3-oep.log.pdb", "ACS-g1", true);
}

TEST_F (MolHandlerTest, Acetone)
{
    test("acetone-3-oep.log.pdb", "ACS-g1", true);
}

TEST_F (MolHandlerTest, Uracil)
{
    test("uracil.sdf", "ACS-g1", true, 1e-14);
}

TEST_F (MolHandlerTest, CarbonDioxidePol)
{
    test("carbon-dioxide.sdf", "ACS-pg1", true, 1e-10);
}

TEST_F (MolHandlerTest, HydrogenChloridePol)
{
    test("hydrogen-chloride.sdf", "ACS-pg1", true, 1e-12);
}

TEST_F (MolHandlerTest, WaterPol)
{
    test("water-3-oep.log.pdb", "ACS-pg1", true, 1e-12);
}

TEST_F (MolHandlerTest, AcetonePol)
{
    test("acetone-3-oep.log.pdb", "ACS-pg1", true, 1e-12);
}

TEST_F (MolHandlerTest, UracilPol)
{
    // In single precision the minimization of polarizable uracil reaches
    // forces within the rounding of the energies on a plateau, from where
    // it either finds the minimum or another one, depending on that
    // rounding. The result is not reproducible, see the integer
    // coordinates in coordinate.h.
    if (!GMX_DOUBLE)
    {
        return;
    }
    test("uracil.sdf", "ACS-pg1", true, 1e-12);
}

// Test: Without a lower minimum the structure is usable and the message
// gives its energy, without convergence in the steps it is not usable
TEST(MinimizeStatusTest, NoLowerMinimum)
{
    EXPECT_TRUE(minimumUsable(eMinimizeStatus::OK));
    EXPECT_TRUE(minimumUsable(eMinimizeStatus::NoMinimum));
    EXPECT_FALSE(minimumUsable(eMinimizeStatus::TooManySteps));
    EXPECT_FALSE(minimumUsable(eMinimizeStatus::Solver));
    EXPECT_EQ("Could not find a lower minimum than -1982.11 kJ/mol",
              minimizeStatusMessage(eMinimizeStatus::NoMinimum, -1982.11));
    EXPECT_EQ("Too many steps", minimizeStatusMessage(eMinimizeStatus::TooManySteps, -1982.11));
}

} // namespace

} // namespace alexandria
