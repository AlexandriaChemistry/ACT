/*
 * This source file is part of the Alexandria program.
 *
 * Copyright (C) 2014-2026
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
 * \author Mohammad Mehdi Ghahremanpour <mohammad.ghahremanpour@icm.uu.se>
 * \author David van der Spoel <david.vanderspoel@icm.uu.se>
 */
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <gtest/gtest.h>
#include <limits>
#include <map>
#include <numeric>
#include <string>
#include <utility>
#include <vector>

#include "act/basics/act_particle.h"
#include "act/basics/chargemodel.h"
#include "act/basics/identifier.h"
#include "act/basics/interactiontype.h"
#include "act/basics/msg_handler.h"
#include "act/coulombintegrals/gaussian_integrals.h"
#include "act/forcefield/forcefield.h"
#include "act/forcefield/forcefield_xml.h"
#include "act/forcefield/particletype.h"
#include "act/forces/forcecomputer.h"
#include "act/forces/vsitehandler.h"
#include "act/import/chargemap.h"
#include "act/import/import.h"
#include "act/molprop/experiment.h"
#include "act/molprop/molprop.h"
#include "act/qgen/qgen_acm.h"
#include "act/testutils/forcefield_utils.h"
#include "act/topology/actmol.h"
#include "act/topology/actmol_low.h"
#include "act/topology/fragmenthandler.h"
#include "gromacs/math/functions.h"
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

//! Simple enum to distinguish file formats
enum class inputFormat {
    PDB,
    SDF,
    ZIP
};

//! Class to test the Alexandria Charge Model
class AcmTest : public gmx::test::CommandLineTestBase
{
    protected:
        //! For checking values computed in these tests
        gmx::test::TestReferenceChecker checker_;
        //! Our testing molecule
        alexandria::ACTMol               mp_;
        //! Our own force field, for tests that change the one in the file
        alexandria::ForceField           pdOwn_;

        //! Init set tolerance
        AcmTest () : checker_(this->rootChecker())
        {
            const auto tolerance = gmx::test::relativeToleranceAsFloatingPoint(1.0, GMX_DOUBLE ? 1e-10 : 1e-5);
            checker_.setDefaultTolerance(tolerance);
        }

        //! Static initiation, only run once every test.
        static void SetUpTestCase()
        {
        }

        //! The actual testing routine
        void testAcm(const std::string               &model, 
                     inputFormat                      inputformat, 
                     const std::string               &molname, 
                     std::vector<double>              qtotal,
                     const std::vector<double>       &qcustom,
                     FixedCharges                     fc = FixedCharges::Uniform)
        {
            const char           *conf      = (char *)"minimum";
            std::string           fileName("molecules/" + molname);
            std::vector<alexandria::MolProp> molprops;
            
            if (inputformat == inputFormat::PDB)
            {
                fileName.append(".pdb");
            }
            else if (inputformat == inputFormat::SDF)
            {
                fileName.append(".sdf");
            }
            const std::string dataName = gmx::test::TestFileManager::getInputFilePath(fileName);
            
            // Compute total charge from input
            int myqtot = 0;
            for(size_t i = 0; i < qtotal.size(); i++)
            {
                myqtot += qtotal[i];
            }
            // Get forcefield
            auto pd           = getForceField(model);
            if (FixedCharges::Uniform != fc)
            {
                // The force fields in the files have the uniform treatment
                readForceField(gmx::test::TestFileManager::getInputFilePath("forcefields/" + model + ".xml"), &pdOwn_);
                pdOwn_.findForces(InteractionType::ELECTRONEGATIVITYEQUALIZATION)->addOption(fixedChargesOption, fixedChargesName(fc));
                pd = &pdOwn_;
            }
            bool   userqtot   = !qcustom.empty();
            double qtot_babel = myqtot;
            MsgHandler msghandler;
            msghandler.setPrintLevel(ACTStatus::Warning);
            importFile(&msghandler, pd, dataName, &molprops,
                       conf, JobType::OPT, userqtot ,&qtot_babel,
                       true);
            EXPECT_TRUE(msghandler.ok());
            if (!msghandler.ok())
            {
                return;
            }
            auto &molprop = molprops[0];
            
            double qtot_sum = 0;
            auto fptr = molprop.fragmentPtr();
            EXPECT_TRUE(fptr->size() == qtotal.size());
            for(size_t i = 0; i < qtotal.size(); i++)
            {
                qtot_sum += qtotal[i];
                (*fptr)[i].setCharge(qtotal[i]);
            }
            mp_.Merge(&molprop);
            // Uncomment in case of issues
            // msghandler.setACTStatus(ACTStatus::Debug);
            // Generate charges and topology
            mp_.GenerateTopology(&msghandler, pd,
                                 missingParameters::Ignore);
            EXPECT_TRUE(msghandler.ok());
            if (!msghandler.ok())
            {
                return;
            }
            
            // Needed for GenerateCharges
            auto forceComp = new ForceComputer();
            std::vector<gmx::RVec> forces(mp_.atomsConst().size());
            std::vector<gmx::RVec> coords = mp_.xOriginal();
            auto alg = pd->chargeGenerationAlgorithm();
            if (!qcustom.empty())
            {
                alg = ChargeGenerationAlgorithm::Custom;
                mp_.setCharges(qcustom);
            }
            else
            {
                mp_.generateCharges(&msghandler, pd, forceComp, alg, &coords, &forces);
            }
            std::vector<double> qtotValues;
            auto myatoms = mp_.atomsConst();
            for (size_t atom = 0; atom < myatoms.size(); atom++)
            {
                qtotValues.push_back(myatoms[atom].charge());
            }
            double qtot_all = std::accumulate(qtotValues.begin(), qtotValues.end(), 0.0);
            EXPECT_TRUE(std::fabs(qtot_all - qtot_sum) < 1e-4);
            char   buf[256];
            snprintf(buf, sizeof(buf), "qtotValuesEqdAlgorithm_%s", 
                     chargeGenerationAlgorithmName(pd->chargeGenerationAlgorithm()).c_str());
            checker_.checkInteger(static_cast<int>(qtotValues.size()), "qtotSize");
            checker_.checkSequence(qtotValues.begin(), qtotValues.end(), buf);
            auto fh        = mp_.fragmentHandler();
            if (fh)
            {
                auto atomStart = fh->atomStart();
                if (atomStart.size() >= 2)
                {
                    for(size_t f = 0; f < atomStart.size(); f++)
                    {
                        auto   natom = fh->topologies()[f].atoms().size();
                        double qt    = 0;
                        for(size_t atom = atomStart[f]; atom < atomStart[f]+natom; atom++)
                        {
                            qt += myatoms[atom].charge();
                        }
                        const auto label = gmx::formatString("Molecule %zu charge", f+1);
                        checker_.checkReal(qt, label.c_str());
                    }
                }
            }
        }

        //! For cleaning
        static void TearDownTestCase()
        {
        }

};

TEST_F (AcmTest, WaterDimerACSg)
{
    const std::vector<double> qcustom;
    testAcm("ACS-g4", inputFormat::PDB, "water_dimer", {0,0}, qcustom);
}

TEST_F (AcmTest, AXpgPDB)
{
    const std::vector<double> qcustom;
    testAcm("ACM-pg2", inputFormat::PDB, "1-butanol", {0}, qcustom);
}

TEST_F (AcmTest, AXpgNoSymmPDB)
{
    const std::vector<double> qcustom;
    testAcm("ACM-pg2", inputFormat::PDB, "1-butanol", {0}, qcustom);
}

TEST_F (AcmTest, AXgPDB)
{
    const std::vector<double> qcustom;
    testAcm("ACM-g2", inputFormat::PDB, "1-butanol", {0}, qcustom);
}

TEST_F (AcmTest, AXgNoSymmPDB)
{
    const std::vector<double> qcustom;
    testAcm("ACM-g2", inputFormat::PDB, "1-butanol", {0}, qcustom);
}

TEST_F (AcmTest, AXgPositive)
{
    const std::vector<double> qcustom;
    testAcm("ACM-g2", inputFormat::SDF, "guanidinium", {1}, qcustom);
}

TEST_F (AcmTest, AXgPositive_FixedQ)
{
    const std::vector<double> qcustom;
    // This call is expected to throw gmx::InvalidInputError due to invalid input.
    EXPECT_THROW(testAcm("ACM-g-fixed", inputFormat::SDF, "guanidinium", {1}, qcustom), gmx::InvalidInputError);
}

TEST_F (AcmTest, AXpgPositive)
{
    const std::vector<double> qcustom;
    testAcm("ACM-pg2", inputFormat::SDF, "guanidinium", {1}, qcustom);
}

TEST_F (AcmTest, SQEgNeutral)
{
    const std::vector<double> qcustom;
    testAcm("ACS-g4", inputFormat::PDB, "1-butanol", {0}, qcustom);
}

TEST_F (AcmTest, SQEgPositive)
{
    const std::vector<double> qcustom;
    testAcm("ACS-g4", inputFormat::SDF, "guanidinium", {1}, qcustom);
}

TEST_F (AcmTest, SQEpgNeutral)
{
    const std::vector<double> qcustom;
    testAcm("ACS-pg2", inputFormat::PDB, "1-butanol", {0}, qcustom);
}

TEST_F (AcmTest, SQEpgPositive)
{
    const std::vector<double> qcustom;
    testAcm("ACS-pg2", inputFormat::SDF, "guanidinium", {1}, qcustom);
}

TEST_F (AcmTest, WaterDimerACSpg)
{
    const std::vector<double> qcustom;
    testAcm("ACS-pg2", inputFormat::PDB, "water_dimer", {0,0}, qcustom);
}

TEST_F (AcmTest, CustomButanolPDB)
{
    const std::vector<double> qcustom = { -0.18, 0.06, 0.06, 0.06, -0.12, 0.06, 0.06,  -0.12, 0.06, 0.06, -0.12, 0.06, 0.06, -0.4, 0.4};
    testAcm("ACM-g2", inputFormat::PDB, "1-butanol", {0}, qcustom);
}

TEST_F (AcmTest, CustomGuanidiniumSDF)
{
    const std::vector<double> qcustom = { -0.3, -0.3, -0.3, 0.1, 0.3, 0.3, 0.3, 0.3, 0.3, 0.3 };
    testAcm("ACM-g2", inputFormat::SDF, "guanidinium", {1}, qcustom);
}

TEST_F (AcmTest, MethanolWaterACSg)
{
    const std::vector<double> qcustom;
    testAcm("ACS-g4", inputFormat::SDF, "methanol-water", {0,0}, qcustom);
}

TEST_F (AcmTest, MethanolWaterACSpg)
{
    const std::vector<double> qcustom;
    testAcm("ACS-pg2", inputFormat::SDF, "methanol-water", {0,0}, qcustom);
}

TEST_F (AcmTest, AcetateWaterACSg)
{
    const std::vector<double> qcustom;
    testAcm("ACS-g4", inputFormat::SDF, "acetate-water", {-1,0}, qcustom);
}

TEST_F (AcmTest, AcetateWaterACSpg)
{
    const std::vector<double> qcustom;
    testAcm("ACS-pg2", inputFormat::SDF, "acetate-water", {-1,0}, qcustom);
}

// The fixed charges assigned to the atoms, see FixedCharges::Atom: SQE and
// EEM with shells, and SQE with a shell and a virtual site.
TEST_F (AcmTest, SQEpgNeutralFixedChargesAtom)
{
    const std::vector<double> qcustom;
    testAcm("ACS-pg2", inputFormat::PDB, "1-butanol", {0}, qcustom, FixedCharges::Atom);
}

TEST_F (AcmTest, AcetateWaterACSpgFixedChargesAtom)
{
    const std::vector<double> qcustom;
    testAcm("ACS-pg2", inputFormat::SDF, "acetate-water", {-1,0}, qcustom, FixedCharges::Atom);
}

TEST_F (AcmTest, AXpgFixedChargesAtom)
{
    const std::vector<double> qcustom;
    testAcm("ACM-pg2", inputFormat::PDB, "1-butanol", {0}, qcustom, FixedCharges::Atom);
}

TEST_F (AcmTest, WaterDimerVsiteFixedChargesAtom)
{
    const std::vector<double> qcustom;
    testAcm("water_hyperpol1", inputFormat::PDB, "water_dimer", {0,0}, qcustom, FixedCharges::Atom);
}


//! \return The charges of SQE for butanol, which must be supported if ok is true
static std::vector<double> butanolSQE(ForceField *pd, bool ok)
{
    MsgHandler msghandler;
    msghandler.setPrintLevel(ACTStatus::Warning);
    std::vector<MolProp> molprops;
    double qtot = 0;
    importFile(&msghandler, pd, gmx::test::TestFileManager::getInputFilePath("molecules/1-butanol.pdb"),
               &molprops, "minimum", JobType::OPT, false, &qtot, true);
    EXPECT_TRUE(msghandler.ok());
    ACTMol mol;
    mol.Merge(&molprops[0]);
    mol.GenerateTopology(&msghandler, pd, missingParameters::Ignore);
    EXPECT_TRUE(msghandler.ok());
    auto    atoms = mol.atomsConst();
    const auto x     = mol.xOriginal();
    QgenAcm qgen(&msghandler, pd, atoms, mol.bondsConst(), 0);
    auto    eqgen = qgen.generateCharges(&msghandler, "1-butanol", pd, &atoms, x, mol.bondsConst());
    EXPECT_EQ(ok ? eQgen::OK : eQgen::NOSUPPORT, eqgen) << qgen.status();
    std::vector<double> q;
    for (const auto &a : atoms)
    {
        q.push_back(a.charge());
    }
    return q;
}

/*! \brief The spread of the chemical potential of the atoms of butanol with EEM charges
 * The chemical potential of atom i is chi_i + eta_i q_i + sum_l J_il q_l,
 * where J_il is the Coulomb interaction between unit charges on the atoms
 * i and l times a factor, see the manual, Eq. eem_mu. The charges of the
 * EEM make it the same for all atoms.
 * \param[in]  factor The factor in J_il
 * \param[out] qtotal The sum of the charges
 * \return the largest minus the smallest chemical potential in eV
 */
double chemicalPotentialSpread(double factor, double *qtotal)
{
    // Gaussian charges without shells and without bond corrections, EEM
    ForceField *pd = getForceField("ACM-g1");
    EXPECT_EQ(ChargeGenerationAlgorithm::EEM, pd->chargeGenerationAlgorithm());
    EXPECT_EQ(ChargeDistributionType::Gaussian, pd->chargeDistribution());
    EXPECT_FALSE(pd->polarizable());
    MsgHandler msghandler;
    msghandler.setPrintLevel(ACTStatus::Warning);
    std::vector<MolProp> molprops;
    double qtot = 0;
    importFile(&msghandler, pd, gmx::test::TestFileManager::getInputFilePath("molecules/1-butanol.pdb"),
               &molprops, "minimum", JobType::OPT, false, &qtot, true);
    EXPECT_TRUE(msghandler.ok());
    ACTMol mol;
    mol.Merge(&molprops[0]);
    mol.GenerateTopology(&msghandler, pd, missingParameters::Ignore);
    EXPECT_TRUE(msghandler.ok());
    auto       atoms = mol.atomsConst();
    const auto x     = mol.xOriginal();
    QgenAcm    qgen(&msghandler, pd, atoms, mol.bondsConst(), 0);
    EXPECT_EQ(eQgen::OK, qgen.generateCharges(&msghandler, "1-butanol", pd, &atoms, x, mol.bondsConst())) << qgen.status();
    // The parameters from the force field
    const auto          entype = InteractionType::ELECTRONEGATIVITYEQUALIZATION;
    const auto         &eem    = pd->findForcesConst(entype);
    std::vector<double> chi, eta, zeta;
    *qtotal = 0;
    for (const auto &a : atoms)
    {
        const auto atype = pd->findParticleType(a.ffType());
        const auto acm   = atype->interactionTypeToIdentifier(entype).id();
        chi.push_back(eem.findParameterTypeConst(acm, "chi").value());
        eta.push_back(eem.findParameterTypeConst(acm, "eta").value());
        zeta.push_back(atype->parameterConst(zetaName).value());
        *qtotal += a.charge();
    }
    double mumin = 0, mumax = 0;
    for (size_t i = 0; i < atoms.size(); i++)
    {
        double mu = chi[i] + eta[i]*atoms[i].charge();
        for (size_t l = 0; l < atoms.size(); l++)
        {
            if (l != i)
            {
                const double r = std::sqrt(gmx::square(x[i][XX]-x[l][XX]) +
                                           gmx::square(x[i][YY]-x[l][YY]) +
                                           gmx::square(x[i][ZZ]-x[l][ZZ]));
                // The Coulomb interaction in eV, the unit of chi
                mu += factor*atoms[l].charge()*ONE_4PI_EPS0*Coulomb_GG(r, zeta[i], zeta[l])/ELECTRONVOLT;
            }
        }
        mumin = (i == 0) ? mu : std::min(mu, mumin);
        mumax = (i == 0) ? mu : std::max(mu, mumax);
    }
    return mumax - mumin;
}

/* Test: The charges of the EEM equalize the chemical potential
 * chi_i + eta_i q_i + sum_l J_il q_l, in which J_il is half the Coulomb
 * interaction between the atoms. This is the definition in the manual
 * with which all parameters are trained: with the full Coulomb
 * interaction the chemical potential of these charges is not equal.
 */
TEST(EemEquationsTest, EqualChemicalPotential)
{
    double       qtotal = 1;
    const double half   = chemicalPotentialSpread(0.5, &qtotal);
    EXPECT_NEAR(0, qtotal, 1e-10);
    EXPECT_LT(half, GMX_DOUBLE ? 1e-10 : 1e-4);
    const double full   = chemicalPotentialSpread(1.0, &qtotal);
    EXPECT_GT(full, 0.1);
}

/*! \brief Charges of the alexandria charge model for a compound
 * \param[in]  pd       The force field
 * \param[in]  fileName The structure in the molecules
 * \param[in]  qtotal   The total charge
 * \param[out] atoms    The atoms with their charges
 * \param[out] x        The coordinates
 * \return whether there are charges
 */
bool acmCharges(ForceField             *pd,
                const std::string      &fileName,
                int                     qtotal,
                std::vector<ActAtom>   *atoms,
                std::vector<gmx::RVec> *x)
{
    MsgHandler msghandler;
    msghandler.setPrintLevel(ACTStatus::Warning);
    std::vector<MolProp> molprops;
    double qtot = 0;
    importFile(&msghandler, pd, gmx::test::TestFileManager::getInputFilePath("molecules/" + fileName),
               &molprops, "minimum", JobType::OPT, false, &qtot, true);
    EXPECT_TRUE(msghandler.ok());
    if (!msghandler.ok() || molprops.empty())
    {
        return false;
    }
    ACTMol mol;
    mol.Merge(&molprops[0]);
    mol.GenerateTopology(&msghandler, pd, missingParameters::Ignore);
    EXPECT_TRUE(msghandler.ok());
    if (!msghandler.ok())
    {
        return false;
    }
    *atoms = mol.atomsConst();
    *x     = mol.xOriginal();
    QgenAcm qgen(&msghandler, pd, *atoms, mol.bondsConst(), qtotal);
    auto    eqgen = qgen.generateCharges(&msghandler, fileName, pd, atoms, *x, mol.bondsConst());
    EXPECT_EQ(eQgen::OK, eqgen) << qgen.status();
    return eQgen::OK == eqgen;
}

/* Test: The charges of a diatomic follow from two equations,
 * eta_0 q_0 + J q_1/2 + chi_0 = eta_1 q_1 + J q_0/2 + chi_1 and
 * q_0 + q_1 = Q, so
 * q_0 = (chi_1 - chi_0 + (eta_1 - J/2) Q)/(eta_0 + eta_1 - J)
 * with J the Coulomb interaction between unit charges on the two atoms.
 * For the neutral molecule and for both ions.
 */
TEST(EemEquationsTest, DiatomicClosedForm)
{
    ForceField *pd = getForceField("ACM-g1");
    ASSERT_EQ(ChargeGenerationAlgorithm::EEM, pd->chargeGenerationAlgorithm());
    ASSERT_EQ(ChargeDistributionType::Gaussian, pd->chargeDistribution());
    const auto  entype = InteractionType::ELECTRONEGATIVITYEQUALIZATION;
    const auto &eem    = pd->findForcesConst(entype);
    const double toler = 1e-10;
    const std::vector<double> neutral;
    for (int qtotal : { 0, 1, -1 })
    {
        std::vector<ActAtom>   atoms;
        std::vector<gmx::RVec> x;
        ASSERT_TRUE(acmCharges(pd, "hydrogen-chloride.sdf", qtotal, &atoms, &x));
        ASSERT_EQ(2u, atoms.size());
        double chi[2], eta[2], zeta[2];
        for (int i = 0; i < 2; i++)
        {
            const auto atype = pd->findParticleType(atoms[i].ffType());
            const auto acm   = atype->interactionTypeToIdentifier(entype).id();
            chi[i]  = eem.findParameterTypeConst(acm, "chi").value();
            eta[i]  = eem.findParameterTypeConst(acm, "eta").value();
            zeta[i] = atype->parameterConst(zetaName).value();
        }
        const double r  = std::sqrt(gmx::square(x[0][XX]-x[1][XX]) +
                                    gmx::square(x[0][YY]-x[1][YY]) +
                                    gmx::square(x[0][ZZ]-x[1][ZZ]));
        // In eV, the unit of chi
        const double J  = ONE_4PI_EPS0*Coulomb_GG(r, zeta[0], zeta[1])/ELECTRONVOLT;
        const double q0 = (chi[1] - chi[0] + (eta[1] - 0.5*J)*qtotal)/(eta[0] + eta[1] - J);
        EXPECT_NEAR(q0, atoms[0].charge(), toler) << "total charge " << qtotal;
        EXPECT_NEAR(qtotal - q0, atoms[1].charge(), toler) << "total charge " << qtotal;
        if (0 == qtotal)
        {
            // Chlorine is the first atom and the more electronegative one
            EXPECT_EQ("Cl", atoms[0].element());
            EXPECT_LT(q0, -0.05);
        }
    }
}

/*! \brief Charges of a compound for split charge equilibration without bond corrections
 * \param[in]  model    The force field, which must use split charge equilibration
 * \param[in]  fileName The structure in the molecules
 * \param[in]  qtotal   The total charge
 * \param[out] qfile    The charges for the force field as it is in the file
 * \param[out] qsqe     The charges for split charge equilibration without
 *                      bond corrections: no bond hardness and no difference
 *                      in electronegativity
 * \param[out] qeem     The charges of the electronegativity equalization
 *                      with the same parameters of the atoms
 */
void withoutBondCorrections(const std::string   &model,
                            const std::string   &fileName,
                            int                  qtotal,
                            std::vector<double> *qfile,
                            std::vector<double> *qsqe,
                            std::vector<double> *qeem)
{
    // A force field of our own, since it is changed
    ForceField pd;
    readForceField(gmx::test::TestFileManager::getInputFilePath("forcefields/" + model + ".xml"), &pd);
    ASSERT_EQ(ChargeGenerationAlgorithm::SQE, pd.chargeGenerationAlgorithm());
    ASSERT_TRUE(pd.interactionPresent(InteractionType::BONDCORRECTIONS));
    ASSERT_FALSE(pd.polarizable());
    const auto charges = [&](std::vector<double> *q)
    {
        std::vector<ActAtom>   atoms;
        std::vector<gmx::RVec> x;
        ASSERT_TRUE(acmCharges(&pd, fileName, qtotal, &atoms, &x));
        for (const auto &a : atoms)
        {
            q->push_back(a.charge());
        }
    };
    charges(qfile);
    for (auto &plist : *pd.findForces(InteractionType::BONDCORRECTIONS)->parameters())
    {
        for (auto &param : plist.second)
        {
            param.second.forceSetValue(0);
        }
    }
    charges(qsqe);
    pd.setChargeGenerationAlgorithm(ChargeGenerationAlgorithm::EEM);
    charges(qeem);
}

/* Test: Split charge equilibration moves charge over the bonds. Without
 * bond hardness and without difference in electronegativity of the bonds
 * it minimizes the same energy as the electronegativity equalization, and
 * the charges over the bonds can give any distribution of the charges, so
 * the two give the same charges. For a neutral molecule and for an ion,
 * where the charge is first divided equally over the atoms. In a ring the
 * charge that goes round does not change the charges of the atoms, such
 * that the matrix of the bonds is singular without bond hardness: the
 * charges of the atoms are determined all the same, and this is no error.
 */
TEST(EemEquationsTest, SqeWithoutBondCorrectionsIsEem)
{
    struct Compound
    {
        std::string fileName;
        int         qtotal;
    };
    for (const auto &c : { Compound{ "1-butanol.pdb", 0 }, Compound{ "guanidinium.sdf", 1 },
                           Compound{ "acetate.sdf", -1 }, Compound{ "furan.sdf", 0 },
                           Compound{ "pyridine.sdf", 0 }, Compound{ "uracil.sdf", 0 },
                           Compound{ "123-trimethyl-imidazolium.sdf", 1 },
                           Compound{ "fluoranthene.sdf", 0 } })
    {
        SCOPED_TRACE(c.fileName);
        std::vector<double> qfile, qsqe, qeem;
        withoutBondCorrections("ACS-g1", c.fileName, c.qtotal, &qfile, &qsqe, &qeem);
        ASSERT_FALSE(qsqe.empty());
        ASSERT_EQ(qsqe.size(), qeem.size());
        ASSERT_EQ(qsqe.size(), qfile.size());
        double diff = 0, change = 0;
        for (size_t i = 0; i < qsqe.size(); i++)
        {
            diff   = std::max(diff, std::abs(qsqe[i] - qeem[i]));
            change = std::max(change, std::abs(qsqe[i] - qfile[i]));
        }
        EXPECT_LT(diff, 1e-10);
        // The bond corrections of the force field do change the charges
        EXPECT_GT(change, 0.01);
        EXPECT_NEAR(c.qtotal, std::accumulate(qsqe.begin(), qsqe.end(), 0.0), 1e-10);
        EXPECT_NEAR(c.qtotal, std::accumulate(qeem.begin(), qeem.end(), 0.0), 1e-10);
    }
}

/* Test: A coordinate that is not a number gives a matrix that cannot be
 * solved, which is an error of the charge generation and no charges that
 * are not a number, for the electronegativity equalization and for the
 * split charge equilibration.
 */
TEST(EemEquationsTest, NotANumberIsMatrixSolverError)
{
    for (const std::string model : { "ACM-g1", "ACS-g1" })
    {
        SCOPED_TRACE(model);
        ForceField *pd = getForceField(model);
        MsgHandler  msghandler;
        msghandler.setPrintLevel(ACTStatus::Fatal);
        std::vector<MolProp> molprops;
        double               qtot = 0;
        importFile(&msghandler, pd, gmx::test::TestFileManager::getInputFilePath("molecules/1-butanol.pdb"),
                   &molprops, "minimum", JobType::OPT, false, &qtot, true);
        ASSERT_TRUE(msghandler.ok());
        ASSERT_FALSE(molprops.empty());
        ACTMol mol;
        mol.Merge(&molprops[0]);
        mol.GenerateTopology(&msghandler, pd, missingParameters::Ignore);
        ASSERT_TRUE(msghandler.ok());
        {
            // As it is the compound is fine
            auto    atoms = mol.atomsConst();
            QgenAcm qgen(&msghandler, pd, atoms, mol.bondsConst(), 0);
            EXPECT_EQ(eQgen::OK, qgen.generateCharges(&msghandler, "1-butanol", pd, &atoms,
                                                      mol.xOriginal(), mol.bondsConst())) << qgen.status();
        }
        auto x     = mol.xOriginal();
        x[2][YY]   = std::numeric_limits<real>::quiet_NaN();
        auto atoms = mol.atomsConst();
        std::vector<double> before;
        for (const auto &a : atoms)
        {
            before.push_back(a.charge());
        }
        QgenAcm qgen(&msghandler, pd, atoms, mol.bondsConst(), 0);
        EXPECT_EQ(eQgen::MATRIXSOLVER, qgen.generateCharges(&msghandler, "1-butanol", pd, &atoms,
                                                            x, mol.bondsConst())) << qgen.status();
        for (size_t i = 0; i < atoms.size(); i++)
        {
            EXPECT_TRUE(std::isfinite(atoms[i].charge())) << "atom " << i;
            EXPECT_EQ(before[i], atoms[i].charge()) << "atom " << i;
        }
    }
}

/*! \brief The net charges of the atoms
 * \param[in] mol The compound with charges
 * \param[in] x   The coordinates
 * \return for each particle its charge, plus those of its shells and its
 *         share of the virtual sites, see vsiteWeights, and zero for the
 *         shells and virtual sites themselves
 */
std::vector<double> netCharges(const ACTMol &mol, const std::vector<gmx::RVec> &x)
{
    const auto          &atoms = mol.atomsConst();
    std::vector<double>  q;
    for (const auto &a : atoms)
    {
        q.push_back(a.charge() + a.chargeVS());
    }
    for (size_t i = 0; i < atoms.size(); i++)
    {
        for (auto shell : atoms[i].shells())
        {
            q[i]    += q[shell];
            q[shell] = 0;
        }
    }
    if (mol.topology()->hasVsites())
    {
        const auto weights = vsiteWeights(mol.topology(), x);
        std::vector<double> spread(q.size(), 0.0);
        for (const auto &w : weights)
        {
            spread[w.particle] += w.weight*q[w.vsite];
        }
        for (const auto &w : weights)
        {
            q[w.vsite] = 0;
        }
        for (size_t i = 0; i < q.size(); i++)
        {
            q[i] += spread[i];
        }
    }
    return q;
}

//! What generateWithFixedCharges returns
struct FixedChargesResult
{
    //! The charges of all particles
    std::vector<double> q;
    //! The net charges of the atoms, see netCharges
    std::vector<double> net;
    //! The net charges of the atoms according to netAtomCharges
    std::vector<double> netAtom;
    //! The dipole in e nm of the charges where the particles are, with the shells on their atoms
    gmx::RVec           dipole = { 0, 0, 0 };
    //! The types of the particles
    std::vector<ActParticle> ptype;
    //! The sum of the charges, with the second charges
    double              total  = 0;
    //! Whether the GPU can generate the charges, see FragmentHandler::sqeOnGpu
    bool                sqeOnGpu = false;
    /*! What the GPU adds to the charges of the uniform treatment, from
     * QgenAcm::sqeSources: for each ACM particle the fixed charge assigned
     * to all of its fragment divided by their number, minus its own.
     */
    std::vector<double> gpuShift;
    //! The number of fixed charges assigned to ACM particles, and those with a weight that has parameters
    size_t              nassigned = 0, nweight = 0;
};

/*! \brief Generate charges after scaling those of the shells and virtual sites
 * \param[in] model     Name of the force field
 * \param[in] fileName  The structure in the molecules
 * \param[in] qtotal    The charge of each fragment
 * \param[in] fc        The treatment of the fixed charges
 * \param[in] scale     Factor for the charges of shells and virtual sites
 * \param[in] vsiteStep Change of the parameters that position the virtual sites
 * \return the charges
 */
FixedChargesResult generateWithFixedCharges(const std::string         &model,
                                            const std::string         &fileName,
                                            const std::vector<double> &qtotal,
                                            FixedCharges               fc,
                                            double                     scale,
                                            double                     vsiteStep = 0)
{
    // A force field of our own, since it is changed
    ForceField pd;
    readForceField(gmx::test::TestFileManager::getInputFilePath("forcefields/" + model + ".xml"), &pd);
    pd.findForces(InteractionType::ELECTRONEGATIVITYEQUALIZATION)->addOption(fixedChargesOption, fixedChargesName(fc));
    for (auto &pt : *pd.particleTypes())
    {
        if ((ActParticle::Shell == pt.second.apType() || ActParticle::Vsite == pt.second.apType()) &&
            pt.second.hasParameter("charge"))
        {
            auto *charge = pt.second.parameter("charge");
            charge->forceSetValue(scale*charge->value());
        }
    }
    if (vsiteStep != 0)
    {
        for (auto &fs : *pd.forces())
        {
            if (!isVsite(fs.first))
            {
                continue;
            }
            for (auto &plist : *fs.second.parameters())
            {
                for (auto &param : plist.second)
                {
                    param.second.forceSetValue(param.second.value() + vsiteStep);
                }
            }
        }
    }
    MsgHandler msghandler;
    msghandler.setPrintLevel(ACTStatus::Warning);
    std::vector<MolProp> molprops;
    double qtot = std::accumulate(qtotal.begin(), qtotal.end(), 0.0);
    importFile(&msghandler, &pd, gmx::test::TestFileManager::getInputFilePath("molecules/" + fileName),
               &molprops, "minimum", JobType::OPT, false, &qtot, true);
    EXPECT_TRUE(msghandler.ok());
    FixedChargesResult result;
    if (!msghandler.ok() || molprops.empty())
    {
        return result;
    }
    auto fptr = molprops[0].fragmentPtr();
    EXPECT_EQ(qtotal.size(), fptr->size());
    for (size_t i = 0; i < std::min(qtotal.size(), fptr->size()); i++)
    {
        (*fptr)[i].setCharge(qtotal[i]);
    }
    ACTMol mol;
    mol.Merge(&molprops[0]);
    mol.GenerateTopology(&msghandler, &pd, missingParameters::Ignore);
    EXPECT_TRUE(msghandler.ok());
    if (!msghandler.ok())
    {
        return result;
    }
    const ForceComputer    forceComp;
    std::vector<gmx::RVec> forces(mol.atomsConst().size());
    std::vector<gmx::RVec> coords = mol.xOriginal();
    mol.generateCharges(&msghandler, &pd, &forceComp, pd.chargeGenerationAlgorithm(), &coords, &forces);
    EXPECT_TRUE(msghandler.ok());
    const auto &atoms = mol.atomsConst();
    // The shells were relaxed, for the dipole they are on their atoms
    auto        xs    = coords;
    for (size_t i = 0; i < atoms.size(); i++)
    {
        for (auto shell : atoms[i].shells())
        {
            xs[shell] = xs[i];
        }
    }
    for (size_t i = 0; i < atoms.size(); i++)
    {
        result.q.push_back(atoms[i].charge());
        result.ptype.push_back(atoms[i].pType());
        result.total += atoms[i].charge() + atoms[i].chargeVS();
        for (int m = 0; m < DIM; m++)
        {
            result.dipole[m] += (atoms[i].charge() + atoms[i].chargeVS())*xs[i][m];
        }
    }
    result.net      = netCharges(mol, coords);
    result.netAtom  = netAtomCharges(mol.topology(), coords);
    const auto *fh  = mol.fragmentHandler();
    result.sqeOnGpu = fh->sqeOnGpu(&pd);
    result.gpuShift.assign(atoms.size(), 0.0);
    if (result.sqeOnGpu && ChargeGenerationAlgorithm::SQE == pd.chargeGenerationAlgorithm())
    {
        // As the kernel generateAcmCharges in gpu/sycl/system.cpp
        for (size_t ff = 0; ff < fh->topologies().size(); ff++)
        {
            const auto &acm = fh->acmParticles(ff);
            if (acm.empty())
            {
                continue;
            }
            QgenAcm::SqeSources src;
            fh->sqeSources(ff, &pd, &src);
            std::vector<double> held(acm.size(), 0.0);
            double              sum = 0;
            for (const auto &sa : src.assigned)
            {
                double weight  = sa.constant;
                bool   havePar = false;
                for (int m = 0; m < 3; m++)
                {
                    if (sa.param[m])
                    {
                        weight += sa.factor[m]*sa.param[m]->value();
                        havePar = true;
                    }
                }
                result.nassigned += 1;
                result.nweight   += havePar ? 1 : 0;
                double part       = weight*src.fixedCharges[sa.fixed]->value();
                held[sa.acm]     += part;
                sum              += part;
            }
            for (size_t i = 0; i < acm.size(); i++)
            {
                result.gpuShift[fh->atomStart()[ff] + acm[i]] = sum/acm.size() - held[i];
            }
        }
    }
    return result;
}

//! The largest difference between two sets of charges
double largestDifference(const std::vector<double> &a, const std::vector<double> &b)
{
    EXPECT_EQ(a.size(), b.size());
    double diff = 0;
    for (size_t i = 0; i < std::min(a.size(), b.size()); i++)
    {
        diff = std::max(diff, std::abs(a[i] - b[i]));
    }
    return diff;
}

//! A compound and a force field for the tests of the fixed charges
struct FixedChargesCase
{
    //! Name in the output of the test
    std::string         name;
    //! The force field
    std::string         model;
    //! The structure
    std::string         fileName;
    //! The charges of the fragments
    std::vector<double> qtotal;
    //! Whether the dipole of the virtual sites is that of their weights, not for out-of-plane sites
    bool                dipole;
};

//! \return the compounds: SQE and EEM, with shells, virtual sites, second charges or several of these
std::vector<FixedChargesCase> fixedChargesCases()
{
    return {
        { "SQE-shells",          "ACS-pg2",         "1-butanol.pdb",      { 0 },    true },
        { "SQE-shells-cation",   "ACS-pg2",         "guanidinium.sdf",    { 1 },    true },
        { "SQE-shells-dimer",    "ACS-pg2",         "acetate-water.sdf",  { -1, 0 }, true },
        { "SQE-shell-vsite",     "water_hyperpol1", "water_dimer.pdb",    { 0, 0 }, true },
        { "EEM-shells",          "ACM-pg2",         "1-butanol.pdb",      { 0 },    true },
        { "EEM-shells-cation",   "ACM-pg2",         "guanidinium.sdf",    { 1 },    true },
        { "SQE-vsites",          "ff-hh",           "hbr-hf.sdf",         { 0, 0 }, true },
        { "SQE-vsites-two",      "hh-intra",        "hbr-hf.sdf",         { 0, 0 }, true },
        { "EEM-vsites",          "HF-LJ14-7",       "hfdimer.sdf",        { 0, 0 }, true }
    };
}

/* Test: The option of the force field with the treatment of the fixed
 * charges. Without it the treatment is the uniform one that force fields
 * were made with, and an unknown value is an error.
 */
TEST(FixedChargesTest, Option)
{
    ForceField pd;
    readForceField(gmx::test::TestFileManager::getInputFilePath("forcefields/ACS-pg2.xml"), &pd);
    EXPECT_EQ(FixedCharges::Uniform, fixedCharges(&pd));
    auto *eem = pd.findForces(InteractionType::ELECTRONEGATIVITYEQUALIZATION);
    eem->addOption(fixedChargesOption, "atom");
    EXPECT_EQ(FixedCharges::Atom, fixedCharges(&pd));
    eem->removeOption(fixedChargesOption);
    eem->addOption(fixedChargesOption, "uniform");
    EXPECT_EQ(FixedCharges::Uniform, fixedCharges(&pd));
    eem->removeOption(fixedChargesOption);
    eem->addOption(fixedChargesOption, "shell");
    EXPECT_THROW(fixedCharges(&pd), gmx::InvalidInputError);
    EXPECT_EQ("atom", fixedChargesName(FixedCharges::Atom));
    EXPECT_EQ(FixedCharges::Atom, nameToFixedCharges("atom"));
    // A force field without charge generation
    const ForceField none;
    EXPECT_EQ(FixedCharges::Uniform, fixedCharges(&none));
}

/* Test: With the fixed charges assigned to the atoms, the net charges of
 * the atoms do not depend on the charges of the shells and the virtual
 * sites, for SQE and EEM: the charge of each atom changes by what its
 * shells and virtual sites take. The total charge of each compound is kept
 * and the dipole of the charges, before the shells are relaxed, does not
 * change either. With the uniform treatment the net charges do change, which
 * is what makes the parameters of the charge generation depend on those of
 * the shells.
 */
TEST(FixedChargesTest, NetChargesIndependentOfFixedCharges)
{
    const double toler = GMX_DOUBLE ? 1e-9 : 2e-4;
    for (const auto &c : fixedChargesCases())
    {
        SCOPED_TRACE(c.name);
        const auto atom1 = generateWithFixedCharges(c.model, c.fileName, c.qtotal, FixedCharges::Atom, 1.0);
        const auto atom2 = generateWithFixedCharges(c.model, c.fileName, c.qtotal, FixedCharges::Atom, 0.8);
        ASSERT_FALSE(atom1.q.empty());
        ASSERT_EQ(atom1.q.size(), atom2.q.size());
        const double qtot = std::accumulate(c.qtotal.begin(), c.qtotal.end(), 0.0);
        EXPECT_NEAR(qtot, atom1.total, toler);
        EXPECT_NEAR(qtot, atom2.total, toler);
        EXPECT_NEAR(qtot, std::accumulate(atom1.net.begin(), atom1.net.end(), 0.0), toler);
        // The fixed charges did change, and so did those of the atoms
        EXPECT_GT(largestDifference(atom1.q, atom2.q), 0.1);
        EXPECT_LT(largestDifference(atom1.net, atom2.net), toler);
        if (c.dipole)
        {
            for (int m = 0; m < DIM; m++)
            {
                EXPECT_NEAR(atom1.dipole[m], atom2.dipole[m], toler);
            }
        }
        const auto uni1 = generateWithFixedCharges(c.model, c.fileName, c.qtotal, FixedCharges::Uniform, 1.0);
        const auto uni2 = generateWithFixedCharges(c.model, c.fileName, c.qtotal, FixedCharges::Uniform, 0.8);
        EXPECT_NEAR(qtot, uni1.total, toler);
        EXPECT_GT(largestDifference(uni1.net, uni2.net), 0.001);
    }
}

/* Test: The net charges of the atoms that the statistics of a training run
 * are made of, netAtomCharges, are those computed here: the charges of
 * shells and virtual sites are on the atoms, their sum is the charge of
 * the compound, and with the fixed charges assigned to the atoms they do
 * not change when the charges of shells and virtual sites or the positions
 * of the sites do.
 */
TEST(FixedChargesTest, NetAtomCharges)
{
    const double toler = GMX_DOUBLE ? 1e-9 : 2e-4;
    for (const auto &c : fixedChargesCases())
    {
        SCOPED_TRACE(c.name);
        const double qtot = std::accumulate(c.qtotal.begin(), c.qtotal.end(), 0.0);
        for (const auto fc : { FixedCharges::Atom, FixedCharges::Uniform })
        {
            SCOPED_TRACE(fixedChargesName(fc));
            const auto result = generateWithFixedCharges(c.model, c.fileName, c.qtotal, fc, 1.0);
            ASSERT_FALSE(result.q.empty());
            ASSERT_EQ(result.q.size(), result.netAtom.size());
            EXPECT_LT(largestDifference(result.net, result.netAtom), 1e-12);
            EXPECT_NEAR(qtot, std::accumulate(result.netAtom.begin(), result.netAtom.end(), 0.0), toler);
            for (size_t i = 0; i < result.q.size(); i++)
            {
                if (ActParticle::Atom != result.ptype[i])
                {
                    EXPECT_EQ(0, result.netAtom[i]) << "particle " << i;
                }
            }
        }
        const auto atom1 = generateWithFixedCharges(c.model, c.fileName, c.qtotal, FixedCharges::Atom, 1.0);
        const auto atom2 = generateWithFixedCharges(c.model, c.fileName, c.qtotal, FixedCharges::Atom, 0.8);
        EXPECT_GT(largestDifference(atom1.q, atom2.q), 0.1);
        EXPECT_LT(largestDifference(atom1.netAtom, atom2.netAtom), toler);
    }
    const std::vector<double> qtotal = { 0, 0 };
    const auto site1 = generateWithFixedCharges("water_hyperpol1", "water_dimer.pdb", qtotal, FixedCharges::Atom, 1.0);
    const auto site2 = generateWithFixedCharges("water_hyperpol1", "water_dimer.pdb", qtotal, FixedCharges::Atom, 1.0, -0.1);
    EXPECT_GT(largestDifference(site1.q, site2.q), 0.01);
    EXPECT_LT(largestDifference(site1.netAtom, site2.netAtom), toler);
}

/* Test: An atom with a fixed charge keeps it when the fixed charges are
 * assigned to the atoms, and the total charge is that of the compound: the
 * other atoms take the rest. In this force field the oxygen of the alcohol
 * has a fixed charge and a shell, and the charges are generated with EEM.
 */
TEST(FixedChargesTest, AtomWithFixedCharge)
{
    const double toler = GMX_DOUBLE ? 1e-9 : 2e-4;
    const auto   atom  = generateWithFixedCharges("ACS-pg-vs2", "1-butanol.pdb", { 0 }, FixedCharges::Atom, 1.0);
    const auto   uni   = generateWithFixedCharges("ACS-pg-vs2", "1-butanol.pdb", { 0 }, FixedCharges::Uniform, 1.0);
    ASSERT_FALSE(atom.q.empty());
    ASSERT_EQ(atom.q.size(), uni.q.size());
    EXPECT_NEAR(0, atom.total, toler);
    EXPECT_NEAR(0, uni.total, toler);
    // The charges that are the same in both are the fixed ones
    size_t nfixedAtom = 0;
    for (size_t i = 0; i < atom.q.size(); i++)
    {
        if (ActParticle::Atom != atom.ptype[i])
        {
            EXPECT_DOUBLE_EQ(uni.q[i], atom.q[i]);
        }
        else if (uni.q[i] == atom.q[i])
        {
            nfixedAtom += 1;
            EXPECT_GT(atom.q[i], 2);
        }
    }
    EXPECT_EQ(1, nfixedAtom);
}

/* Test: The GPU generates the charges of the uniform treatment and adds
 * for each atom the fixed charge assigned to all atoms divided by their
 * number minus its own, see gpu::AcmAssigned. These are functions of the
 * force field parameters that QgenAcm::sqeSources gives: of the charges of
 * the shells, the second charges and the virtual sites, and for the sites
 * of the parameters that position them. That gives the charges of the
 * processor, also after the charges and the positions of the sites change.
 */
TEST(FixedChargesTest, GpuAssignedCharges)
{
    struct Case
    {
        std::string         model, fileName;
        std::vector<double> qtotal;
        //! Whether weights of virtual sites with parameters are expected
        bool                weights;
    };
    const std::vector<Case> cases = {
        { "ACS-pg2",         "1-butanol.pdb",     { 0 },     false },
        { "ACS-pg2",         "guanidinium.sdf",   { 1 },     false },
        { "ACS-pg2",         "acetate-water.sdf", { -1, 0 }, false },
        { "water_hyperpol1", "water_dimer.pdb",   { 0, 0 },  true },
        { "PG-pol-ions",     "water_dimer.pdb",   { 0, 0 },  true },
        { "ff-hh",           "hbr-hf.sdf",        { 0, 0 },  true },
        { "hh-intra",        "hbr-hf.sdf",        { 0, 0 },  true }
    };
    const double toler = GMX_DOUBLE ? 1e-9 : 2e-4;
    for (const auto &c : cases)
    {
        for (const auto &change : std::vector<std::pair<double, double>>{ { 1.0, 0.0 }, { 1.3, -0.05 } })
        {
            SCOPED_TRACE(c.model + " " + c.fileName + gmx::formatString(" scale %g step %g", change.first, change.second));
            const auto uni  = generateWithFixedCharges(c.model, c.fileName, c.qtotal, FixedCharges::Uniform,
                                                       change.first, change.second);
            const auto atom = generateWithFixedCharges(c.model, c.fileName, c.qtotal, FixedCharges::Atom,
                                                       change.first, change.second);
            ASSERT_FALSE(atom.q.empty());
            ASSERT_EQ(uni.q.size(), atom.q.size());
            EXPECT_TRUE(uni.sqeOnGpu);
            EXPECT_TRUE(atom.sqeOnGpu);
            // Nothing is assigned with the uniform treatment
            EXPECT_EQ(0, uni.nassigned);
            EXPECT_GT(atom.nassigned, 0);
            EXPECT_EQ(c.weights, atom.nweight > 0);
            double largest = 0;
            for (size_t i = 0; i < atom.q.size(); i++)
            {
                EXPECT_EQ(0.0, uni.gpuShift[i]);
                EXPECT_NEAR(uni.q[i] + atom.gpuShift[i], atom.q[i], toler) << "particle " << i;
                largest = std::max(largest, std::abs(atom.gpuShift[i]));
            }
            EXPECT_GT(largest, 0.01);
        }
    }
    // Without fixed charges there is nothing to assign
    const auto none = generateWithFixedCharges("ACS-g4", "1-butanol.pdb", { 0 }, FixedCharges::Atom, 1.0);
    EXPECT_TRUE(none.sqeOnGpu);
    EXPECT_EQ(0, none.nassigned);
}

/* Test: The weights of a virtual site at a fixed distance or angle depend
 * on the positions of the atoms, so they are not functions of the force
 * field parameters only, and with the fixed charges assigned to the atoms
 * the processor generates the charges of compounds with such sites.
 */
TEST(FixedChargesTest, GpuNotWithPositionDependentWeights)
{
    for (const auto &model : { "ACS-v3fad", "ACS-v3fds" })
    {
        SCOPED_TRACE(model);
        const auto uni  = generateWithFixedCharges(model, "water_dimer.pdb", { 0, 0 }, FixedCharges::Uniform, 1.0);
        const auto atom = generateWithFixedCharges(model, "water_dimer.pdb", { 0, 0 }, FixedCharges::Atom, 1.0);
        ASSERT_FALSE(atom.q.empty());
        EXPECT_TRUE(uni.sqeOnGpu);
        EXPECT_FALSE(atom.sqeOnGpu);
    }
}

/* Test: With SQE the bond transfers are the same for both treatments of
 * the fixed charges, so the net charges of the atoms are those of the
 * uniform treatment with the sum of the fixed charges taken out of the
 * uniform shift: the generated charge plus the fixed charge of the compound
 * divided by its number of atoms.
 */
TEST(FixedChargesTest, SqeNetChargesFromUniform)
{
    const double toler = GMX_DOUBLE ? 1e-9 : 2e-4;
    const auto   atom  = generateWithFixedCharges("ACS-pg2", "1-butanol.pdb", { 0 }, FixedCharges::Atom, 1.0);
    const auto   uni   = generateWithFixedCharges("ACS-pg2", "1-butanol.pdb", { 0 }, FixedCharges::Uniform, 1.0);
    ASSERT_FALSE(atom.q.empty());
    ASSERT_EQ(atom.q.size(), uni.q.size());
    double qfixed = 0;
    size_t natom  = 0;
    for (size_t i = 0; i < uni.q.size(); i++)
    {
        if (ActParticle::Atom == uni.ptype[i])
        {
            natom += 1;
        }
        else
        {
            qfixed += uni.q[i];
            // The fixed charges are what the force field has
            EXPECT_DOUBLE_EQ(uni.q[i], atom.q[i]);
        }
    }
    ASSERT_GT(natom, 0);
    EXPECT_LT(qfixed, -1);
    for (size_t i = 0; i < uni.q.size(); i++)
    {
        if (ActParticle::Atom == uni.ptype[i])
        {
            EXPECT_NEAR(uni.q[i] + qfixed/natom, atom.net[i], toler);
        }
    }
}

/* Test: With the fixed charges assigned to the atoms the dipole does not
 * depend on where the virtual site of water is, since its charge is taken
 * from the atoms with the weights that give its position. With the uniform
 * treatment the dipole follows the site.
 */
TEST(FixedChargesTest, DipoleIndependentOfVsitePosition)
{
    const double toler = GMX_DOUBLE ? 1e-9 : 2e-4;
    const std::vector<double> qtotal = { 0, 0 };
    const auto atom1 = generateWithFixedCharges("water_hyperpol1", "water_dimer.pdb", qtotal, FixedCharges::Atom, 1.0);
    const auto atom2 = generateWithFixedCharges("water_hyperpol1", "water_dimer.pdb", qtotal, FixedCharges::Atom, 1.0, -0.1);
    ASSERT_FALSE(atom1.q.empty());
    EXPECT_GT(largestDifference(atom1.q, atom2.q), 0.01);
    EXPECT_LT(largestDifference(atom1.net, atom2.net), toler);
    const auto uni1 = generateWithFixedCharges("water_hyperpol1", "water_dimer.pdb", qtotal, FixedCharges::Uniform, 1.0);
    const auto uni2 = generateWithFixedCharges("water_hyperpol1", "water_dimer.pdb", qtotal, FixedCharges::Uniform, 1.0, -0.1);
    double datom = 0, duni = 0;
    for (int m = 0; m < DIM; m++)
    {
        datom = std::max(datom, std::abs(static_cast<double>(atom1.dipole[m] - atom2.dipole[m])));
        duni  = std::max(duni, std::abs(static_cast<double>(uni1.dipole[m] - uni2.dipole[m])));
    }
    EXPECT_LT(datom, toler);
    EXPECT_GT(duni, 0.001);
}

/* Test: SQE for a compound with a bond that has no bond charge correction,
 * which cannot be swapped, is not supported, rather than done with zero
 * corrections for all bonds.
 */
TEST(AcmBondCorrectionTest, MissingBondCorrection)
{
    ForceField pd;
    readForceField(gmx::test::TestFileManager::getInputFilePath("forcefields/ACS-g4.xml"), &pd);
    ASSERT_EQ(ChargeGenerationAlgorithm::SQE, pd.chargeGenerationAlgorithm());
    auto &bcc = pd.findForcesConst(InteractionType::BONDCORRECTIONS);
    ASSERT_EQ(CanSwap::No, bcc.canSwap());
    butanolSQE(&pd, true);
    // Remove the corrections of the O-H bond in either order
    auto   *params  = pd.findForces(InteractionType::BONDCORRECTIONS)->parameters();
    size_t  nerased = 0;
    for (auto it = params->begin(); it != params->end(); )
    {
        auto atoms = it->first.atoms();
        if ((atoms[0] == "h_z" && atoms[1] == "o3_z") || (atoms[0] == "o3_z" && atoms[1] == "h_z"))
        {
            it = params->erase(it);
            nerased++;
        }
        else
        {
            ++it;
        }
    }
    ASSERT_GT(nerased, 0u);
    butanolSQE(&pd, false);
}
}

// ============================================================
// Charges copied from a charge map, see train_ff -charges
// ============================================================

/*! \brief Methanol and water with the polarizable ACS-pg2, which has shells
 * \param[in] mol The molecule to fill
 */
static void methanolWater(ACTMol *mol)
{
    auto pd = getForceField("ACS-pg2");
    MsgHandler msghandler;
    msghandler.setPrintLevel(ACTStatus::Fatal);
    std::vector<MolProp> molprops;
    double qtot = 0;
    importFile(&msghandler, pd, gmx::test::TestFileManager::getInputFilePath("molecules/methanol-water.sdf"),
               &molprops, "minimum", JobType::OPT, false, &qtot, true);
    ASSERT_TRUE(msghandler.ok());
    mol->Merge(&molprops[0]);
    mol->setChargesFromForceField(false);
    mol->GenerateTopology(&msghandler, pd, missingParameters::Ignore);
    ASSERT_TRUE(msghandler.ok());
}

//! \return A charge map with all particles of each fragment, with charges that differ per particle
static ChargeMap chargeMapOf(const FragmentHandler &fh)
{
    ChargeMap qmap;
    for (size_t f = 0; f < fh.topologies().size(); f++)
    {
        std::vector<std::pair<Identifier, double>> q;
        const auto &atoms = fh.topologies()[f].atoms();
        for (size_t a = 0; a < atoms.size(); a++)
        {
            q.emplace_back(atoms[a].id(), 0.125*(f + 1) + 0.0625*a);
        }
        qmap.insert({ fh.ids()[f], q });
    }
    return qmap;
}

// Test: All particles, including shells, get the charges of the map, which are then fixed
TEST(ChargeMapTest, CopiesAllParticles)
{
    ACTMol mol;
    methanolWater(&mol);
    auto *fh   = mol.fragmentHandler();
    auto  qmap = chargeMapOf(*fh);
    bool  hasShell = false;
    for (const auto &a : fh->topologies()[0].atoms())
    {
        hasShell = hasShell || a.pType() == ActParticle::Shell;
    }
    EXPECT_TRUE(hasShell);
    MsgHandler msghandler;
    msghandler.setPrintLevel(ACTStatus::Fatal);
    mol.setCharges(&msghandler, qmap);
    EXPECT_TRUE(msghandler.ok());
    EXPECT_TRUE(fh->fixedCharges());
    for (size_t f = 0; f < fh->topologies().size(); f++)
    {
        const auto &atoms = fh->topologies()[f].atoms();
        const auto &q     = qmap[fh->ids()[f]];
        for (size_t a = 0; a < atoms.size(); a++)
        {
            EXPECT_DOUBLE_EQ(q[a].second, atoms[a].charge()) << "fragment " << f << " particle " << a;
            EXPECT_DOUBLE_EQ(q[a].second, mol.atomsConst()[fh->atomStart()[f] + a].charge());
        }
    }
}

// Test: A compound that is not in the map is an error, and the charges are not fixed
TEST(ChargeMapTest, MissingCompoundIsError)
{
    ACTMol mol;
    methanolWater(&mol);
    auto *fh   = mol.fragmentHandler();
    auto  qmap = chargeMapOf(*fh);
    qmap.erase(fh->ids()[1]);
    MsgHandler msghandler;
    msghandler.setPrintLevel(ACTStatus::Fatal);
    mol.setCharges(&msghandler, qmap);
    EXPECT_FALSE(msghandler.ok());
    EXPECT_FALSE(fh->fixedCharges());
    EXPECT_EQ(1u, msghandler.warningCount(ACTMessage::NoMolpropCharges));
}

// Test: Particles in another order than in the map are an error
TEST(ChargeMapTest, ParticleMismatchIsError)
{
    ACTMol mol;
    methanolWater(&mol);
    auto *fh   = mol.fragmentHandler();
    auto  qmap = chargeMapOf(*fh);
    auto &q    = qmap[fh->ids()[0]];
    std::reverse(q.begin(), q.end());
    MsgHandler msghandler;
    msghandler.setPrintLevel(ACTStatus::Fatal);
    mol.setCharges(&msghandler, qmap);
    EXPECT_FALSE(msghandler.ok());
    EXPECT_FALSE(fh->fixedCharges());
}

// Test: A map with another number of particles, such as one without shells, is an error
TEST(ChargeMapTest, ParticleCountIsError)
{
    ACTMol mol;
    methanolWater(&mol);
    auto *fh   = mol.fragmentHandler();
    auto  qmap = chargeMapOf(*fh);
    qmap[fh->ids()[1]].pop_back();
    MsgHandler msghandler;
    msghandler.setPrintLevel(ACTStatus::Fatal);
    mol.setCharges(&msghandler, qmap);
    EXPECT_FALSE(msghandler.ok());
    EXPECT_FALSE(fh->fixedCharges());
}

}
