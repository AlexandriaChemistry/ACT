/*
 * This source file is part of the Alexandria Chemistry Toolkit.
 *
 * Copyright (C) 2024-2026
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
 * Tests of the polarization of one atom with a shell in an electric field
 * against the equations.
 *
 * \ingroup group_forces_tests
 */
#include "actpre.h"

#include <cmath>
#include <cstddef>
#include <gtest/gtest.h>
#include <map>
#include <string>
#include <vector>

#include "act/basics/act_particle.h"
#include "act/basics/interactiontype.h"
#include "act/basics/msg_handler.h"
#include "act/forcefield/forcefield.h"
#include "act/forcefield/forcefield_xml.h"
#include "act/forces/forcecomputer.h"
#include "act/import/import.h"
#include "act/molprop/molprop.h"
#include "act/qgen/qtype.h"
#include "act/topology/actmol.h"
#include "gromacs/math/units.h"
#include "gromacs/math/vectypes.h"
#include "testutils/testasserts.h"
#include "testutils/testfilemanager.h"

namespace alexandria
{

namespace
{

//! The polarizability of the ion in nm^3
const double ionAlpha = 3.5e-3;
//! The same in the unit of the force field, cubic Angstrom
const double ionAlphaAngstrom3 = 3.5;

/*! \brief A chloride ion with a shell
 * The polarization of the shell is set here, the force field has no
 * trained value.
 */
class ChlorideIon
{
public:
    //! The force field
    ForceField             pd;
    //! The ion
    ACTMol                 mol;
    //! The coordinates
    std::vector<gmx::RVec> x;
    //! The indices of the atom and its shell
    size_t                 atom = 0, shell = 0;
    //! The charge of the shell
    double                 qshell = 0;
    //! Whether the ion could be made
    bool                   ok = false;

    /*! \brief Constructor
     * \param[in] fchyper The force constant of the quartic term in kJ/mol nm^4
     * \param[in] rhyper  The distance beyond which that term acts in nm
     */
    ChlorideIon(double fchyper, double rhyper)
    {
        readForceField(gmx::test::TestFileManager::getInputFilePath("forcefields/PG-pol-ions.xml"), &pd);
        auto *pol = pd.findForces(InteractionType::POLARIZATION);
        for (auto &plist : *pol->parameters())
        {
            if (plist.first.id() == "Cl-_s")
            {
                plist.second.find("alpha")->second.forceSetValue(ionAlphaAngstrom3);
                plist.second.find("fchyper")->second.forceSetValue(fchyper);
                plist.second.find("rhyper")->second.forceSetValue(rhyper);
            }
        }
        MsgHandler msghandler;
        msghandler.setPrintLevel(ACTStatus::Warning);
        std::vector<MolProp> molprops;
        double               qtot = -1;
        importFile(&msghandler, &pd, gmx::test::TestFileManager::getInputFilePath("molecules/chloride.xyz"),
                   &molprops, "minimum", JobType::OPT, true, &qtot, false);
        EXPECT_TRUE(msghandler.ok());
        if (!msghandler.ok() || molprops.empty())
        {
            return;
        }
        mol.Merge(&molprops[0]);
        mol.GenerateTopology(&msghandler, &pd, missingParameters::Ignore);
        EXPECT_TRUE(msghandler.ok());
        if (!msghandler.ok())
        {
            return;
        }
        const ForceComputer    forceComp;
        std::vector<gmx::RVec> forces(mol.atomsConst().size());
        x = mol.xOriginal();
        mol.generateCharges(&msghandler, &pd, &forceComp, pd.chargeGenerationAlgorithm(), &x, &forces);
        EXPECT_TRUE(msghandler.ok());
        const auto &atoms = mol.atomsConst();
        double      total = 0;
        int         nshell = 0;
        for (size_t i = 0; i < atoms.size(); i++)
        {
            // With the second charge of the atom
            total += atoms[i].charge() + atoms[i].chargeVS();
            if (ActParticle::Shell == atoms[i].pType())
            {
                shell  = i;
                qshell = atoms[i].charge();
                nshell++;
            }
            else if (ActParticle::Atom == atoms[i].pType())
            {
                atom = i;
            }
        }
        EXPECT_EQ(1, nshell);
        EXPECT_NEAR(-1, total, 1e-8);
        ok = msghandler.ok() && 1 == nshell;
    }

    /*! \brief The position of the shell relative to the atom in a field
     * \param[in] field The field in V/nm
     * \return the displacement in nm
     */
    gmx::DVec displacement(const gmx::RVec &field)
    {
        const ForceComputer               forceComp(1e-14, 200, 1.0);
        std::vector<gmx::RVec>            forces(x.size());
        std::vector<gmx::RVec>            coords = x;
        std::map<InteractionType, double> energies;
        forceComp.compute(nullptr, &pd, mol.topology(), &coords, &forces, &energies, field);
        gmx::DVec d;
        for (int m = 0; m < DIM; m++)
        {
            d[m] = static_cast<double>(coords[shell][m]) - coords[atom][m];
        }
        return d;
    }
};

/* Test: The polarizability of one atom with a shell is the alpha of the
 * force field, in all directions, since the force constant of the shell
 * is q^2/(4 pi epsilon0 alpha) and the induced dipole is the charge of the
 * shell times its displacement.
 */
TEST(PolarizabilityTest, OneAtomHasThePolarizabilityOfTheForceField)
{
    ChlorideIon ion(0, 0);
    ASSERT_TRUE(ion.ok);
    MsgHandler          msghandler;
    const ForceComputer forceComp(1e-14, 200, 1.0);
    QtypeProps          qp(qPropertyType::ACM, ion.mol.atomsConst(), ion.x);
    qp.initializeMoments();
    qp.calcPolarizability(&msghandler, &ion.pd, ion.mol.topology(), &forceComp);
    ASSERT_TRUE(qp.hasPolarizability());
    const auto   alpha = qp.polarizabilityTensor();
    const double toler = gmx::test::precisionTolerance(1e-8, 2e-5)*ionAlpha;
    for (int m = 0; m < DIM; m++)
    {
        for (int n = 0; n < DIM; n++)
        {
            EXPECT_NEAR(m == n ? ionAlpha : 0, alpha[m][n], toler) << m << " " << n;
        }
    }
    EXPECT_NEAR(ionAlpha, qp.isotropicPolarizability(), toler);
    EXPECT_NEAR(0, qp.anisotropicPolarizability(), 10*toler);
}

/* Test: In a field E the shell moves until the force of its spring,
 * k d with k = q^2/(4 pi epsilon0 alpha), is the force of the field
 * q E, in the direction of the field for a positive charge. The
 * displacement is proportional to the field.
 */
TEST(PolarizabilityTest, ShellDisplacementInField)
{
    ChlorideIon ion(0, 0);
    ASSERT_TRUE(ion.ok);
    ASSERT_LT(ion.qshell, 0);
    const double k = ONE_4PI_EPS0*ion.qshell*ion.qshell/ionAlpha;
    // The directions of the field as unit vectors
    const std::vector<gmx::DVec> directions = {
        { 1, 0, 0 }, { 0, 0, 1 }, { 2.0/7.0, -3.0/7.0, 6.0/7.0 }
    };
    for (double efield : { 0.5, 2.0, 10.0 })
    {
        for (const auto &u : directions)
        {
            const gmx::RVec field = { static_cast<real>(efield*u[XX]), static_cast<real>(efield*u[YY]),
                                      static_cast<real>(efield*u[ZZ]) };
            const auto      d     = ion.displacement(field);
            const double    dref  = FIELDFAC*ion.qshell*efield/k;
            for (int m = 0; m < DIM; m++)
            {
                EXPECT_NEAR(dref*u[m], d[m], gmx::test::precisionTolerance(1e-9, 2e-5)*std::abs(dref))
                    << "field " << efield << " V/nm, component " << m;
            }
        }
    }
}

/* Test: With a quartic term k2 (d - rh)^4 beyond the distance rh the
 * displacement d of the shell solves k d + 4 k2 (d - rh)^3 = |q| E.
 * In a weak field the shell stays within rh and nothing changes.
 */
TEST(PolarizabilityTest, HyperpolarizableShellDisplacement)
{
    const double k2 = 5e10, rh = 0.002;
    ChlorideIon  ion(k2, rh);
    ASSERT_TRUE(ion.ok);
    const double k  = ONE_4PI_EPS0*ion.qshell*ion.qshell/ionAlpha;
    for (double efield : { 2.0, 20.0, 60.0 })
    {
        const double force    = FIELDFAC*std::abs(ion.qshell)*efield;
        const double harmonic = force/k;
        // Bisection, the left hand side increases with d
        double       lo = 0, hi = harmonic;
        for (int iter = 0; iter < 200; iter++)
        {
            const double mid = 0.5*(lo + hi);
            const double lhs = k*mid + (mid > rh ? 4*k2*(mid - rh)*(mid - rh)*(mid - rh) : 0);
            (lhs < force ? lo : hi) = mid;
        }
        const double dref = 0.5*(lo + hi);
        const auto   d    = ion.displacement({ 0, 0, static_cast<real>(efield) });
        // The shell has a negative charge and moves against the field
        EXPECT_NEAR(-dref, d[ZZ], gmx::test::precisionTolerance(1e-8, 5e-5)*dref) << "field " << efield;
        EXPECT_NEAR(0, d[XX], 1e-9);
        EXPECT_NEAR(0, d[YY], 1e-9);
        if (harmonic < rh)
        {
            EXPECT_DOUBLE_EQ(harmonic, dref);
        }
        else
        {
            // The quartic term holds the shell back, here by more than 1%
            EXPECT_LT(dref, 0.99*harmonic);
            EXPECT_GT(dref, rh);
        }
    }
}

} // namespace

} // namespace alexandria
