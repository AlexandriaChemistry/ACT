/*
 * This source file is part of the Alexandria program.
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
 * Implements part of the alexandria program.
 * \author David van der Spoel <david.vanderspoel@icm.uu.se>
 */
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <gtest/gtest.h>
#include <string>
#include <vector>

#include "act/basics/act_particle.h"
#include "act/basics/interactiontype.h"
#include "act/basics/msg_handler.h"
#include "act/constraints/shake.h"
#include "act/forcefield/forcefield.h"
#include "act/forcefield/forcefield_parametername.h"
#include "act/forcefield/potential.h"
#include "act/forces/forcecomputer.h"
#include "act/forces/forcecomputerutils.h"
#include "act/testutils/actmol_util.h"
#include "act/testutils/forcefield_utils.h"
#include "act/topology/actmol.h"
#include "act/topology/topology.h"
#include "gromacs/math/vec.h"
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

class ConstraintsTest : public gmx::test::CommandLineTestBase
{
protected:
    gmx::test::TestReferenceChecker checker_;
    
    ConstraintsTest () : checker_(this->rootChecker())
    {
        const auto tolerance = gmx::test::relativeToleranceAsFloatingPoint(1.0, GMX_DOUBLE ? 1e-10 : 1e-6);
        checker_.setDefaultTolerance(tolerance);
    }
    
    // Static initiation, only run once every test.
    static void SetUpTestCase()
    {
    }
    
    void testConstrainer(const std::string &molname,
                         ConstraintType     ctype,
                         int                maxiter,
                         double             toler,
                         double             invdt,
                         const std::string &ffName = "PC+GV-elec")
    {
        auto               *pd = getForceField(ffName);
        Constrainer         ccc(maxiter, toler, invdt);
        ForceComputer       forceComp;
        std::vector<ACTMol> mps;
        MsgHandler msghandler;
        msghandler.setPrintLevel(ACTStatus::Warning);
        std::string dirmolname("molecules/");
        dirmolname += molname;
        const auto dataName = gmx::test::TestFileManager::getInputFilePath(dirmolname);
        initACTMol(&msghandler, dataName, pd, &forceComp, &mps);
        const gmx::RVec     vZero = { 0, 0, 0 };
        int isign                 = 0;
        std::vector<double> signs = { 0.3, 0.7, -0.6, -0.9, 0.5 };
        for(auto &mol: mps)
        {
            checker_.checkString(mol.getMolname(), "molname");
            std::vector<gmx::RVec> coords = mol.xOriginal();
            ccc.makeConstraints(&msghandler, ctype, pd, mol.topology(), coords);
            if (ConstraintType::Bonds != ctype)
            {
                checker_.checkInt64(ccc.numBondConstraints(), "bond constraints");
                checker_.checkInt64(ccc.numAngleConstraints(), "angle constraints");
                checker_.checkInt64(ccc.numRedundantAngles(), "redundant angles");
            }
            std::vector<gmx::RVec> velocities(coords.size(), vZero);
            auto atoms = mol.topology()->atoms();
            for(size_t i = 0; i < atoms.size(); i++)
            {
                if (atoms[i].pType() == ActParticle::Atom)
                {
                    for(int m = 0; m < DIM; m++)
                    {
                        coords[i][m]    += 0.002*signs[isign];
                        velocities[i][m] = 0.1*signs[isign];
                        isign            = (isign+1) % signs.size();
                    }
                }
            }
            checker_.checkSequence(coords.begin(), coords.end(), "coordinates before");
            int error = ccc.shake(&msghandler, &coords);
            EXPECT_TRUE(error == 0);
            if (error == 0)
            {
                checker_.checkSequence(coords.begin(), coords.end(), "coordinates after");
            }
            // All distances should be at their constrained values
            auto &pairs = ccc.pairs();
            for(size_t ll = 0; ll < pairs.size(); ll++)
            {
                rvec dx;
                rvec_sub(coords[pairs[ll][0]], coords[pairs[ll][1]], dx);
                EXPECT_NEAR(ccc.length(ll), norm(dx), 2*toler*ccc.length(ll)) << "constraint " << ll;
            }
            if (ConstraintType::Angles == ctype && ccc.numRedundantAngles() == 0)
            {
                // Without redundant constraints all angles are at their reference values
                auto crossBond = (Potential::CROSS_BOND_ANGLES ==
                                  pd->findForcesConst(InteractionType::ANGLES).potential());
                for(const auto &a : mol.topology()->entry(InteractionType::ANGLES))
                {
                    auto &ind = a->atomIndices();
                    rvec  r_ij, r_kj;
                    real  costh;
                    auto  theta = bond_angle(coords[ind[0]], coords[ind[1]], coords[ind[2]],
                                             r_ij, r_kj, &costh);
                    auto &p     = a->params();
                    if (crossBond)
                    {
                        // No angle parameter: the angle of a triangle with
                        // the reference lengths of the bonds and of the
                        // distance of the outer atoms
                        double r1e = p[cbaR1E], r2e = p[cbaR2E], r3e = p[cbaR3E];
                        EXPECT_NEAR(std::acos((r1e*r1e + r2e*r2e - r3e*r3e)/(2*r1e*r2e)), theta, 1e-3);
                    }
                    else
                    {
                        EXPECT_NEAR(p[angleANGLE], theta, 1e-3);
                    }
                }
            }
            checker_.checkSequence(velocities.begin(), velocities.end(), "velocities before");
            error = ccc.rattle(&msghandler, coords, &velocities);
            EXPECT_TRUE(error == 0);
            if (error == 0)
            {
                checker_.checkSequence(velocities.begin(), velocities.end(), "velocities after");
            }
            // No relative velocity along the constraints, within the
            // tolerance of rattle, which is relative to the change of
            // the distance in one time step.
            for(size_t ll = 0; ll < pairs.size(); ll++)
            {
                rvec dx, dv;
                rvec_sub(coords[pairs[ll][0]], coords[pairs[ll][1]], dx);
                rvec_sub(velocities[pairs[ll][0]], velocities[pairs[ll][1]], dv);
                EXPECT_NEAR(0, iprod(dx, dv)/norm(dx), 2*toler*ccc.length(ll)*invdt) << "constraint " << ll;
            }
        }
    }
    
    static void TearDownTestCase()
    {
    }
};

TEST_F (ConstraintsTest, Water) 
{
    testConstrainer("water-3-oep.log.pdb", ConstraintType::Bonds, 100, 1e-4, 1000);
}

TEST_F (ConstraintsTest, Acetate) 
{
    testConstrainer("acetate.sdf", ConstraintType::Bonds, 1000, 1e-4, 1000);
}

TEST_F (ConstraintsTest, WaterAngles) 
{
    testConstrainer("water-3-oep.log.pdb", ConstraintType::Angles, 100, 1e-4, 1000);
}

TEST_F (ConstraintsTest, AcetateAngles) 
{
    testConstrainer("acetate.sdf", ConstraintType::Angles, 1000, 1e-4, 1000);
}

TEST_F (ConstraintsTest, MethanethiolAngles) 
{
    testConstrainer("methanethiol.sdf", ConstraintType::Angles, 1000, 1e-4, 1000);
}

TEST_F (ConstraintsTest, WaterCrossBondAngles) 
{
    // https://github.com/AlexandriaChemistry/ACT/issues/1670
    testConstrainer("water-3-oep.log.pdb", ConstraintType::Angles, 100, 1e-4, 1000, "TIP4P-Flex");
}

TEST_F (ConstraintsTest, NoConstraints) 
{
    testConstrainer("acetate.sdf", ConstraintType::No, 1000, 1e-4, 1000);
}

//! \brief Load a molecule with a force field for the constraint tests
static void loadMolecule(ForceField          *pd,
                         const std::string   &molname,
                         std::vector<ACTMol> *mps)
{
    ForceComputer forceComp;
    MsgHandler    msghandler;
    msghandler.setPrintLevel(ACTStatus::Warning);
    const auto dataName = gmx::test::TestFileManager::getInputFilePath("molecules/" + molname);
    initACTMol(&msghandler, dataName, pd, &forceComp, mps);
}

TEST(ConstrainerTest, ProjectForces)
{
    auto               *pd  = getForceField("PC+GV-elec");
    std::vector<ACTMol> mps;
    loadMolecule(pd, "acetate.sdf", &mps);
    ASSERT_EQ(1u, mps.size());
    const auto         &mol = mps[0];
    // Bond lengths within a relative tolerance that single precision allows
    Constrainer         ccc(100, gmx::test::precisionTolerance(1e-8, 1e-6), 1);
    auto        coords = mol.xOriginal();
    ccc.makeConstraints(nullptr, ConstraintType::Angles, pd, mol.topology(), coords);
    ASSERT_EQ(0, ccc.shake(nullptr, &coords));
    std::vector<gmx::RVec> forces(coords.size());
    for(size_t i = 0; i < forces.size(); i++)
    {
        for(int m = 0; m < DIM; m++)
        {
            forces[i][m] = std::sin(1.0 + 3*i + m);
        }
    }
    ASSERT_EQ(0, ccc.projectForces(nullptr, coords, &forces));
    // The accelerations do not change the constrained distances
    auto &atoms = mol.topology()->atoms();
    for(size_t c = 0; c < ccc.numConstraints(); c++)
    {
        auto  &p = ccc.pairs()[c];
        rvec   dx, ai, aj, da;
        rvec_sub(coords[p[0]], coords[p[1]], dx);
        svmul(atoms[p[0]].invmass(), forces[p[0]], ai);
        svmul(atoms[p[1]].invmass(), forces[p[1]], aj);
        rvec_sub(ai, aj, da);
        // In single precision relative to the products of the vectors
        EXPECT_NEAR(0, iprod(dx, da),
                    gmx::test::precisionTolerance(1e-10, 1e-6*norm(dx)*(norm(ai) + norm(aj)))) << "constraint " << c;
    }
    // Projecting again does not change anything. In single precision it
    // removes what the rounding of the forces left along the constraints,
    // which the coupling of the angle constraints amplifies, relative to
    // the largest force.
    auto forces2 = forces;
    ASSERT_EQ(0, ccc.projectForces(nullptr, coords, &forces2));
    double fmax = 0;
    for(const auto &f : forces)
    {
        for(int m = 0; m < DIM; m++)
        {
            fmax = std::max(fmax, std::abs(static_cast<double>(f[m])));
        }
    }
    for(size_t i = 0; i < forces.size(); i++)
    {
        for(int m = 0; m < DIM; m++)
        {
            EXPECT_NEAR(forces[i][m], forces2[i][m], gmx::test::precisionTolerance(1e-10, 1e-5*fmax));
        }
    }
}

TEST(ConstrainerTest, Frozen)
{
    auto               *pd  = getForceField("PC+GV-elec");
    std::vector<ACTMol> mps;
    loadMolecule(pd, "acetate.sdf", &mps);
    ASSERT_EQ(1u, mps.size());
    const auto         &mol = mps[0];
    // Bond lengths within a relative tolerance that single precision allows
    double              toler = gmx::test::precisionTolerance(1e-8, 1e-6);
    Constrainer         ccc(100, toler, 1);
    auto        coords = mol.xOriginal();
    ccc.makeConstraints(nullptr, ConstraintType::Bonds, pd, mol.topology(), coords);
    // Freeze the two carbons, the bond between them is not constrained anymore
    ccc.setFrozen({ 0, 1 });
    EXPECT_EQ(5u, ccc.numConstraints());
    auto xfrozen = coords;
    ASSERT_EQ(0, ccc.shake(nullptr, &coords));
    for(int i : { 0, 1 })
    {
        for(int m = 0; m < DIM; m++)
        {
            EXPECT_EQ(xfrozen[i][m], coords[i][m]);
        }
    }
    for(size_t c = 0; c < ccc.numConstraints(); c++)
    {
        auto &p = ccc.pairs()[c];
        rvec  dx;
        rvec_sub(coords[p[0]], coords[p[1]], dx);
        EXPECT_NEAR(ccc.length(c), norm(dx), toler*ccc.length(c));
    }
}

/*! \brief The sums of mass times a change, and of its moment around the origin
 * \param[in]  mass   The masses
 * \param[in]  x      The positions for the moment
 * \param[in]  before The values before
 * \param[in]  after  The values after
 * \param[out] sum    sum_i m_i (after_i - before_i)
 * \param[out] moment sum_i m_i x_i cross (after_i - before_i)
 * \param[out] scale  sum_i m_i |after_i - before_i|
 */
template <typename X, typename V>
static void changeSums(const std::vector<double> &mass,
                       const std::vector<X>      &x,
                       const std::vector<V>      &before,
                       const std::vector<V>      &after,
                       gmx::DVec                 *sum,
                       gmx::DVec                 *moment,
                       double                    *scale)
{
    *sum    = { 0, 0, 0 };
    *moment = { 0, 0, 0 };
    *scale  = 0;
    for (size_t i = 0; i < mass.size(); i++)
    {
        double d[DIM], xi[DIM], d2 = 0;
        for (int m = 0; m < DIM; m++)
        {
            d[m]       = static_cast<double>(after[i][m]) - before[i][m];
            xi[m]      = x[i][m];
            (*sum)[m] += mass[i]*d[m];
            d2        += d[m]*d[m];
        }
        (*moment)[XX] += mass[i]*(xi[YY]*d[ZZ] - xi[ZZ]*d[YY]);
        (*moment)[YY] += mass[i]*(xi[ZZ]*d[XX] - xi[XX]*d[ZZ]);
        (*moment)[ZZ] += mass[i]*(xi[XX]*d[YY] - xi[YY]*d[XX]);
        *scale        += mass[i]*std::sqrt(d2);
    }
}

/* Test: SHAKE and RATTLE as molecular dynamics uses them. The reference
 * coordinates satisfy the constraints, the coordinates after a step
 * without constraints do not. The forces of the constraints act along the
 * constrained pairs in the reference coordinates, in opposite directions
 * on the two atoms, so they change neither the momentum, sum m dx = 0,
 * nor the angular momentum, sum m x_ref cross dx = 0. The velocities
 * change by the displacements divided by the time step. RATTLE then
 * removes the velocities along the constraints with sum m dv = 0 and
 * sum m x cross dv = 0. For bonds and angles, also in rings, with real
 * coordinates and with coordinates in double precision, which are
 * constrained to a tolerance below the precision of single.
 */
TEST(ConstrainerTest, ShakeAndRattleAsInDynamics)
{
    struct Case
    {
        const char    *file;
        ConstraintType ctype;
    };
    auto *pd = getForceField("ACS-g1");
    for (const auto &c : { Case{ "water-3-oep.log.pdb", ConstraintType::Bonds },
                           Case{ "water-3-oep.log.pdb", ConstraintType::Angles },
                           Case{ "acetone.sdf", ConstraintType::Bonds },
                           Case{ "acetone.sdf", ConstraintType::Angles },
                           Case{ "uracil.sdf", ConstraintType::Bonds },
                           Case{ "uracil.sdf", ConstraintType::Angles },
                           Case{ "pyridine.sdf", ConstraintType::Angles } })
    {
        std::vector<ACTMol> mps;
        loadMolecule(pd, c.file, &mps);
        ASSERT_EQ(1u, mps.size());
        const auto &mol   = mps[0];
        const auto &atoms = mol.topology()->atoms();
        std::vector<double> mass;
        for (const auto &a : atoms)
        {
            ASSERT_EQ(ActParticle::Atom, a.pType());
            mass.push_back(a.mass());
        }
        const double invdt = 1000;
        for (bool doublePrecision : { false, true })
        {
            SCOPED_TRACE(gmx::formatString("%s %s%s", c.file, constraintTypeToString(c.ctype).c_str(),
                                           doublePrecision ? " double precision coordinates" : ""));
            const double toler = doublePrecision ? 1e-12 : gmx::test::precisionTolerance(1e-10, 1e-5);
            Constrainer  ccc(200, toler, invdt);
            MsgHandler   msghandler;
            msghandler.setPrintLevel(ACTStatus::Warning);
            auto         reference = mol.xOriginal();
            ccc.makeConstraints(&msghandler, c.ctype, pd, mol.topology(), reference);
            ASSERT_GT(ccc.numConstraints(), 0u);
            std::vector<gmx::DVec> dreference;
            if (doublePrecision)
            {
                for (const auto &r : reference)
                {
                    dreference.emplace_back(r[XX], r[YY], r[ZZ]);
                }
                ASSERT_EQ(0, ccc.shakeDouble(&msghandler, dreference, &dreference));
            }
            else
            {
                ASSERT_EQ(0, ccc.shake(&msghandler, &reference));
            }
            // A step without constraints
            std::vector<gmx::RVec> velocities(atoms.size());
            auto                   positions  = reference;
            auto                   dpositions = dreference;
            for (size_t i = 0; i < atoms.size(); i++)
            {
                for (int m = 0; m < DIM; m++)
                {
                    velocities[i][m] = 0.6*std::sin(1.0 + 3*i + m);
                    if (doublePrecision)
                    {
                        dpositions[i][m] += velocities[i][m]/invdt;
                    }
                    else
                    {
                        positions[i][m] += velocities[i][m]/invdt;
                    }
                }
            }
            const auto unconstrained  = positions;
            const auto dunconstrained = dpositions;
            const auto vbefore        = velocities;
            gmx::DVec  sum, moment;
            double     scale;
            if (doublePrecision)
            {
                ASSERT_EQ(0, ccc.shakeDouble(&msghandler, dreference, &dpositions));
                changeSums(mass, dreference, dunconstrained, dpositions, &sum, &moment, &scale);
            }
            else
            {
                ASSERT_EQ(0, ccc.shake(&msghandler, reference, &positions, &velocities));
                changeSums(mass, reference, unconstrained, positions, &sum, &moment, &scale);
                // The velocities change by the displacements over the time step
                for (size_t i = 0; i < atoms.size(); i++)
                {
                    for (int m = 0; m < DIM; m++)
                    {
                        const double dx = static_cast<double>(positions[i][m]) - unconstrained[i][m];
                        EXPECT_NEAR(vbefore[i][m] + dx*invdt, velocities[i][m],
                                    gmx::test::precisionTolerance(1e-9, 2e-4)) << "atom " << i;
                    }
                }
            }
            // The constraints did something
            EXPECT_GT(scale, 1e-4);
            const double sumToler = (doublePrecision ? 1e-9 : gmx::test::precisionTolerance(1e-9, 1e-3))*scale;
            for (int m = 0; m < DIM; m++)
            {
                EXPECT_NEAR(0, sum[m], sumToler) << "momentum";
                // The atoms are within 0.3 nm from the origin
                EXPECT_NEAR(0, moment[m], 0.3*sumToler) << "angular momentum";
            }
            const auto &pairs = ccc.pairs();
            for (size_t ll = 0; ll < pairs.size(); ll++)
            {
                double r2 = 0;
                for (int m = 0; m < DIM; m++)
                {
                    const double d = doublePrecision ?
                        dpositions[pairs[ll][0]][m] - dpositions[pairs[ll][1]][m] :
                        static_cast<double>(positions[pairs[ll][0]][m]) - positions[pairs[ll][1]][m];
                    r2 += d*d;
                }
                EXPECT_NEAR(ccc.length(ll), std::sqrt(r2), 2*toler*ccc.length(ll)) << "constraint " << ll;
            }
            // The second part: no velocity along the constraints
            if (doublePrecision)
            {
                // The velocities as the dynamics makes them
                for (size_t i = 0; i < atoms.size(); i++)
                {
                    for (int m = 0; m < DIM; m++)
                    {
                        velocities[i][m] += (dpositions[i][m] - dunconstrained[i][m])*invdt;
                    }
                }
            }
            const auto vshake = velocities;
            if (doublePrecision)
            {
                ASSERT_EQ(0, ccc.rattleDouble(&msghandler, dpositions, &velocities));
                changeSums(mass, dpositions, vshake, velocities, &sum, &moment, &scale);
            }
            else
            {
                ASSERT_EQ(0, ccc.rattle(&msghandler, positions, &velocities));
                changeSums(mass, positions, vshake, velocities, &sum, &moment, &scale);
            }
            double vscale = 0;
            for (size_t i = 0; i < atoms.size(); i++)
            {
                vscale += mass[i]*0.6;
            }
            const double vToler = gmx::test::precisionTolerance(1e-10, 1e-5)*vscale;
            for (int m = 0; m < DIM; m++)
            {
                EXPECT_NEAR(0, sum[m], vToler) << "momentum of rattle";
                EXPECT_NEAR(0, moment[m], 0.3*vToler) << "angular momentum of rattle";
            }
            for (size_t ll = 0; ll < pairs.size(); ll++)
            {
                double dxdv = 0, r2 = 0;
                for (int m = 0; m < DIM; m++)
                {
                    const double dx = doublePrecision ?
                        dpositions[pairs[ll][0]][m] - dpositions[pairs[ll][1]][m] :
                        static_cast<double>(positions[pairs[ll][0]][m]) - positions[pairs[ll][1]][m];
                    dxdv += dx*(static_cast<double>(velocities[pairs[ll][0]][m]) - velocities[pairs[ll][1]][m]);
                    r2   += dx*dx;
                }
                // Relative to the velocities, which are of the order of 0.6 nm/ps
                EXPECT_NEAR(0, dxdv/std::sqrt(r2), gmx::test::precisionTolerance(1e-8, 1e-5)) << "constraint " << ll;
            }
        }
    }
}

TEST(ConstraintTypeTest, Strings)
{
    for(auto ct : { ConstraintType::No, ConstraintType::Bonds, ConstraintType::Angles })
    {
        EXPECT_EQ(ct, stringToConstraintType(constraintTypeToString(ct)));
    }
    EXPECT_EQ("angles", constraintTypeToString(ConstraintType::Angles));
    EXPECT_THROW(stringToConstraintType("dihedrals"), gmx::InvalidInputError);
}

}

} // namespace
