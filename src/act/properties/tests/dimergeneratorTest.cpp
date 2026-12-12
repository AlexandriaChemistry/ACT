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
 * Tests of the settings of the generator of dimers, as the command lines of
 * alexandria b2 and simulate give them and as a program sets them.
 * \author David van der Spoel <david.vanderspoel@icm.uu.se>
 */
#include "actpre.h"

#include <cmath>
#include <gtest/gtest.h>
#include <string>
#include <utility>
#include <vector>

#include "act/properties/dimergenerator.h"
#include "act/properties/rotator.h"
#include "gromacs/commandline/filenm.h"
#include "gromacs/commandline/pargs.h"
#include "gromacs/fileio/oenv.h"
#include "gromacs/math/vec.h"
#include "gromacs/math/vectypes.h"
#include "gromacs/utility/exceptions.h"
#include "gromacs/utility/real.h"
#include "gromacs/utility/stringutil.h"
#include "testutils/cmdlinetest.h"
#include "testutils/testasserts.h"
#include "testutils/testfilemanager.h"

namespace alexandria
{

namespace
{

/*! \brief Parse a command line into a generator of dimers as the tools do
 * \param[in] gendimers The generator
 * \param[in] args      The arguments
 * \param[in] cmd       The command line, which must exist as long as it is
 *                      parsed
 */
void parseDimerOptions(DimerGenerator                 *gendimers,
                       const std::vector<std::string> &args,
                       gmx::test::CommandLine         *cmd)
{
    std::vector<t_pargs>      pargs;
    std::vector<t_filenm>     fnms;
    std::vector<const char *> desc;
    gendimers->addOptions(&pargs, &fnms, &desc);
    cmd->append("test");
    for (const auto &a : args)
    {
        cmd->append(a);
    }
    gmx_output_env_t *oenv = nullptr;
    ASSERT_TRUE(parse_common_args(&cmd->argc(), cmd->argv(), 0, fnms.size(), fnms.data(),
                                  pargs.size(), pargs.data(), 0, nullptr, 0, nullptr, &oenv));
    output_env_done(oenv);
    gendimers->finishOptions(fnms);
}

TEST(DimerGeneratorOptionsTest, Defaults)
{
    DimerGenerator         gendimers;
    gmx::test::CommandLine cmd;
    parseDimerOptions(&gendimers, {}, &cmd);
    EXPECT_EQ(RandAlg::Sobol, gendimers.randAlg());
    EXPECT_EQ(1993, gendimers.seed());
    EXPECT_FALSE(gendimers.flexible());
    EXPECT_DOUBLE_EQ(static_cast<real>(0.1), gendimers.mindist());
    EXPECT_DOUBLE_EQ(static_cast<real>(4.0), gendimers.maxdist());
    // Bins of 2.5 pm from the shortest to the longest distance
    EXPECT_EQ(1 + std::lround((gendimers.maxdist() - gendimers.mindist())/0.0025), gendimers.ndist());
    EXPECT_FALSE(gendimers.hasTrajectory());
    EXPECT_EQ(nullptr, gendimers.outCoords());
}

TEST(DimerGeneratorOptionsTest, AllSet)
{
    const auto             traj = gmx::test::TestFileManager::getInputFilePath("molecules/water_dimer.pdb");
    DimerGenerator         gendimers;
    gmx::test::CommandLine cmd;
    parseDimerOptions(&gendimers, { "-ndist", "11", "-mindist", "0.2", "-maxdist", "1.2", "-dimerseed", "7",
                                    "-randalg", "Pseudo", "-flex", "-traj", traj, "-ox", "out.xyz" },
                      &cmd);
    EXPECT_EQ(11, gendimers.ndist());
    EXPECT_DOUBLE_EQ(static_cast<real>(0.2), gendimers.mindist());
    EXPECT_DOUBLE_EQ(static_cast<real>(1.2), gendimers.maxdist());
    EXPECT_NEAR(0.1, gendimers.binwidth(), 1e-6);
    EXPECT_EQ(7, gendimers.seed());
    EXPECT_EQ(RandAlg::Pseudo, gendimers.randAlg());
    EXPECT_TRUE(gendimers.flexible());
    EXPECT_TRUE(gendimers.hasTrajectory());
    EXPECT_EQ(traj, std::string(gendimers.trajname()));
    ASSERT_NE(nullptr, gendimers.outCoords());
    EXPECT_EQ("out.xyz", std::string(gendimers.outCoords()));
}

TEST(DimerGeneratorOptionsTest, RandomAlgorithms)
{
    const std::vector<std::pair<const char *, RandAlg>> choices = {
        { "Sobol", RandAlg::Sobol }, { "SobolOwen", RandAlg::SobolOwen },
        { "Pseudo", RandAlg::Pseudo }, { "Gauss", RandAlg::Gauss }
    };
    for (const auto &choice : choices)
    {
        DimerGenerator         gendimers;
        gmx::test::CommandLine cmd;
        parseDimerOptions(&gendimers, { "-randalg", choice.first }, &cmd);
        EXPECT_EQ(choice.second, gendimers.randAlg()) << choice.first;
    }
}

TEST(DimerGeneratorOptionsTest, NotKeptBetweenParses)
{
    // The choice of one command line does not carry over to the next one
    DimerGenerator first;
    {
        gmx::test::CommandLine cmd;
        parseDimerOptions(&first, { "-randalg", "Pseudo" }, &cmd);
    }
    DimerGenerator         second;
    gmx::test::CommandLine cmd;
    parseDimerOptions(&second, {}, &cmd);
    EXPECT_EQ(RandAlg::Sobol, second.randAlg());
}

TEST(DimerGeneratorOptionsTest, CopyOutlivesTheCommandLine)
{
    // The settings of a generator belong to it, not to the command line
    const auto     traj = gmx::test::TestFileManager::getInputFilePath("molecules/water_dimer.pdb");
    DimerGenerator copy;
    {
        DimerGenerator         gendimers;
        gmx::test::CommandLine cmd;
        parseDimerOptions(&gendimers, { "-traj", traj, "-ox", "out.xyz", "-randalg", "Pseudo" }, &cmd);
        copy = gendimers;
    }
    EXPECT_TRUE(copy.hasTrajectory());
    EXPECT_EQ(traj, std::string(copy.trajname()));
    EXPECT_EQ("out.xyz", std::string(copy.outCoords()));
    // A copy makes the same orientations as the original
    DimerGenerator original;
    original.setRandAlg(RandAlg::Pseudo);
    original.setSeed(11);
    original.finishSettings();
    DimerGenerator twin = original;
    original.generateRandomNumbers(16);
    twin.generateRandomNumbers(16);
    EXPECT_EQ(original.allRandom(), twin.allRandom());
}

TEST(DimerGeneratorOptionsTest, WithoutCommandLine)
{
    // As a program sets it up
    DimerGenerator gendimers;
    gendimers.setDistances(0.2, 1.2, 11);
    gendimers.setTrajectory("dimers.trr");
    gendimers.setOutputCoordinates("");
    gendimers.finishSettings();
    EXPECT_EQ(11, gendimers.ndist());
    EXPECT_NEAR(0.1, gendimers.binwidth(), 1e-6);
    EXPECT_TRUE(gendimers.hasTrajectory());
    EXPECT_EQ(nullptr, gendimers.outCoords());
}

TEST(DimerGeneratorOptionsTest, WrongSettings)
{
    // Each is refused, with the name of the option in the message
    const std::vector<std::pair<std::vector<std::string>, std::string>> wrong = {
        { { "-ndist", "-2" }, "-ndist" },
        { { "-mindist", "-0.1" }, "-mindist" },
        { { "-mindist", "1", "-maxdist", "0.5" }, "-maxdist" },
        { { "-randalg", "Gauss", "-nalpha", "0" }, "-nalpha" },
        { { "-randalg", "Gauss", "-nbeta", "-1" }, "-nbeta" }
    };
    for (const auto &w : wrong)
    {
        DimerGenerator         gendimers;
        gmx::test::CommandLine cmd;
        try
        {
            parseDimerOptions(&gendimers, w.first, &cmd);
            ADD_FAILURE() << "Accepted a wrong " << w.second;
        }
        catch (const gmx::InvalidInputError &ex)
        {
            EXPECT_NE(std::string::npos, std::string(ex.what()).find(w.second)) << ex.what();
        }
    }
    DimerGenerator set;
    set.setDistances(1, 0.5, 0);
    EXPECT_THROW(set.finishSettings(), gmx::InvalidInputError);
}

//! The unit vectors along the axes of a molecule
const std::vector<gmx::RVec> bodyAxes = { { 1, 0, 0 }, { 0, 1, 0 }, { 0, 0, 1 } };

/* Test: The matrices of the Rotator are proper rotations, the images of
 * the three axes have length one, are perpendicular and right-handed.
 * The numbers r1, r2 and r3 are Euler angles: the molecule is first
 * rotated about its z axis by gamma = 2 pi r3, then z moves to the point
 * of the sphere with cos(beta) = 2 r2 - 1 and azimuth alpha = 2 pi r1.
 */
TEST(RotatorTest, ProperRotations)
{
    Rotator      rot(false);
    const double toler = gmx::test::precisionTolerance(1e-14, 1e-6);
    const int    n     = 12;
    for (int i1 = 0; i1 < n; i1++)
    {
        for (int i2 = 0; i2 <= n; i2++)
        {
            for (int i3 = 0; i3 < n; i3++)
            {
                const double r1 = (i1 + 0.3)/n, r2 = (1.0*i2)/n, r3 = (i3 + 0.7)/n;
                SCOPED_TRACE(gmx::formatString("r1 %g r2 %g r3 %g", r1, r2, r3));
                const auto R = rot.randomRotate(r1, r2, r3, bodyAxes);
                ASSERT_EQ(3u, R.size());
                for (int a = 0; a < DIM; a++)
                {
                    for (int b = 0; b < DIM; b++)
                    {
                        EXPECT_NEAR(a == b ? 1 : 0, iprod(R[a], R[b]), toler);
                    }
                }
                gmx::RVec xy;
                cprod(R[XX], R[YY], xy);
                for (int m = 0; m < DIM; m++)
                {
                    EXPECT_NEAR(R[ZZ][m], xy[m], toler);
                }
                const double alpha = 2*M_PI*r1, cosb = 2*r2 - 1, gamma = 2*M_PI*r3;
                const double sinb  = std::sqrt(1 - cosb*cosb);
                EXPECT_NEAR(std::cos(alpha)*sinb, R[ZZ][XX], toler);
                EXPECT_NEAR(std::sin(alpha)*sinb, R[ZZ][YY], toler);
                EXPECT_NEAR(cosb, R[ZZ][ZZ], toler);
                // The rotation by gamma comes first, about the z axis of the molecule
                const std::vector<gmx::RVec> turned = { { static_cast<real>(std::cos(gamma)), static_cast<real>(std::sin(gamma)), 0 } };
                const auto R0 = rot.randomRotate(r1, r2, 0, turned);
                for (int m = 0; m < DIM; m++)
                {
                    EXPECT_NEAR(R[XX][m], R0[0][m], 2*toler);
                }
            }
        }
    }
}

/*! \brief A generator with orientations
 * \param[in] randAlg The algorithm
 * \param[in] n       The number of orientations, for Gauss the number of points for each angle
 * \return the generator and the number of orientations
 */
std::pair<DimerGenerator, int> orientations(RandAlg randAlg, int n)
{
    DimerGenerator gendimers;
    if (RandAlg::Gauss == randAlg)
    {
        gendimers.setGaussGrid(n, n, n);
    }
    else
    {
        gendimers.setRandAlg(randAlg);
    }
    gendimers.setSeed(1993);
    gendimers.finishSettings();
    int nori = gendimers.numberOfOrientations(n);
    gendimers.generateRandomNumbers(nori);
    EXPECT_EQ(static_cast<size_t>(nori), gendimers.allRandom().size());
    return { gendimers, nori };
}

//! The algorithms, the number of orientations and the tolerance of an average of numbers of order one
struct SamplerCase
{
    //! Name for messages
    const char *name;
    //! The algorithm
    RandAlg     randAlg;
    //! Number of orientations, or of points for each angle
    int         n;
    //! Tolerance of averages
    double      toler;
};

/* Pseudo random numbers: the standard deviation of the average of
 * N numbers with variance 1/3 is 0.0045 for N = 16384, the tolerance is
 * five times that. The quasi random numbers and the grid do better.
 */
const std::vector<SamplerCase> samplerCases = {
    { "Sobol",     RandAlg::Sobol,     16384, 2e-3 },
    { "SobolOwen", RandAlg::SobolOwen, 16384, 5e-3 },
    { "Pseudo",    RandAlg::Pseudo,    16384, 2.3e-2 },
    { "Gauss",     RandAlg::Gauss,     6,     1e-12 }
};

/* Test: The orientations of all algorithms are uniform. For uniform
 * rotations R of each molecule the averages are <R_ij> = 0 and
 * <R_ij R_kl> = delta_ik delta_jl/3, and the two molecules are not
 * correlated. The grid of Gauss leaves out the rotation of the first
 * molecule about the line between the molecules (the z axis), so there
 * only what does not change with a rotation of the dimer about z is
 * averaged: the z components, and the inner products of the axes of the
 * two molecules, with average 0 and average square 1/3.
 */
TEST(DimerGeneratorTest, UniformOrientations)
{
    for (const auto &sc : samplerCases)
    {
        SCOPED_TRACE(sc.name);
        auto   gen = orientations(sc.randAlg, sc.n);
        const std::vector<gmx::RVec> x[2] = { bodyAxes, bodyAxes };
        std::vector<gmx::RVec>       xrot[2];
        // First and second moments of all the matrix elements of both molecules
        const int           nel = 2*DIM*DIM;
        std::vector<double> first(nel, 0.0), second(nel*nel, 0.0), el(nel);
        double              wsum = 0, dot[DIM][DIM] = {}, dot2[DIM][DIM] = {};
        for (int i = 0; i < gen.second; i++)
        {
            double w = gen.first.rotateNext(x, xrot);
            wsum    += w;
            for (int mol = 0; mol < 2; mol++)
            {
                for (int a = 0; a < DIM; a++)
                {
                    for (int m = 0; m < DIM; m++)
                    {
                        el[mol*DIM*DIM + a*DIM + m] = xrot[mol][a][m];
                    }
                }
            }
            for (int p = 0; p < nel; p++)
            {
                first[p] += w*el[p];
                for (int q = 0; q < nel; q++)
                {
                    second[p*nel + q] += w*el[p]*el[q];
                }
            }
            for (int a = 0; a < DIM; a++)
            {
                for (int b = 0; b < DIM; b++)
                {
                    double ip   = iprod(xrot[0][a], xrot[1][b]);
                    dot[a][b]  += w*ip;
                    dot2[a][b] += w*ip*ip;
                }
            }
        }
        // No orientations left
        EXPECT_THROW(gen.first.rotateNext(x, xrot), gmx::InternalError);
        bool grid = RandAlg::Gauss == sc.randAlg;
        if (!grid)
        {
            EXPECT_EQ(gen.second, wsum);
        }
        const double toler = grid ? gmx::test::precisionTolerance(sc.toler, 1e-6) : sc.toler;
        for (int p = 0; p < nel; p++)
        {
            // Element p is component p % DIM of an axis of a molecule
            bool pz = (p % DIM) == ZZ;
            if (!grid || pz)
            {
                EXPECT_NEAR(0, first[p]/wsum, toler) << "element " << p;
            }
            for (int q = 0; q < nel; q++)
            {
                bool qz = (q % DIM) == ZZ;
                if (!grid || (pz && qz))
                {
                    EXPECT_NEAR(p == q ? 1.0/3 : 0, second[p*nel + q]/wsum, toler) << "elements " << p << " " << q;
                }
            }
        }
        for (int a = 0; a < DIM; a++)
        {
            for (int b = 0; b < DIM; b++)
            {
                EXPECT_NEAR(0, dot[a][b]/wsum, toler) << "axes " << a << " " << b;
                EXPECT_NEAR(1.0/3, dot2[a][b]/wsum, toler) << "axes " << a << " " << b;
            }
        }
    }
}

/* Test: The Keesom limit. Two dipoles mu at a distance r, far apart,
 * have the energy U = mu^2/(4 pi eps0 r^3) (u1.u2 - 3 u1z u2z) for the
 * unit vectors u along the dipoles. The average of U over the
 * orientations is zero and that of U^2 is 2/3 (mu^2/(4 pi eps0 r^3))^2,
 * so the Mayer function is x^2/3 for small x = beta mu^2/(4 pi eps0 r^3),
 * as the free energy of Keesom, -mu^4/(3 kT (4 pi eps0)^2 r^6). The
 * whole series is x^2/3 + x^4/25 + 29 x^6/11025 + 11 x^8/99225 +
 * 13 x^10/4002075 + ... The dipoles are along the x axes of the
 * molecules, such that all three angles count.
 *
 * With N random orientations the error of the average of exp(-beta U) - 1
 * is that of the average of beta U, x sqrt(2/(3 N)), which is larger
 * than x^2/3 for x < sqrt(6/N): random orientations cannot give the
 * limit of small x, the grid can. The random orientations are tested
 * with x = 1.
 */
TEST(DimerGeneratorTest, KeesomLimit)
{
    for (const auto &sc : samplerCases)
    {
        SCOPED_TRACE(sc.name);
        bool         grid = RandAlg::Gauss == sc.randAlg;
        const double xdip = grid ? 0.01 : 1.0;
        auto         gen  = orientations(sc.randAlg, grid ? sc.n : 4*sc.n);
        const std::vector<gmx::RVec> x[2] = { { bodyAxes[XX] }, { bodyAxes[XX] } };
        std::vector<gmx::RVec>       xrot[2];
        double wsum = 0, usum = 0, fsum = 0;
        for (int i = 0; i < gen.second; i++)
        {
            double w      = gen.first.rotateNext(x, xrot);
            double betaU  = xdip*(iprod(xrot[0][0], xrot[1][0]) - 3.0*xrot[0][0][ZZ]*xrot[1][0][ZZ]);
            wsum         += w;
            usum         += w*betaU;
            fsum         += w*std::expm1(-betaU);
        }
        const double x2     = xdip*xdip;
        const double keesom = x2*(1.0/3 + x2*(1.0/25 + x2*(29.0/11025 + x2*(11.0/99225 + x2*13.0/4002075))));
        // Relative to x^2/3
        double       rtoler = gmx::test::precisionTolerance(1e-8, 1e-3);
        if (RandAlg::Pseudo == sc.randAlg)
        {
            // Five times the standard deviation, which is about 1.1/sqrt(N) for x = 1
            rtoler = 5*3*1.1/std::sqrt(1.0*gen.second);
        }
        else if (RandAlg::SobolOwen == sc.randAlg)
        {
            // Measured 5e-3, not much better than pseudo random numbers
            rtoler = 2e-2;
        }
        else if (RandAlg::Sobol == sc.randAlg)
        {
            // Measured 3e-4
            rtoler = 3e-3;
        }
        EXPECT_NEAR(0, usum/wsum, rtoler*x2/3);
        EXPECT_NEAR(keesom, fsum/wsum, rtoler*x2/3);
    }
}

} // namespace

} // namespace alexandria
