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
/*! \internal \brief
 * Tests of the Coulomb interaction of 1s Slater charges in single precision
 * that the GPU computes, see slater1s.h, on the processor.
 * \author David van der Spoel <david.vanderspoel@icm.uu.se>
 * \ingroup module_gpu
 */
#include "actpre.h"

#include <cmath>
#include <gtest/gtest.h>
#include <vector>

#include "../slater1s.h"
#include "act/coulombintegrals/slater_integrals.h"
#include "slater1sreferences.h"

namespace alexandria
{

namespace
{

using slater1s::slaterReferences;
using slater1s::nuclearReferences;


/*! \brief The energy and the force divided by the distance of a term, see gpu::slaterTerm
 * \param[in]  r     The distance
 * \param[in]  zi    The width of the first charge
 * \param[in]  zj    The width of the second charge
 * \param[out] fscal The scalar force divided by the distance
 * \param[in]  qq    The charge product
 * \return the energy
 */
float term(float r, float zi, float zj, float *fscal, float qq = 1)
{
    *fscal = 0;
    return gpu::slaterTerm<gpu::StdMath>(qq, zi, zj, r*r, r > 0 ? 1/r : 0.0f, fscal);
}

//! Relative tolerance of the energy and the force in single precision
const double energyTolerance = 1e-6;
const double forceTolerance  = 5e-6;

// Test: two Slater charges give the integral and its derivative in single
// precision, for equal, close and very different widths, at distances from
// zero to where the charges do not overlap
TEST(Slater1sTest, ReferenceValues)
{
    for (const auto &ref : slaterReferences)
    {
        SCOPED_TRACE(::testing::Message() << "r " << ref.r << " zi " << ref.zi << " zj " << ref.zj);
        float f;
        float e = term(ref.r, ref.zi, ref.zj, &f);
        EXPECT_NEAR(ref.energy, e, energyTolerance*ref.energy);
        if (ref.r > 0)
        {
            EXPECT_NEAR(ref.force, f, forceTolerance*ref.force);
        }
        else
        {
            // Not used, but not infinite either
            EXPECT_TRUE(std::isfinite(f));
        }
        // The same with the charges the other way around
        float fSwap;
        float eSwap = term(ref.r, ref.zj, ref.zi, &fSwap);
        EXPECT_EQ(e, eSwap);
        EXPECT_EQ(f, fSwap);
        // The charge product scales both, and the force is added
        float f2 = 1;
        float e2 = gpu::slaterTerm<gpu::StdMath>(-2.5f, ref.zi, ref.zj, ref.r*ref.r,
                                                 ref.r > 0 ? 1/ref.r : 0.0f, &f2);
        EXPECT_NEAR(-2.5*e, e2, 2e-6*std::abs(e));
        EXPECT_NEAR(1 - 2.5*f, f2, 2e-6*(1 + 2.5*std::abs(f)));
    }
}

// Test: a Slater charge and a point charge, also at distances where the
// difference from two point charges is tiny, and the same for either order
TEST(Slater1sTest, NuclearReferenceValues)
{
    for (const auto &ref : nuclearReferences)
    {
        SCOPED_TRACE(::testing::Message() << "r " << ref.r << " zeta " << ref.zeta);
        float f;
        float e = term(ref.r, ref.zeta, 0, &f);
        EXPECT_NEAR(ref.energy, e, energyTolerance*ref.energy);
        EXPECT_NEAR(ref.force, f, forceTolerance*ref.force);
        float fSwap;
        float eSwap = term(ref.r, 0, ref.zeta, &fSwap);
        EXPECT_EQ(e, eSwap);
        EXPECT_EQ(f, fSwap);
    }
}

// Test: particles on top of each other have the energy of Coulomb_SS and
// no infinite force, and two point charges are Coulomb's law
TEST(Slater1sTest, ZeroDistanceAndPointCharges)
{
    float f;
    EXPECT_FLOAT_EQ(Coulomb_SS(0, 1, 1, 25, 20), term(0, 25, 20, &f));
    EXPECT_TRUE(std::isfinite(f));
    EXPECT_FLOAT_EQ(Coulomb_SS(0, 1, 1, 12, 12), term(0, 12, 12, &f));
    EXPECT_TRUE(std::isfinite(f));
    EXPECT_FLOAT_EQ(Coulomb_SS(0, 1, 0, 14, 0), term(0, 14, 0, &f));
    EXPECT_TRUE(std::isfinite(f));
    EXPECT_FLOAT_EQ(Coulomb_SS(0, 0, 1, 0, 9), term(0, 0, 9, &f));
    EXPECT_TRUE(std::isfinite(f));
    EXPECT_EQ(0, term(0, 0, 0, &f));
    EXPECT_EQ(0, f);
    EXPECT_FLOAT_EQ(1/0.2f, term(0.2f, 0, 0, &f));
    EXPECT_FLOAT_EQ(1/(0.2f*0.2f*0.2f), f);
    // The smallest distances of coordinates in fixed point do not overflow
    for (float r : { 1e-17f, 1e-12f, 1e-8f })
    {
        EXPECT_FLOAT_EQ(Coulomb_SS(0, 1, 1, 25, 20), term(r, 25, 20, &f));
        EXPECT_TRUE(std::isfinite(f));
        EXPECT_FLOAT_EQ(14, term(r, 14, 0, &f));
        EXPECT_FLOAT_EQ(4.0f/3.0f*14*14*14, f);
    }
}

// Test: the same as the integrals of the processor, Coulomb_SS and
// DCoulomb_SS in double precision, on a grid of widths and distances where
// those are accurate: not for close widths at short distances
TEST(Slater1sTest, AsProcessor)
{
    const std::vector<float> widths = { 0, 4, 9, 9.5f, 13, 20, 20, 31, 55 };
    for (float zi : widths)
    {
        for (float zj : widths)
        {
            for (float r = 0.02f; r < 1.2f; r *= 1.17f)
            {
                bool close = zi > 0 && zj > 0 && zi != zj && std::abs(zi - zj) < 0.1*(zi + zj);
                if (close && (zi + zj)*r < 3)
                {
                    continue;
                }
                SCOPED_TRACE(::testing::Message() << "r " << r << " zi " << zi << " zj " << zj);
                double eRef = Coulomb_SS(r, 1, 1, zi, zj);
                double fRef = -DCoulomb_SS(r, 1, 1, zi, zj)/r;
                float  f;
                float  e    = term(r, zi, zj, &f);
                EXPECT_NEAR(eRef, e, 2e-6*eRef);
                EXPECT_NEAR(fRef, f, 1e-5*fRef);
            }
        }
    }
}

// Test: the integral in double precision of the charge generation is that
// of the processor, with rows 0 and 1, also at large distances
TEST(Slater1sTest, CoulombDoublePrecision)
{
    const std::vector<double> widths = { 0, 4, 9, 9.05, 9.5, 13, 20, 20, 31, 55 };
    for (double zi : widths)
    {
        for (double zj : widths)
        {
            for (double r : { 0.0, 0.07, 0.1, 0.153, 0.24, 0.5, 1.5 })
            {
                SCOPED_TRACE(::testing::Message() << "r " << r << " zi " << zi << " zj " << zj);
                double ref = Coulomb_SS(r, zi > 0 ? 1 : 0, zj > 0 ? 1 : 0, zi, zj);
                EXPECT_NEAR(ref, gpu::slaterCoulomb<gpu::StdMath>(r, zi, zj), 1e-8*std::abs(ref));
            }
            // No overflow of the exponentials
            EXPECT_NEAR(1.0/50, gpu::slaterCoulomb<gpu::StdMath>(50, zi, zj), 1e-12);
        }
    }
}

} // namespace

} // namespace alexandria
