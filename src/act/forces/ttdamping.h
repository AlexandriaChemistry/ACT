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
 * The constants of the Tang-Toennies damping functions.
 *
 * They are used by the processor code in forces_simd.cpp and
 * forces_explicit_simd.cpp and by the GPU kernels in
 * gpu/sycl/pairkernels.h, which is why they are in a header of their own
 * without other dependencies.
 *
 * \author David van der Spoel <david.vanderspoel@icm.uu.se>
 */
#ifndef ACT_FORCES_TTDAMPING_H
#define ACT_FORCES_TTDAMPING_H

#include <array>

namespace alexandria
{

/*! \brief Terms of the Tang-Toennies damping functions
 * The damping functions for C6, C8 and C10 use the terms (br)^k/k! up to
 * ttTerms. For br < ttTailMax, they are computed from the terms beyond,
 * up to ttTailTerms, which then have a relative error below 1e-17. For
 * br >= ttTailMax, the relative error of the difference 1 - exp(-br)
 * sum_k (br)^k/k! is below 1e-14 in double precision.
 */
constexpr int    ttTerms     = 10;
//! \copydoc ttTerms
constexpr int    ttTailTerms = 38;
//! \copydoc ttTerms
constexpr double ttTailMax   = 6;

/*! \brief Coefficients of the terms beyond ttTerms of the damping functions
 * The sum of (br)^k/k! for k = ttTerms+1 ... ttTailTerms is
 * (br)^(ttTerms+1)/(ttTerms+1)! times the polynomial in br with these
 * coefficients, (ttTerms+1)!/k!.
 */
constexpr std::array<double, ttTailTerms-ttTerms> ttTailCoefficients = []()
{
    std::array<double, ttTailTerms-ttTerms> c{};
    double                                  f = 1;
    for (int j = 0; j < ttTailTerms-ttTerms; j++)
    {
        if (j > 0)
        {
            f /= ttTerms+1+j;
        }
        c[j] = f;
    }
    return c;
}();

} // namespace alexandria

#endif
