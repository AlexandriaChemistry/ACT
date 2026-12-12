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

/*! \file
 * \brief
 * Coulomb integral of two Slater charges in double precision, for widths
 * that are equal, close or far apart.
 *
 * \author David van der Spoel <david.vanderspoel@icm.uu.se>
 * \inpublicapi
 * \ingroup module_alexandria
 */
#ifndef SLATER_STABLE_H
#define SLATER_STABLE_H

/*! \brief Coulomb integral of two Slater charges and its derivative
 *
 * The formulas for two different widths in the files Slater_nS_mS.cpp
 * divide by a power of the difference of the widths, up to the eleventh
 * for two charges of the third row. In double precision they are off by
 * 1e-3 for third row widths that are 10% apart and meaningless when the
 * widths are closer. This routine computes the same integral without
 * such a division, for any two widths.
 *
 * With a = 2 xi, b = 2 xj and the normalized densities
 * rho_n(r) = a^(2n+1) r^(2n-2) exp(-a r)/(4 pi (2n)!) the potential of the
 * second charge is Phi_m(t) = (1 - exp(-b t) P_m(b t))/t, where
 * P_m(x) = sum_k=0^2m-1 (2m - k)/(2m k!) x^k. The integral of
 * rho_n(s) Phi_m(|s - r|) over space reduces to one over the distance s to
 * the center of the first charge. That gives the potential of the first
 * charge at r and three integrals with exponentials: over all s with
 * exp(-b(r+s)), over s > r with exp(-b(s-r)) and over s < r with
 * exp(-b(r-s)). The first two are sums of positive terms. The last one
 * consists of the integrals
 * int_0^1 x^p (1-x)^k exp(-(a-b) r x) dx, where the differences of the
 * widths in the denominators come from in the closed formulas. These
 * are computed from a series of positive terms, or from the moments of
 * exp(-w x) when w = |a-b| r is large.
 *
 * The charge with the smaller width is taken as the first one, which
 * limits the cancellation at short distance. Below (a+b) r = 0.1 the
 * integral is taken from its expansion to fourth order in r, which
 * follows from the overlap of the two densities.
 *
 * Compared to the formulas evaluated with 320 digits the relative error
 * of the integral is below 1e-11 for widths from 2 to 60/nm, equal up
 * to nine digits or far apart, and distances from 1e-7 to 100 nm. The
 * error of the derivative is below 1e-11 S/r. Since the derivative
 * vanishes at zero distance, and is small for charges with very different
 * widths, its relative error can be larger: up to 1e-7 for comparable
 * widths and up to 1e-3 for widths that are a factor of ten or more apart,
 * both around (a+b) r = 0.1, less than a picometer for common widths.
 *
 * \param[in]  r    The distance (nm), larger than zero
 * \param[in]  irow The row of the first charge, 1 to SLATER_MAX
 * \param[in]  jrow The row of the second charge, 1 to SLATER_MAX
 * \param[in]  xi   The width of the first charge (1/nm), larger than zero
 * \param[in]  xj   The width of the second charge (1/nm), larger than zero
 * \param[out] S    The integral, may be nullptr
 * \param[out] dSdr The derivative of the integral with respect to r, may be nullptr
 */
void slaterCoulombStable(double r, int irow, int jrow, double xi, double xj,
                         double *S, double *dSdr);

#endif
