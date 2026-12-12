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

#include "actpre.h"

#include <algorithm>
#include <array>
#include <cmath>

#include "act/coulombintegrals/slater_integrals.h"
#include "slater_stable.h"

namespace
{

//! The number of coefficients of the polynomials of the highest row
constexpr int c_maxCoeff = 2*SLATER_MAX;

//! Factorials up to that of the highest power, 4 SLATER_MAX - 1
constexpr std::array<double, 4*SLATER_MAX> c_factorial = []()
{
    std::array<double, 4*SLATER_MAX> f {};
    f[0] = 1;
    for (int i = 1; i < 4*SLATER_MAX; i++)
    {
        f[i] = i*f[i-1];
    }
    return f;
}();

//! Binomial coefficients up to 2 SLATER_MAX - 1 over k
constexpr std::array<std::array<double, c_maxCoeff>, c_maxCoeff> c_binomial = []()
{
    std::array<std::array<double, c_maxCoeff>, c_maxCoeff> b {};
    for (int n = 0; n < c_maxCoeff; n++)
    {
        b[n][0] = 1;
        for (int k = 1; k <= n; k++)
        {
            b[n][k] = b[n-1][k-1] + (k < n ? b[n-1][k] : 0);
        }
    }
    return b;
}();

//! Above this w = |a-b| r the integrals over x are computed from the moments of exp(-w x)
constexpr double c_seriesMax = 25;

//! Below this (a+b) r the integral is taken from the expansion around zero distance
constexpr double c_shortDistance = 0.1;

/*! \brief The coefficients of P_m, the polynomial in the potential of a Slater charge
 * \param[in] m The row
 * \return (2m - k)/(2m k!) for k = 0 .. 2m-1
 */
std::array<double, c_maxCoeff> potentialCoefficients(int m)
{
    std::array<double, c_maxCoeff> p {};
    for (int k = 0; k < 2*m; k++)
    {
        p[k] = (2*m - k)/(2*m*c_factorial[k]);
    }
    return p;
}

/*! \brief The coefficients of G_m, where exp(-x) G_m(x) is the integral of exp(-y) P_m(y) from x to infinity
 * \param[in] m The row
 * \return (2m - j)(2m - j + 1)/(4m j!) for j = 0 .. 2m-1
 */
std::array<double, c_maxCoeff> integratedCoefficients(int m)
{
    std::array<double, c_maxCoeff> g {};
    for (int j = 0; j < 2*m; j++)
    {
        g[j] = (2*m - j)*(2*m - j + 1)/(4*m*c_factorial[j]);
    }
    return g;
}

/*! \brief int_0^1 x^p (1-x)^k exp(-w x) dx for w >= 0
 * For w up to c_seriesMax from exp(-w) sum_i w^i/i! B(k+i+1, p+1), which
 * has positive terms only, with B the beta function. Beyond that from the
 * binomial expansion of (1-x)^k, the terms of which decrease then.
 * \param[in] p       The power of x
 * \param[in] k       The power of 1-x
 * \param[in] w       The exponent
 * \param[in] emw     exp(-w)
 * \param[in] moments int_0^1 x^q exp(-w x) dx for q = 0 .. p+k, used
 *                    for w above c_seriesMax only
 * \return the integral
 */
double decayIntegral(int p, int k, double w, double emw, const double *moments)
{
    if (w <= c_seriesMax)
    {
        double term = c_factorial[k]*c_factorial[p]/c_factorial[k+p+1];
        double sum  = term;
        // The terms decrease from i = w on, 200 is more than is needed
        for (int i = 0; i < 200; i++)
        {
            term *= w*(k+i+1)/((i+1.0)*(k+p+i+2));
            sum  += term;
            if (term < 1e-17*sum)
            {
                break;
            }
        }
        return emw*sum;
    }
    double sum  = 0;
    double sign = 1;
    for (int i = 0; i <= k; i++)
    {
        sum  += sign*c_binomial[k][i]*moments[p+i];
        sign  = -sign;
    }
    return sum;
}

}

void slaterCoulombStable(double r, int irow, int jrow, double xi, double xj,
                         double *S, double *dSdr)
{
    // The first charge, with row n and a = 2 xi, is the one with the smaller
    // width. The integral is symmetric in the charges.
    int    n = std::min(irow, SLATER_MAX), m = std::min(jrow, SLATER_MAX);
    double a = 2*xi, b = 2*xj;
    if (a > b)
    {
        std::swap(a, b);
        std::swap(n, m);
    }
    const double x  = a*r;
    const double y  = b*r;
    const double s  = x + y;
    const auto   pn = potentialCoefficients(n);
    const auto   pm = potentialCoefficients(m);
    if (s < c_shortDistance)
    {
        // The Laplacian of the integral is -4 pi times the overlap of the
        // two densities, which is O0 + O2 r^2 for a short distance r, where
        // O2 is a sixth of the integral of the first density times the
        // Laplacian of the second one. Therefore the integral is
        // S(0) - 4 pi (O0 r^2/6 + O2 r^4/20).
        const double ab      = a + b;
        const double norm    = std::pow(a, 2*n+1)*std::pow(b, 2*m+1)/(c_factorial[2*n]*c_factorial[2*m]);
        const double overlap = norm*c_factorial[2*n+2*m-2]/std::pow(ab, 2*n+2*m-1);
        const int    q       = 2*m - 2;
        // No term with r^(q-2) for the first row
        const double first   = (q > 0) ? q*(q+1)*c_factorial[2*n+q-2]/std::pow(ab, 2*n+q-1) : 0;
        const double laplace = norm*(first - 2*b*(q+1)*c_factorial[2*n+q-1]/std::pow(ab, 2*n+q)
                                     + b*b*c_factorial[2*n+q]/std::pow(ab, 2*n+q+1))/6;
        const double r2      = r*r;
        if (S)
        {
            // The integral of the first density times the potential of the second one
            double sum = 0;
            double bk  = 1;
            double abn = std::pow(ab, -2*n);
            for (int k = 0; k < 2*m; k++)
            {
                sum += pm[k]*bk*c_factorial[2*n-1+k]*abn;
                bk  *= b;
                abn /= ab;
            }
            *S = a/(2*n) - std::pow(a, 2*n+1)/c_factorial[2*n]*sum - r2*(overlap/6 + laplace*r2/20);
        }
        if (dSdr)
        {
            *dSdr = -r*(overlap/3 + laplace*r2/5);
        }
        return;
    }
    const double w    = y - x;
    const double emw  = std::exp(-w);
    const double ex   = std::exp(-x);
    const double ey   = std::exp(-y);
    const double sinv = 1/s;
    // The moments of exp(-w x), by a recursion that is stable for large w
    std::array<double, 4*SLATER_MAX> moments {};
    if (w > c_seriesMax)
    {
        moments[0] = (1 - emw)/w;
        for (int q = 0; q < 2*n+2*m-2; q++)
        {
            moments[q+1] = ((q+1)*moments[q] - emw)/w;
        }
    }
    // Powers of 1/s
    std::array<double, 4*SLATER_MAX+1> sinvPower {};
    sinvPower[0] = 1;
    for (int i = 1; i <= 2*n+2*m; i++)
    {
        sinvPower[i] = sinvPower[i-1]*sinv;
    }
    // The three integrals for each power of b times the distance in the
    // polynomials: over all s, over s < r and over s > r. The exponentials
    // exp(-y), exp(-x) and exp(-x) are taken out.
    const auto gm = integratedCoefficients(m);
    double     allG = 0, innerG = 0, outerG = 0;
    double     allP = 0, innerP = 0, outerP = 0;
    double     yj   = 1;
    for (int j = 0; j < 2*m; j++)
    {
        double all = 0;
        for (int i = 0; i <= j; i++)
        {
            all += c_binomial[j][i]*c_factorial[2*n-1+i]*sinvPower[2*n+i];
        }
        double outer = 0;
        for (int i = 0; i < 2*n; i++)
        {
            outer += c_binomial[2*n-1][i]*c_factorial[i+j]*sinvPower[i+j+1];
        }
        // With t = 1 - s/r the integral over s < r of s^(2n-1) (r-s)^j exp(-(a-b) s)
        const double inner = decayIntegral(j, 2*n-1, w, emw, moments.data());
        allG   += gm[j]*yj*all;
        innerG += gm[j]*yj*inner;
        outerG += gm[j]*yj*outer;
        allP   += pm[j]*yj*all;
        innerP += pm[j]*yj*inner;
        outerP += pm[j]*yj*outer;
        yj     *= y;
    }
    // The potential of the first charge and its derivative
    double polynomial = 0, derivative = 0;
    for (int k = 2*n-1; k >= 0; k--)
    {
        derivative = derivative*x + polynomial;
        polynomial = polynomial*x + pn[k];
    }
    const double nuclear = 1 - ex*polynomial;
    const double kappa   = std::pow(x, 2*n+1)/(2*y*c_factorial[2*n]);
    const double sumG    = ey*allG - ex*(innerG + outerG);
    if (S)
    {
        *S = (nuclear + kappa*sumG)/r;
    }
    if (dSdr)
    {
        *dSdr = (-nuclear + x*ex*(polynomial - derivative)
                 + kappa*y*(-ey*allP + ex*(innerP - outerP)) - kappa*sumG)/(r*r);
    }
}
