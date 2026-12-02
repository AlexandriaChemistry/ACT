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
 * The Coulomb interaction of 1s Slater charges and point charges for the
 * GPU kernels, in single precision. The mathematical functions are those
 * of a class, such that the processor can compute the same in a test.
 *
 * The integrals of slater_integrals.cpp, Slater_1S_1S and Nuclear_1S and
 * their derivatives, are differences of large numbers for close widths,
 * since they divide by the cube of the difference of the widths, and at
 * short distances, where the Coulomb interaction of point charges is
 * subtracted. In single precision nothing would remain of them. Here they
 * are written such that no such differences are taken:
 *
 * Slater and point charge, with y = 2 zeta r:
 *   r J    = tau2(y) + y exp(-y)/2
 *   r^2 F  = tau3(y)
 * where tau_k(y) = exp(-y) sum_{j>=k} y^j/j! = 1 - exp(-y) sum_{j<k} y^j/j!,
 * of which the series is used for small y.
 *
 * Two Slater charges with widths zi >= zj, s = (zi + zj) r,
 * delta = (zi - zj)/(zi + zj), d = delta s, t = zj/zi:
 *
 * 1. s < 2: the Taylor series r J = sum_n s^n p_n(delta^2), in which the
 *    p_n are polynomials with a factor (1 - delta^2)^k, such that
 *    r^2 F = -sum_n (n-1) s^n p_n(delta^2). It also holds at zero distance.
 *
 * 2. Otherwise, widths that differ a factor of two or more:
 *    r J   = cA tau2(2 zi r) + cB tau2(2 zj r) +
 *            (zi r exp(-2 zi r) t^4 (5 - t^2) + zj r exp(-2 zj r) (1 - 5 t^2))/(1 - t^2)^3
 *    r^2 F = cA tau3(2 zi r) + cB tau3(2 zj r) -
 *            4 (zi r)^2 t^4 (exp(-2 zj r) - exp(-2 zi r))/(1 - t^2)^3
 *    with cA = t^4 (3 - t^2)/(1 - t^2)^3 and cB = (1 - 3 t^2)/(1 - t^2)^3.
 *
 * 3. Otherwise, also for equal widths:
 *    r J   = 1 - exp(-s) (k0(d) A0 + k1(d) A1)
 *    r^2 F = 1 - exp(-s) (k0(d) B0 + k1(d) B1 + k2(d) B2)
 *    where k_n(d) = sum_j d^2j/(2^j j! (2n+2j+1)!!), the modified spherical
 *    Bessel function of the first kind of order n divided by d^n, k0 =
 *    sinh(d)/d, and A and B polynomials in s and delta^2, see slaterTerm.
 *    The division by the cube of the difference of the widths is in the
 *    k_n, which have a series for small d.
 *
 * The relative error is below 4e-7 for the energy and below 3e-6 for the
 * force, for all widths and distances, as compared to a calculation with
 * 80 digits.
 *
 * \author David van der Spoel <david.vanderspoel@icm.uu.se>
 * \ingroup module_gpu
 */
#ifndef ACT_GPU_SLATER1S_H
#define ACT_GPU_SLATER1S_H

#include <cmath>

namespace alexandria
{

namespace gpu
{

//! The mathematical functions of the standard library, see slaterTerm
struct StdMath
{
    //! \return the exponential function of x
    static float exp(float x) { return std::exp(x); }
    //! \return the exponential function of x
    static double exp(double x) { return std::exp(x); }
};

//! The value of s = (zi + zj) r below which the Taylor series is used, see slaterTerm
constexpr float slaterSeriesMax = 2.0f;

//! The number of terms of the Taylor series, see slaterTerm
constexpr int slaterSeriesTerms = 18;

//! The ratio of the widths below which the terms of each charge are computed, see slaterTerm
constexpr float slaterDirectRatio = 0.5f;

//! The value of d = (zi - zj) r below which the series of k_n(d) are used, see slaterTerm
constexpr float slaterBesselMax = 2.0f;

//! The value of y below which the series of tau3(y) is used, see slaterTau3
constexpr float slaterTauMax = 1.5f;

/*! \brief tau3(y)/y^3 with tau3(y) = 1 - exp(-y) (1 + y + y^2/2)
 * For small y the series exp(-y) sum_{k>=3} y^(k-3)/k! is used, which has
 * only positive terms.
 * \tparam     M  The mathematical functions
 * \param[in]  y  The argument, not negative
 * \param[out] ey exp(-y)
 * \return tau3(y)/y^3, which is 1/6 for y = 0
 */
template <typename M>
inline float slaterTau3(float y, float *ey)
{
    *ey = M::exp(-y);
    if (y < slaterTauMax)
    {
        return (*ey)*(0.166666667f + y*(0.0416666667f + y*(0.00833333333f + y*(0.00138888889f + y*(0.000198412698f + y*(2.48015873e-5f + y*(2.75573192e-6f + y*(2.75573192e-7f + y*(2.50521084e-8f + y*(2.0876757e-9f + y*(1.60590438e-10f)))))))))));
    }
    return (1 - (*ey)*(1 + y*(1 + 0.5f*y)))/(y*y*y);
}

/*! \brief Energy and scalar force divided by r of one term of a Coulomb interaction of Slater charges
 * As Coulomb_SS and DCoulomb_SS for charges of the first row and point
 * charges, see the description of this file. Particles on top of each
 * other have an energy unless both are point charges.
 * \tparam     M     The mathematical functions
 * \param[in]  qq    The charge product
 * \param[in]  zi    The width of the first charge, zero for a point charge
 * \param[in]  zj    The width of the second charge, zero for a point charge
 * \param[in]  rsq   The distance squared
 * \param[in]  rinv  The inverse distance, zero if rsq is zero
 * \param[out] fscal The scalar force divided by r, added to. It is finite
 *                   for a distance zero if one of the charges has a width.
 * \return the energy
 */
template <typename M>
inline float slaterTerm(float qq, float zi, float zj, float rsq, float rinv, float *fscal)
{
    if (zi == 0 && zj == 0)
    {
        // Two point charges
        if (rsq > 0)
        {
            *fscal += qq*rinv*rinv*rinv;
            return qq*rinv;
        }
        return 0;
    }
    float r = rsq*rinv;
    if (zi == 0 || zj == 0)
    {
        // A Slater charge and a point charge, without dividing by r
        float zeta2 = 2*(zi + zj);
        float y     = zeta2*r;
        float ey;
        float t3    = slaterTau3<M>(y, &ey);
        *fscal     += qq*zeta2*zeta2*zeta2*t3;
        return qq*zeta2*(y*y*t3 + 0.5f*ey*(y + 1));
    }
    if (zj > zi)
    {
        float tmp = zi;
        zi        = zj;
        zj        = tmp;
    }
    float zs = zi + zj;
    float s  = zs*r;
    if (s < slaterSeriesMax)
    {
        float dl = (zi - zj)/zs;
        float x  = dl*dl;
        // 1 - delta^2 without the difference
        float y  = 4*zi*zj/(zs*zs);
        float y3 = y*y*y;
        float y4 = y3*y;
        float p[slaterSeriesTerms+1];
        p[0]  = 0;
        p[1]  = y*(0.3125f + x*(-0.0625f));
        p[2]  = 0;
        p[3]  = y3*(-0.0104166667f);
        p[4]  = 0;
        p[5]  = y4*(0.000520833333f);
        p[6]  = 0;
        p[7]  = y4*(-6.20039683e-5f + x*(1.24007937e-5f));
        p[8]  = y4*(2.48015873e-5f);
        p[9]  = y4*(-6.02816358e-6f + x*(-2.41126543e-6f + x*(1.72233245e-7f)));
        p[10] = y4*(1.10229277e-6f + x*(1.10229277e-6f));
        p[11] = y4*(-1.64404461e-7f + x*(-2.9592803e-7f + x*(-4.22754329e-8f + x*(1.56575677e-9f))));
        p[12] = y4*(2.0876757e-8f + x*(5.84549196e-8f + x*(2.0876757e-8f)));
        p[13] = y4*(-2.31852445e-9f + x*(-9.27409782e-9f + x*(-5.96192002e-9f + x*(-4.41623706e-10f + x*(1.00369024e-11f)))));
        p[14] = y4*(2.29414912e-10f + x*(1.23884052e-9f + x*(1.23884052e-9f + x*(2.29414912e-10f))));
        p[15] = y4*(-2.05039578e-11f + x*(-1.43527704e-10f + x*(-2.05039578e-10f + x*(-6.83465259e-11f + x*(-3.10666027e-12f + x*(4.77947733e-14f))))));
        p[16] = y4*(1.67281707e-12f + x*(1.47207902e-11f + x*(2.83900954e-11f + x*(1.47207902e-11f + x*(1.67281707e-12f)))));
        p[17] = y4*(-1.25636996e-13f + x*(-1.35687956e-12f + x*(-3.39219889e-12f + x*(-2.51273992e-12f + x*(-5.13969529e-13f + x*(-1.58144471e-14f + x*(1.75716078e-16f)))))));
        p[18] = y4*(8.7467559e-15f + x*(1.13707827e-13f + x*(3.57367455e-13f + x*(3.57367455e-13f + x*(1.13707827e-13f + x*(8.7467559e-15f))))));
        // J = zs sum_n s^(n-1) p_n and F/r = -zs^3 sum_n (n-1) s^(n-3) p_n
        float e = 0;
        float f = 0;
        for (int n = slaterSeriesTerms; n >= 1; n--)
        {
            e = e*s + p[n];
            if (n >= 3)
            {
                f = f*s + (n - 1)*p[n];
            }
        }
        *fscal -= qq*zs*zs*zs*f;
        return qq*zs*e;
    }
    float a = zi*r;
    float b = zj*r;
    float t = zj/zi;
    float jr, fr;
    if (t < slaterDirectRatio)
    {
        float t2  = t*t;
        float t4  = t2*t2;
        float om  = 1 - t2;
        float inv = 1/(om*om*om);
        float cA  = t4*(3 - t2)*inv;
        float cB  = (1 - 3*t2)*inv;
        float ya  = 2*a;
        float yb  = 2*b;
        float ea, eb;
        // tau3 and tau2 = tau3 + exp(-y) y^2/2
        float t3a = ya*ya*ya*slaterTau3<M>(ya, &ea);
        float t3b = yb*yb*yb*slaterTau3<M>(yb, &eb);
        float t2a = t3a + 2*a*a*ea;
        float t2b = t3b + 2*b*b*eb;
        jr = cA*t2a + cB*t2b + (a*ea*t4*(5 - t2) + b*eb*(1 - 5*t2))*inv;
        fr = cA*t3a + cB*t3b - 4*a*a*t4*(eb - ea)*inv;
    }
    else
    {
        float dl = (zi - zj)/zs;
        float x  = dl*dl;
        float d  = dl*s;
        float d2 = d*d;
        // exp(-s) k_n(d)
        float k0, k1, k2;
        if (d < slaterBesselMax)
        {
            float es = M::exp(-s);
            k1 = es*(0.333333333f + d2*(0.0333333333f + d2*(0.00119047619f + d2*(2.20458554e-5f + d2*(2.50521084e-7f + d2*(1.92708526e-9f + d2*(1.07060292e-11f + d2*(4.49833161e-14f))))))));
            k2 = es*(0.0666666667f + d2*(0.00476190476f + d2*(0.000132275132f + d2*(2.00416867e-6f + d2*(1.92708526e-8f + d2*(1.28472351e-10f + d2*(6.29766425e-13f + d2*(2.36754295e-15f))))))));
            k0 = 3*k1 + d2*k2;
        }
        else
        {
            float ea = M::exp(-2*a);
            float eb = M::exp(-2*b);
            k0 = 0.5f*(eb - ea)/d;
            k1 = (0.5f*(eb + ea) - k0)/d2;
            k2 = (k0 - 3*k1)/d2;
        }
        float ca = (11 + x*(6 - x))*0.0625f;
        float kk = (1 - x)*(3 + x)*0.0625f;
        float ll = (1 + x)*(1 + x*(x - 10))*0.0625f;
        float a0 = 1 + s*(ca + s*kk);
        float a1 = s*s*(x*(1 + s*ca) + s*ll);
        float b0 = (1 + s)*a0 - s*(ca + 2*s*kk);
        float b1 = (1 + s)*a1 - d2*a0 - s*s*(x*(2 + 3*s*ca) + 3*s*ll);
        float b2 = -d2*a1;
        jr = 1 - (k0*a0 + k1*a1);
        fr = 1 - (k0*b0 + k1*b1 + k2*b2);
    }
    *fscal += qq*fr*rinv*rinv*rinv;
    return qq*jr*rinv;
}

//! Relative difference of the widths below which slaterCoulomb interpolates, as closeWidths in Slater_1S_1S.cpp
constexpr double slaterCloseWidths = 1e-2;

/*! \brief The Coulomb integral of two 1s Slater charges of different or equal widths in double precision
 * As Slater_1S_1SFormula in Slater_1S_1S.cpp, divided by the exponentials.
 * \tparam    M  The mathematical functions
 * \param[in] r  The distance
 * \param[in] xi The width of the first charge, not zero
 * \param[in] xj The width of the second charge, not zero
 * \return the integral
 */
template <typename M>
inline double slaterFormula(double r, double xi, double xj)
{
    double rxi = r*xi;
    double rxj = r*xj;
    // The exponentials have negative arguments here, such that large
    // distances do not overflow
    if (xi == xj)
    {
        if (r == 0)
        {
            return (5*xi)/8;
        }
        return (1/r)*(1 - M::exp(-2*rxi)*(24 + 33*rxi + 18*rxi*rxi + 4*rxi*rxi*rxi)/24);
    }
    if (r == 0)
    {
        double xs = xi + xj;
        return (xi*xj*(xi*xi + 3*xi*xj + xj*xj))/(xs*xs*xs);
    }
    double rxi2 = rxi*rxi;
    double rxj2 = rxj*rxj;
    double rxij = rxi + rxj;
    double dif  = rxi2 - rxj2;
    double dm   = rxi - rxj;
    return (1/r)*((dif*dif*dif +
                   M::exp(-2*rxi)*rxj2*rxj2*(-3*rxi2 - rxi2*rxi + rxj2 + rxi*rxj2) -
                   M::exp(-2*rxj)*rxi2*rxi2*(rxi2*(1 + rxj) - rxj2*(3 + rxj)))/
                  (dm*dm*dm*rxij*rxij*rxij));
}

/*! \brief The Coulomb integral of 1s Slater charges and point charges in double precision
 * As Coulomb_SS for charges of the first row and point charges, with the
 * formulas of slater_integrals.cpp and Slater_1S_1S.cpp, for the charge
 * generation, which needs the integrals at the distances of atoms only.
 * \tparam    M  The mathematical functions
 * \param[in] r  The distance
 * \param[in] xi The width of the first charge, zero for a point charge
 * \param[in] xj The width of the second charge, zero for a point charge
 * \return the integral
 */
template <typename M>
inline double slaterCoulomb(double r, double xi, double xj)
{
    if (xi > 0 && xj > 0)
    {
        // As Slater_1S_1S
        double xm = 0.5*(xi + xj);
        double d  = (xi > xj ? xi - xj : xj - xi)/xm;
        if (r == 0 || xi == xj || d >= slaterCloseWidths)
        {
            return slaterFormula<M>(r, xi, xj);
        }
        double s0 = slaterFormula<M>(r, xm, xm);
        double s1 = slaterFormula<M>(r, xm*(1 - slaterCloseWidths/2), xm*(1 + slaterCloseWidths/2));
        double f  = d/slaterCloseWidths;
        return s0 + (s1 - s0)*f*f;
    }
    double xn = xi > 0 ? xi : xj;
    if (xn > 0)
    {
        // As Nuclear_1S
        if (r == 0)
        {
            return xn;
        }
        return 1/r - (1 + r*xn)*M::exp(-2*r*xn)/r;
    }
    return r == 0 ? 0.0 : 1/r;
}

} // namespace gpu

} // namespace alexandria

#endif
