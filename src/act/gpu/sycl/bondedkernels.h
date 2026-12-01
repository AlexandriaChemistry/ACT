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
 * Bonded potentials and virtual sites for the GPU kernels, as the explicit
 * SIMD routines in forces_explicit_simd.cpp and the routines of
 * vsitehandler.cpp compute them, in single precision.
 * \author David van der Spoel <david.vanderspoel@icm.uu.se>
 */
#ifndef ACT_GPU_SYCL_BONDEDKERNELS_H
#define ACT_GPU_SYCL_BONDEDKERNELS_H

#include <cfloat>
#include <sycl/sycl.hpp>

#include "gpu.h"

namespace alexandria
{

namespace gpu
{

//! Cross product
inline void cross(const float *a, const float *b, float *axb)
{
    axb[0] = a[1]*b[2] - a[2]*b[1];
    axb[1] = a[2]*b[0] - a[0]*b[2];
    axb[2] = a[0]*b[1] - a[1]*b[0];
}

//! Inner product
inline float dot(const float *a, const float *b)
{
    return a[0]*b[0] + a[1]*b[1] + a[2]*b[2];
}

/*! \brief The forces of a dihedral, as dihedralForces in forces_explicit_simd.cpp
 * \param[in]  r_ij  Vector from j to i
 * \param[in]  r_kj  Vector from j to k
 * \param[in]  r_kl  Vector from l to k
 * \param[in]  m     r_ij x r_kj
 * \param[in]  n     r_kj x r_kl
 * \param[in]  iprm  |m|^2
 * \param[in]  iprn  |n|^2
 * \param[in]  nrkj2 |r_kj|^2
 * \param[in]  nrkj  |r_kj|
 * \param[in]  s     1/(|m| |n|)
 * \param[in]  ddphi The derivative of the energy to the angle
 * \param[out] f     The forces on i, j, k and l
 */
inline void dihedralForces(const float *r_ij, const float *r_kj, const float *r_kl,
                           const float *m, const float *n, float iprm, float iprn,
                           float nrkj2, float nrkj, float s, float ddphi, float f[4][3])
{
    float toler  = nrkj2*FLT_EPSILON;
    bool  ok     = iprm > toler && iprn > toler;
    float dd     = (ok ? ddphi : 0.0f)*nrkj;
    float s2     = s*s;
    float a      = -dd*(s2*iprn);
    float b      = dd*(s2*iprm);
    float nrkj_2 = 1.0f/(ok ? nrkj2 : 1.0f);
    float p      = dot(r_ij, r_kj)*nrkj_2;
    float q      = dot(r_kl, r_kj)*nrkj_2;
    for (int d = 0; d < 3; d++)
    {
        float f_i  = a*m[d];
        float f_l  = b*n[d];
        float svec = p*f_i - q*f_l;
        f[0][d] = f_i;
        f[1][d] = -(f_i - svec);
        f[2][d] = -(f_l + svec);
        f[3][d] = f_l;
    }
}

/*! \brief The angle i-j-k and its forces, as computeAngles in forces_explicit_simd.cpp
 * The energy is a function of the angle, of which the caller gives minus
 * the derivative.
 * \param[in]  rij    Vector from j to i
 * \param[in]  rkj    Vector from j to k
 * \param[in]  fangle Function that returns minus the derivative of the energy
 *                    to the angle, given the angle
 * \param[out] f      Forces on i, j and k
 * \return the cosine of the angle
 */
template <typename FAngle>
inline float angleForces(const float *rij, const float *rkj, FAngle fangle, float f[4][3])
{
    float ip    = dot(rij, rkj);
    float ipa   = dot(rij, rij);
    float ipb   = dot(rkj, rkj);
    float ipab  = ipa*ipb;
    float costh = ipab > 0 ? ip*sycl::rsqrt(ipab) : 1.0f;
    costh       = sycl::fmin(sycl::fmax(costh, -1.0f), 1.0f);
    float fa    = fangle(sycl::acos(costh));
    // There is no force for angles of 0 and 180 degrees
    float costh2 = costh*costh;
    float st     = costh2 < 1 ? fa*sycl::rsqrt(1 - costh2) : 0.0f;
    float sth    = st*costh;
    float nrij_1 = sycl::rsqrt(ipa);
    float nrkj_1 = sycl::rsqrt(ipb);
    float cik    = st*nrij_1*nrkj_1;
    float cii    = sth*nrij_1*nrij_1;
    float ckk    = sth*nrkj_1*nrkj_1;
    for (int d = 0; d < 3; d++)
    {
        float f_i = -(cik*rkj[d] - cii*rij[d]);
        float f_k = -(cik*rij[d] - ckk*rkj[d]);
        f[0][d] = f_i;
        f[1][d] = -f_i - f_k;
        f[2][d] = f_k;
    }
    return costh;
}

/*! \brief Compute one bonded interaction
 * \param[in]  kernel The potential
 * \param[in]  p      The parameters, see BondedKernel
 * \param[in]  r      Positions of the second to fourth particle relative
 *                    to the first, r[0] of particle 1 and so on
 * \param[out] f      Forces on the particles, zero for those not used
 * \return the energy
 */
inline float bondedInteraction(BondedKernel kernel, const float *p, const float r[3][3], float f[4][3])
{
    for (int k = 0; k < 4; k++)
    {
        for (int d = 0; d < 3; d++)
        {
            f[k][d] = 0;
        }
    }
    switch (kernel)
    {
    case BondedKernel::HarmonicAngle:
    case BondedKernel::QuarticAngle:
    case BondedKernel::UreyBradley:
    {
        // Atoms i j k, r_ij = x_i - x_j, r_kj = x_k - x_j
        float rij[3], rkj[3];
        for (int d = 0; d < 3; d++)
        {
            rij[d] = -r[0][d];
            rkj[d] = r[1][d] - r[0][d];
        }
        float energy = 0;
        if (kernel == BondedKernel::QuarticAngle)
        {
            // The angle and the coefficients of the powers of the deviation
            angleForces(rij, rkj, [p, &energy](float theta)
            {
                float dth = theta - p[0];
                energy = p[1] + dth*(p[2] + dth*(p[3] + dth*(p[4] + dth*p[5])));
                return -(p[2] + dth*(2*p[3] + dth*(3*p[4] + dth*(4*p[5]))));
            }, f);
            return energy;
        }
        // The force constant and the angle
        angleForces(rij, rkj, [p, &energy](float theta)
        {
            float dth = theta - p[1];
            energy = 0.5f*p[0]*dth*dth;
            return -p[0]*dth;
        }, f);
        if (kernel == BondedKernel::UreyBradley)
        {
            // The distance of i and k, as ureyBradleyOne in forces_simd.cpp,
            // with r_ik = x_i - x_k
            float rik[3];
            for (int d = 0; d < 3; d++)
            {
                rik[d] = -r[1][d];
            }
            float rik2 = dot(rik, rik);
            float dr   = sycl::sqrt(rik2) - p[2];
            energy    += 0.5f*p[3]*dr*dr;
            // Its force is there at all angles, also at 0 and 180 degrees,
            // where the angle has none (issue #1689)
            if (rik2 > 0)
            {
                float fub = -p[3]*dr*sycl::rsqrt(rik2);
                for (int d = 0; d < 3; d++)
                {
                    f[0][d] += fub*rik[d];
                    f[2][d] -= fub*rik[d];
                }
            }
        }
        return energy;
    }
    case BondedKernel::LinearAngle:
    {
        // As linearAngleOne in forces_simd.cpp
        float a = p[0], klin = p[1], b = 1 - a;
        float dr2 = 0;
        for (int d = 0; d < 3; d++)
        {
            float rij = -r[0][d];
            float rkj = r[1][d] - r[0][d];
            float dr  = -a*rij - b*rkj;
            dr2      += dr*dr;
            float f_i = a*klin*dr;
            float f_k = b*klin*dr;
            f[0][d] = f_i;
            f[1][d] = -(f_i + f_k);
            f[2][d] = f_k;
        }
        return 0.5f*klin*dr2;
    }
    case BondedKernel::CrossBondAngle:
    {
        // As crossBondAngleOne in forces_simd.cpp, with j the central atom
        float rij[3], rkj[3], rik[3];
        for (int d = 0; d < 3; d++)
        {
            rij[d] = -r[0][d];
            rkj[d] = r[1][d] - r[0][d];
            rik[d] = -r[1][d];
        }
        float nrij_1 = sycl::rsqrt(dot(rij, rij));
        float nrkj_1 = sycl::rsqrt(dot(rkj, rkj));
        float nrik_1 = sycl::rsqrt(dot(rik, rik));
        // Deviations of the two bond lengths and of the distance of the outer atoms
        float d1     = dot(rij, rij)*nrij_1 - p[0];
        float d2     = dot(rkj, rkj)*nrkj_1 - p[1];
        float d3     = dot(rik, rik)*nrik_1 - p[2];
        float dbonds = d1 + d2;
        // Minus the derivatives of the energy to the three distances, divided by them
        float fbi = -(p[3]*d3 + p[4]*d2)*nrij_1;
        float fbk = -(p[3]*d3 + p[4]*d1)*nrkj_1;
        float f13 = -(p[3]*dbonds + p[5]*d3)*nrik_1;
        for (int d = 0; d < 3; d++)
        {
            float f_i = fbi*rij[d] + f13*rik[d];
            float f_k = fbk*rkj[d] - f13*rik[d];
            f[0][d] = f_i;
            f[1][d] = -(f_i + f_k);
            f[2][d] = f_k;
        }
        return p[3]*d3*dbonds + p[4]*d1*d2 + 0.5f*p[5]*d3*d3;
    }
    case BondedKernel::FourierDihedral:
    case BondedKernel::HarmonicDihedral:
    case BondedKernel::ProperDihedral:
    {
        // Atoms i j k l, as dihedralVectors
        float r_ij[3], r_kj[3], r_kl[3], m[3], n[3];
        for (int d = 0; d < 3; d++)
        {
            r_ij[d] = -r[0][d];
            r_kj[d] = r[1][d] - r[0][d];
            r_kl[d] = r[1][d] - r[2][d];
        }
        cross(r_ij, r_kj, m);
        cross(r_kj, r_kl, n);
        float iprm  = dot(m, m);
        float iprn  = dot(n, n);
        float nrkj2 = dot(r_kj, r_kj);
        float mn    = dot(m, n);
        float ipr   = dot(r_ij, n);
        float mn2   = iprm*iprn;
        float s     = sycl::rsqrt(mn2 > 0 ? mn2 : 1.0f);
        float nrkj  = sycl::sqrt(nrkj2);
        if (kernel == BondedKernel::HarmonicDihedral)
        {
            float phi = sycl::atan2(nrkj*ipr, mn);
            dihedralForces(r_ij, r_kj, r_kl, m, n, iprm, iprn, nrkj2, nrkj, s, p[0]*phi, f);
            return 0.5f*p[0]*phi*phi;
        }
        if (kernel == BondedKernel::ProperDihedral)
        {
            // As properOne in forces_simd.cpp: the angle, the force constant
            // and the multiplicity, with the signed angle of dih_angle
            float phi   = sycl::atan2(nrkj*ipr, mn);
            float mdphi = p[2]*phi - p[0];
            float ddphi = -p[1]*p[2]*sycl::sin(mdphi);
            dihedralForces(r_ij, r_kj, r_kl, m, n, iprm, iprn, nrkj2, nrkj, s, ddphi, f);
            return p[1]*(1 + sycl::cos(mdphi));
        }
        // Fourier: c0..c5 in p[0..5], the number of them in p[6]
        int   nparam  = static_cast<int>(p[6]);
        float cos_phi = -(mn2 > 0 ? mn*s : 1.0f);
        float cosfac  = 1;
        float ener    = p[0];
        float dvdphi  = 0;
        for (int j = 1; j < nparam; j++)
        {
            dvdphi += j*p[j]*cosfac;
            cosfac *= cos_phi;
            ener   += p[j]*cosfac;
        }
        dvdphi *= nrkj*ipr*s;
        dihedralForces(r_ij, r_kj, r_kl, m, n, iprm, iprn, nrkj2, nrkj, s, dvdphi, f);
        return ener;
    }
    }
    return 0;
}

/*! \brief The position of a virtual site relative to its first parent
 * As constructSlots and the construction routines in vsitehandler.cpp,
 * with the parents ordered as those routines get them, see VsiteEntry.
 * \param[in]  kind The construction, see VsiteKind
 * \param[in]  p    The parameters
 * \param[in]  r    The positions of the other parents relative to the first,
 *                  r[0] of the second parent and so on
 * \param[out] x    The position of the site relative to the first parent
 */
inline void vsitePosition(VsiteKind kind, const float *p, const float r[3][3], float *x)
{
    switch (kind)
    {
    case VsiteKind::Copy:
        x[0] = x[1] = x[2] = 0;
        return;
    case VsiteKind::Linear2:
        for (int d = 0; d < 3; d++)
        {
            x[d] = p[0]*r[0][d];
        }
        return;
    case VsiteKind::Fd2:
    {
        float factor = p[0]*sycl::rsqrt(dot(r[0], r[0]));
        for (int d = 0; d < 3; d++)
        {
            x[d] = factor*r[0][d];
        }
        return;
    }
    case VsiteKind::Linear3:
        // c*xj + a*xi + b*xk with xi the first parent: a*0 + c*rj + b*rk
        for (int d = 0; d < 3; d++)
        {
            x[d] = (1 - p[0] - p[1])*r[0][d] + p[1]*r[1][d];
        }
        return;
    case VsiteKind::Fd3:
    {
        // xij = xi - xj, xjk = xk - xj, temp = xij + a xjk, x = xj + c temp
        float temp[3];
        for (int d = 0; d < 3; d++)
        {
            temp[d] = -r[0][d] + p[0]*(r[1][d] - r[0][d]);
        }
        float c = p[1]*sycl::rsqrt(dot(temp, temp));
        for (int d = 0; d < 3; d++)
        {
            x[d] = r[0][d] + c*temp[d];
        }
        return;
    }
    case VsiteKind::Fad3:
    {
        // As constr_vsite3FAD: xij = xj - xi, xjk = xk - xj, xp the part
        // of xjk perpendicular to xij, x = xi + d cos(theta) xij/|xij|
        // + d sin(theta) xp/|xp|
        float xjk[3], xp[3];
        for (int d = 0; d < 3; d++)
        {
            xjk[d] = r[1][d] - r[0][d];
        }
        float invdij = sycl::rsqrt(dot(r[0], r[0]));
        float c1     = invdij*invdij*dot(r[0], xjk);
        for (int d = 0; d < 3; d++)
        {
            xp[d] = xjk[d] - c1*r[0][d];
        }
        float a1 = p[1]*sycl::cos(p[0])*invdij;
        float b1 = p[1]*sycl::sin(p[0])*sycl::rsqrt(dot(xp, xp));
        for (int d = 0; d < 3; d++)
        {
            x[d] = a1*r[0][d] + b1*xp[d];
        }
        return;
    }
    case VsiteKind::Out3:
    {
        // x = xi + a xij + b xik + c (xij x xik), xij = xj - xi, xik = xk - xi
        float temp[3];
        cross(r[0], r[1], temp);
        for (int d = 0; d < 3; d++)
        {
            x[d] = p[0]*r[0][d] + p[1]*r[1][d] + p[2]*temp[d];
        }
        return;
    }
    case VsiteKind::Linear4:
        // d*xj + a*xi + b*xk + c*xl with xi first
        for (int d = 0; d < 3; d++)
        {
            x[d] = (1 - p[0] - p[1] - p[2])*r[0][d] + p[1]*r[1][d] + p[2]*r[2][d];
        }
        return;
    }
}

/*! \brief Spread the force on a virtual site over its parents
 * The transpose of the derivative of vsitePosition with respect to the
 * positions of the parents, as the spreading routines in vsitehandler.cpp:
 * the work of the forces on the parents equals that of the force on the
 * site for every displacement of the parents.
 * \param[in]  kind The construction, see VsiteKind
 * \param[in]  p    The parameters
 * \param[in]  r    The positions of the other parents relative to the first,
 *                  as vsitePosition gets them
 * \param[in]  f    The force on the site
 * \param[out] fr   The forces on the other parents, fr[0] of the second
 *                  parent and so on, zero for parents that the site does
 *                  not have. The first parent gets f minus their sum.
 */
inline void vsiteSpread(VsiteKind kind, const float *p, const float r[3][3], const float *f, float fr[3][3])
{
    for (int k = 0; k < 3; k++)
    {
        for (int d = 0; d < 3; d++)
        {
            fr[k][d] = 0;
        }
    }
    switch (kind)
    {
    case VsiteKind::Copy:
        return;
    case VsiteKind::Linear2:
        for (int d = 0; d < 3; d++)
        {
            fr[0][d] = p[0]*f[d];
        }
        return;
    case VsiteKind::Fd2:
    {
        // x = p[0] r/|r|: the part of f perpendicular to r, scaled
        float inv = sycl::rsqrt(dot(r[0], r[0]));
        float uf  = inv*inv*dot(r[0], f);
        for (int d = 0; d < 3; d++)
        {
            fr[0][d] = p[0]*inv*(f[d] - uf*r[0][d]);
        }
        return;
    }
    case VsiteKind::Linear3:
        for (int d = 0; d < 3; d++)
        {
            fr[0][d] = (1 - p[0] - p[1])*f[d];
            fr[1][d] = p[1]*f[d];
        }
        return;
    case VsiteKind::Fd3:
    {
        // x = r0 + p[1] temp/|temp|, temp = -(1 + p[0]) r0 + p[0] r1
        float temp[3];
        for (int d = 0; d < 3; d++)
        {
            temp[d] = -r[0][d] + p[0]*(r[1][d] - r[0][d]);
        }
        float inv = sycl::rsqrt(dot(temp, temp));
        float uf  = inv*inv*dot(temp, f);
        for (int d = 0; d < 3; d++)
        {
            float fp = p[1]*inv*(f[d] - uf*temp[d]);
            fr[0][d] = f[d] - (1 + p[0])*fp;
            fr[1][d] = p[0]*fp;
        }
        return;
    }
    case VsiteKind::Fad3:
    {
        // x = A r0/|r0| + B xp/|xp|, xp the part of xjk = r1 - r0
        // perpendicular to r0, A = p[1] cos(p[0]), B = p[1] sin(p[0])
        float xjk[3], xp[3], h[3];
        for (int d = 0; d < 3; d++)
        {
            xjk[d] = r[1][d] - r[0][d];
        }
        float invdij = sycl::rsqrt(dot(r[0], r[0]));
        float c1     = invdij*invdij*dot(r[0], xjk);
        for (int d = 0; d < 3; d++)
        {
            xp[d] = xjk[d] - c1*r[0][d];
        }
        float invp = sycl::rsqrt(dot(xp, xp));
        float a1   = p[1]*sycl::cos(p[0])*invdij;
        float b1   = p[1]*sycl::sin(p[0])*invp;
        // The part of f perpendicular to xp, scaled
        float upf  = invp*invp*dot(xp, f);
        for (int d = 0; d < 3; d++)
        {
            h[d] = b1*(f[d] - upf*xp[d]);
        }
        // The components along r0, of unit length, of h and f
        float uh = invdij*dot(r[0], h);
        float uf = invdij*dot(r[0], f);
        for (int d = 0; d < 3; d++)
        {
            float u  = invdij*r[0][d];
            float ph = h[d] - uh*u;
            fr[1][d] = ph;
            fr[0][d] = a1*(f[d] - uf*u) - (1 + c1)*ph - uh*invdij*xp[d];
        }
        return;
    }
    case VsiteKind::Out3:
    {
        // x = a r0 + b r1 + c (r0 x r1)
        float r1f[3], fr0[3];
        cross(r[1], f, r1f);
        cross(f, r[0], fr0);
        for (int d = 0; d < 3; d++)
        {
            fr[0][d] = p[0]*f[d] + p[2]*r1f[d];
            fr[1][d] = p[1]*f[d] + p[2]*fr0[d];
        }
        return;
    }
    case VsiteKind::Linear4:
        for (int d = 0; d < 3; d++)
        {
            fr[0][d] = (1 - p[0] - p[1] - p[2])*f[d];
            fr[1][d] = p[1]*f[d];
            fr[2][d] = p[2]*f[d];
        }
        return;
    }
}

} // namespace gpu

} // namespace alexandria

#endif
