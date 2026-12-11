/*
 * This file is part of the GROMACS molecular simulation package.
 *
 * Copyright (c) 1991-2000, University of Groningen, The Netherlands.
 * Copyright (c) 2001-2004, The GROMACS development team.
 * Copyright (c) 2012,2014,2015,2016,2017 by the GROMACS development team.
 * Copyright (c) 2018,2019,2020, by the GROMACS development team, led by
 * Mark Abraham, David van der Spoel, Berk Hess, and Erik Lindahl,
 * and including many others, as listed in the AUTHORS file in the
 * top-level source directory and at http://www.gromacs.org.
 * Copyright (C) 2026, the Alexandria Chemistry Toolkit developers.
 *
 * GROMACS is free software; you can redistribute it and/or
 * modify it under the terms of the GNU Lesser General Public License
 * as published by the Free Software Foundation; either version 2.1
 * of the License, or (at your option) any later version.
 *
 * GROMACS is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
 * Lesser General Public License for more details.
 *
 * You should have received a copy of the GNU Lesser General Public
 * License along with GROMACS; if not, see
 * http://www.gnu.org/licenses, or write to the Free Software Foundation,
 * Inc., 51 Franklin Street, Fifth Floor, Boston, MA  02110-1301  USA.
 *
 * If you want to redistribute modifications to GROMACS, please
 * consider that scientific software is very special. Version
 * control is crucial - bugs must be traceable. We will be happy to
 * consider code for inclusion in the official distribution, but
 * derived work must not be called official GROMACS. Details are found
 * in the README & COPYING files - if they are missing, get the
 * official version at http://www.gromacs.org.
 *
 * To help us fund GROMACS development, we humbly ask that you cite
 * the research papers on the package. Check out http://www.gromacs.org.
 */
/* Adopted for ACT structure by DvdS 2023-05 */

#include "actpre.h"

#include <cmath>
#include <cstddef>
#include <vector>

#include "act/topology/actatom.h"
#include "act/utility/rotation.h"
#include "gromacs/math/functions.h"
#include "gromacs/math/vec.h"
#include "gromacs/math/vectypes.h"
#include "gromacs/utility/exceptions.h"
#include "gromacs/utility/real.h"
#include "gromacs/utility/stringutil.h"
#include "princ.h"

namespace alexandria
{

/*! \brief Check the index that the routines here need
 * \param[in] routine The name of the calling routine
 * \param[in] index   List of atom numbers
 * \param[in] natom   The number of coordinates
 * \throws InvalidInputError if the index is empty or an atom number is out of range
 */
static void checkIndex(const char             *routine,
                       const std::vector<int> &index,
                       size_t                  natom)
{
    if (index.empty())
    {
        GMX_THROW(gmx::InvalidInputError(gmx::formatString("%s needs an index with at least one atom", routine).c_str()));
    }
    for (const int ai : index)
    {
        if (ai < 0 || static_cast<size_t>(ai) >= natom)
        {
            GMX_THROW(gmx::InvalidInputError(gmx::formatString("%s: atom number %d in the index is out of range, there are %zu coordinates",
                                                               routine, ai, natom).c_str()));
        }
    }
}

void principal_comp(const std::vector<int>       &index,
                    const std::vector<real>      &mass,
                    const std::vector<gmx::RVec> &x, 
                    matrix                       *trans,
                    gmx::RVec                    *inertia)
{
    checkIndex("principal_comp", index, x.size());
    // The inertia tensor
    double inten[DIM][DIM] = { { 0 } };
    for (size_t i = 0; (i < index.size()); i++)
    {
        int  ai = index[i];
        real mm = mass[ai];
        real rx = x[ai][XX];
        real ry = x[ai][YY];
        real rz = x[ai][ZZ];
        inten[0][0] += mm * (gmx::square(ry) + gmx::square(rz));
        inten[1][1] += mm * (gmx::square(rx) + gmx::square(rz));
        inten[2][2] += mm * (gmx::square(rx) + gmx::square(ry));
        inten[1][0] -= mm * (ry * rx);
        inten[2][0] -= mm * (rx * rz);
        inten[2][1] -= mm * (rz * ry);
    }
    // The moments of inertia in increasing order and the principal axes,
    // which form a rotation.
    double dd[DIM], ev[DIM][DIM];
    diagonalizeSymmetric(inten, dd, ev);
    for (int i = 0; (i < DIM); i++)
    {
        (*inertia)[i] = dd[i];
        for (int m = 0; (m < DIM); m++)
        {
            (*trans)[i][m] = ev[i][m];
        }
    }
}

void rotate_atoms(const std::vector<int> &index,
                  std::vector<gmx::RVec> *x,
                  const matrix            trans)
{
    checkIndex("rotate_atoms", index, x->size());
    for (const int ii : index)
    {
        real xt   = (*x)[ii][XX];
        real yt   = (*x)[ii][YY];
        real zt   = (*x)[ii][ZZ];
        (*x)[ii][XX] = trans[XX][XX] * xt + trans[XX][YY] * yt + trans[XX][ZZ] * zt;
        (*x)[ii][YY] = trans[YY][XX] * xt + trans[YY][YY] * yt + trans[YY][ZZ] * zt;
        (*x)[ii][ZZ] = trans[ZZ][XX] * xt + trans[ZZ][YY] * yt + trans[ZZ][ZZ] * zt;
    }
}

real calc_xcm(const std::vector<gmx::RVec> &x,
              const std::vector<int>       &index,
              const std::vector<ActAtom>   &atoms,
              gmx::RVec                    *xcm,
              bool                          bQ)
{
    checkIndex("calc_xcm", index, x.size());
    clear_rvec(*xcm);
    real   tm = 0;
    for (const int ii : index)
    {
        real m0 = 1;
        if (!atoms.empty())
        {
            if (bQ)
            {
                m0 = std::abs(atoms[ii].totalCharge());
            }
            else
            {
                m0 = atoms[ii].mass();
            }
        }
        tm += m0;
        for (int m = 0; (m < DIM); m++)
        {
            (*xcm)[m] += m0 * x[ii][m];
        }
    }
    for (int m = 0; (m < DIM); m++)
    {
        (*xcm)[m] /= tm;
    }

    return tm;
}

real sub_xcm(std::vector<gmx::RVec>       *x,
             const std::vector<int>       &index,
             const std::vector<ActAtom>   &atoms,
             gmx::RVec                    *xcm,
             bool                          bQ)
{
    // This checks the index as well
    real tm  = calc_xcm(*x, index, atoms, xcm, bQ);
    for (const int ii : index)
    {
        rvec_dec((*x)[ii], *xcm);
    }
    return tm;
}

void add_xcm(std::vector<gmx::RVec>       *x,
             const std::vector<int>       &index,
             const gmx::RVec              &xcm)
{
    checkIndex("add_xcm", index, x->size());
    for (const int ii : index)
    {
        rvec_inc((*x)[ii], xcm);
    }
}

} // namespace
