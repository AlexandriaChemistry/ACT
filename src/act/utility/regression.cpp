/*
 * This source file is part of the Alexandria Chemistry Toolkit.
 *
 * Copyright (C) 2014-2026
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
 * \author Mohammad Mehdi Ghahremanpour <mohammad.ghahremanpour@icm.uu.se>
 * \author David van der Spoel <david.vanderspoel@icm.uu.se>
 */

#include <algorithm>
#include <cstring>
#include <Eigen/Core>
#include <Eigen/QR>
#include <string>
#include <utility>
#include <vector>

#include "regression.h"

#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wpragmas"
#pragma GCC diagnostic ignored "-Wdeprecated-enum-enum-conversion"
#pragma GCC diagnostic ignored "-Wdeprecated-redundant-constexpr-static-def"
#pragma GCC diagnostic ignored "-Wdeprecated-copy-with-dtor"
#include <Eigen/Dense>
#pragma GCC diagnostic pop

#include "gromacs/math/matrix.h"
#include "gromacs/utility/stringutil.h"

/*! \brief Linear regression with many columns
 *
 * The least squares solution, and for a matrix without full rank the one
 * with the smallest norm. A QR decomposition with column pivoting alone
 * will not do for such a matrix: its solver divides by the pivots that
 * are zero but for the rounding, which gives elements of the order of
 * 1e15 that are no least squares solution, or not a number at all for a
 * matrix of zeroes.
 * \param[in]  rhs  The right hand side of the equation
 * \param[in]  a    The matrix
 * \param[out] x    The solution of the problem
 * \return 0
 */
static int multi_regression1(const std::vector<double>  *rhs,
                             double                    **a, 
                             std::vector<double>        *x)
{
    int nrow  = rhs->size();
    int ncol  = x->size();
   
    Eigen::MatrixXd Aeigen(nrow, ncol);
    Eigen::VectorXd Beigen(nrow);
    for(int i = 0; i < nrow; i++)
    {
        Beigen(i) = (*rhs)[i];
        for(int j = 0; j < ncol; j++)
        {
            Aeigen(i, j) = a[j][i];
        }
    }
    
    const Eigen::CompleteOrthogonalDecomposition<Eigen::MatrixXd> dec(Aeigen);
    Eigen::VectorXd Xeigen = dec.solve(Beigen);
    for(int i = 0; i < ncol; i++)
    {
        (*x)[i] = Xeigen(i);
    }
    return 0;
}

MatrixWrapper::MatrixWrapper(int ncolumn, int nrow)
: ncol_(ncolumn), nrow_(nrow)
{
    a_ = alloc_matrix(ncolumn, nrow);
}

MatrixWrapper::MatrixWrapper(const MatrixWrapper &source)
: MatrixWrapper(source.ncol_, source.nrow_)
{
    std::copy(&source.a_[0][0], &source.a_[0][0] + source.ncol_ * source.nrow_, &a_[0][0]);
}

MatrixWrapper::MatrixWrapper(MatrixWrapper &&source)
: a_(source.a_), ncol_(source.ncol_), nrow_(source.nrow_)
{
    source.a_ = nullptr;
}

MatrixWrapper &MatrixWrapper::operator=(const MatrixWrapper &rhs)
{
    if (&rhs != this)
    {
        // When tmp goes out of scope it will free the old memory
        MatrixWrapper tmp(rhs);
        std::swap(a_, tmp.a_);
        std::swap(ncol_, tmp.ncol_);
        std::swap(nrow_, tmp.nrow_);
    }
    return *this;
}

MatrixWrapper &MatrixWrapper::operator=(MatrixWrapper &&rhs)
{
    MatrixWrapper tmp(std::move(rhs));
    std::swap(a_, tmp.a_);
    std::swap(ncol_, tmp.ncol_);
    std::swap(nrow_, tmp.nrow_);
    return *this;
}

MatrixWrapper::~MatrixWrapper()
{
    if (a_ != nullptr)
    {
        free_matrix(a_);
    }
}

int MatrixWrapper::solve(std::vector<double> rhs, std::vector<double> *solution)
{
    return multi_regression1(&rhs, a_, solution);
}

std::string MatrixWrapper::toString() const
{
    const int FLOAT_SIZE = 13;
    std::string str;
    for (int i = 0; i < nrow_; i++)
    {
        str.append("[ ");
        for (int j = 0; j < ncol_; j++)
        {
            str.append(gmx::formatString("%-*g ", FLOAT_SIZE, a_[j][i]));
        }
        str.append("]\n");
    }
    return str;
}
