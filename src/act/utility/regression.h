/*
 * This source file is part of the Alexandria Chemistry Toolkit.
 *
 * Copyright (C) 2014-2022,2026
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
 
 
#ifndef ALEXANDRIA_REGRESSION_H
#define ALEXANDRIA_REGRESSION_H

#include <string>
#include <vector>

class MatrixWrapper
{
    public:
        //! \brief Default constructor
        MatrixWrapper() = default;

        /*! \brief Constructor
         *
         * \param[in] ncolumn Number of columns in the matrix
         * \param[in] nrow    Number of rows
         */
        MatrixWrapper(int ncolumn, int nrow);

        /*! \brief Copy constructor
         * \param[in] source the matrix to copy values from
         */
        MatrixWrapper(const MatrixWrapper &source);

        /*! \brief Move constructor
         * \param[in] source the matrix to move values from
         */
        MatrixWrapper(MatrixWrapper &&source);

        /*! \brief Copy assignment operator
         * \param[in] rhs matrix to copy from
         */
        MatrixWrapper &operator=(const MatrixWrapper &rhs);

        /*! \brief Move assignment operator
         * \param[in] rhs matrix to move from
         */
        MatrixWrapper &operator=(MatrixWrapper &&rhs);

        //! \brief Destructor in charge of freeing memory
        ~MatrixWrapper();

        /*! \brief Set a value in the matrix
         *
         * \param[in] col    The column
         * \param[in] row    The row
         * \param[in] value  The value
         */
        void set(int col, int row, double value)
        {
            a_[col][row] = value;
        }

        /*! \brief Multiply a matrix element by a factor
         *
         * \param[in] col    the column of the element
         * \param[in] row    the row of the element
         * \param[in] factor the multiplicaion factor
         */
        void mult(int col, int row, double factor)
        {
            a_[col][row] *= factor;
        }

        //! \return the number of columns
        int nColumn() const { return ncol_; }

        //! \return the number of rows
        int nRow() const { return nrow_; }

        /*! \brief Get a value from the matrix
         *
         * \param[in] col    The column
         * \param[in] row    The row
         * \returns The value
         */
        double get(int col, int row) const
        {
            return a_[col][row];
        }

        /*! \brief Solve a matrix equation A solution = rhs
         *
         * With more rows than columns this is the least squares solution.
         * The solution vector must have the size of the number of columns.
         *
         * \param[in]  rhs      Vector of right hand side values. This needs to be a copy (hence no &)
         *                      since the underlying routines will modify the (copy) of the vector.
         * \param[out] solution Pointer to vector of solution
         * \return 0 if ok. A positive number if the equations do not
         * determine the solution: the number of elements of the solution
         * that are not determined, that is the number of columns minus
         * the rank of the matrix (two equal columns give 1). The solution
         * is the least squares solution with the smallest norm then, one
         * out of infinitely many. If the matrix, the right hand side or
         * the solution contains a number that is not finite the number of
         * columns is returned and the solution is zero.
         */
        int solve(std::vector<double> rhs, std::vector<double> *solution);

        //! \return a string description of the matrix
        std::string toString() const;

    private:
        // The internal data structure
        double **a_ = nullptr;
        // The number of columns
        int      ncol_;
        // The number of rows
        int      nrow_;
};

#endif
