/*
 * This source file is part of the Alexandria program.
 *
 * Copyright (C) 2014-2018,2021,2026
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
 
 
#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <gtest/gtest.h>
#include <limits>
#include <utility>
#include <vector>

#include "../regression.h"
#include "testutils/cmdlinetest.h"
#include "testutils/refdata.h"
#include "testutils/testasserts.h"

//! Class to test the regression analysis code
class RegressionTest : public gmx::test::CommandLineTestBase
{
    protected:
        //! Checking data structure
        gmx::test::TestReferenceChecker checker_;

        //! Init set tolecrance
        RegressionTest () : checker_(this->rootChecker())
        {
            // The solver computes in double precision in all builds
            const auto tolerance = gmx::test::relativeToleranceAsFloatingPoint(1.0, 1e-10);
            checker_.setDefaultTolerance(tolerance);
        }

        /*! \brief Do the actual test for solving A x = b
         * \param[in] a A matrix
         * \param[in] b Right-hand side
         * \return error code from the solver.
         */
        int testRegression(MatrixWrapper &a, std::vector<double> b)
        {
            std::vector<double> x(a.nColumn());
            int info = a.solve(b, &x);
            // There is a solution for a singular matrix as well, the one
            // with the smallest norm
            checker_.checkSequence(x.begin(), x.end(), "solution");
            return info;
        }
};

TEST_F (RegressionTest, Solve_A_x_is_B_2)
{
#define NCOL 3
#define NROW 3
    const double  aa[NROW][NCOL] =
    {
        { 3, 0, 0 },
        { 0, 2, 0 },
        { 0, 0, 1 }
    };
    MatrixWrapper a(NCOL, NROW);
    for (int i = 0; i < NROW; i++)
    {
        for (int j = 0; j < NCOL; j++)
        {
            a.set(j, i, aa[i][j]);
        }
    }
    const std::vector<double> b({ 3, 4, 5 });

    // Diagonal matrix, should give as answer ( 1, 2, 5 )
    EXPECT_FALSE(testRegression(a, b));
#undef NCOL
#undef NROW
}

TEST_F (RegressionTest, Solve_A_x_is_B_3)
{
#define NCOL 2
#define NROW 4
    const double  aa[NROW][NCOL] =
    {
        { 3, 0 },
        { 0, 2 },
        { 1, 0 },
        { 1, 2 }
    };
    MatrixWrapper a(NCOL, NROW);
    for (int i = 0; i < NROW; i++)
    {
        for (int j = 0; j <NCOL; j++)
        {
            a.set(j, i, aa[i][j]);
        }
    }
    const std::vector<double> b({ 6, 2, 2, 4 });
    // Answer should be ( 2, 1 )
    EXPECT_FALSE(testRegression(a, b));
#undef NCOL
#undef NROW
}

TEST_F (RegressionTest, Solve_A_x_is_B_4)
{
#define NCOL 1
#define NROW 2
    const double  aa[NROW][NCOL] =
    {
        { 3 },
        { 2 }
    };
    MatrixWrapper a(NCOL, NROW);
    for (int i = 0; i < NROW; i++)
    {
        for (int j = 0; j <NCOL; j++)
        {
            a.set(j, i, aa[i][j]);
        }
    }
    const std::vector<double> b({ 6, 4 });
    // Answer should be ( 2 )
    EXPECT_FALSE(testRegression(a, b));
#undef NCOL
#undef NROW
}

TEST_F (RegressionTest, Solve_A_x_is_B_5)
{
#define NCOL 2
#define NROW 2
    const double  aa[NROW][NCOL] =
    {
        { 3, 0 },
        { 0, 2 }
    };
    MatrixWrapper a(NCOL, NROW);
    for (int i = 0; i < NROW; i++)
    {
        for (int j = 0; j <NCOL; j++)
        {
            a.set(j, i, aa[i][j]);
        }
    }
    const std::vector<double> b({ 5, -5 });
    // Answer should be ( 1.6666, -2.5)
    EXPECT_FALSE(testRegression(a, b));
#undef NCOL
#undef NROW
}

TEST_F (RegressionTest, Solve_A_x_is_B_6)
{
#define NCOL 2
#define NROW 3
    const double  aa[NROW][NCOL] =
    {
        { 1, 0 },
        { 0, 1 },
        { 1, 2 }
    };
    MatrixWrapper a(NCOL, NROW);
    for (int i = 0; i < NROW; i++)
    {
        for (int j = 0; j <NCOL; j++)
        {
            a.set(j, i, aa[i][j]);
        }
    }
    const std::vector<double> b({ 1, 2, 5 });
    // Answer should be ( 1, 2 )
    EXPECT_FALSE(testRegression(a, b));
#undef NCOL
#undef NROW
}

TEST_F (RegressionTest, Fail_A_x_is_B)
{
#define NCOL 3
#define NROW 3
    const double  aa[NROW][NCOL] =
    {
        { 1, 0, 0 },
        { 0, 0, 0 },
        { 0, 0, 0 }
    };
    MatrixWrapper a(NCOL, NROW);
    for (int i = 0; i < NROW; i++)
    {
        for (int j = 0; j <NCOL; j++)
        {
            a.set(j, i, aa[i][j]);
        }
    }
    const std::vector<double> b({ 1, -1, 1 });
    // Two of the three unknowns are not determined by this matrix of
    // rank one, which the solver reports. The solution is the least
    // squares one with the smallest norm, see SingularMatrixIsReported
    EXPECT_EQ(2, testRegression(a, b));
#undef NCOL
#undef NROW
}

/*! \brief Make a matrix
 * \param[in] rows The rows of the matrix
 * \return the matrix
 */
static MatrixWrapper makeMatrix(const std::vector<std::vector<double>> &rows)
{
    MatrixWrapper m(rows[0].size(), rows.size());
    for (size_t r = 0; r < rows.size(); r++)
    {
        for (size_t c = 0; c < rows[r].size(); c++)
        {
            m.set(c, r, rows[r][c]);
        }
    }
    return m;
}

//! \return the matrix times a vector
static std::vector<double> times(const MatrixWrapper &m, const std::vector<double> &x)
{
    std::vector<double> y(m.nRow(), 0.0);
    for (int r = 0; r < m.nRow(); r++)
    {
        for (int c = 0; c < m.nColumn(); c++)
        {
            y[r] += m.get(c, r)*x[c];
        }
    }
    return y;
}

/*! \brief The gradient of the sum of squares of A x - b
 * \return the transpose of the matrix times the residual, zero for a
 *         least squares solution
 */
static std::vector<double> normalEquations(const MatrixWrapper       &m,
                                           const std::vector<double> &x,
                                           const std::vector<double> &b)
{
    const auto          ax = times(m, x);
    std::vector<double> g(m.nColumn(), 0.0);
    for (int c = 0; c < m.nColumn(); c++)
    {
        for (int r = 0; r < m.nRow(); r++)
        {
            g[c] += m.get(c, r)*(ax[r] - b[r]);
        }
    }
    return g;
}

//! \return the sum of squares of A x - b
static double sumOfSquares(const MatrixWrapper       &m,
                           const std::vector<double> &x,
                           const std::vector<double> &b)
{
    const auto ax  = times(m, x);
    double     sum = 0;
    for (size_t r = 0; r < b.size(); r++)
    {
        sum += (ax[r] - b[r])*(ax[r] - b[r]);
    }
    return sum;
}

// Test: A square matrix without structure: the solution is the vector that
// the right hand side was made from. The matrix is not changed, such that
// it can be used again for another right hand side.
TEST(MatrixSolveTest, SquareMatrix)
{
    const int     n = 6;
    MatrixWrapper a(n, n);
    for (int r = 0; r < n; r++)
    {
        for (int c = 0; c < n; c++)
        {
            // Dominant diagonal, no symmetry
            a.set(c, r, std::sin(1.0 + 3*r + 7*c) + (r == c ? 4 : 0));
        }
    }
    const MatrixWrapper before(a);
    for (int k = 0; k < 3; k++)
    {
        std::vector<double> expected;
        for (int c = 0; c < n; c++)
        {
            expected.push_back(std::cos(2.0*c + k) - 0.3*k);
        }
        std::vector<double> x(n, 0.0);
        EXPECT_EQ(0, a.solve(times(a, expected), &x));
        for (int c = 0; c < n; c++)
        {
            EXPECT_NEAR(expected[c], x[c], 1e-13) << "right hand side " << k << " element " << c;
        }
    }
    for (int r = 0; r < n; r++)
    {
        for (int c = 0; c < n; c++)
        {
            EXPECT_EQ(before.get(c, r), a.get(c, r));
        }
    }
}

// Test: More equations than unknowns that all hold for one vector: that
// vector is the solution.
TEST(MatrixSolveTest, ConsistentEquations)
{
    const auto a = makeMatrix({ { 1, 2, 0 }, { 0, 1, -1 }, { 3, 0, 1 }, { 1, 1, 1 }, { 2, -1, 4 } });
    const std::vector<double> expected = { 0.5, -2, 3 };
    std::vector<double>       x(3, 0.0);
    MatrixWrapper             work(a);
    EXPECT_EQ(0, work.solve(times(a, expected), &x));
    for (size_t c = 0; c < x.size(); c++)
    {
        EXPECT_NEAR(expected[c], x[c], 1e-13);
    }
}

// Test: A straight line through five points that are not on a line is the
// least squares line, y = 1.4 + 0.8 x from the sums by hand, for which the
// transpose of the matrix times the residual is zero and any other line
// has a larger sum of squares.
TEST(MatrixSolveTest, LeastSquaresLine)
{
    const auto a = makeMatrix({ { 1, 0 }, { 1, 1 }, { 1, 2 }, { 1, 3 }, { 1, 4 } });
    const std::vector<double> y = { 1, 3, 2, 5, 4 };
    std::vector<double>       x(2, 0.0);
    MatrixWrapper             work(a);
    EXPECT_EQ(0, work.solve(y, &x));
    EXPECT_NEAR(1.4, x[0], 1e-13);
    EXPECT_NEAR(0.8, x[1], 1e-13);
    for (double g : normalEquations(a, x, y))
    {
        EXPECT_NEAR(0.0, g, 1e-12);
    }
    // 2^2 + 0 + 1 + 2^2 + 1 - 0.8^2 10
    const double best = sumOfSquares(a, x, y);
    EXPECT_NEAR(3.6, best, 1e-12);
    for (int c = 0; c < 2; c++)
    {
        for (double delta : { -0.01, 0.01 })
        {
            auto other = x;
            other[c]  += delta;
            EXPECT_GT(sumOfSquares(a, other, y), best);
        }
    }
}

// Test: A matrix without full column rank is reported by the number of
// unknowns that are not determined, and the solution is the least squares
// one with the smallest norm. With two equal columns only the sum of the
// two unknowns is determined, and they are equal in the solution. For a
// right hand side that cannot be reached the residual is perpendicular to
// the columns. A matrix of zeroes gives zeroes.
TEST(MatrixSolveTest, SingularMatrixIsReported)
{
    const auto a = makeMatrix({ { 1, 1, 0 }, { 2, 2, 1 }, { 3, 3, 0 }, { 4, 4, -1 } });
    {
        // Reachable: twice a column and three times the last column
        const std::vector<double> b = { 2, 7, 6, 5 };
        std::vector<double>       x(3, -123.0);
        MatrixWrapper             work(a);
        EXPECT_EQ(1, work.solve(b, &x));
        EXPECT_NEAR(1.0, x[0], 1e-12);
        EXPECT_NEAR(1.0, x[1], 1e-12);
        EXPECT_NEAR(3.0, x[2], 1e-12);
        EXPECT_NEAR(0.0, sumOfSquares(a, x, b), 1e-24);
    }
    {
        // Not reachable. With s the sum of the equal unknowns the normal
        // equations are 30 s - 2 z = 7 and -2 s + 2 z = -1.5
        const std::vector<double> b = { 1, -1, 2, 0.5 };
        std::vector<double>       x(3, -123.0);
        MatrixWrapper             work(a);
        EXPECT_EQ(1, work.solve(b, &x));
        EXPECT_NEAR(5.5/56, x[0], 1e-12);
        EXPECT_NEAR(5.5/56, x[1], 1e-12);
        EXPECT_NEAR(5.5/28 - 0.75, x[2], 1e-12);
        for (double g : normalEquations(a, x, b))
        {
            EXPECT_NEAR(0.0, g, 1e-12);
        }
        EXPECT_GT(sumOfSquares(a, x, b), 0.1);
    }
    {
        // Columns that are equal but for the rounding
        const double third = 1.0/3;
        const auto   c     = makeMatrix({ { third, 1 - 2*third, 0.1 }, { 2*third, 2 - 4*third, 0.7 },
                                          { 0.7, 0.1*7, 0.3 }, { 0.9, 3*0.3, -1 } });
        const std::vector<double> b = { 1, -1, 2, 0.5 };
        std::vector<double>       x(3, -123.0);
        MatrixWrapper             work(c);
        EXPECT_EQ(1, work.solve(b, &x));
        EXPECT_NEAR(x[0], x[1], 1e-10);
        EXPECT_LT(std::abs(x[0]), 1.0);
        for (double g : normalEquations(c, x, b))
        {
            EXPECT_NEAR(0.0, g, 1e-12);
        }
    }
    {
        // Two equal equations for two unknowns: the shortest vector on
        // the line x + 2 y = 1.5
        MatrixWrapper       rows(makeMatrix({ { 1, 2 }, { 1, 2 } }));
        std::vector<double> x(2, -123.0);
        EXPECT_EQ(1, rows.solve({ 1, 2 }, &x));
        EXPECT_NEAR(0.3, x[0], 1e-12);
        EXPECT_NEAR(0.6, x[1], 1e-12);
    }
    {
        // Fewer equations than unknowns: the shortest vector in the
        // plane x + 2 y + 2 z = 9
        MatrixWrapper       wide(makeMatrix({ { 1, 2, 2 } }));
        std::vector<double> x(3, -123.0);
        EXPECT_EQ(2, wide.solve({ 9 }, &x));
        EXPECT_NEAR(1.0, x[0], 1e-12);
        EXPECT_NEAR(2.0, x[1], 1e-12);
        EXPECT_NEAR(2.0, x[2], 1e-12);
    }
    {
        MatrixWrapper       zero(makeMatrix({ { 0, 0 }, { 0, 0 } }));
        std::vector<double> x(2, -123.0);
        EXPECT_EQ(2, zero.solve({ 1, 2 }, &x));
        EXPECT_EQ(0.0, x[0]);
        EXPECT_EQ(0.0, x[1]);
    }
}

// Test: Columns that differ by much more than the rounding make a matrix
// of full rank, however small the difference is for the user: no error,
// and the solution that the right hand side was made from, with the
// accuracy that the difference of the columns leaves.
TEST(MatrixSolveTest, NearlySingularMatrixIsSolved)
{
    for (double delta : { 1e-3, 1e-6, 1e-9 })
    {
        MatrixWrapper a(makeMatrix({ { 1, 1, 0 }, { 2, 2 + delta, 1 }, { 3, 3, 0 }, { 4, 4, -1 } }));
        const std::vector<double> expected = { 0.5, -1.5, 2 };
        std::vector<double>       x(3, -123.0);
        EXPECT_EQ(0, a.solve(times(a, expected), &x)) << "delta " << delta;
        for (size_t c = 0; c < x.size(); c++)
        {
            EXPECT_NEAR(expected[c], x[c], 1e-14/delta) << "delta " << delta << " unknown " << c;
        }
    }
}

// Test: A number that is not finite in the matrix or in the right hand
// side is reported as a solution without any determined element, and the
// solution is zero instead of not a number.
TEST(MatrixSolveTest, NotFiniteIsReported)
{
    const double                           nan = std::numeric_limits<double>::quiet_NaN();
    const double                           inf = std::numeric_limits<double>::infinity();
    const std::vector<std::vector<double>> rows = { { 2, 1, 0 }, { 1, 3, 1 }, { 0, 1, 4 }, { 1, 0, 1 } };
    const std::vector<double>              b    = { 1, 2, 3, 4 };
    {
        // The matrix and the right hand side as such are fine
        MatrixWrapper       fine(makeMatrix(rows));
        std::vector<double> x(3, -123.0);
        EXPECT_EQ(0, fine.solve(b, &x));
    }
    for (double bad : { nan, inf, -inf })
    {
        {
            auto badRows  = rows;
            badRows[2][1] = bad;
            MatrixWrapper       a(makeMatrix(badRows));
            std::vector<double> x(3, -123.0);
            EXPECT_EQ(3, a.solve(b, &x)) << "matrix with " << bad;
            for (double xx : x)
            {
                EXPECT_EQ(0.0, xx) << "matrix with " << bad;
            }
        }
        {
            auto badB = b;
            badB[3]   = bad;
            MatrixWrapper       a(makeMatrix(rows));
            std::vector<double> x(3, -123.0);
            EXPECT_EQ(3, a.solve(badB, &x)) << "right hand side with " << bad;
            for (double xx : x)
            {
                EXPECT_EQ(0.0, xx) << "right hand side with " << bad;
            }
        }
    }
}

// Test: The solution scales with the right hand side and the solutions of
// two right hand sides add up
TEST(MatrixSolveTest, Linear)
{
    const auto a = makeMatrix({ { 2, 1, 0 }, { 1, 3, 1 }, { 0, 1, 4 }, { 1, 0, 1 } });
    const std::vector<double> b1 = { 1, 2, 3, 4 };
    const std::vector<double> b2 = { -2, 0.5, 1, 7 };
    std::vector<double>       sum;
    for (size_t r = 0; r < b1.size(); r++)
    {
        sum.push_back(2*b1[r] - 3*b2[r]);
    }
    std::vector<double> x1(3), x2(3), xsum(3);
    MatrixWrapper       work(a);
    EXPECT_EQ(0, work.solve(b1, &x1));
    EXPECT_EQ(0, work.solve(b2, &x2));
    EXPECT_EQ(0, work.solve(sum, &xsum));
    for (size_t c = 0; c < x1.size(); c++)
    {
        EXPECT_NEAR(2*x1[c] - 3*x2[c], xsum[c], 1e-13);
    }
}

//! \return a matrix of which the elements are their column and row number
static MatrixWrapper numbered(int ncol, int nrow)
{
    MatrixWrapper m(ncol, nrow);
    for (int c = 0; c < ncol; c++)
    {
        for (int r = 0; r < nrow; r++)
        {
            m.set(c, r, 10*c + r);
        }
    }
    return m;
}

//! Check the dimensions and elements of a numbered matrix
static void expectNumbered(const MatrixWrapper &m, int ncol, int nrow)
{
    ASSERT_EQ(ncol, m.nColumn());
    ASSERT_EQ(nrow, m.nRow());
    for (int c = 0; c < ncol; c++)
    {
        for (int r = 0; r < nrow; r++)
        {
            EXPECT_EQ(10*c + r, m.get(c, r)) << c << " " << r;
        }
    }
}

// Test: Copies and moves of a matrix, also assigned to a matrix of another
// size, have the dimensions and elements of the original
TEST(MatrixWrapperTest, CopyAndMove)
{
    const auto a = numbered(3, 2);
    MatrixWrapper copy(a);
    expectNumbered(copy, 3, 2);
    const MatrixWrapper moved(std::move(copy));
    expectNumbered(moved, 3, 2);
    MatrixWrapper assigned(1, 4);
    assigned = a;
    expectNumbered(assigned, 3, 2);
    expectNumbered(a, 3, 2);
    MatrixWrapper moveAssigned(5, 5);
    moveAssigned = numbered(2, 3);
    expectNumbered(moveAssigned, 2, 3);
}
