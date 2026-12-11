/*
 * This file is part of the GROMACS molecular simulation package.
 *
 * Copyright (c) 1991-2000, University of Groningen, The Netherlands.
 * Copyright (c) 2001-2008, The GROMACS development team.
 * Copyright (c) 2010,2014,2015, by the GROMACS development team, led by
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
/*! \libinternal \file
 * \brief
 * Declares simple statistics toolbox
 *
 * \authors David van der Spoel <david.vanderspoel@icm.uu.se>
 * \inlibraryapi
 */
#ifndef GMX_STATISTICS_H
#define GMX_STATISTICS_H

#include <cstdio>
#include <vector>

#include "gromacs/utility/real.h"

//! Error codes returned by the routines
enum class eStats 
{
    //! All well
    OK,
    //! Not enough points
    NO_POINTS,
    //! Not enough memory
    NO_MEMORY,
    //! Unknown error
    ERROR,
    //! Invalid user input
    INVALID_INPUT,
    //! Something not yet implementd
    NOT_IMPLEMENTED
};

//! Enum for statistical weights
enum {
    elsqWEIGHT_NONE, elsqWEIGHT_X, elsqWEIGHT_Y,
    elsqWEIGHT_XY, elsqWEIGHT_NR
};

//! Enum determining which coordinate to histogram
enum class eHisto {
    //! Histogram of X values
    X, 
    //! Histogram of Y values
    Y
};

/*! \brief Class for simple statistics on a set of (x, y) data points
 * Computes averages, deviations between x and y, correlation coefficients
 * and linear regression, and can make histograms.
 */
class gmx_stats
{
private:
    //! The x values
    std::vector<double> x_;
    //! The y values
    std::vector<double> y_;
    //! The uncertainties in the x values
    std::vector<double> dx_;
    //! The uncertainties in the y values
    std::vector<double> dy_;
    //! Slope of the fit to y = aa x
    double              aa_         = 0;
    //! Slope of the fit to y = a x + b
    double              a_          = 0;
    //! Intercept of the fit to y = a x + b
    double              b_          = 0;
    //! Uncertainty in the slope a
    double              sigma_a_    = 0;
    //! Uncertainty in the intercept b
    double              sigma_b_    = 0;
    //! Uncertainty in the slope aa
    double              sigma_aa_   = 0;
    //! Average of the y values
    double              aver_       = 0;
    //! Standard deviation of the y values
    double              sigma_aver_ = 0;
    //! Standard error of the average of the y values
    double              error_      = 0;
    //! Root mean square deviation between y and x
    double              rmsd_       = 0;
    //! Correlation coefficient (Pearson) between x and y, with its sign
    double              Rdata_      = 0;
    //! Correlation coefficient for the fit to y = a x + b, equal to Rdata_ for more than two points
    double              Rfit_       = 0;
    //! Correlation coefficient for the fit to y = aa x (currently equal to Rfit_)
    double              Rfitaa_     = 0;
    //! Square root of chi-squared per degree of freedom (N-2) for y = a x + b
    double              chi2_       = 0;
    //! Square root of chi-squared per degree of freedom (N-1) for y = aa x
    double              chi2aa_     = 0;
    //! Mean signed error, y minus x
    double              mse_        = 0;
    //! Mean absolute error between y and x
    double              mae_        = 0;
    //! Whether the statistics are up to date with the data
    bool                computed_   = false;
    //! The type of weighting the statistics were computed with
    int                 computedWeight_ = elsqWEIGHT_NONE;

    /*! \brief Compute all statistics, unless they are up to date
     * Only elsqWEIGHT_Y gives a weighted fit, with weight 1/dy^2 for the
     * points that have an uncertainty dy and 1 for the other ones.
     * \param[in] weight Type of weighting, see elsqWEIGHT_NONE etc.
     * \return error code
     */
    eStats compute(int weight);
    
public:    
    //! Constructor
    gmx_stats() = default;
    
    /*! \brief
     * Add a point to the data set
     * \param[in] x   The x value
     * \param[in] y   The y value
     * \param[in] dx  The error in the x value
     * \param[in] dy  The error in the y value
     * \return error code
     */
    eStats add_point(double x, double y,
                     double dx, double dy);

    /*! \brief
     * Add a point to the data set
     * \param[in] x   The x value
     * \param[in] y   The y value
     * \return error code
     */
    eStats add_point(double x, double y) { return add_point(x, y, 0, 0); }

    /*! \brief
     * Add a point to the data set
     * \param[in] y   The y value
     * \return error code
     */
    eStats add_point(double y) { return add_point(y_.size(), y, 0, 0); }

    //! \return the x values
    const std::vector<double> &getX() const { return x_; }
    //! \return the y values
    const std::vector<double> &getY() const { return y_; }
    /*! \brief
     * Fit the data to y = ax + b, weighted with elsqWEIGHT_Y if
     * uncertainties in y have been input. With uncertainties for all
     * points da and db follow from those, otherwise from the spread of
     * the points around the line. The pointers may be null.
     * \param[in] weight type of weighting
     * \param[out] a slope
     * \param[out] b intercept
     * \param[out] da sigma in a
     * \param[out] db sigma in b
     * \param[out] chi2 square root of the (weighted) sum of squared deviations
     *                  from the line, per degree of freedom (N-2)
     * \param[out] Rfit correlation coefficient, with the sign of the slope
     * \return error code
     */
    eStats get_ab(int weight,
                  real *a, real *b,
                  real *da, real *db, real *chi2, real *Rfit);
    
    /*! \brief
     * Fit the data to y = ax, a line through the origin, weighted with
     * elsqWEIGHT_Y if uncertainties in y have been input. The pointers
     * may be null.
     * \param[in] weight type of weighting
     * \param[out] a slope
     * \param[out] da sigma in a
     * \param[out] chi2 square root of the (weighted) sum of squared deviations
     *                  from the line, per degree of freedom (N-1)
     * \param[out] Rfit correlation coefficient
     * \return error code
     */
    eStats get_a(int weight,
                 real *a, real *da, real *chi2, real *Rfit);

    /*! \brief
     * Get the correlation coefficient.
     * \param[out] R the correlation coefficient of Pearson between the data (x and y)
     *               as input to the structure, between -1 and 1.
     * \return error code
     */
    eStats get_corr_coeff(real *R);

    /*! \brief
     * Get the root mean square deviation.
     * \param[out] rmsd  the root mean square deviation between x and y values.
     * \return error code
     */
    eStats get_rmsd(real *rmsd);

    /*! \brief
     * Get the number of points.
     * \return the number
     */
    size_t get_npoints() const { return x_.size(); };
    
    /*! \brief
     * Computes and returns the average value.
     * \param[out] aver  Average value
     * \return error code
     */
    eStats get_average(real *aver);
    
    /*! \brief
     * Computes and returns the standard deviation.
     * \param[out] sigma  Standard deviation
     * \return error code
     */
    eStats get_sigma(real *sigma);
    
    /*! \brief
     * Pointers may be null, in which case no assignment will be done.
     * \param[out] aver  Average value
     * \param[out] sigma  Standard deviation
     * \param[out] error Standard error
     * \return error code
     */
    eStats get_ase(real *aver, real *sigma, real *error);

    /*! \brief
     * Return mean signed error and mean absolute error
     * \param[out] mse  mean signed error
     * \param[out] mae  mean absolute
     * \return error code
     */
    eStats get_mse_mae(real *mse, real *mae);

    /*! \brief
     * Dump the x, y, dx, dy data to a text file
     * \param[in] fp  File pointer
     * \return error code
     */
    eStats dump_xy(FILE *fp);
    
    /*! \brief
     * Make a histogram of the data present.
     *
     * Uses either binwidth to
     * determine the number of bins, or nbins to determine the binwidth,
     * therefore one of these should be zero, but not the other. If *nbins = 0
     * the number of bins will be returned in this variable. ehisto should be one of
     * ehistoX or ehistoY. If
     * normalized, the integral of the histogram will be
     * normalized to one. The output is in two arrays, *x and *y, to which
     * you should pass a pointer. Memory for the arrays will be allocated
     * as needed. Function returns one of the eStats codes.
     * \param[in] binwidth For the histogram
     * \param[in] nbins    Number of bins
     * \param[in] ehisto   Type (see enum above)
     * \param[in] normalized see above
     * \param[out] x see above
     * \param[out] y see above
     * \return error code
     */
    eStats make_histogram(real binwidth, int *nbins,
                          eHisto ehisto, bool normalized,
                          std::vector<double> *x,
                          std::vector<double> *y);
};

/*! \brief
 * Return message belonging to error code
 * \param[in] estats error code
 */
const char *gmx_stats_message(eStats estats);

#endif
