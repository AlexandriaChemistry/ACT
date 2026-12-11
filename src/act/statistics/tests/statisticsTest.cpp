/*
 * This source file is part of the Alexandria program.
 *
 * Copyright (C) 2021,2026
 *
 * Developers:
 *             Mohammad Mehdi Ghahremanpour,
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
 * \author David van der Spoel <david.vanderspoel@icm.uu.se>
 */

#include "actpre.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <gtest/gtest.h>
#include <vector>

#include "act/statistics/statistics.h"
#include "gromacs/utility/real.h"
#include "testutils/cmdlinetest.h"
#include "testutils/refdata.h"
#include "testutils/testasserts.h"

namespace 
{

class StatisticsTest : public gmx::test::CommandLineTestBase
{
    std::vector<double> x, y, dx, dy;
protected:
    StatisticsTest()
    {
        x  = {  3 , 5,  8, 11, 13, 17, 21, 4,   6,  9, 12 };
        y  = { 13, 51, 18, 21, 16, 27, 26, 40, 36, 19, 42 };
        dx = {  1,  2,  3,  1,  1,1.3,  1,  2,  2,  1,  2 };
        dy = {  1,  2,1.3,  1,  2,  3,  1,  2,  3,  1,  2 };
    }

    //! Static initiation, only run once every test.
    static void SetUpTestCase()
    {
    }
    
    void analyze(gmx_stats *gs)
    {
        gmx::test::TestReferenceChecker myCheck(this->rootChecker());
        // In single precision the data are stored as real
        const auto tolerance = gmx::test::relativeToleranceAsFloatingPoint(1.0, gmx::test::precisionTolerance(1e-12, 1e-7));
        myCheck.setDefaultTolerance(tolerance);

        real a, b, da, db, chi2, Rfit;
        gs->get_ab(elsqWEIGHT_NONE, &a, &b, &da, &db, &chi2, &Rfit);
        myCheck.checkDouble(a, "a");
        myCheck.checkDouble(b, "b");
        myCheck.checkDouble(da, "da");
        myCheck.checkDouble(db, "db");
        myCheck.checkDouble(chi2, "chi2");
        myCheck.checkDouble(Rfit, "Rfit");
        real R, rmsd;
        gs->get_corr_coeff(&R);
        gs->get_rmsd(&rmsd);
        myCheck.checkDouble(R, "R");
        myCheck.checkDouble(rmsd, "rmsd");
        myCheck.checkInt64(static_cast<int>(gs->get_npoints()), "npoints");
        real aver, sigma, error;
        gs->get_ase(&aver, &sigma, &error);
        myCheck.checkDouble(aver, "average");
        myCheck.checkDouble(sigma, "standard deviation");
        myCheck.checkDouble(error, "standard error");
        real mse, mae;
        gs->get_mse_mae(&mse, &mae);
        myCheck.checkDouble(mae, "mean absolute error");
        myCheck.checkDouble(mse, "mean signed error");
    }
    
    //! Do the actual testing
    void testXYDXDY ()
    {
        gmx_stats gs;
        for(size_t i = 0; i < x.size(); i++)
        {
            gs.add_point(x[i], y[i], dx[i], dy[i]);
        }
        analyze(&gs);
    }
    void testHisto(eHisto ehisto, bool normalized)
    {
        gmx::test::TestReferenceChecker myCheck(this->rootChecker());
        gmx_stats gs;
        for(size_t i = 0; i < x.size(); i++)
        {
            gs.add_point(x[i], y[i], dx[i], dy[i]);
        }
        int N = gs.get_npoints();
        myCheck.checkInteger(N, "Number of points");
        std::vector<double> xx, yy;
        int nbins=0;
        eStats ok = gs.make_histogram(1.0, &nbins, ehisto, normalized, &xx, &yy);
        myCheck.checkString(gmx_stats_message(ok), "Histogram");
        myCheck.checkInteger(nbins, "nbins");
        myCheck.checkSequenceArray(xx.size(), xx.data(), "x-histo");
        myCheck.checkSequenceArray(yy.size(), yy.data(), "y-histo");
    }
    //! Clean the test data.
    static void TearDownTestCase()
    {
    }
    
};

/*! \brief Straight line fit from the normal equations
 * The equations of Press et al., Numerical Recipes, section 15.2 with
 * the plain sums, to compare the statistics class to.
 */
struct LineFit
{
    //! Slope and intercept of y = ax + b and their uncertainties
    double a, b, da, db;
    //! Square root of chi squared per degree of freedom of y = ax + b
    double chi2;
    //! Slope of y = ax, its uncertainty and its chi squared as above
    double aa, daa, chi2aa;
    //! Correlation coefficient
    double R;

    /*! \brief Do the fit
     * \param[in] x  The x values
     * \param[in] y  The y values
     * \param[in] dy The uncertainties in y, or empty for an unweighted fit
     */
    LineFit(const std::vector<double> &x,
            const std::vector<double> &y,
            const std::vector<double> &dy)
    {
        const size_t N = x.size();
        double S = 0, Sx = 0, Sy = 0, Sxx = 0, Sxy = 0;
        double Tx = 0, Ty = 0, Txx = 0, Tyy = 0, Txy = 0;
        std::vector<double> w;
        for(size_t i = 0; i < N; i++)
        {
            w.push_back(dy.empty() ? 1.0 : 1.0/(dy[i]*dy[i]));
            S   += w[i];
            Sx  += w[i]*x[i];
            Sy  += w[i]*y[i];
            Sxx += w[i]*x[i]*x[i];
            Sxy += w[i]*x[i]*y[i];
            Tx  += x[i];
            Ty  += y[i];
            Txx += x[i]*x[i];
            Tyy += y[i]*y[i];
            Txy += x[i]*y[i];
        }
        const double Delta = S*Sxx - Sx*Sx;
        a  = (S*Sxy - Sx*Sy)/Delta;
        b  = (Sxx*Sy - Sx*Sxy)/Delta;
        aa = Sxy/Sxx;
        double c2 = 0, c2aa = 0;
        for(size_t i = 0; i < N; i++)
        {
            c2   += w[i]*(y[i]-a*x[i]-b)*(y[i]-a*x[i]-b);
            c2aa += w[i]*(y[i]-aa*x[i])*(y[i]-aa*x[i]);
        }
        c2    /= (N-2);
        c2aa  /= (N-1);
        chi2   = std::sqrt(c2);
        chi2aa = std::sqrt(c2aa);
        // Without uncertainties these follow from the spread around the line
        const double scale   = dy.empty() ? c2 : 1.0;
        const double scaleaa = dy.empty() ? c2aa : 1.0;
        da  = std::sqrt(scale*S/Delta);
        db  = std::sqrt(scale*Sxx/Delta);
        daa = std::sqrt(scaleaa/Sxx);
        R   = (N*Txy - Tx*Ty)/std::sqrt((N*Txx - Tx*Tx)*(N*Tyy - Ty*Ty));
    }
};

//! Tolerance for numbers that are returned as real
static double realTolerance(double value)
{
#if GMX_DOUBLE
    return 1e-12*std::max(1.0, std::abs(value));
#else
    return 2e-6*std::max(1.0, std::abs(value));
#endif
}

/*! \brief Compare both line fits of the statistics class to the normal equations
 * \param[in] x      The x values
 * \param[in] y      The y values
 * \param[in] dy     The uncertainties in y, zero if empty
 * \param[in] weight The type of weighting
 */
static void compareLineFit(const std::vector<double> &x,
                           const std::vector<double> &y,
                           const std::vector<double> &dy,
                           int                        weight)
{
    gmx_stats gs;
    for(size_t i = 0; i < x.size(); i++)
    {
        gs.add_point(x[i], y[i], 0, dy.empty() ? 0.0 : dy[i]);
    }
    const LineFit ref(x, y, weight == elsqWEIGHT_Y ? dy : std::vector<double>{});
    real a, b, da, db, chi2, Rfit;
    EXPECT_EQ(eStats::OK, gs.get_ab(weight, &a, &b, &da, &db, &chi2, &Rfit));
    EXPECT_NEAR(a, ref.a, realTolerance(ref.a));
    EXPECT_NEAR(b, ref.b, realTolerance(ref.b));
    EXPECT_NEAR(da, ref.da, realTolerance(ref.da));
    EXPECT_NEAR(db, ref.db, realTolerance(ref.db));
    EXPECT_NEAR(chi2, ref.chi2, realTolerance(ref.chi2));
    EXPECT_NEAR(Rfit, ref.R, realTolerance(ref.R));
    real aa, daa, chi2aa, Rfitaa;
    EXPECT_EQ(eStats::OK, gs.get_a(weight, &aa, &daa, &chi2aa, &Rfitaa));
    EXPECT_NEAR(aa, ref.aa, realTolerance(ref.aa));
    EXPECT_NEAR(daa, ref.daa, realTolerance(ref.daa));
    EXPECT_NEAR(chi2aa, ref.chi2aa, realTolerance(ref.chi2aa));
    real R;
    EXPECT_EQ(eStats::OK, gs.get_corr_coeff(&R));
    EXPECT_NEAR(R, ref.R, realTolerance(ref.R));
}

TEST(LineFitTest, ByHand)
{
    // Four points for which the sums are easy: N = 4, sum x = 6, sum y = 11,
    // sum xx = 14, sum xy = 22, sum yy = 39, hence Delta = 4*14 - 6*6 = 20,
    // a = (4*22 - 6*11)/20 = 1.1 and b = (14*11 - 6*22)/20 = 1.1.
    // The deviations from the line are -0.1, 0.8, -1.3 and 0.6, the sum of
    // their squares is 2.7, and 1.35 per degree of freedom. The variance
    // of a is 1.35*4/20 = 0.27 and that of b is 1.35*14/20 = 0.945.
    gmx_stats gs;
    const std::vector<double> x = { 0, 1, 2, 3 };
    const std::vector<double> y = { 1, 3, 2, 5 };
    for(size_t i = 0; i < x.size(); i++)
    {
        gs.add_point(x[i], y[i]);
    }
    real a, b, da, db, chi2, Rfit;
    EXPECT_EQ(eStats::OK, gs.get_ab(elsqWEIGHT_NONE, &a, &b, &da, &db, &chi2, &Rfit));
    EXPECT_NEAR(a, 1.1, realTolerance(1));
    EXPECT_NEAR(b, 1.1, realTolerance(1));
    EXPECT_NEAR(da, std::sqrt(0.27), realTolerance(1));
    EXPECT_NEAR(db, std::sqrt(0.945), realTolerance(1));
    EXPECT_NEAR(chi2, std::sqrt(1.35), realTolerance(1));
    EXPECT_NEAR(Rfit, 22/std::sqrt(700.0), realTolerance(1));
    // Through the origin: a = 22/14, the sum of squared deviations is
    // 39 - 22*22/14 = 31/7, and 31/21 per degree of freedom (three here).
    real aa, daa, chi2aa;
    EXPECT_EQ(eStats::OK, gs.get_a(elsqWEIGHT_NONE, &aa, &daa, &chi2aa, nullptr));
    EXPECT_NEAR(aa, 22.0/14.0, realTolerance(1));
    EXPECT_NEAR(daa, std::sqrt(31.0/(21.0*14.0)), realTolerance(1));
    EXPECT_NEAR(chi2aa, std::sqrt(31.0/21.0), realTolerance(1));
}

TEST(LineFitTest, NormalEquations)
{
    const std::vector<double> x  = {  3,  5,  8, 11, 13, 17, 21,  4,  6,  9, 12 };
    const std::vector<double> y  = { 13, 51, 18, 21, 16, 27, 26, 40, 36, 19, 42 };
    const std::vector<double> dy = {  1,  2,1.3,  1,  2,  3,  1,  2,  3,  1,  2 };
    compareLineFit(x, y, {}, elsqWEIGHT_NONE);
    // Uncertainties do not count if there is no weighting
    compareLineFit(x, y, dy, elsqWEIGHT_NONE);
    compareLineFit(x, y, dy, elsqWEIGHT_Y);
}

TEST(LineFitTest, ExactLine)
{
    // Points on a line give that line without uncertainty, and a
    // correlation coefficient with the sign of the slope.
    for(const double slope : { 2.0, -2.0 })
    {
        gmx_stats gs;
        for(int i = 0; i < 6; i++)
        {
            gs.add_point(i, slope*i + 3);
        }
        real a, b, da, db, chi2, Rfit, R;
        EXPECT_EQ(eStats::OK, gs.get_ab(elsqWEIGHT_NONE, &a, &b, &da, &db, &chi2, &Rfit));
        EXPECT_EQ(eStats::OK, gs.get_corr_coeff(&R));
        EXPECT_NEAR(a, slope, realTolerance(1));
        EXPECT_NEAR(b, 3, realTolerance(1));
        EXPECT_NEAR(da, 0, 1e-6);
        EXPECT_NEAR(db, 0, 1e-6);
        EXPECT_NEAR(chi2, 0, 1e-6);
        EXPECT_NEAR(Rfit, slope > 0 ? 1 : -1, realTolerance(1));
        EXPECT_NEAR(R, slope > 0 ? 1 : -1, realTolerance(1));
    }
}

TEST(LineFitTest, ThroughOrigin)
{
    // Points on y = 3x: both fits give this line, with y = 3x + 2 the fit
    // through the origin differs from the one with intercept.
    for(const double intercept : { 0.0, 2.0 })
    {
        gmx_stats gs;
        double    sxy = 0, sxx = 0;
        for(int i = 1; i < 6; i++)
        {
            const double y = 3.0*i + intercept;
            gs.add_point(i, y);
            sxy += i*y;
            sxx += i*i;
        }
        real a, b, aa;
        EXPECT_EQ(eStats::OK, gs.get_ab(elsqWEIGHT_NONE, &a, &b, nullptr, nullptr, nullptr, nullptr));
        EXPECT_EQ(eStats::OK, gs.get_a(elsqWEIGHT_NONE, &aa, nullptr, nullptr, nullptr));
        EXPECT_NEAR(a, 3, realTolerance(3));
        EXPECT_NEAR(b, intercept, realTolerance(3));
        EXPECT_NEAR(aa, sxy/sxx, realTolerance(3));
    }
}

TEST(LineFitTest, ScalingY)
{
    // If all y are multiplied by a factor, so are a, b and their
    // uncertainties, while the correlation coefficient stays the same.
    const std::vector<double> x = { 1, 2, 4, 5, 7, 8 };
    const std::vector<double> y = { 2, 3, 3, 6, 6, 9 };
    const double              factor = 100;
    gmx_stats gs, gsf;
    for(size_t i = 0; i < x.size(); i++)
    {
        gs.add_point(x[i], y[i]);
        gsf.add_point(x[i], factor*y[i]);
    }
    real a, b, da, db, chi2, Rfit;
    real af, bf, daf, dbf, chi2f, Rfitf;
    EXPECT_EQ(eStats::OK, gs.get_ab(elsqWEIGHT_NONE, &a, &b, &da, &db, &chi2, &Rfit));
    EXPECT_EQ(eStats::OK, gsf.get_ab(elsqWEIGHT_NONE, &af, &bf, &daf, &dbf, &chi2f, &Rfitf));
    EXPECT_GT(da, 0);
    EXPECT_GT(db, 0);
    EXPECT_NEAR(af, factor*a, realTolerance(factor*a));
    EXPECT_NEAR(bf, factor*b, realTolerance(factor*b));
    EXPECT_NEAR(daf, factor*da, realTolerance(factor*da));
    EXPECT_NEAR(dbf, factor*db, realTolerance(factor*db));
    EXPECT_NEAR(chi2f, factor*chi2, realTolerance(factor*chi2));
    EXPECT_NEAR(Rfitf, Rfit, realTolerance(1));
}

TEST(LineFitTest, WeightingChangesFit)
{
    // The statistics are computed again when the weighting changes. The
    // last point is far from the line through the other ones, with a
    // large uncertainty it hardly counts.
    gmx_stats gs;
    for(int i = 0; i < 5; i++)
    {
        gs.add_point(i, i, 0, 0.1);
    }
    gs.add_point(5, 20, 0, 100);
    real a, aw, b, bw;
    EXPECT_EQ(eStats::OK, gs.get_ab(elsqWEIGHT_NONE, &a, &b, nullptr, nullptr, nullptr, nullptr));
    EXPECT_EQ(eStats::OK, gs.get_ab(elsqWEIGHT_Y, &aw, &bw, nullptr, nullptr, nullptr, nullptr));
    EXPECT_GT(a, 2);
    EXPECT_NEAR(aw, 1, 1e-4);
    EXPECT_NEAR(bw, 0, 1e-4);
    // And back
    real a2;
    EXPECT_EQ(eStats::OK, gs.get_ab(elsqWEIGHT_NONE, &a2, nullptr, nullptr, nullptr, nullptr, nullptr));
    EXPECT_EQ(a, a2);
}

TEST(LineFitTest, NoSpreadInX)
{
    // The slope is not determined: a horizontal line through the average
    gmx_stats gs;
    for(const double y : { 1.0, 2.0, 6.0 })
    {
        gs.add_point(4, y);
    }
    real a, b, da, db, chi2, Rfit, R;
    EXPECT_EQ(eStats::OK, gs.get_ab(elsqWEIGHT_NONE, &a, &b, &da, &db, &chi2, &Rfit));
    EXPECT_EQ(eStats::OK, gs.get_corr_coeff(&R));
    EXPECT_EQ(a, 0);
    EXPECT_NEAR(b, 3, realTolerance(3));
    EXPECT_EQ(da, 0);
    EXPECT_EQ(db, 0);
    EXPECT_EQ(Rfit, 0);
    EXPECT_EQ(R, 0);
    EXPECT_TRUE(std::isfinite(chi2));
}

TEST_F (StatisticsTest, XYDXDY){
    testXYDXDY();
}

TEST_F (StatisticsTest, HistoX){
    testHisto(eHisto::X, false);
}

TEST_F (StatisticsTest, HistoXNormalized){
    testHisto(eHisto::X, true);
}

TEST_F (StatisticsTest, HistoY){
    testHisto(eHisto::Y, false);
}

TEST_F (StatisticsTest, HistoYNormalized){
    testHisto(eHisto::Y, true);
}

} // anonymous
