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
 * Tests of the Coulomb interaction of 1s Slater charges in single precision
 * that the GPU computes, see slater1s.h, on the processor.
 * \author David van der Spoel <david.vanderspoel@icm.uu.se>
 * \ingroup module_gpu
 */
#include "actpre.h"

#include <cmath>
#include <gtest/gtest.h>
#include <vector>

#include "../slater1s.h"
#include "act/coulombintegrals/slater_integrals.h"

namespace alexandria
{

namespace
{

//! Two Slater charges: distance, widths, the integral and minus its derivative divided by the distance
struct SlaterReference
{
    float  r, zi, zj;
    double energy, force;
};

//! A Slater and a point charge: distance, width, the integral and minus its derivative divided by the distance
struct NuclearReference
{
    float  r, zeta;
    double energy, force;
};

/*! Computed with 80 digits (mpmath) from the formula of Slater_1S_1S for the
 * numbers in single precision, at all forms of slaterTerm and close to
 * where it changes from one to the other.
 */
const std::vector<SlaterReference> slaterReferences = {
    { 0, 15, 15, 9.375, 0.0 },
    { 0.00166666671, 15, 15, 9.3742188475899344, 562.35943632750723 },
    { 0.0566666685, 15, 15, 8.5785008849751648, 440.2024319422016 },
    { 0.0663333312, 15, 15, 8.3268345961173534, 407.22527368226903 },
    { 0.0670000017, 15, 15, 8.3087864779935168, 404.93919889684099 },
    { 0.086666666, 15, 15, 7.7495092333133655, 338.70428264729883 },
    { 0.400000006, 15, 15, 2.4988901645667939, 15.551172762674969 },
    { 0, 25, 20, 13.854595336076818, 0.0 },
    { 2.22222225e-05, 25, 20, 13.854594884474488, 1828.9893026695625 },
    { 0.0222222228, 25, 20, 13.423489950915339, 1668.9315131369236 },
    { 0.0442222208, 25, 20, 12.336755872446625, 1329.5929659341966 },
    { 0.0446666665, 25, 20, 12.310565102346513, 1322.226957345075 },
    { 0.155555561, 25, 20, 6.2849732041604113, 231.12215351338965 },
    { 1.33333337, 25, 20, 0.74999997764825888, 0.42187496228143798 },
    { 0, 12, 12.000001, 7.5000002980232097, 0.0 },
    { 4.16666666e-08, 12, 12.000001, 7.5000002980229597, 288.00003433224659 },
    { 0.0166666657, 12, 12.000001, 7.460315089737484, 283.50163518648558 },
    { 0.0829166621, 12, 12.000001, 6.6614679168374116, 208.49936296880249 },
    { 0.0837499946, 12, 12.000001, 6.6470295181089399, 207.32890034103225 },
    { 0.166666657, 12, 12.000001, 5.1116917758188156, 106.54575780389809 },
    { 1.04166663, 12, 12.000001, 0.96000003047623549, 0.88473596909950143 },
    { 0, 20, 20.0100002, 12.503124134217, 0.0 },
    { 0.00124968763, 20, 20.0100002, 12.50208233742782, 1333.9999183243611 },
    { 0.0424893759, 20, 20.0100002, 11.440860126547981, 1044.2254487491533 },
    { 0.0497375652, 20, 20.0100002, 11.105221040413009, 965.99869912019877 },
    { 0.0502374396, 20, 20.0100002, 11.081151041741169, 960.57582971919618 },
    { 0.0649837554, 20, 20.0100002, 10.335261526354069, 803.45675490465881 },
    { 0.299925029, 20, 20.0100002, 3.3326864472276875, 36.889690194751681 },
    { 0, 20, 20.3999996, 12.623514759359192, 0.0 },
    { 2.47524749e-05, 20, 20.3999996, 12.623514338649653, 1373.3305308102655 },
    { 0.0247524753, 20, 20.3999996, 12.22213144932042, 1251.7083925982983 },
    { 0.0492574275, 20, 20.3999996, 11.212377337738054, 994.26365367858659 },
    { 0.0497524738, 20, 20.3999996, 11.188079174386329, 988.68272187186946 },
    { 0.17326732, 20, 20.3999996, 5.6547830309281775, 168.99407608136049 },
    { 1.48514855, 20, 20.3999996, 0.67333331781493329, 0.30527434926327767 },
    { 0, 18, 22, 12.35025, 0.0 },
    { 2.50000003e-08, 18, 22, 12.350249999999596, 1293.7319999998719 },
    { 0.00999999978, 18, 22, 12.286067401317998, 1273.7255735644677 },
    { 0.0497500002, 18, 22, 10.991952346090978, 939.74675735144295 },
    { 0.0502500013, 18, 22, 10.968523980330332, 934.52736608228093 },
    { 0.100000001, 18, 22, 8.4684732074533886, 483.75735794788804 },
    { 0.625, 18, 22, 1.5999999795321431, 4.095998838266374 },
    { 0, 30, 14, 11.616265965439519, 0.0 },
    { 0.0011363636, 30, 14, 11.615517302882368, 1159.4029240498194 },
    { 0.038636364, 30, 14, 10.840117130595359, 938.19708437645015 },
    { 0.0452272743, 30, 14, 10.589419920091305, 877.36799933832859 },
    { 0.0456818193, 30, 14, 10.571336348988236, 873.12991214527323 },
    { 0.0590909086, 30, 14, 10.003686713490244, 748.96392620720231 },
    { 0.272727281, 30, 14, 3.6543429391933878, 48.013804648842124 },
    { 0, 30, 15.5, 12.515250719573869, 0.0 },
    { 2.19780213e-05, 30, 15.5, 12.515250375849304, 1423.1915820065409 },
    { 0.0219780225, 30, 15.5, 12.185746369342239, 1309.5520953029121 },
    { 0.0437362641, 30, 15.5, 11.342754967657848, 1065.8440417341694 },
    { 0.044175826, 30, 15.5, 11.322213044158639, 1060.5031509800797 },
    { 0.15384616, 30, 15.5, 6.2266061798414435, 218.21163080699941 },
    { 1.31868136, 30, 15.5, 0.75833330997990304, 0.43609428841417127 },
    { 0, 30, 14.5, 11.922609362964896, 0.0 },
    { 2.24719106e-08, 30, 14.5, 11.922609362964582, 1245.4505091712158 },
    { 0.00898876414, 30, 14.5, 11.872642569087004, 1228.345663901772 },
    { 0.0447191, 30, 14.5, 10.846386877544914, 938.87539037135705 },
    { 0.0451685376, 30, 14.5, 10.827468601292418, 934.28001677662368 },
    { 0.0898876414, 30, 14.5, 8.728609453285965, 523.92401165364753 },
    { 0.561797738, 30, 14.5, 1.779997872912178, 5.6396399187550765 },
    { 0, 40, 9, 8.4485205994101097, 0.0 },
    { 0.00102040812, 40, 9, 8.4482453393102174, 528.6800263684459 },
    { 0.0346938781, 40, 9, 8.1533901210409652, 457.23234324960851 },
    { 0.0406122431, 40, 9, 8.0538128589144935, 436.8481235686251 },
    { 0.0410204083, 40, 9, 8.0465470205892544, 435.41365806703086 },
    { 0.0530612245, 40, 9, 7.8125813780550031, 392.44679514035143 },
    { 0.244897962, 40, 9, 3.9124498028552521, 54.702204077413748 },
    { 0, 60, 3, 2.9867184969225786, 0.0 },
    { 1.58730163e-05, 60, 3, 2.9867184930049475, 31.098152982994352 },
    { 0.0158730168, 60, 3, 2.9828341280265937, 30.58441694302986 },
    { 0.0315873027, 60, 3, 2.9716648310297042, 29.377251998307245 },
    { 0.0319047607, 60, 3, 2.9713689097002405, 29.348781216067766 },
    { 0.111111112, 60, 3, 2.8313515551203534, 21.618968079579867 },
    { 0.952380955, 60, 3, 1.0365914504244729, 1.0693327867388032 },
    { 0, 300, 2, 1.9998251499948736, 0.0 },
    { 3.31125838e-09, 300, 2, 1.9998251499948735, 10.456146485965065 },
    { 0.00132450333, 300, 2, 1.9998159802448687, 10.451825069240614 },
    { 0.00658940384, 300, 2, 1.9995991359152822, 10.370598936272763 },
    { 0.00665562926, 300, 2, 1.9995945879064216, 10.36915362184657 },
    { 0.0132450331, 300, 2, 1.9989205726461874, 10.203284707175132 },
    { 0.0827814564, 300, 2, 1.9688159305115201, 8.3322540458800682 },
    { 0, 7.5, 7.5, 4.6875, 0.0 },
    { 0.00333333341, 7.5, 7.5, 4.6871094237949672, 70.294929540938403 },
    { 0.113333337, 7.5, 7.5, 4.2892504424875824, 55.025303992775199 },
    { 0.132666662, 7.5, 7.5, 4.1634172980586767, 50.903159210283628 },
    { 0.134000003, 7.5, 7.5, 4.1543932389967584, 50.617399862105124 },
    { 0.173333332, 7.5, 7.5, 3.8747546166566828, 42.338035330912354 },
    { 0.800000012, 7.5, 7.5, 1.2494450822833969, 1.9438965953343711 },
    { 0, 9, 10, 5.9177722700102056, 0.0 },
    { 5.2631578e-05, 9, 10, 5.9177720737337407, 141.71160563774207 },
    { 0.0526315793, 9, 10, 5.7304886482090703, 129.19402933318347 },
    { 0.104736842, 9, 10, 5.2591328049167919, 102.68821958995799 },
    { 0.105789475, 9, 10, 5.2477864904846647, 102.11345234111873 },
    { 0.368421048, 9, 10, 2.6581977531566139, 17.539536574473037 },
    { 3.15789485, 9, 10, 0.31666665534178456, 0.031754626222727719 },
};

//! As slaterReferences, from the formula of Nuclear_1S
const std::vector<NuclearReference> nuclearReferences = {
    { 1.25e-07, 4, 3.9999999999993333, 85.333269333359095 },
    { 0.000125000006, 4, 3.9999993336665034, 85.26935892318634 },
    { 0.0125000002, 4, 3.993656884795035, 79.182371887464846 },
    { 0.0874999985, 4, 3.7669696052917127, 50.963531261986171 },
    { 0.186250001, 4, 3.2575823617516426, 29.198561143675511 },
    { 0.188749999, 4, 3.2439893504871097, 28.800229379712088 },
    { 0.375, 4, 2.3347528775475737, 10.938025128261338 },
    { 1, 4, 0.99832268686048744, 0.98624603225599701 },
    { 3.75, 4, 0.26666666666626741, 0.018962962962109437 },
    { 11.25, 4, 0.088888888888888889, 0.00070233196159122085 },
    { 3.33333325e-08, 15, 14.9999999999975, 4499.9966250014305 },
    { 3.33333337e-05, 15, 14.99999750124957, 4496.6263495875882 },
    { 0.00333333341, 15, 14.976213317549286, 4175.6328896010879 },
    { 0.0233333334, 15, 14.12613598869601, 2687.5299399708984 },
    { 0.0496666655, 15, 12.215933970525496, 1539.7679201178842 },
    { 0.0503333323, 15, 12.164960121282147, 1518.7621194948784 },
    { 0.100000001, 15, 8.7553232048520262, 576.80990310319326 },
    { 0.266666681, 15, 3.7437098828390668, 52.009060205990272 },
    { 1, 15, 0.99999999999850278, 0.99999999995498983 },
    { 3, 15, 0.33333333333333333, 0.037037037037037037 },
    { 1.25000001e-08, 40, 39.999999999993333, 85333.269333358185 },
    { 1.24999997e-05, 40, 39.999993336666003, 85269.358927839229 },
    { 0.00124999997, 40, 39.936568852559371, 79182.372107582448 },
    { 0.00875000004, 40, 37.669695969856026, 50963.530713522222 },
    { 0.0186250005, 40, 32.575823414926495, 29198.560545623235 },
    { 0.0188749991, 40, 32.439893909887882, 28800.230557899895 },
    { 0.0375000015, 40, 23.347528164265964, 10938.024330807416 },
    { 0.100000001, 40, 9.9832267216427655, 986.24598944705327 },
    { 0.375, 40, 2.6666666666626741, 18.962962962109437 },
    { 1.125, 40, 0.88888888888888889, 0.70233196159122085 },
};

/*! \brief The energy and the force divided by the distance of a term, see gpu::slaterTerm
 * \param[in]  r     The distance
 * \param[in]  zi    The width of the first charge
 * \param[in]  zj    The width of the second charge
 * \param[out] fscal The scalar force divided by the distance
 * \param[in]  qq    The charge product
 * \return the energy
 */
float term(float r, float zi, float zj, float *fscal, float qq = 1)
{
    *fscal = 0;
    return gpu::slaterTerm<gpu::StdMath>(qq, zi, zj, r*r, r > 0 ? 1/r : 0.0f, fscal);
}

//! Relative tolerance of the energy and the force in single precision
const double energyTolerance = 1e-6;
const double forceTolerance  = 5e-6;

// Test: two Slater charges give the integral and its derivative in single
// precision, for equal, close and very different widths, at distances from
// zero to where the charges do not overlap
TEST(Slater1sTest, ReferenceValues)
{
    for (const auto &ref : slaterReferences)
    {
        SCOPED_TRACE(::testing::Message() << "r " << ref.r << " zi " << ref.zi << " zj " << ref.zj);
        float f;
        float e = term(ref.r, ref.zi, ref.zj, &f);
        EXPECT_NEAR(ref.energy, e, energyTolerance*ref.energy);
        if (ref.r > 0)
        {
            EXPECT_NEAR(ref.force, f, forceTolerance*ref.force);
        }
        else
        {
            // Not used, but not infinite either
            EXPECT_TRUE(std::isfinite(f));
        }
        // The same with the charges the other way around
        float fSwap;
        float eSwap = term(ref.r, ref.zj, ref.zi, &fSwap);
        EXPECT_EQ(e, eSwap);
        EXPECT_EQ(f, fSwap);
        // The charge product scales both, and the force is added
        float f2 = 1;
        float e2 = gpu::slaterTerm<gpu::StdMath>(-2.5f, ref.zi, ref.zj, ref.r*ref.r,
                                                 ref.r > 0 ? 1/ref.r : 0.0f, &f2);
        EXPECT_NEAR(-2.5*e, e2, 2e-6*std::abs(e));
        EXPECT_NEAR(1 - 2.5*f, f2, 2e-6*(1 + 2.5*std::abs(f)));
    }
}

// Test: a Slater charge and a point charge, also at distances where the
// difference from two point charges is tiny, and the same for either order
TEST(Slater1sTest, NuclearReferenceValues)
{
    for (const auto &ref : nuclearReferences)
    {
        SCOPED_TRACE(::testing::Message() << "r " << ref.r << " zeta " << ref.zeta);
        float f;
        float e = term(ref.r, ref.zeta, 0, &f);
        EXPECT_NEAR(ref.energy, e, energyTolerance*ref.energy);
        EXPECT_NEAR(ref.force, f, forceTolerance*ref.force);
        float fSwap;
        float eSwap = term(ref.r, 0, ref.zeta, &fSwap);
        EXPECT_EQ(e, eSwap);
        EXPECT_EQ(f, fSwap);
    }
}

// Test: particles on top of each other have the energy of Coulomb_SS and
// no infinite force, and two point charges are Coulomb's law
TEST(Slater1sTest, ZeroDistanceAndPointCharges)
{
    float f;
    EXPECT_FLOAT_EQ(Coulomb_SS(0, 1, 1, 25, 20), term(0, 25, 20, &f));
    EXPECT_TRUE(std::isfinite(f));
    EXPECT_FLOAT_EQ(Coulomb_SS(0, 1, 1, 12, 12), term(0, 12, 12, &f));
    EXPECT_TRUE(std::isfinite(f));
    EXPECT_FLOAT_EQ(Coulomb_SS(0, 1, 0, 14, 0), term(0, 14, 0, &f));
    EXPECT_TRUE(std::isfinite(f));
    EXPECT_FLOAT_EQ(Coulomb_SS(0, 0, 1, 0, 9), term(0, 0, 9, &f));
    EXPECT_TRUE(std::isfinite(f));
    EXPECT_EQ(0, term(0, 0, 0, &f));
    EXPECT_EQ(0, f);
    EXPECT_FLOAT_EQ(1/0.2f, term(0.2f, 0, 0, &f));
    EXPECT_FLOAT_EQ(1/(0.2f*0.2f*0.2f), f);
    // The smallest distances of coordinates in fixed point do not overflow
    for (float r : { 1e-17f, 1e-12f, 1e-8f })
    {
        EXPECT_FLOAT_EQ(Coulomb_SS(0, 1, 1, 25, 20), term(r, 25, 20, &f));
        EXPECT_TRUE(std::isfinite(f));
        EXPECT_FLOAT_EQ(14, term(r, 14, 0, &f));
        EXPECT_FLOAT_EQ(4.0f/3.0f*14*14*14, f);
    }
}

// Test: the same as the integrals of the processor, Coulomb_SS and
// DCoulomb_SS in double precision, on a grid of widths and distances where
// those are accurate: not for close widths at short distances
TEST(Slater1sTest, AsProcessor)
{
    const std::vector<float> widths = { 0, 4, 9, 9.5f, 13, 20, 20, 31, 55 };
    for (float zi : widths)
    {
        for (float zj : widths)
        {
            for (float r = 0.02f; r < 1.2f; r *= 1.17f)
            {
                bool close = zi > 0 && zj > 0 && zi != zj && std::abs(zi - zj) < 0.1*(zi + zj);
                if (close && (zi + zj)*r < 3)
                {
                    continue;
                }
                SCOPED_TRACE(::testing::Message() << "r " << r << " zi " << zi << " zj " << zj);
                double eRef = Coulomb_SS(r, 1, 1, zi, zj);
                double fRef = -DCoulomb_SS(r, 1, 1, zi, zj)/r;
                float  f;
                float  e    = term(r, zi, zj, &f);
                EXPECT_NEAR(eRef, e, 2e-6*eRef);
                EXPECT_NEAR(fRef, f, 1e-5*fRef);
            }
        }
    }
}

// Test: the integral in double precision of the charge generation is that
// of the processor, with rows 0 and 1, also at large distances
TEST(Slater1sTest, CoulombDoublePrecision)
{
    const std::vector<double> widths = { 0, 4, 9, 9.05, 9.5, 13, 20, 20, 31, 55 };
    for (double zi : widths)
    {
        for (double zj : widths)
        {
            for (double r : { 0.0, 0.07, 0.1, 0.153, 0.24, 0.5, 1.5 })
            {
                SCOPED_TRACE(::testing::Message() << "r " << r << " zi " << zi << " zj " << zj);
                double ref = Coulomb_SS(r, zi > 0 ? 1 : 0, zj > 0 ? 1 : 0, zi, zj);
                EXPECT_NEAR(ref, gpu::slaterCoulomb<gpu::StdMath>(r, zi, zj), 1e-8*std::abs(ref));
            }
            // No overflow of the exponentials
            EXPECT_NEAR(1.0/50, gpu::slaterCoulomb<gpu::StdMath>(50, zi, zj), 1e-12);
        }
    }
}

} // namespace

} // namespace alexandria
