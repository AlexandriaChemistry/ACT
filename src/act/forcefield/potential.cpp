/*
 * This source file is part of the Alexandria Chemistry Toolkit.
 *
 * Copyright (C) 2024-2026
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
 * \author David van der Spoel <david.vanderspoel@icm.uu.se>
 */
#include <cstring>
#include <map>
#include <string>
#include <vector>

#include "act/basics/chargemodel.h"
#include "act/basics/interactiontype.h"
#include "gromacs/math/units.h"
#include "gromacs/topology/ifunc.h"
#include "gromacs/utility/exceptions.h"
#include "gromacs/utility/stringutil.h"
#include "potential.h"

namespace alexandria
{

// The energy expressions of the nonbonded potentials are in terms of the
// parameters of a pair of particles. The combination rules of the force
// field, which make these from the parameters of the two particles, are
// added when an OpenMM force field file is written, see
// combinationRuleExpressions.

/*! \brief The Coulomb energy of two charges for OpenMM
 * The interaction of two charges with a screening function of their
 * charge distributions, screen, which the prefactor of the potential
 * defines. One expression serves all methods for long range
 * electrostatics, with two global parameters that are zero without
 * cut-off and that the program that runs OpenMM sets otherwise:
 * act_ewald_alpha, the Ewald parameter with particle mesh Ewald, where
 * the reciprocal space part computes the remainder, and act_rf_shift, the
 * inverse of the cut-off for a plain cut-off, which makes the potential
 * zero there.
 * \return the expression
 */
static std::string coulombEnergy()
{
    return gmx::formatString("%.11g*charge1*charge2*((screen-erf(act_ewald_alpha*r))/r-act_rf_shift)",
                             ONE_4PI_EPS0);
}

/*! \brief A polynomial for OpenMM
 * \param[in] coeff The coefficients, that of the lowest power first
 * \param[in] var   The name of the variable
 * \return the polynomial in the form of Horner, without parentheses around it
 */
static std::string hornerExpression(const std::vector<double> &coeff, const std::string &var)
{
    std::string out;
    for (auto c = coeff.rbegin(); c != coeff.rend(); ++c)
    {
        const auto number = gmx::formatString("%.17g", *c);
        out = out.empty() ? number : number + "+" + var + "*(" + out + ")";
    }
    return out;
}

/*! \brief The series of tau3(y)/y^3 exp(y) for OpenMM
 * tau3(y) = 1 - exp(-y) (1 + y + y^2/2) = exp(-y) sum_{k>=3} y^k/k!
 * \param[in] var The name of y
 * \return sum_{k>=3} y^(k-3)/k!, which has positive terms only
 */
static std::string slaterTauSeries(const std::string &var)
{
    std::vector<double> coeff;
    double              factorial = 2;
    for (int k = 3; k <= 18; k++)
    {
        factorial *= k;
        coeff.push_back(1.0/factorial);
    }
    return hornerExpression(coeff, var);
}

/*! \brief The series of k_n(d) for OpenMM
 * k_n(d) = sum_j d^2j/(2^j j! (2n+2j+1)!!) is the modified spherical
 * Bessel function of the first kind of order n divided by d^n.
 * \param[in] n   The order
 * \param[in] var The name of d^2
 * \return the series
 */
static std::string slaterBesselSeries(int n, const std::string &var)
{
    std::vector<double> coeff;
    // 2^j j! and (2n+2j+1)!!
    double              even = 1;
    double              odd  = 1;
    for (int q = 3; q <= 2*n+1; q += 2)
    {
        odd *= q;
    }
    for (int j = 0; j <= 10; j++)
    {
        if (j > 0)
        {
            even *= 2*j;
            odd  *= 2*n + 2*j + 1;
        }
        coeff.push_back(1.0/(even*odd));
    }
    return hornerExpression(coeff, var);
}

/*! \brief The screening of the Coulomb interaction of 1s Slater charges and point charges for OpenMM
 *
 * The definition of screen in the Coulomb energy, see coulombEnergy: the
 * Coulomb integral of two charge distributions times their distance. A
 * width zeta of zero is a point charge. The integrals of
 * slater_integrals.cpp are differences of large numbers for close widths
 * and at short distances, and OpenMM computes in single precision on
 * most platforms. The three forms of act/gpu/slater1s.h are used
 * therefore, see there and the reference manual:
 * - s = (zi + zj) r < 2: a Taylor series in s, of which the coefficients
 *   are polynomials in x = delta^2, delta = (zi - zj)/(zi + zj), times a
 *   power of 1 - x,
 * - otherwise, for widths that differ a factor of two or more: the terms
 *   of both charges, with tau3(y) = 1 - exp(-y) (1 + y + y^2/2),
 * - otherwise, also for equal widths: the form with the functions k_n(d),
 *   d = delta s, which hold the division by the difference of the widths.
 * OpenMM derives the force from the expression, and evaluates all forms
 * for each pair. A form that is not used may not be finite, which the
 * select function of OpenMM permits.
 *
 * Slater charges of the second row and beyond have no expression, the
 * program that writes the OpenMM force field file has to refuse those.
 * \return the definitions
 */
static std::string slaterScreening()
{
    // The polynomials q_n(x) of the terms s^n (1 - x)^4 q_n(x) of the
    // Taylor series of the integral times the distance, n = 7 to 18, the
    // lowest power of x first. The terms 1, 3 and 5 are below, the terms
    // 2, 4 and 6 are zero.
    const std::vector<std::vector<double>> taylor = {
        { -1.0/16128.0, 1.0/80640.0 },
        { 1.0/40320.0 },
        { -1.0/165888.0, -1.0/414720.0, 1.0/5806080.0 },
        { 1.0/907200.0, 1.0/907200.0 },
        { -1.0/6082560.0, -1.0/3379200.0, -1.0/23654400.0, 1.0/638668800.0 },
        { 1.0/47900160.0, 1.0/17107200.0, 1.0/47900160.0 },
        { -1.0/431308800.0, -1.0/107827200.0, -1.0/167731200.0, -1.0/2264371200.0, 1.0/99632332800.0 },
        { 1.0/4358914560.0, 1.0/807206400.0, 1.0/807206400.0, 1.0/4358914560.0 },
        { -1.0/48771072000.0, -1.0/6967296000.0, -1.0/4877107200.0, -1.0/14631321600.0,
          -1.0/321889075200.0, 1.0/20922789888000.0 },
        { 1.0/597793996800.0, 1.0/67931136000.0, 1.0/35223552000.0, 1.0/67931136000.0, 1.0/597793996800.0 },
        { -1.0/7959438950400.0, -1.0/736985088000.0, -1.0/294794035200.0, -1.0/397971947520.0,
          -1.0/1945640632320.0, -1.0/63233320550400.0, 1.0/5690998849536000.0 },
        { 1.0/114328101888000.0, 1.0/8794469376000.0, 1.0/2798240256000.0, 1.0/2798240256000.0,
          1.0/8794469376000.0, 1.0/114328101888000.0 }
    };
    // q7 + s (q8 + s (q9 + ...))
    std::string series;
    for (auto q = taylor.rbegin(); q != taylor.rend(); ++q)
    {
        const auto poly = "(" + hornerExpression(*q, "x") + ")";
        series    = series.empty() ? poly : poly + "+s*(" + series + ")";
    }
    const std::vector<std::string> definitions = {
        "screen=select(zeta1*zeta2,scrss,select(zeta1+zeta2,scrsp,1))",
        // A Slater charge and a point charge, yp = 2 zeta r
        "scrsp=yp*(yp^2*tp+0.5*ep*(yp+1))",
        "tp=select(step(1.5-yp),ep*(" + slaterTauSeries("yp") + "),(1-ep*(1+yp*(1+0.5*yp)))/yp^3)",
        "ep=exp(-yp)",
        "yp=2*(zeta1+zeta2)*r",
        // Two Slater charges
        "scrss=select(step(2-s),sser,select(step(0.5-t),sdir,sbes))",
        // The Taylor series
        "sser=s*(yy*(0.3125-0.0625*x)+s^2*(yy^3*(" + gmx::formatString("%.17g", -1.0/96.0) +
        ")+s^2*yy^4*(" + gmx::formatString("%.17g", 1.0/1920.0) + "+s^2*(" + series + "))))",
        // The terms of both charges, ya is larger than 8/3 here
        "sdir=cA*(t3a+2*a^2*ea)+cB*(t3b+2*b^2*eb)+(a*ea*tq^2*(5-tq)+b*eb*(1-5*tq))*inv",
        "t3a=1-ea*(1+ya*(1+0.5*ya))",
        "t3b=select(step(1.5-yb),eb*yb^3*(" + slaterTauSeries("yb") + "),1-eb*(1+yb*(1+0.5*yb)))",
        "cA=tq^2*(3-tq)*inv",
        "cB=(1-3*tq)*inv",
        "inv=1/(1-tq)^3",
        "tq=t^2",
        // The functions k_n(d) times exp(-s)
        "sbes=1-(k0*a0+k1*a1)",
        "k0=select(step(2-d),es*(" + slaterBesselSeries(0, "d2") + "),0.5*(eb-ea)/d)",
        "k1=select(step(2-d),es*(" + slaterBesselSeries(1, "d2") + "),(0.5*(eb+ea)-0.5*(eb-ea)/d)/d2)",
        "a0=1+s*(ca+s*kk)",
        "a1=s^2*(x*(1+s*ca)+s*ll)",
        "ca=(11+x*(6-x))/16",
        "kk=(1-x)*(3+x)/16",
        "ll=(1+x)*(1+x*(x-10))/16",
        "es=exp(-s)",
        "d2=d^2",
        "d=dl*s",
        // The two charges, zi the larger width
        "ea=exp(-ya)",
        "eb=exp(-yb)",
        "ya=2*a",
        "yb=2*b",
        "a=zi*r",
        "b=zj*r",
        "yy=4*zi*zj/zs^2",
        "x=dl^2",
        "dl=(zi-zj)/zs",
        "t=zj/zi",
        "s=zs*r",
        "zs=zi+zj",
        "zi=max(zeta1,zeta2)",
        "zj=min(zeta1,zeta2)"
    };
    std::string out;
    for (const auto &def : definitions)
    {
        if (!out.empty())
        {
            out += "; ";
        }
        out += def;
    }
    return out;
}

std::map<Potential, PotentialProperties> potprops = {
    { Potential::NONE, { "", -1, { }, "0" } },
    { Potential::LJ12_6,
      { "LJ12_6" , F_LJ, { "sigma", "epsilon" },
        "4*epsilon*((sigma/r)^12 - (sigma/r)^6)", "" } },
    { Potential::LJ12_6_4,
      { "LJ12_6_4" , -1, { "sigma", "epsilon", "gamma" },
        "4*epsilon*((sigma/r)^12 - (sigma/r)^6) - gamma*(1/r)^4", "" } },
    { Potential::LJ8_6,
      {  "LJ8_6", -1, { "sigma", "epsilon" },
         "epsilon*(3*(sigma/r)^8 - 4*(sigma/r)^6)", ""} },
    { Potential::LJ14_7,
      { "LJ14_7", -1, { "sigma", "epsilon", "gamma", "delta" },
        "select(epsilon*sigma,( epsilon*( ( (1+ delta)/((r/sigma)+ delta))^7 ) * ( ( (1+ gamma)/(((r/sigma)^7) +gamma )  ) -2 ) ),0)", "" } },
    { Potential::BORN_MAYER,
      // vsite is no parameter of the force field, but the kind of each
      // particle in an OpenMM force field file, for the Kronecker
      // combination rule, see CombinationNames
      { "BORN_MAYER", -1, { "aexp", "bexp", "vsite" },
        "-aexp*exp(-bexp*r)", "" } },
    { Potential::SLATER_ISA,
      { "SLATER_ISA", -1, { "aexp", "bexp" },
        "aexp*exp(-br)*(br*br/3 + br + 1)",
        "br=bexp*r" } },
    { Potential::MACDANIEL_SCHMIDT,
      { "MACDANIEL_SCHMIDT", -1, { "a1dexp", "a2dexp", "bdexp" },
        "(a2dexp-a1dexp)*exp(-bdexp*r)", "" } },
    { Potential::WANG_BUCKINGHAM,
      { "WANG_BUCKINGHAM", F_WBHAM, { "sigma", "epsilon", "gamma" }, 
        "select(epsilon*sigma,(((2*epsilon)/(1-(3/(gamma+3)))) * (1.0/(1.0+(r/sigma)^6)) * ((3/(gamma+3))*exp(gamma*(1-(r/sigma)))-1)),0)", "" } },
    { Potential::BUCKINGHAM,
      { "BUCKINGHAM", -1, { "Abh", "bbh", "c6bh" },
        // Zero if a parameter is zero, as the function of ACT
        "select(Abh*bbh*c6bh,Abh*exp(-bbh*r) - c6bh/(r^6),0)", "" } },
    { Potential::TANG_TOENNIES,
      { "TANG_TOENNIES", -1, { "Att", "btt", "c6tt", "c8tt", "c10tt" },
        "0", "" } },
    // The damping of the dispersion of the next two potentials, 1 minus
    // exp(-br1) times a polynomial in br1, is one to all digits beyond
    // br1 = 100. There br1 is kept at 100, since otherwise br1^10 overflows
    // at large distances, already in single precision at a few hundred nm,
    // where exp(-br1) is zero and their product is not a number. OpenMM
    // evaluates the potential at such distances for the long range
    // correction, see https://github.com/AlexandriaChemistry/ACT/issues/1733
    { Potential::SLATER_ISA_TT,
      { "SLATER_ISA_TT", -1, { "A", "bExch", "bDisp", "c6", "c8", "c10" },
        "A*exp(-bExchR)*((bExchR^2)/3 + bExchR + 1) - ((1-ebDr*sum6)*c6n + (1-ebDr*sum8)*c8n + (1-ebDr*sum10)*c10n)",
        "bExchR=bExch*r; sum10=sum8+br9/362880+br10/3628800; sum8=sum6+br7/5040+br8/40320; sum6=br0+br1+br2/2+br3/6+br4/24+br5/120+br6/720 ; ebDr=exp(-br1); c6n=c6/(r^6); c8n=c8/(r^8); c10n=c10/(r^10); br10=br5*br5; br9=br5*br4; br8=br4*br4; br7=br4*br3; br6=br3*br3; br5=br3*br2; br4=br2*br2; br3=br1*br2; br2=br1*br1; br1=min(bDisp*r,100); br0=1;" } },
    { Potential::TT2b,
      { "TT2b", -1, { "Att2b", "bExchtt2b", "bDisptt2b", "c6tt2b", "c8tt2b", "c10tt2b" },
        "Att2b*exp(-bExchtt2b*r) - ((1-ebDr*sum6)*c6n + (1-ebDr*sum8)*c8n + (1-ebDr*sum10)*c10n)", 
        "sum10=sum8+br9/362880+br10/3628800; sum8=sum6+br7/5040+br8/40320; sum6=br0+br1+br2/2+br3/6+br4/24+br5/120+br6/720 ; ebDr=exp(-br1); c6n=c6tt2b/(r^6); c8n=c8tt2b/(r^8); c10n=c10tt2b/(r^10); br10=br5*br5; br9=br5*br4; br8=br4*br4; br7=br4*br3; br6=br3*br3; br5=br3*br2; br4=br2*br2; br3=br1*br2; br2=br1*br1; br1=min(bDisptt2b*r,100); br0=1;" } },
    { Potential::GENERALIZED_BUCKINGHAM,
      { "GENERALIZED_BUCKINGHAM", F_GBHAM, { "rmin", "epsilon", "gamma", "delta" },
        "select(epsilon*rmin*gamma,( epsilon*((delta + 2*gamma + 6)/(2*gamma)) * (1/(1+((r/rmin)^6))) * (  ((6+delta)/(delta + 2*gamma + 6)) * exp(gamma*(1-(r/rmin))) -1 ) - (epsilon/(1+(r/rmin)^delta)) ),0)", "" } },
    // The widths of the charge distributions, zeta, are those of the
    // atoms. A width of zero is a point charge. The prefactor is the
    // screening of the Coulomb interaction of two charge distributions.
    { Potential::COULOMB_GAUSSIAN,
      { "COULOMB_GAUSSIAN", -1, {}, coulombEnergy(),
        "screen=select(zeta1*zeta2, erf((zeta1*zeta2*r)/sqrt((zeta1^2)+(zeta2^2))), select(zeta1+zeta2, select(zeta1, erf(zeta1*r), erf(zeta2*r)), 1))" } },
    { Potential::COULOMB_POINT, { "COULOMB_POINT", F_COUL_SR, {}, coulombEnergy(), "screen=1" } },
    // Slater charges of the first row and point charges only, a width
    // of zero is a point charge, see slaterScreening
    { Potential::COULOMB_SLATER, { "COULOMB_SLATER", -1, {}, coulombEnergy(), slaterScreening() } },
    { Potential::HARMONIC_BONDS, { "HARMONIC_BONDS", F_BONDS, { "kb", "bondlength", "bondenergy" }, "0", "" } },
    // Constant beyond its maximum at (2*rmax+bondlength)/3, as the function
    // of ACT, such that the potential does not go to minus infinity
    { Potential::CUBIC_BONDS,
      { "CUBIC_BONDS", F_CUBICBONDS, { "bondlength", "rmax", "kb", "De" },
        "(kb*(rc-bondlength)^2*(rmax-rc)-De);rc=min(r,(2*rmax+bondlength)/3)", ""} },
    { Potential::HARMONIC_ANGLES, { "HARMONIC_ANGLES", F_ANGLES, { "kt", "angle" }, "0", "" } },
    { Potential::MORSE_BONDS,
      { "MORSE_BONDS", F_MORSE, { "beta", "De", "D0", "bondlength" },
        "(De*((1 - exp(-beta*(r-bondlength)))^2-1)+D0)", "" } },
    { Potential::HUA_BONDS,
      { "HUA_BONDS", F_HUA, { "De", "b", "bondlength", "c" },
        "(De*(((1-myexp)/(1-c*myexp))^2 -1));myexp=exp(-b*(r-bondlength))", "" } },
    // A polynomial of the fourth order in the deviation from the bond
    // length, with the parameters in the order of the quartic angle
    { Potential::QUARTIC_BONDS,
      { "QUARTIC_BONDS", F_QUARTIC_BONDS, { "bondlength", "cb0", "cb1", "cb2", "cb3", "cb4" },
        "(cb0+dr*(cb1+dr*(cb2+dr*(cb3+dr*cb4))));dr=r-bondlength", "" } },
    // The energy expressions of the angles that need the distances between
    // the atoms are in the language of the CustomCompoundBondForce of
    // OpenMM, since its CustomAngleForce knows the angle theta only.
    // The square of the distance of the central atom from the point
    // a*x1+(1-a)*x3 on the line through the outer atoms follows from the
    // three distances between the atoms (Stewart's theorem).
    { Potential::LINEAR_ANGLES,
      { "LINEAR_ANGLES", F_LINEAR_ANGLES, { "a", "klin" },
        "0.5*klin*(a*d12^2+(1-a)*d23^2-a*(1-a)*d13^2); d12=distance(p1,p2); d23=distance(p2,p3); d13=distance(p1,p3)", "" } },
    { Potential::UREY_BRADLEY_ANGLES,
      { "UREY_BRADLEY_ANGLES", F_UREY_BRADLEY, { "kt", "ub_angle", "r13", "kub" },
        "0.5*kt*(angle(p1,p2,p3)-ub_angle)^2+0.5*kub*(distance(p1,p3)-r13)^2", "" } },
    // The bond-angle cross term with its parameters in the order of GROMACS,
    // followed by the force constants of the bond-bond cross term and of
    // the harmonic potential on the distance between the outer atoms
    { Potential::CROSS_BOND_ANGLES,
      { "CROSS_BOND_ANGLES", F_CROSS_BOND_ANGLES, { "r1e", "r2e", "r3e", "krt", "krr", "kub" },
        "krt*(d13-r3e)*(d12-r1e+d23-r2e)+krr*(d12-r1e)*(d23-r2e)+0.5*kub*(d13-r3e)^2; d12=distance(p1,p2); d23=distance(p2,p3); d13=distance(p1,p3)", "" } },
    // The quartic angle with its parameters in the order of GROMACS
    { Potential::QUARTIC_ANGLES,
      { "QUARTIC_ANGLES", F_QUARTIC_ANGLES, { "angle", "ct0", "ct1", "ct2", "ct3", "ct4" },
        "(ct0+dt*(ct1+dt*(ct2+dt*(ct3+dt*ct4))));dt=theta-angle", "" } },
    // The angle theta of a CustomTorsionForce of OpenMM
    { Potential::HARMONIC_DIHEDRALS, { "HARMONIC_DIHEDRALS", F_IDIHS, { "kimp" }, "0.5*kimp*theta^2", "" } },
    { Potential::FOURIER_DIHEDRALS, { "FOURIER_DIHEDRALS", F_FOURDIHS, { "c0", "c1", "c2", "c3", "c4", "c5" }, "0", "" } },
    { Potential::PROPER_DIHEDRALS, { "PROPER_DIHEDRALS", F_PDIHS, { "phi0", "kp", "mult" }, "0", "" } },
    { Potential::POLARIZATION, { "POLARIZATION", F_POLARIZATION, { "alpha", "rhyper", "fchyper" }, "0", "" } },
    { Potential::POSITION_RESTRAINT, { "POSITION_RESTRAINT", -1, { "k", "r0", "x0", "y0", "z0" }, "0", "" } },
    { Potential::VSITE1, { "VSITE1", F_VSITEN, { "vs1a" }, "0", "" } },
    { Potential::VSITE2, { "VSITE2", F_VSITE2, { "vs2a" }, "0", "" } },
    { Potential::VSITE2FD, { "VSITE2FD", F_VSITE2FD, { "vs2fd_a" }, "0", "" } },
    { Potential::VSITE3, { "VSITE3", F_VSITE3, { "vs3a", "vs3b" }, "0", "" } },
    { Potential::VSITE3S, { "VSITE3S", F_VSITE3, { "vs3sa" }, "0", "" } },
    { Potential::VSITE3FD, { "VSITE3FD", F_VSITE3FD, { "vs3fd_a", "vs3fd_b" }, "0", "" } },
    { Potential::VSITE3FAD, { "VSITE3FAD", F_VSITE3FAD, { "vs3fad_a", "vs3fad_b" }, "0", "" } },
    { Potential::VSITE3OUT, { "VSITE3OUT", F_VSITE3OUT, { "vs3out_a", "vs3out_b", "vs3out_c" }, "0", "" } },
    { Potential::VSITE4, { "VSITE4", -1, { "vs4a", "vs4b", "vs4c" }, "0", "" } },
    { Potential::VSITE4S, { "VSITE4S", -1, { "vs4sa", "vs4sb" }, "0", "" } },
    { Potential::VSITE4S3, { "VSITE4S3", -1, { "vs4s3a" }, "0", "" } },
    { Potential::VSITE3OUTS, { "VSITE3OUTS", F_VSITE3OUTS, { "vs3outs_a", "vs3outs_c" }, "0", "" } }
};

const std::string &potentialToString(Potential p)
{
    const auto pp = potprops.find(p);
    if (potprops.end() == pp)
    {
        GMX_THROW(gmx::InternalError(gmx::formatString("No support for potential %d", static_cast<int>(p))));
    }
    return pp->second.name;
}

const std::vector<const char *> potentialToParameterName(Potential p)
{
    const auto pp = potprops.find(p);
    if (potprops.end() == pp)
    {
        GMX_THROW(gmx::InternalError(gmx::formatString("No support for potential %d", static_cast<int>(p))));
    }
    return pp->second.param;
}

const std::string &potentialToEnergy(Potential p)
{
    const auto pp = potprops.find(p);
    if (potprops.end() == pp)
    {
        GMX_THROW(gmx::InternalError(gmx::formatString("No support for potential %d", static_cast<int>(p))));
    }
    return pp->second.energy;
}

const std::string &potentialToPreFactor(Potential p)
{
    const auto pp = potprops.find(p);
    if (potprops.end() == pp)
    {
        GMX_THROW(gmx::InternalError(gmx::formatString("No support for potential %d", static_cast<int>(p))));
    }
    return pp->second.prefactor;
}

bool stringToPotential(const std::string &pname, Potential *p)
{
    // Search for native ACT names first.
    for (const auto &ps : potprops)
    {
        if (pname == ps.second.name)
        {
            *p = ps.first;
            return true;
        }
    }
    // Now search for old-style GROMACS names
    for (const auto &ps : potprops)
    {
        if (ps.second.ftype >= 0 && ps.second.ftype < F_NRE)
        {
            if (pname.compare(interaction_function[ps.second.ftype].name) == 0 ||
                pname.compare(interaction_function[ps.second.ftype].longname) == 0)
            {
                *p = ps.first;
                return true;
            }
        }
    }
    return false;
}

Potential defaultPotential(InteractionType itype)
{
    std::map<InteractionType, Potential> special = {
        { InteractionType::POSITION_RESTRAINT, Potential::POSITION_RESTRAINT }
    };
    if (special.find(itype) == special.end())
    {
        GMX_THROW(gmx::InternalError(gmx::formatString("Can not find suitable potential for interaction type %s", interactionTypeToString(itype).c_str())));
    }
    return special[itype];
}

bool potentialEnergyConstant(Potential p, std::string *name, int *sign)
{
    // See the energy functions in act/forces/forces_simd.cpp
    static const std::map<Potential, std::pair<const char *, int>> constants = {
        { Potential::HARMONIC_BONDS,    { "bondenergy", 1 } },
        { Potential::MORSE_BONDS,       { "D0", 1 } },
        { Potential::CUBIC_BONDS,       { "De", -1 } },
        { Potential::QUARTIC_BONDS,     { "cb0", 1 } },
        { Potential::QUARTIC_ANGLES,    { "ct0", 1 } },
        { Potential::FOURIER_DIHEDRALS, { "c0", 1 } }
    };
    const auto c = constants.find(p);
    if (constants.end() == c)
    {
        return false;
    }
    *name = c->second.first;
    *sign = c->second.second;
    return true;
}

int potentialToGromacsType(Potential p)
{
    const auto ppp = potprops.find(p);
    if (potprops.end() != ppp)
    {
        return ppp->second.ftype;
    }
    return -1;
}

const char *potentialToGromacsString(Potential p)
{
    int ftype = potentialToGromacsType(p);
    if (-1 == ftype)
    {
        return nullptr;
    }
    else
    {
        return interaction_function[ftype].name;
    }
}

//! \brief Map from ChargeDistributionType to Potential for Coulomb interactions
static const std::map<ChargeDistributionType, Potential> cp = {
    { ChargeDistributionType::Point, Potential::COULOMB_POINT },
    { ChargeDistributionType::Gaussian, Potential::COULOMB_GAUSSIAN },
    { ChargeDistributionType::Slater, Potential::COULOMB_SLATER }
};

Potential chargeDistributionTypeToPotential(ChargeDistributionType c)
{
    return cp.find(c)->second;
}

ChargeDistributionType potentialToChargeDistributionType(Potential p)
{
    ChargeDistributionType ct = ChargeDistributionType::Point;
    for (const auto &cccp : cp)
    {
        if (cccp.second == p)
        {
            ct = cccp.first;
        }
    }
    return ct;
}

} // namespace alexandria
