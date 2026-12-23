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
 * \author David van der Spoel <david.vanderspoel@icm.uu.se>
 */

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <map>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#include "act/alexandria/molselect.h"
#include "act/alexandria/train_utility.h"
#include "act/basics/act_particle.h"
#include "act/basics/dataset.h"
#include "act/basics/identifier.h"
#include "act/basics/interactiontype.h"
#include "act/basics/msg_handler.h"
#include "act/basics/mutability.h"
#include "act/forcefield/forcefield.h"
#include "act/forcefield/forcefield_parameter.h"
#include "act/forcefield/forcefield_parametername.h"
#include "act/forcefield/potential.h"
#include "act/forces/forcecomputerutils.h"
#include "act/molprop/molprop.h"
#include "act/molprop/molpropobservable.h"
#include "act/statistics/statistics.h"
#include "act/topology/actmol.h"
#include "act/topology/actmol_low.h"
#include "act/utility/jsontree.h"
#include "act/utility/regression.h"
#include "act/utility/units.h"
#include "allbondeds.h"
#include "gromacs/commandline/pargs.h"
#include "gromacs/fileio/xvgr.h"
#include "gromacs/math/functions.h"
#include "gromacs/math/units.h"
#include "gromacs/math/vec.h"
#include "gromacs/math/vectypes.h"
#include "gromacs/utility/basedefinitions.h"
#include "gromacs/utility/exceptions.h"
#include "gromacs/utility/fatalerror.h"
#include "gromacs/utility/real.h"
#include "gromacs/utility/stringutil.h"
#include "gromacs/utility/textwriter.h"

namespace alexandria
{

void roundAverageSigma(real *av, real *sig, int power10)
{
    *av  = std::round(*av*power10)/(1.0*power10);
    *sig = std::round(*sig*1.5*power10)/(1.0*power10);
}

void OneBonded::addPoint(double x)
{
    values_.push_back(x);
    auto N  = lsq_.get_npoints();
    auto ok = lsq_.add_point(N, x, 0, 0);

    if (eStats::OK != ok)
    {
        fprintf(stderr, "Problem adding a point %s\n", gmx_stats_message(ok));
    }
}

void OneBonded::writeHistogram(const char             *fn_prefix,
                               const char             *xaxis,
                               const gmx_output_env_t *oenv,
                               double                  binwidth)
{
    int     nbins      = 0;
    int     normalized = 0;
    std::vector<double> x, y;
    eStats  estats     = lsq_.make_histogram(binwidth, &nbins,
                                             eHisto::Y, normalized, &x, &y);
    if (eStats::OK != estats)
    {
        fprintf(stderr, "Could not make a histogram for %s because of %s\n",
                id_.id().c_str(), gmx_stats_message(estats));
        return;
    }
    auto Nsample = lsq_.get_npoints();

    const std::string title = gmx::formatString("%s N = %d", id_.id().c_str(),
                                                static_cast<int>(Nsample));
    const std::string fn    = gmx::formatString("%s_%s.xvg", fn_prefix, id_.id().c_str());
    FILE        *fp    = xvgropen(fn.c_str(), title.c_str(),
                                  xaxis, "N", oenv);
    for (int j = 0; (j < nbins); j++)
    {
        fprintf(fp, "%g  %g\n", x[j], y[j]);
    }
    xvgrclose(fp);
}

eStats OneBonded::getAverageSigmaN(real   *average,
                                   real   *sigma,
                                   size_t *N,
                                   double  period)
{
    gmx_stats  shifted;
    gmx_stats *lsq = &lsq_;
    if (period > 0 && !values_.empty())
    {
        // The direction of the sum of the unit vectors of the angles
        const double toRadian = 2*M_PI/period;
        double       sumCos   = 0, sumSin = 0;
        for (const double v : values_)
        {
            sumCos += std::cos(toRadian*v);
            sumSin += std::sin(toRadian*v);
        }
        // Without a direction, for instance for values spread evenly over the
        // period, there is no circular average and the values are used as is
        if (std::hypot(sumCos, sumSin) > 1e-8*values_.size())
        {
            const double center = std::atan2(sumSin, sumCos)/toRadian;
            for (const double v : values_)
            {
                shifted.add_point(shifted.get_npoints(),
                                  center + std::remainder(v - center, period), 0, 0);
            }
            lsq = &shifted;
        }
    }
    eStats ok = lsq->get_average(average);
    if (eStats::OK == ok)
    {
        ok = lsq->get_sigma(sigma);
    }
    if (eStats::OK == ok)
    {
        *N = lsq->get_npoints();
        if (period > 0)
        {
            *average -= period*std::floor(*average/period);
        }
    }
    return ok;
}

double huaMaximumC(double bMax, double lengthMax)
{
    // Without a steepness or a bond length there is no pole to avoid, the
    // limit of the potential itself remains
    return std::exp(-std::max(0.0, bMax)*std::max(0.0, lengthMax));
}

BondEnergyFit fitBondEnergies(const std::vector<std::map<size_t, int>> &bonds,
                              const std::vector<double>                &atomization,
                              size_t                                    ntypes,
                              double                                    start,
                              double                                    minimum,
                              double                                    maximum)
{
    BondEnergyFit fit;
    fit.energy.assign(ntypes, start);
    fit.compounds.assign(ntypes, 0);
    const size_t nmol = std::min(bonds.size(), atomization.size());
    for (size_t i = 0; i < nmol; i++)
    {
        for (const auto &b : bonds[i])
        {
            if (b.first < ntypes && b.second > 0)
            {
                fit.compounds[b.first] += 1;
            }
        }
    }
    // The sum of the energies of the bonds of a compound minus its
    // atomization energy
    const auto deviation = [&](size_t i)
    {
        double sum = -atomization[i];
        for (const auto &b : bonds[i])
        {
            if (b.first < ntypes)
            {
                sum += b.second*fit.energy[b.first];
            }
        }
        return sum;
    };
    const auto rmsd = [&]()
    {
        double sum2 = 0;
        for (size_t i = 0; i < nmol; i++)
        {
            sum2 += gmx::square(deviation(i));
        }
        return nmol > 0 ? std::sqrt(sum2/nmol) : 0.0;
    };
    fit.rmsdStart = rmsd();
    // A bond type that is in none of the compounds keeps the starting
    // energy, as does one that was set to a bound keep that.
    std::vector<bool> fixed(ntypes);
    for (size_t t = 0; t < ntypes; t++)
    {
        fixed[t] = (0 == fit.compounds[t]);
    }
    // Each round fixes at least one more bond type, or is the last one
    for (size_t round = 0; round <= ntypes && nmol > 0; round++)
    {
        std::vector<int> column(ntypes, -1);
        int              ncol = 0;
        for (size_t t = 0; t < ntypes; t++)
        {
            if (!fixed[t])
            {
                column[t] = ncol++;
            }
        }
        if (0 == ncol)
        {
            break;
        }
        // The changes of the energies with respect to the starting energy
        // are solved for, since the solution of smallest norm is returned
        // when the compounds do not determine all of them: what is not
        // determined stays close to the starting energy then.
        MatrixWrapper       a(ncol, nmol);
        std::vector<double> rhs(nmol);
        for (size_t i = 0; i < nmol; i++)
        {
            for (int c = 0; c < ncol; c++)
            {
                a.set(c, i, 0.0);
            }
            for (const auto &b : bonds[i])
            {
                if (b.first < ntypes && !fixed[b.first])
                {
                    a.set(column[b.first], i, b.second);
                }
            }
            // The free bond types still have the starting energy here
            rhs[i] = -deviation(i);
        }
        std::vector<double> change(ncol, 0.0);
        const int           undetermined = a.solve(rhs, &change);
        if (0 == round)
        {
            fit.undetermined = undetermined;
        }
        bool outside = false;
        for (size_t t = 0; t < ntypes; t++)
        {
            if (fixed[t])
            {
                continue;
            }
            const double energy = start + change[column[t]];
            if (energy < minimum || energy > maximum)
            {
                fit.energy[t] = std::max(minimum, std::min(maximum, energy));
                fixed[t]      = true;
                outside       = true;
            }
        }
        if (!outside)
        {
            for (size_t t = 0; t < ntypes; t++)
            {
                if (!fixed[t])
                {
                    fit.energy[t] = start + change[column[t]];
                }
            }
            break;
        }
    }
    for (size_t t = 0; t < ntypes; t++)
    {
        if (fit.compounds[t] > 0)
        {
            fit.atMinimum += (fit.energy[t] <= minimum) ? 1 : 0;
            fit.atMaximum += (fit.energy[t] >= maximum) ? 1 : 0;
        }
    }
    fit.rmsdFit = rmsd();
    return fit;
}

void AllBondeds::addCompoundEnergy(ACTMol *mmi)
{
    if (0 != mmi->totalCharge())
    {
        chargedCompounds_ += 1;
        return;
    }
    // The structure closest to the minimum has the lowest energy
    bool   haveEnergy = false;
    double lowest     = 0;
    for (const auto &exper : mmi->experimentConst())
    {
        if (!exper.hasProperty(MolPropObservable::DELTAE0))
        {
            continue;
        }
        for (const auto &ep : exper.propertyConst(MolPropObservable::DELTAE0))
        {
            const double energy = ep->getValue();
            if (!haveEnergy || energy < lowest)
            {
                lowest     = energy;
                haveEnergy = true;
            }
        }
    }
    CompoundEnergy ce;
    ce.atomization   = -lowest;
    const auto bType = InteractionType::BONDS;
    const auto obs   = bondeds_.find(bType);
    if (haveEnergy && bondeds_.end() != obs && mmi->topology()->hasEntry(bType))
    {
        for (const auto &bond : mmi->topology()->entry(bType))
        {
            const auto &bondId = bond->id();
            const auto  ob     = std::find_if(obs->second.begin(), obs->second.end(),
                                              [&bondId](const OneBonded &b){ return bondId == b.id(); });
            if (obs->second.end() == ob)
            {
                // A bond without a length cannot get an energy either
                haveEnergy = false;
                break;
            }
            ce.bonds[ob - obs->second.begin()] += 1;
        }
    }
    if (!haveEnergy || ce.bonds.empty())
    {
        noEnergyCompounds_ += 1;
        return;
    }
    compoundEnergies_.push_back(std::move(ce));
}

void AllBondeds::addOptions(std::vector<t_pargs> *pargs)
{
    t_pargs mypargs[] =
        {
            { "-De",    FALSE, etREAL, {&De_},
              "Dissociation energy (kJ/mol) that the bonds start with: De of Morse, Hua and cubic bonds. With [TT]-De_fit[tt] this is the energy of the bonds that the fit does not determine." },
            { "-De_fit", FALSE, etBOOL, {&DeFit_},
              "Take the energies that the bonds start with from the atomization energies (DeltaE0) of the compounds, if these are in the molprop file: the energy of a compound at its minimum is close to minus the sum of the energies of its bonds, so those follow from a linear least squares fit of the lowest atomization energy of each compound to the number of bonds of each type in it. This sets De of Morse, Hua and cubic bonds and, with a negative sign, the energy at the minimum of harmonic and quartic bonds (bondenergy, cb0), within the bounds of [TT]-De_min[tt] and [TT]-De_max[tt]. Only neutral compounds of the training set are used: the energy of an ion relative to neutral atoms holds an ionization energy or electron affinity, which is no energy of a bond. A bond type that is in none of these compounds keeps the energy of [TT]-De[tt], and what the compounds do not determine, such as the two energies of bond types that only occur together, stays as close to that as the fit allows. The log file has the energies and how well their sums match the atomization energies. Note that [TT]train_ff[tt] only starts from these energies with [TT]-norandom_init[tt]." },
            { "-De_min", FALSE, etREAL, {&DeMin_},
              "Smallest energy of a bond (kJ/mol) that training may reach. Together with [TT]-De_max[tt] it gives the bounds of De of Morse, Hua and cubic bonds and, with a negative sign, those of the energy at the minimum of harmonic and quartic bonds (bondenergy, cb0). The bounds are the same for all bonds and wide, from a weak single bond to a triple bond, since the energies of the bonds differ much more than [TT]-factor[tt] allows for: with absolute energies in the training, [TT]train_ff -fc_epot[tt], these parameters have to add up to the atomization energy of each compound." },
            { "-De_max", FALSE, etREAL, {&DeMax_},
              "Largest energy of a bond (kJ/mol) that training may reach, see [TT]-De_min[tt]. D0 of Morse bonds, which is zero to start with, can go down to minus this energy." },
            { "-beta",    FALSE, etREAL, {&beta_},
              "Steepness of the Morse or Hua potential (1/nm). For QUARTIC_BONDS the coefficients of the cubic and the quartic term are those of the expansion of a Morse potential with this steepness around its minimum." },
            { "-beta_max", FALSE, etREAL, {&betaMax_},
              "Largest steepness b of a Hua bond (1/nm) that training may reach, if that is less than what [TT]-factor[tt] gives; it is at least [TT]-beta[tt]. The steepness of covalent bonds, the square root of the force constant over twice the dissociation energy, is between 15 and 30 per nm. The limit matters for the parameter c of these bonds: the potential has a pole at the distance bondlength + ln(c)/b for a positive c, and the largest c that training may reach is therefore set for each bond to exp(-b bondlength) of the largest b and the largest bond length, such that no values within the bounds have the pole at a distance above zero. The longer the bond and the larger this option, the less room there is for a positive c." },
            { "-kt",    FALSE, etREAL, {&kt_},
              "Angle force constant (kJ/mol/rad^2). QUARTIC_ANGLES start as the harmonic angle with this force constant, with half of it as the coefficient of the quadratic term." },
            { "-klin",  FALSE, etREAL, {&klin_},
              "Linear angle force constant (kJ/mol/nm^2)" },
            { "-kp",    FALSE, etREAL, {&kp_},
              "Dihedral angle force constant (kJ/mol/rad^2)" },
            { "-kimp",    FALSE, etREAL, {&kimp_},
              "Improper dihedral angle force constant (kJ/mol/rad^2)" },
            { "-kub",   FALSE, etREAL, {&kub_},
              "Urey_Bradley force constant" },
            { "-krt",   FALSE, etREAL, {&krt_},
              "Force constant of the bond-angle cross term of CROSS_BOND_ANGLES (kJ/mol/nm^2), which can have either sign" },
            { "-krr",   FALSE, etREAL, {&krr_},
              "Force constant of the bond-bond cross term of CROSS_BOND_ANGLES (kJ/mol/nm^2), which can have either sign. The harmonic term of this potential on the distance between the outer atoms takes the force constant of [TT]-kub[tt]." },
            { "-bond_tol",   FALSE, etREAL, {&bond_tol_},
              "Tolerance for warning about large sigma in bond-lengths (pm)" },
            { "-angle_tol",   FALSE, etREAL, {&angle_tol_},
              "Tolerance for harmonic and linear angles" },
            { "-analyse", FALSE, etBOOL, {&analyse_},
              "Test whether the bond lengths and the angles of each bond and angle type are normally distributed (Anderson-Darling test) and warn in the log file if not. Values that are not normally distributed can mean that one type covers different kinds of bonds or angles, or that there are structures that are off. The log file ends with the number of distributions that are not normal, and with [TT]-json[tt] the result for each type is in the json file under the key analysis. Types with fewer than 8 values and linear angles are not tested." },
            { "-alpha", FALSE, etREAL, {&alpha_},
              "Significance level for [TT]-analyse[tt]: a distribution is called not normal if the p-value of the test is below this. With thousands of values the test finds small deviations as well; the skewness and the kurtosis in the warning tell how large the deviation is." },
            { "-factor", FALSE, etREAL, {&factor_},
              "Scale factor to set minimum and maximum values of parameters. Min will be set to value*factor and max to value/factor, assuming factor < 1. The energies of the bonds have their own bounds, see [TT]-De_min[tt]." },
            { "-bfactor", FALSE, etREAL, {&bfactor_},
              "Scale factor to set minimum and maximum values of bond lengths. See also previous option." },
            { "-afactor", FALSE, etREAL, {&afactor_},
              "Scale factor to set minimum and maximum values of bond angles. See also previous option." },
            { "-bspacing", FALSE, etREAL, {&bspacing_},
              "Spacing for bond histograms in pm" },
            { "-aspacing", FALSE, etREAL, {&aspacing_},
              "Spacing for angle histograms in degrees" },
            { "-laspacing", FALSE, etREAL, {&laspacing_},
              "Spacing for linear angle histograms (no unit)" },
            { "-dspacing", FALSE, etREAL, {&dspacing_},
              "Spacing for dihedral angle histograms in degrees" },
        };
    doAddOptions(pargs, sizeof(mypargs)/sizeof(mypargs[0]), mypargs);
}

std::string AllBondeds::analyseDistribution(InteractionType  iType,
                                            const OneBonded &ob,
                                            double           average,
                                            double           sigma,
                                            double           tolerance,
                                            bool             test)
{
    if (!analyse_)
    {
        return "";
    }
    Distribution dist;
    dist.id        = ob.id().id();
    dist.average   = average;
    dist.sigma     = sigma;
    dist.wide      = sigma > tolerance;
    dist.normality = testNormality(ob.values());
    if (!test)
    {
        dist.normality.tested = false;
    }
    std::string warning;
    if (!dist.normality.normal(alpha_))
    {
        const auto &normality = dist.normality;
        warning = gmx::formatString(" WARNING not normal (p %s skewness %.2f kurtosis %.2f)",
                                    normality.pvalue > 0 ? gmx::formatString("%.2g", normality.pvalue).c_str() : "< 1e-30",
                                    normality.skewness, normality.kurtosis);
    }
    distributions_[iType].push_back(std::move(dist));
    return warning;
}

size_t AllBondeds::notNormal() const
{
    size_t n = 0;
    for (const auto &dd : distributions_)
    {
        for (const auto &dist : dd.second)
        {
            if (!dist.normality.normal(alpha_))
            {
                n += 1;
            }
        }
    }
    return n;
}

JsonTree AllBondeds::analysisToJson() const
{
    const std::map<InteractionType, std::pair<std::string, double>> scales = {
        { InteractionType::BONDS,         { "pm", bond_tol_ } },
        { InteractionType::ANGLES,        { "degree", angle_tol_ } },
        { InteractionType::LINEAR_ANGLES, { "degree", angle_tol_ } }
    };
    // Numbers with the digits that mean something
    const auto digits = [](double value) { return gmx::formatString("%.4g", value); };
    JsonTree ja = JsonTree::object("analysis");
    ja.addObject("test", std::string("Anderson-Darling"));
    ja.addNumber("alpha", digits(alpha_));
    ja.addObject("minimum", static_cast<int>(normalityMinimum));
    for (const auto &dd : distributions_)
    {
        const auto scale = scales.find(dd.first);
        if (scales.end() == scale)
        {
            continue;
        }
        int      wide = 0, tested = 0, notNormal = 0;
        JsonTree jentries = JsonTree::array("entries");
        for (const auto &dist : dd.second)
        {
            const auto &normality = dist.normality;
            JsonTree    je("");
            je.addObject("identifier", dist.id);
            je.addObject("count", static_cast<int>(normality.n));
            je.addNumber("average", digits(dist.average));
            je.addNumber("sigma", digits(dist.sigma));
            je.addBool("wide", dist.wide);
            je.addBool("tested", normality.tested);
            if (normality.tested)
            {
                je.addBool("normal", normality.normal(alpha_));
                je.addNumber("statistic", digits(normality.statistic));
                je.addNumber("pvalue", digits(normality.pvalue));
                je.addNumber("skewness", digits(normality.skewness));
                je.addNumber("kurtosis", digits(normality.kurtosis));
                tested += 1;
            }
            wide      += dist.wide ? 1 : 0;
            notNormal += normality.normal(alpha_) ? 0 : 1;
            jentries.addObject(je);
        }
        JsonTree jtype = JsonTree::object(interactionTypeToString(dd.first));
        jtype.addObject("unit", scale->second.first);
        jtype.addNumber("tolerance", digits(scale->second.second));
        jtype.addObject("distributions", static_cast<int>(dd.second.size()));
        jtype.addObject("wide", wide);
        jtype.addObject("tested", tested);
        jtype.addObject("not_normal", notNormal);
        jtype.addObject(jentries);
        ja.addObject(jtype);
    }
    return ja;
}

void AllBondeds::addBondeds(MsgHandler             *msghandler,
                            InteractionType         iType,
                            const ACTMol           &mmi,
                            const Identifier       &bondId,
                            const std::vector<int> &atomid)
{
    // Virtual sites have no geometric observable that can be measured from
    // QM coordinates, their positions are determined by the vsite parameters,
    // consistent with what addBonded() does for these types.
    if (isVsite(iType))
    {
        return;
    }
    // Loop over experiments
    for (const auto &exper : mmi.experimentConst())
    {
        // If there are shells or virtual sites, the coordinates will not match.
        // But there is a simple routine to fix it. Only the atoms are needed,
        // the virtual sites cannot be constructed since the topology is built
        // without parameters, see missingParameters::Generate.
        const auto coords = mmi.experCoords(exper.getCoordinates(), false);
        addBonded(msghandler, iType, mmi, bondId, atomid, coords,
                  static_cast<int>(&exper - mmi.experimentConst().data()));
    }
}

void AllBondeds::addBonded(MsgHandler                   *msghandler,
                           InteractionType               iType,
                           const ACTMol                 &mmi,
                           const Identifier             &bondId,
                           const std::vector<int>       &atomid,
                           const std::vector<gmx::RVec> &x,
                           int                           experiment)
{
    // We need to check for linear angles here before we
    // add this to the tables.
    double refValue = 0;
    switch(iType)
    {
    case InteractionType::ANGLES:
    case InteractionType::LINEAR_ANGLES:
        {
            rvec rij, rkj;
            rvec_sub(x[atomid[0]], x[atomid[1]], rij);
            rvec_sub(x[atomid[2]], x[atomid[1]], rkj);
            refValue = RAD2DEG*gmx_angle(rij, rkj);
            if ( (refValue > 175) || (refValue < 5) )
            {
                iType = InteractionType::LINEAR_ANGLES;
            }
        }
        break;
    case InteractionType::BONDS:
        {
            rvec rij;
            rvec_sub(x[atomid[0]], x[atomid[1]], rij);
            refValue = norm(rij)*1000;
        }
        break;
    case InteractionType::PROPER_DIHEDRALS:
        {
            rvec  r_ij, r_kj, r_kl, mm, nn;
            refValue = RAD2DEG*dih_angle(x[atomid[0]],
                                         x[atomid[1]],
                                         x[atomid[2]],
                                         x[atomid[3]],
                                         r_ij, r_kj, r_kl, mm, nn);
            if (refValue < 0)
            {
                refValue += 360;
            }
        }
        break;
    case InteractionType::IMPROPER_DIHEDRALS:
        {
            rvec  r_ij, r_kj, r_kl, mm, nn;
            refValue = RAD2DEG*dih_angle(x[atomid[0]],
                                         x[atomid[1]],
                                         x[atomid[2]],
                                         x[atomid[3]],
                                         r_ij, r_kj, r_kl, mm, nn);
            // All angles should be within -90 to +90
            if (refValue > 90)
            {
                refValue -= 180;
            }
            if (refValue < -90)
            {
                refValue += 180;
            }
        }
        break;
    case InteractionType::ELECTROSTATICS:
    case InteractionType::VDW:
    case InteractionType::VDWCORRECTION:
    case InteractionType::INDUCTIONCORRECTION:
    case InteractionType::CHARGETRANSFER:
    case InteractionType::VSITE1:
    case InteractionType::VSITE2:
    case InteractionType::VSITE2FD:
    case InteractionType::VSITE3:
    case InteractionType::VSITE3S:
    case InteractionType::VSITE3FD:
    case InteractionType::VSITE3FAD:
    case InteractionType::VSITE3OUT:
    case InteractionType::VSITE3OUTS:
        // Nothing to be done for non-bonded interactions.
        return;
    default: // gmx_fatal called
        {
            gmx_fatal(FARGS, "Help interactiontypes==%s!", interactionTypeToString(iType).c_str());
        }
    }
    // Look up the interaction type
    if (bondeds_.find(iType) == bondeds_.end())
    {
        std::vector<OneBonded> ob;
        bondeds_.insert(std::pair<InteractionType, std::vector<OneBonded> >(iType, std::move(ob)));
    }
    // Look up the bondId in the data structure
    auto ob = std::find_if(bondeds_[iType].begin(), bondeds_[iType].end(),
                           [bondId](const OneBonded &b){ return bondId == b.id(); });
    if (bondeds_[iType].end() == ob)
    {
        bondeds_[iType].emplace_back(bondId);
        ob = bondeds_[iType].end()-1;
    }
    ob->addPoint(refValue);
    if (keepSamples_ && !molecules_.empty())
    {
        ob->addSample({ refValue, static_cast<int>(molecules_.size()) - 1, experiment, atomid });
    }

    msghandler->msg(ACTStatus::Verbose,
                    gmx::formatString("%s %s-%s %g\n",
                                      mmi.getMolname().c_str(), interactionTypeToString(iType).c_str(),
                                      bondId.id().c_str(), refValue));
}

void AllBondeds::writeHistogram(const gmx_output_env_t *oenv)
{
    std::map<InteractionType, const char *> xaxis = {
        { InteractionType::BONDS,              "Distance (pm)" },
        { InteractionType::ANGLES,             "Angle (deg.)" },
        { InteractionType::LINEAR_ANGLES,      "Linear Angle (deg.)" },
        { InteractionType::PROPER_DIHEDRALS,   "Dihedral angle (deg.)" },
        { InteractionType::IMPROPER_DIHEDRALS, "Improper angle (deg.)" }
    };
    std::map<InteractionType, real> spacing = {
        { InteractionType::BONDS,              bspacing_ },
        { InteractionType::ANGLES,             aspacing_ },
        { InteractionType::LINEAR_ANGLES,      laspacing_ },
        { InteractionType::PROPER_DIHEDRALS,   dspacing_ },
        { InteractionType::IMPROPER_DIHEDRALS, dspacing_ }
    };
    for (auto &mm : bondeds_)
    {
        for (auto &nn : mm.second)
        {
            nn.writeHistogram(interactionTypeToString(mm.first).c_str(),
                              xaxis[mm.first],
                              oenv, spacing[mm.first]);
        }
    }
}

/*! \brief Look up the lengths of the two bonds of an angle
 * \param[in]  pd     Force field
 * \param[in]  bondId Identifier corresponding to angle, i.e. three atoms
 * \param[out] r12    Length of the bond between the first two atoms (nm)
 * \param[out] r23    Length of the bond between the last two atoms (nm)
 * \return whether both bonds are in the force field
 */
static bool angleBondLengths(const ForceField *pd,
                             const Identifier &bondId,
                             double           *r12,
                             double           *r23)
{
    auto atoms      = bondId.atoms();
    auto bondOrders = bondId.bondOrders();
    const Identifier aij ({atoms[0], atoms[1] }, { bondOrders[0] }, CanSwap::Yes);
    const Identifier akj ({atoms[2], atoms[1] }, { bondOrders[1] }, CanSwap::Yes);

    const std::string type("bondlength");
    auto &fs  = pd->findForcesConst(InteractionType::BONDS);
    if (fs.parameterExists(aij) && fs.parameterExists(akj))
    {
        const auto &bij = fs.findParameterTypeConst(aij, type);
        const auto &bkj = fs.findParameterTypeConst(akj, type);

        *r12 = convertToGromacs(bij.value(), bij.unit());
        *r23 = convertToGromacs(bkj.value(), bkj.unit());
        return true;
    }
    fprintf(stderr, "Cannot find one of %s or %s\n", aij.id().c_str(), akj.id().c_str());
    return false;
}

//! \return The Distance between the 1-3 atoms in an angle
static real calc_r13(const ForceField    *pd,
                     const Identifier &bondId,
                     const real        angle)
{
    double r12 = 0, r23 = 0;
    if (angleBondLengths(pd, bondId, &r12, &r23))
    {
        return std::sqrt((r12*r12) + (r23*r23) - (2*r12*r23*std::cos(DEG2RAD*angle)));
    }
    return 0.0;
}


/*! \brief Compute geometry parameters for linear angles
 * \param[in]  pd       Force field
 * \param[in]  bondId   Identifier corresponding to angle, i.e. three atoms
 * \param[out] alin     The constant determining the center of the bond
 * \param[out] sigmalin The uncertainty in alin.
 */
static void calc_linear_angle_a(const ForceField    *pd,
                                const Identifier &bondId,
                                double           *alin,
                                double           *sigmalin)
{
    auto atoms      = bondId.atoms();
    auto bondOrders = bondId.bondOrders();
    const auto bij = Identifier({atoms[0], atoms[1]}, {bondOrders[0]}, CanSwap::Yes);
    const auto bjk = Identifier({atoms[1], atoms[2]}, {bondOrders[1]}, CanSwap::Yes);
    auto &fs = pd->findForcesConst(InteractionType::BONDS);
    if (!fs.parameterExists(bij) || !fs.parameterExists(bjk))
    {
        GMX_THROW(gmx::InternalError(gmx::formatString("Cannot find bond %s or %s in force field", bij.id().c_str(), bjk.id().c_str()).c_str()));
    }
    const std::string blen("bondlength");
    const auto &pij = fs.findParameterTypeConst(bij, blen);
    const auto &pjk = fs.findParameterTypeConst(bjk, blen);
    *alin = pjk.value()/(pij.value()+pjk.value());
    *sigmalin = std::sqrt(gmx::square(pij.uncertainty())+
                          gmx::square(pjk.uncertainty()));
}

void AllBondeds::updateForceField(gmx::TextWriter *tw,
                                  ForceField      *pd)
{
    // Only the interactions found in the compounds are kept, for the
    // interaction types that the force field has.
    for (auto itype : { InteractionType::BONDS, InteractionType::ANGLES,
                        InteractionType::LINEAR_ANGLES, InteractionType::PROPER_DIHEDRALS,
                        InteractionType::IMPROPER_DIHEDRALS })
    {
        if (pd->interactionPresent(itype))
        {
            pd->findForces(itype)->eraseParameter();
        }
    }
    auto bType = InteractionType::BONDS;
    // The bonds come first, since the other interactions need their lengths
    if (pd->interactionPresent(bType))
    {
        auto fs    = pd->findForces(bType);
        auto fType = fs->potential();
        // The energies of bonds range from weak single bonds to triple
        // bonds, much wider than a factor around one starting value,
        // and they have to add up to the atomization energy when
        // absolute energies are trained. The bounds include the
        // starting value, whatever the user gave.
        const double DeMin = std::min<double>({ DeMin_, DeMax_, De_ });
        const double DeMax = std::max<double>({ DeMin_, DeMax_, De_ });
        // The energy at the minimum of harmonic and quartic bonds is
        // negative and starts at half the well depth of the other bonds
        const bool   atMinimum   = (Potential::HARMONIC_BONDS == fType ||
                                    Potential::QUARTIC_BONDS == fType);
        const double startEnergy = atMinimum ? 200 : De_;
        // The energy of each bond, the same for all unless there are
        // atomization energies to fit them to
        std::vector<double> bondEnergy(bondeds_[bType].size(), startEnergy);
        if (DeFit_ && !compoundEnergies_.empty())
        {
            std::vector<std::map<size_t, int>> bonds;
            std::vector<double>                atomization;
            for (const auto &ce : compoundEnergies_)
            {
                bonds.push_back(ce.bonds);
                atomization.push_back(ce.atomization);
            }
            const auto fit = fitBondEnergies(bonds, atomization, bondEnergy.size(), startEnergy,
                                             std::min(DeMin, startEnergy), std::max(DeMax, startEnergy));
            bondEnergy     = fit.energy;
            int notFitted  = 0;
            for (const auto n : fit.compounds)
            {
                notFitted += (0 == n) ? 1 : 0;
            }
            tw->writeStringFormatted("Energies of the bonds from a least squares fit to the lowest atomization energy (DeltaE0) of %zu neutral compounds of the training set, %zu with a net charge and %zu without such an energy were left out.\n",
                                     compoundEnergies_.size(), chargedCompounds_, noEnergyCompounds_);
            tw->writeStringFormatted("Root mean square deviation of the sum of the bond energies of a compound from its atomization energy: %.1f kJ/mol with %g kJ/mol for all bonds, %.1f kJ/mol after the fit.\n",
                                     fit.rmsdStart, startEnergy, fit.rmsdFit);
            tw->writeStringFormatted("%d of the %zu bond types are in none of these compounds and keep %g kJ/mol. The compounds do not determine %d combination(s) of the other bond types, which stay as close to that energy as the fit allows. %d bond type(s) at the minimum and %d at the maximum energy.\n",
                                     notFitted, bondEnergy.size(), startEnergy, fit.undetermined,
                                     fit.atMinimum, fit.atMaximum);
            for (size_t b = 0; b < bondEnergy.size(); b++)
            {
                tw->writeStringFormatted("bondenergy-%s %.1f kJ/mol from %d compound(s)\n",
                                         bondeds_[bType][b].id().id().c_str(), bondEnergy[b], fit.compounds[b]);
            }
            printf("Fitted the energies of %zu bond types to the atomization energies of %zu compounds, deviation %.1f kJ/mol (%.1f with %g kJ/mol for all).\n",
                   bondEnergy.size() - notFitted, compoundEnergies_.size(), fit.rmsdFit, fit.rmsdStart, startEnergy);
            // Energies that are relative to something else than the atoms
            // push the bonds to their bounds
            const size_t fitted = bondEnergy.size() - notFitted;
            if (2*static_cast<size_t>(fit.atMinimum + fit.atMaximum) > fitted)
            {
                const std::string warning = gmx::formatString("WARNING: %d of the %zu fitted bond types are at a bound of their energy. The energies (DeltaE0) of the compounds may not be atomization energies, consider -noDe_fit.",
                                                              fit.atMinimum + fit.atMaximum, fitted);
                tw->writeStringFormatted("%s\n", warning.c_str());
                printf("%s\n", warning.c_str());
            }
        }
        else if (DeFit_)
        {
            tw->writeStringFormatted("No neutral compound of the training set with an atomization energy (DeltaE0), the bonds start with %g kJ/mol.\n",
                                     startEnergy);
        }
        for(auto &i : bondeds_[bType])
        {
            size_t N = 0;
            real   av = 0, sig = 0;
            i.getAverageSigmaN(&av, &sig, &N);
            const auto bondId = i.id();
            // Note that the order of parameters is important!
            // Rounding the numbers to 1/10 pm and 1/10 degree
            roundAverageSigma(&av, &sig, 10);
            auto pname = potentialToParameterName(fType);
            // The depth of the well of this bond
            const double De = bondEnergy[&i - bondeds_[bType].data()];
            switch (fType)
            {
            case Potential::MORSE_BONDS:
                {
                    fs->addParameter(bondId, pname[morseLENGTH],
                                     ForceFieldParameter("pm", av, sig, N, av*bfactor_, av/bfactor_,
                                                         Mutability::Bounded, false, true));
                    fs->addParameter(bondId, pname[morseDE],
                                     ForceFieldParameter("kJ/mol", De, 0, 1, DeMin, DeMax,
                                                         Mutability::Bounded, false, true));
                    fs->addParameter(bondId, pname[morseBETA],
                                     ForceFieldParameter("1/nm", beta_, 0, 1, beta_*factor_, beta_/factor_,
                                                         Mutability::Bounded, false, true));
                    real D0_ = 0;
                    fs->addParameter(bondId, pname[morseD0],
                                     ForceFieldParameter("kJ/mol", D0_, 0, 1, -DeMax, 0,
                                                         Mutability::Bounded, false, false));
                }
                break;
            case Potential::HUA_BONDS:
                {
                    fs->addParameter(bondId, pname[huaLENGTH],
                                     ForceFieldParameter("pm", av, sig, N, av*bfactor_, av/bfactor_,
                                                         Mutability::Bounded, false, true));
                    fs->addParameter(bondId, pname[huaDE],
                                     ForceFieldParameter("kJ/mol", De, 0, 1, DeMin, DeMax,
                                                         Mutability::Bounded, false, true));
                    // The steepness is limited, and with it and the longest
                    // bond the parameter c, such that the pole of the
                    // potential is not at a distance above zero for any
                    // values within the bounds, see huaMaximumC.
                    const double bMin      = std::min<double>(beta_*factor_, beta_/factor_);
                    const double bMax      = std::max<double>(beta_, std::min<double>(betaMax_, std::max<double>(beta_*factor_, beta_/factor_)));
                    const double lengthMax = std::max<double>(av*bfactor_, av/bfactor_);
                    const double cMax      = huaMaximumC(convertToGromacs(bMax, "1/nm"),
                                                         convertToGromacs(lengthMax, "pm"));
                    fs->addParameter(bondId, pname[huaB],
                                     ForceFieldParameter("1/nm", beta_, 0, 1, bMin, bMax,
                                                         Mutability::Bounded, false, true));
                    fs->addParameter(bondId, pname[huaC],
                                     ForceFieldParameter("", 0, 0, 1, -1, cMax,
                                                         Mutability::Bounded, false, false));
                }
                break;
            case Potential::HARMONIC_BONDS:
                {
                    fs->addParameter(bondId, pname[bondLENGTH],
                                     ForceFieldParameter("pm", av, sig, N, av*bfactor_, av/bfactor_, Mutability::Bounded, false, true));
                    fs->addParameter(bondId, pname[bondKB],
                                     ForceFieldParameter("kJ/mol/nm2", kb_, 0, 1, kb_*factor_, kb_/factor_, Mutability::Bounded, false, true));
                    // The bond energy is negative, as the Morse D0 above
                    const double D0 = -De;
                    fs->addParameter(bondId, pname[bondENERGY],
                                     ForceFieldParameter("kJ/mol", D0, 0, 1, std::min(D0, -DeMax), std::max(D0, -DeMin),
                                                         Mutability::Bounded, false, false));
                }
                break;
            case Potential::CUBIC_BONDS:
                {
                    // Compute the numbers such that they make sense
                    fs->addParameter(bondId, pname[cubicLENGTH],
                                     ForceFieldParameter("pm", av, 0, N, av*bfactor_, av/bfactor_, Mutability::Bounded, true, true));
                    double rmax = 3*av;
                    fs->addParameter(bondId, pname[cubicRMAX],
                                     ForceFieldParameter("pm", rmax, 0, 1, rmax*bfactor_, rmax/bfactor_, Mutability::Bounded, true, true));
                    fs->addParameter(bondId, pname[cubicKB],
                                     ForceFieldParameter("kJ/mol nm2", kb_, 0, 1, kb_*factor_, kb_/factor_, Mutability::Bounded, true, true));
                    fs->addParameter(bondId, pname[cubicDE],
                                     ForceFieldParameter("kJ/mol", De, 0, 1, DeMin, DeMax, Mutability::Bounded, true, true));
                }
                break;
            case Potential::QUARTIC_BONDS:
                {
                    fs->addParameter(bondId, pname[qbLENGTH],
                                     ForceFieldParameter("pm", av, sig, N, av*bfactor_, av/bfactor_,
                                                         Mutability::Bounded, false, true));
                    // The bond energy is negative, as for the harmonic bond
                    const double D0 = -De;
                    fs->addParameter(bondId, pname[qbC0],
                                     ForceFieldParameter("kJ/mol", D0, 0, 1, std::min(D0, -DeMax), std::max(D0, -DeMin),
                                                         Mutability::Bounded, false, false));
                    // A linear term would move the minimum away from the bond length
                    fs->addParameter(bondId, pname[qbC1],
                                     ForceFieldParameter("kJ/mol/nm", 0, 0, 1, 0, 0, Mutability::Fixed, false, false));
                    // The harmonic bond, and the next two terms of the
                    // expansion of a Morse potential with the same force
                    // constant and steepness beta: kb/2 times -beta and
                    // 7 beta^2/12. The cubic coefficient is negative.
                    const std::vector<std::tuple<int, const char *, double>> coefficients = {
                        { qbC2, "kJ/mol/nm2", 0.5*kb_ },
                        { qbC3, "kJ/mol/nm3", -0.5*kb_*beta_ },
                        { qbC4, "kJ/mol/nm4", 0.5*kb_*beta_*beta_*7.0/12.0 }
                    };
                    for (const auto &[index, unit, value] : coefficients)
                    {
                        fs->addParameter(bondId, pname[index],
                                         ForceFieldParameter(unit, value, 0, 1,
                                                             std::min(value*factor_, value/factor_),
                                                             std::max(value*factor_, value/factor_),
                                                             Mutability::Bounded, false, value >= 0));
                    }
                }
                break;
            default: // gmx_fatal called
                gmx_fatal(FARGS, "Don't know what to do for ftype %s", potentialToString(fType).c_str());
            }

            tw->writeStringFormatted("bond-%s len %g sigma %g (pm) N = %d%s%s\n",
                    i.id().id().c_str(), av, sig, static_cast<int>(N), (sig > bond_tol_) ? " WARNING" : "",
                    analyseDistribution(bType, i, av, sig, bond_tol_, true).c_str());
        }
    }

    for(auto &bb : bondeds_)
    {
        auto iType = bb.first;
        if (!pd->interactionPresent(iType))
        {
            tw->writeStringFormatted("Ignoring %zu %s, since they are not in the force field\n",
                                     bb.second.size(), interactionTypeToString(iType).c_str());
            continue;
        }
        auto fs    = pd->findForces(iType);
        auto fType = fs->potential();
        auto pname = potentialToParameterName(fType);
        for (auto &i : bb.second)
        {
            size_t N = 0;
            real   av = 0, sig = 0;
            // Dihedral angles are periodic, the average of 1 and 359 degrees is 0
            i.getAverageSigmaN(&av, &sig, &N, InteractionType::PROPER_DIHEDRALS == iType ? 360 : 0);
            const auto bondId = i.id();
            switch (iType)
            {
            case InteractionType::BONDS:
                // Done earlier!
                break;
            case InteractionType::ANGLES:
                {
                    roundAverageSigma(&av, &sig, 10);
                    if (fType == Potential::CROSS_BOND_ANGLES)
                    {
                        // This potential has no angle: the equilibrium
                        // lengths of the two bonds and the distance
                        // between the outer atoms at the average angle.
                        const std::string unit("pm");
                        double r12 = 0, r23 = 0;
                        angleBondLengths(pd, bondId, &r12, &r23);
                        const std::vector<std::pair<int, double>> lengths = {
                            { cbaR1E, convertFromGromacs(r12, unit) },
                            { cbaR2E, convertFromGromacs(r23, unit) },
                            { cbaR3E, convertFromGromacs(calc_r13(pd, bondId, av), unit) }
                        };
                        for (const auto &len : lengths)
                        {
                            fs->addParameter(bondId, pname[len.first],
                                             ForceFieldParameter(unit, len.second, 0, N, len.second*bfactor_,
                                                                 len.second/bfactor_, Mutability::Bounded, false, true));
                        }
                        // The force constants of the cross terms can be negative
                        const std::vector<std::pair<int, real>> crossTerms = {
                            { cbaKRT, krt_ }, { cbaKRR, krr_ }
                        };
                        for (const auto &ct : crossTerms)
                        {
                            fs->addParameter(bondId, pname[ct.first],
                                             ForceFieldParameter("kJ/mol/nm2", ct.second, 0, 1,
                                                                 std::min(ct.second*factor_, ct.second/factor_),
                                                                 std::max(ct.second*factor_, ct.second/factor_),
                                                                 Mutability::Bounded, false, false));
                        }
                        fs->addParameter(bondId, pname[cbaKUB],
                                         ForceFieldParameter("kJ/mol/nm2", kub_, 0, 1, kub_*factor_, kub_/factor_,
                                                             Mutability::Bounded, false, true));
                    }
                    else if (fType == Potential::QUARTIC_ANGLES)
                    {
                        fs->addParameter(bondId, pname[qaANGLE],
                                         ForceFieldParameter("degree", av, sig, N, av*afactor_,
                                                             std::min<double>(180.0, av/afactor_), Mutability::Bounded, false, true));
                        // No constant, and no linear term, which would
                        // move the minimum away from the angle
                        fs->addParameter(bondId, pname[qaC0],
                                         ForceFieldParameter("kJ/mol", 0, 0, 1, 0, 0, Mutability::Fixed, false, false));
                        fs->addParameter(bondId, pname[qaC1],
                                         ForceFieldParameter("kJ/mol/rad", 0, 0, 1, 0, 0, Mutability::Fixed, false, false));
                        // The harmonic angle to start with. The cubic
                        // coefficient can have either sign.
                        const real c2 = 0.5*kt_;
                        fs->addParameter(bondId, pname[qaC2],
                                         ForceFieldParameter("kJ/mol/rad2", c2, 0, 1, c2*factor_, c2/factor_,
                                                             Mutability::Bounded, false, true));
                        fs->addParameter(bondId, pname[qaC3],
                                         ForceFieldParameter("kJ/mol/rad3", 0, 0, 1, -kt_, kt_,
                                                             Mutability::Bounded, false, false));
                        fs->addParameter(bondId, pname[qaC4],
                                         ForceFieldParameter("kJ/mol/rad4", 0, 0, 1, 0, kt_,
                                                             Mutability::Bounded, false, true));
                    }
                    else
                    {
                        fs->addParameter(bondId, pname[angleANGLE],
                                         ForceFieldParameter("degree", av, sig, N, av*afactor_,
                                                             std::min<double>(180.0, av/afactor_), Mutability::Bounded, false, true));
                        fs->addParameter(bondId, pname[angleKT],
                                         ForceFieldParameter("kJ/mol/rad2", kt_, 0, 1, kt_*factor_, kt_/factor_, Mutability::Bounded, false, true));
                    }
                    tw->writeStringFormatted("angle-%s angle %g sigma %g (deg) N = %d%s%s\n",
                            bondId.id().c_str(), av, sig, static_cast<int>(N), (sig > angle_tol_) ? " WARNING" : "",
                            analyseDistribution(iType, i, av, sig, angle_tol_, true).c_str());
                    if (fType == Potential::UREY_BRADLEY_ANGLES)
                    {
                        const std::string unit("pm");
                        double r13 = convertFromGromacs(calc_r13(pd, bondId, av), unit);
                        fs->addParameter(bondId, pname[ubR13],
                                         ForceFieldParameter(unit, r13, 0, N, r13*bfactor_, r13/bfactor_,
                                                             Mutability::Bounded, false, true));
                        fs->addParameter(bondId, pname[ubKUB],
                                         ForceFieldParameter("kJ/mol/nm2", kub_, 0, 1, kub_*factor_, kub_/factor_, Mutability::Bounded, false, true));
                    }
                }
                break;
            case InteractionType::LINEAR_ANGLES:
                {
                    double alin, sigmalin, myfactor = 0.99;

                    calc_linear_angle_a(pd, bondId, &alin, &sigmalin);
                    fs->addParameter(bondId, pname[linangA],
                                     ForceFieldParameter("", alin, sigmalin, N, alin*myfactor, alin/myfactor, Mutability::Bounded, false, true));
                    fs->addParameter(bondId, pname[linangKLIN],
                                     ForceFieldParameter("kJ/mol/nm2", klin_, 0, 1, klin_*factor_, klin_/factor_, Mutability::Bounded, false, true));

                    // A linear angle cannot be more than 180 degrees, so its
                    // values are not normally distributed: not tested
                    analyseDistribution(iType, i, av, sig, angle_tol_, false);
                    tw->writeStringFormatted("linear_angle-%s angle %g sigma %g N = %d%s\n",
                            bondId.id().c_str(), av, sig, static_cast<int>(N), (sig > angle_tol_) ? " WARNING" : "");
                }
                break;
            case InteractionType::PROPER_DIHEDRALS:
                {
                    switch (fType)
                    {
                    case Potential::FOURIER_DIHEDRALS:
                        {
                            double val = 1.0;
                            for(int i = 0; i < fdihNR; i++)
                            {
                                fs->addParameter(bondId, pname[i],
                                                 ForceFieldParameter("kJ/mol", val, 0, 1, -20, 20, Mutability::Bounded, false, false));
                            }
                        }
                        break;
                    case Potential::PROPER_DIHEDRALS:
                        {
                            roundAverageSigma(&av, &sig, 10);
                            // Since the potential is (1+cos(mult*phi-phi0)) it will be at
                            // a maximum if we use the actual angle found here.
                            fs->addParameter(bondId, pname[pdihANGLE],
                                             ForceFieldParameter("degree", av, sig, N, 0, 360, Mutability::Bounded, false, true));
                            auto kpmin = std::min(kp_*factor_, kp_/factor_);
                            auto kpmax = std::max(kp_*factor_, kp_/factor_);
                            fs->addParameter(bondId, pname[pdihKP],
                                             ForceFieldParameter("kJ/mol", kp_, 0, 1, kpmin, kpmax, Mutability::Bounded, false, true));
                            int mult = 3;
                            fs->addParameter(bondId, pname[pdihMULT],
                                             ForceFieldParameter("", mult, 0, 1, mult, mult, Mutability::Fixed, true, true));
                        }
                        break;
                    default: // throws
                        GMX_THROW(gmx::InternalError(gmx::formatString("Unsupported dihedral type %s",
                                                                       potentialToString(fType).c_str()).c_str()));
                    }
                    tw->writeStringFormatted("dihedral-%s angle %g sigma %g (deg)\n",
                            bondId.id().c_str(), av, sig);
                }
                break;
            case InteractionType::IMPROPER_DIHEDRALS:
                {
                    roundAverageSigma(&av, &sig, 10);
                    //! \todo make this a parameter
                    if (fabs(av) > 4)
                    {
                        fprintf(stderr, "Warning: large improper dihedral %g for %s\n",
                                av, bondId.id().c_str());
                    }
                    fs->addParameter(bondId, pname[idihKPHI],
                                     ForceFieldParameter("kJ/mol", kimp_, 0, 1, kimp_*factor_, kimp_/factor_, Mutability::Bounded, false, true));

                    tw->writeStringFormatted("improper-%s angle %g sigma %g (deg)\n",
                            bondId.id().c_str(), av, sig);
                }
                break;
            default: // throws
                GMX_THROW(gmx::InternalError(gmx::formatString("Unsupported InteractionType %s", interactionTypeToString(iType).c_str()).c_str()));
            }
        }
    }
}

void AllBondeds::extractGeometries(MsgHandler           *msghandler,
                                   std::vector<MolProp> *mp,
                                   std::vector<ACTMol>  *actmols,
                                   ForceField           *pd,
                                   const MolSelect      &gms)
{
    for (auto mpi = mp->begin(); mpi < mp->end(); mpi++)
    {
        iMolSelect imol;
        if ((gms.status(mpi->getIupac(), &imol) ||
             gms.status(mpi->getMolname(), &imol)) &&
            (imol == iMolSelect::Train || imol == iMolSelect::Test))
        {
            alexandria::ACTMol mmi;
            mmi.Merge(std::move(&(*mpi)));
            if (mmi.getMolname().empty())
            {
                msghandler->msg(ACTStatus::Warning,
                                gmx::formatString("Empty molname for molecule with formula %s\n", mmi.formula().c_str()));
                continue;
            }
            mmi.GenerateTopology(msghandler, pd, missingParameters::Generate);
            if (!msghandler->ok())
            {
                // If one molecule does not work, it should not ruin the
                // party for the others.
                msghandler->resetStatus();
                continue;
            }
            {
                auto myatoms = mmi.topology()->atoms();
                size_t i;
                for (i = 0; i < myatoms.size(); i++)
                {
                    std::string btpi;
                    if (!pd->atypeToBtype(myatoms[i].ffType(), &btpi))
                    {
                        if (msghandler->debug())
                        {
                            msghandler->writeDebug(gmx::formatString("No bond-type support for atom %s in %s\n",
                                                                     myatoms[i].ffType().c_str(),
                                                                     mmi.getMolname().c_str()));
                        }
                        break;
                    }
                }
                //! \todo Check whether this occurs
                if (i < myatoms.size())
                {
                    msghandler->msg(ACTStatus::Warning,
                                    gmx::formatString("You may need to check the number of atoms for %s", mmi.getMolname().c_str()));
                    continue;
                }
            }
            if (keepSamples_)
            {
                // Where the values of this molecule come from
                SampledMolecule sampled;
                sampled.name = mmi.getMolname();
                for (const auto &exper : mmi.experimentConst())
                {
                    sampled.datafiles.push_back(exper.getDatafile());
                }
                // The topology has the shells and virtual sites in between
                // the atoms, the molprop file has only the atoms
                int real = 0;
                for (const auto &atom : mmi.topology()->atoms())
                {
                    sampled.atomNames.push_back(atom.name());
                    sampled.molpropIndex.push_back(atom.pType() == ActParticle::Atom ? real++ : -1);
                }
                molecules_.push_back(std::move(sampled));
            }
            for(const auto &entry : mmi.topology()->entries())
            {
                for (const auto &topentry : entry.second)
                {
                    addBondeds(msghandler, entry.first, mmi, topentry->id(),
                               topentry->atomIndices());
                }
            }
            // The energies of the bonds are fitted to the training set only
            if (DeFit_ && iMolSelect::Train == imol)
            {
                addCompoundEnergy(&mmi);
            }
            actmols->push_back(std::move(mmi));
        }
    }
}

JsonTree AllBondeds::histogramsToJson(size_t maxSamples) const
{
    // The unit and the width of a bin, as the files of -histo have them,
    // with angles of linear angles in degrees as well
    const std::map<InteractionType, std::pair<std::string, double>> scales = {
        { InteractionType::BONDS,              { "pm", bspacing_ } },
        { InteractionType::ANGLES,             { "degree", aspacing_ } },
        { InteractionType::LINEAR_ANGLES,      { "degree", aspacing_ } },
        { InteractionType::PROPER_DIHEDRALS,   { "degree", dspacing_ } },
        { InteractionType::IMPROPER_DIHEDRALS, { "degree", dspacing_ } }
    };
    JsonTree jh = JsonTree::object("histograms");
    for (const auto &bb : bondeds_)
    {
        const auto scale = scales.find(bb.first);
        if (scales.end() == scale)
        {
            continue;
        }
        const double width = scale->second.second > 0 ? scale->second.second : 1;
        JsonTree     jtype = JsonTree::array(interactionTypeToString(bb.first));
        for (const auto &ob : bb.second)
        {
            JsonTree jo("");
            jo.addObject("identifier", ob.id().id());
            jo.addObject("unit", scale->second.first);
            jo.addObject("binwidth", width);
            jo.addObject("count", static_cast<int>(ob.values().size()));
            // The values in each bin, by the number of the bin
            std::map<long, std::vector<size_t>> bins;
            for (size_t i = 0; i < ob.values().size(); i++)
            {
                bins[static_cast<long>(std::floor(ob.values()[i]/width))].push_back(i);
            }
            const bool withSamples = maxSamples > 0 && ob.samples().size() == ob.values().size();
            JsonTree   jbins       = JsonTree::array("bins");
            for (const auto &bin : bins)
            {
                JsonTree jb("");
                jb.addObject("value", (bin.first + 0.5)*width);
                jb.addObject("count", static_cast<int>(bin.second.size()));
                if (withSamples)
                {
                    JsonTree jsamples = JsonTree::array("samples");
                    const auto n      = std::min(maxSamples, bin.second.size());
                    for (size_t k = 0; k < n; k++)
                    {
                        const auto &sample   = ob.samples()[bin.second[k]];
                        const auto &molecule = molecules_[sample.molecule];
                        JsonTree    js("");
                        js.addObject("value", sample.value);
                        js.addObject("molecule", molecule.name);
                        js.addObject("calculation",
                                     sample.experiment >= 0 && sample.experiment < static_cast<int>(molecule.datafiles.size())
                                     ? molecule.datafiles[sample.experiment] : std::string());
                        std::vector<int> numbers;
                        std::string      names;
                        for (const auto a : sample.atoms)
                        {
                            const bool known  = a >= 0 && a < static_cast<int>(molecule.atomNames.size());
                            // The number in the molprop file, that of the
                            // topology for a particle that it does not have
                            const int  number = (known && molecule.molpropIndex[a] >= 0 ? molecule.molpropIndex[a] : a) + 1;
                            numbers.push_back(number);
                            const auto name   = known ? molecule.atomNames[a] : std::string("?");
                            names += gmx::formatString("%s%s%d", names.empty() ? "" : "-", name.c_str(), number);
                        }
                        js.addArray("atoms", numbers);
                        js.addObject("names", names);
                        jsamples.addObject(js);
                    }
                    jb.addObject(jsamples);
                    jb.addObject("more", static_cast<int>(bin.second.size() - n));
                }
                jbins.addObject(jb);
            }
            jo.addObject(jbins);
            jtype.addObject(jo);
        }
        jh.addObject(jtype);
    }
    return jh;
}

std::map<InteractionType, size_t> AllBondeds::counts() const
{
    std::map<InteractionType, size_t> n;
    for (const auto &bb : bondeds_)
    {
        n[bb.first] = bb.second.size();
    }
    return n;
}

void AllBondeds::writeSummary(gmx::TextWriter *tw)
{
    for(auto &bb : bondeds_)
    {
        tw->writeStringFormatted("Extracted %zu %s\n",
                                 bb.second.size(), interactionTypeToString(bb.first).c_str());
    }
    if (!analyse_)
    {
        return;
    }
    tw->writeStringFormatted("Normality of the distributions: Anderson-Darling test, significance level %g, at least %zu values\n",
                             alpha_, normalityMinimum);
    for (const auto &dd : distributions_)
    {
        size_t tested = 0, notNormal = 0, wide = 0;
        for (const auto &dist : dd.second)
        {
            tested    += dist.normality.tested ? 1 : 0;
            notNormal += dist.normality.normal(alpha_) ? 0 : 1;
            wide      += dist.wide ? 1 : 0;
        }
        tw->writeStringFormatted("%s: %zu of %zu distributions tested, %zu not normal, %zu with sigma above the tolerance\n",
                                 interactionTypeToString(dd.first).c_str(), tested, dd.second.size(),
                                 notNormal, wide);
    }
}

} // namespace alexandria
