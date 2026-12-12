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
#include <algorithm>
#include <array>
#include <cmath>
#include <cstring>
#include <map>
#include <string>
#include <utility>
#include <vector>

#include "act/basics/mutability.h"
#include "act/forcefield/combinationkernels.h"
#include "act/forcefield/forcefield_parameter.h"
#include "act/forcefield/forcefield_parametername.h"
#include "act/forcefield/potential.h"
#include "act/utility/units.h"
#include "combinationrules.h"
#include "gromacs/utility/exceptions.h"
#include "gromacs/utility/fatalerror.h"
#include "gromacs/utility/stringutil.h"

namespace alexandria
{

const std::map<CombRule, const std::string> combRuleName = 
    {
        { CombRule::Geometric, "Geometric" },
        { CombRule::Arithmetic, "Arithmetic" },
        { CombRule::HogervorstEpsilon, "HogervorstEpsilon" },
        { CombRule::HogervorstSigma, "HogervorstSigma" },
        { CombRule::Yang, "Yang" },
        { CombRule::WaldmanSigma, "WaldmanSigma" },
        { CombRule::WaldmanEpsilon, "WaldmanEpsilon" },
        { CombRule::QiSigma, "QiSigma" },
        { CombRule::QiEpsilon, "QiEpsilon" },
        { CombRule::MasonGamma, "MasonGamma" },
        { CombRule::Volumetric, "Volumetric" },
        { CombRule::InverseSquare, "InverseSquare" },
        { CombRule::HalgrenEpsilon, "HalgrenEpsilon" },
        { CombRule::Kronecker, "Kronecker" },
        { CombRule::GeneralizedMean, "GeneralizedMean" }
    };

const std::string &combinationRuleName(CombRule c)
{
    const auto crfind = combRuleName.find(c);
    if (crfind == combRuleName.end())
    {
        GMX_THROW(gmx::InternalError(gmx::formatString("Unsupported combination rule %d",
                                                       static_cast<int>(c)).c_str()));
    }
    return crfind->second;
}

bool combinationRuleRule(const std::string &name, CombRule *cr)
{
    for(const auto &m : combRuleName)
    {
        if (m.second == name)
        {
            *cr = m.first;
            return true;
        }
    }
    return false;
}

ParamCombRule::ParamCombRule(const std::string &rule)
{
    CombRule c;
    if (!combinationRuleRule(rule, &c))
    {
        GMX_THROW(gmx::InvalidInputError(gmx::formatString("Unknown combination rule '%s' (note these are case-sensitive)", rule.c_str())));
    }
    rule_ = c;
}

// The formulas are in combinationkernels.h, here the input is checked

double combineTwo(CombRule comb, double x1, double x2)
{
    bool   ok    = false;
    double value = combination::two<combination::StdMath>(comb, x1, x2, &ok);
    if (!ok)
    {
        GMX_THROW(gmx::InternalError(gmx::formatString("Unknown combination rule %s",
                                                       combRuleName.find(comb)->second.c_str()).c_str()));
    }
    return value;
}

double combineHogervorstSigma(double e1, double e2, double g1, double g2, double s1, double s2)
{
    if (g1 <= 6 || g2 <= 6)
    {
        GMX_THROW(gmx::InvalidInputError("Combination rule HogervorstSigma not defined if gamma1 or gamma2 <= 6"));
    }
    return combination::hogervorstSigma<combination::StdMath>(e1, e2, g1, g2, s1, s2);
}

double combineWaldmanEpsilon(double e1, double e2, double s1, double s2)
{
    return combination::waldmanEpsilon<combination::StdMath>(e1, e2, s1, s2);
}

double combineGeneralizedMean(double x1, double x2, double exponent)
{
    return combination::generalizedMean<combination::StdMath>(x1, x2, exponent);
}

combination::PairCombination pairCombination(Potential ftype)
{
    combination::PairCombination pc;
    switch (ftype)
    {
    case Potential::BORN_MAYER:
    case Potential::SLATER_ISA:
    case Potential::MACDANIEL_SCHMIDT:
    case Potential::BUCKINGHAM:
    case Potential::TANG_TOENNIES:
    case Potential::TT2b:
    case Potential::SLATER_ISA_TT:
    case Potential::MORSE_BONDS:
        pc.simple = true;
        return pc;
    case Potential::GENERALIZED_BUCKINGHAM:
        pc = { false, gbhRMIN, gbhEPSILON, gbhGAMMA };
        return pc;
    case Potential::WANG_BUCKINGHAM:
        pc = { false, wbhSIGMA, wbhEPSILON, wbhGAMMA };
        return pc;
    case Potential::LJ14_7:
        pc = { false, lj14_7SIGMA, lj14_7EPSILON, lj14_7GAMMA };
        return pc;
    case Potential::LJ12_6:
        pc = { false, lj12_6SIGMA, lj12_6EPSILON, -1 };
        return pc;
    case Potential::LJ12_6_4:
        pc = { false, lj12_6_4SIGMA, lj12_6_4EPSILON, lj12_6_4GAMMA };
        return pc;
    case Potential::LJ8_6:
        pc = { false, lj8_6SIGMA, lj8_6EPSILON, -1 };
        return pc;
    default:
        gmx_fatal(FARGS, "Please implement support for potential '%s' ftype %d",
                  potentialToString(ftype).c_str(),
                  static_cast<int>(ftype));
    }
    return pc;
}

CombinationPlan::CombinationPlan(Potential                     ftype,
                                 const CombRuleSet            &combrule,
                                 const ForceFieldParameterMap &ivdw)
    : ftype_(ftype), pc_(pairCombination(ftype))
{
    // The parameters of both particle types in the order of ivdw, with
    // their rules, see combination::pairParameters. They are combined in
    // the units of the program, such that particle types may have their
    // parameters in other units, and so are the parameters of the pair.
    for(const auto &param : ivdw)
    {
        const auto crule = combrule.find(param.first);
        if (combrule.end() == crule)
        {
            std::string allrules;
            for(const auto& c: combrule)
            {
                allrules += " " + c.first;
            }
            GMX_THROW(gmx::InvalidInputError(gmx::formatString("Parameter %s not found. There are combination rules for: %s.", param.first.c_str(), allrules.c_str()).c_str()));
        }
        names_.push_back(param.first);
        sourceUnits_.push_back(param.second.unit());
        units_.push_back(gromacsUnit(param.second.unit()));
        factors_.push_back(convertToGromacs(1.0, units_.back()));
        rules_.push_back(crule->second.rule());
        exponents_.push_back(crule->second.ffplConst().value());
    }
    size_t n = names_.size();
    if (!pc_.simple)
    {
        auto vdwname = potentialToParameterName(ftype);
        const auto where   = [this, &vdwname](int index)
        {
            if (index < 0)
            {
                return -1;
            }
            const auto found = std::find(names_.begin(), names_.end(), vdwname[index]);
            return found == names_.end() ? -1 : static_cast<int>(found - names_.begin());
        };
        int dist = where(pc_.dist);
        if (dist < 0 && n > 0)
        {
            GMX_THROW(gmx::InternalError(gmx::formatString("Parameter %s missing trying to apply combination rule %s for potential %s",
                                                           vdwname[pc_.dist],
                                                           combinationRuleName(rules_[0]).c_str(),
                                                           potentialToString(ftype).c_str()).c_str()));
        }
        int epsilon = where(pc_.epsilon);
        if (epsilon < 0 && n > 0)
        {
            GMX_THROW(gmx::InternalError(gmx::formatString("Parameter %s missing trying to apply combination rule %s for potential %s",
                                                           vdwname[pc_.epsilon],
                                                           combinationRuleName(rules_[0]).c_str(),
                                                           potentialToString(ftype).c_str()).c_str()));
        }
        pc_.dist    = dist;
        pc_.epsilon = epsilon;
        pc_.gamma   = where(pc_.gamma);
    }
}

bool CombinationPlan::matches(const ForceFieldParameterMap &vdw) const
{
    if (vdw.size() != names_.size())
    {
        return false;
    }
    size_t k = 0;
    for(const auto &param : vdw)
    {
        if (param.first != names_[k] || param.second.unit() != sourceUnits_[k])
        {
            return false;
        }
        k++;
    }
    return true;
}

void CombinationPlan::pairValues(const double *vi,
                                 const double *vj,
                                 bool          includePair,
                                 double       *out) const
{
    int  bad    = 0;
    auto status = combination::pairParameters<combination::StdMath>(pc_, static_cast<int>(names_.size()),
                                                                      rules_.data(), exponents_.data(),
                                                                      vi, vj, includePair, out, &bad);
    switch (status)
    {
    case combination::PairStatus::Ok:
        break;
    case combination::PairStatus::UnknownRule:
        GMX_THROW(gmx::InternalError(gmx::formatString("Unknown combination rule %s",
                                                       combinationRuleName(rules_[bad]).c_str()).c_str()));
    case combination::PairStatus::NeedsSigma:
        GMX_THROW(gmx::InvalidInputError(gmx::formatString("Combination rule %s for %s needs sigma and epsilon, which potential %s does not have",
                                                           combinationRuleName(rules_[bad]).c_str(),
                                                           names_[bad].c_str(),
                                                           potentialToString(ftype_).c_str()).c_str()));
    case combination::PairStatus::GammaTooSmall:
        GMX_THROW(gmx::InvalidInputError("Combination rule HogervorstSigma not defined if gamma1 or gamma2 <= 6"));
    }
}

void CombinationPlan::store(const double           *out,
                            ForceFieldParameterMap *pmap) const
{
    size_t n = names_.size();
    // Change the parameters in place if the pair has them already,
    // which avoids making the names and units again.
    bool inplace = pmap->size() == n;
    if (inplace)
    {
        size_t k = 0;
        for(const auto &p : *pmap)
        {
            inplace = inplace && p.first == names_[k] && p.second.unit() == units_[k];
            k++;
        }
    }
    if (inplace)
    {
        size_t k = 0;
        for(auto &p : *pmap)
        {
            p.second.setDependent(out[k], out[k]*factors_[k]);
            k++;
        }
        return;
    }
    // We use dependent mutability to show these are not independent params
    auto mutd = Mutability::Dependent;
    pmap->clear();
    for (size_t k = 0; k < n; k++)
    {
        pmap->insert_or_assign(names_[k],
                               ForceFieldParameter(units_[k], out[k], 0, 1, out[k], out[k], mutd, true, true));
    }
}

void CombinationPlan::combine(const ForceFieldParameterMap &ivdw,
                              const ForceFieldParameterMap &jvdw,
                              bool                          includePair,
                              ForceFieldParameterMap       *pmap) const
{
    // At most a few parameters per potential
    constexpr size_t maxParam = 8;
    size_t n = names_.size();
    if (n > maxParam || ivdw.size() != n || jvdw.size() != n)
    {
        GMX_THROW(gmx::InternalError("Van der Waals parameters of different types cannot be combined"));
    }
    std::array<double, maxParam> vi, vj, out;
    size_t k = 0;
    for(const auto &p : ivdw)
    {
        vi[k++] = p.second.internalValue();
    }
    k = 0;
    for(const auto &p : jvdw)
    {
        vj[k++] = p.second.internalValue();
    }
    out.fill(0.0);
    pairValues(vi.data(), vj.data(), includePair, out.data());
    store(out.data(), pmap);
}

void evalCombinationRule(Potential                     ftype,
                         const CombRuleSet            &combrule,
                         const ForceFieldParameterMap &ivdw,
                         const ForceFieldParameterMap &jvdw,
                         bool                          includePair,
                         ForceFieldParameterMap       *pmap)
{
    for(const auto &param : ivdw)
    {
        if (jvdw.end() == jvdw.find(param.first))
        {
            GMX_THROW(gmx::InternalError("Van der Waals parameters of different types cannot be combined"));
        }
    }
    const CombinationPlan plan(ftype, combrule, ivdw);
    size_t              n = ivdw.size();
    std::vector<double> vi, vj, out(n, 0.0);
    for(const auto &param : ivdw)
    {
        vi.push_back(param.second.internalValue());
        vj.push_back(jvdw.find(param.first)->second.internalValue());
    }
    plan.pairValues(vi.data(), vj.data(), includePair, out.data());
    plan.store(out.data(), pmap);
}

/*! \brief The absolute value of the exponent of GeneralizedMean below which
 * the expression for OpenMM is a series, see combinationRuleExpression.
 * The error of the series is below 1e-10 for values that differ by a factor
 * of 10000, and the power form is good to 1e-5 in single precision here.
 */
constexpr double c_generalizedMeanSeries = 0.01;

//! \return an exponent as text for an expression of OpenMM
static std::string exponentText(double exponent)
{
    return gmx::formatString("(%.10g)", exponent);
}

std::string combinationRuleExpression(CombRule                rule,
                                      const std::string      &name,
                                      double                  exponent,
                                      const CombinationNames &names)
{
    // The values of the two particles
    const std::string x1 = name + "1";
    const std::string x2 = name + "2";
    // What a rule needs besides them
    const auto need = [&rule, &name](const std::string &other, const char *what)
    {
        if (other.empty())
        {
            GMX_THROW(gmx::InvalidInputError(gmx::formatString("Combination rule %s for %s needs %s, which the potential does not have",
                                                               combinationRuleName(rule).c_str(), name.c_str(), what).c_str()));
        }
    };
    const auto text = [](const std::string &format, const std::vector<std::pair<std::string, std::string>> &values)
    {
        // Replace each key between braces by its value
        std::string result = format;
        for (const auto &v : values)
        {
            const std::string key = "{" + v.first + "}";
            for (auto pos = result.find(key); pos != std::string::npos; pos = result.find(key, pos + v.second.size()))
            {
                result.replace(pos, key.size(), v.second);
            }
        }
        return result;
    };
    const std::vector<std::pair<std::string, std::string>> values = {
        { "x", name }, { "x1", x1 }, { "x2", x2 },
        { "s1", names.dist + "1" }, { "s2", names.dist + "2" },
        { "e1", names.epsilon + "1" }, { "e2", names.epsilon + "2" },
        { "g1", names.gamma + "1" }, { "g2", names.gamma + "2" },
        { "k1", names.kind + "1" }, { "k2", names.kind + "2" },
        { "p", exponentText(exponent) }, { "invp", exponentText(exponent == 0 ? 0 : 1/exponent) }
    };
    // select(a,b,c) of OpenMM is b if a is not zero and c otherwise. The
    // conditions are those of combinationkernels.h, for parameters that are
    // not negative.
    switch (rule)
    {
    case CombRule::Geometric:
        return text("{x}=sqrt({x1}*{x2})", values);
    case CombRule::Arithmetic:
        return text("{x}=0.5*({x1}+{x2})", values);
    case CombRule::HogervorstEpsilon:
        return text("{x}=select({x1}+{x2},2*{x1}*{x2}/({x1}+{x2}),0)", values);
    case CombRule::Yang:
        return text("{x}=select({x1}*{x2},{x1}*{x2}*({x1}+{x2})/({x1}^2+{x2}^2),0)", values);
    case CombRule::WaldmanSigma:
        return text("{x}=(0.5*({x1}^6+{x2}^6))^(1/6)", values);
    case CombRule::Volumetric:
        return text("{x}=(0.5*({x1}^3+{x2}^3))^(1/3)", values);
    case CombRule::InverseSquare:
        return text("{x}=select({x1}*{x2},sqrt(2/({x1}^(-2)+{x2}^(-2))),0)", values);
    case CombRule::QiSigma:
        return text("{x}=select({x1}^2+{x2}^2,({x1}^3+{x2}^3)/({x1}^2+{x2}^2),0)", values);
    case CombRule::HalgrenEpsilon:
        return text("{x}=select({x1}+{x2},4*{x1}*{x2}/(sqrt({x1})+sqrt({x2}))^2,0)", values);
    case CombRule::GeneralizedMean:
        // The same function as combination::generalizedMean, which has the
        // explanation. The exponent is a constant here.
        if (exponent == 0)
        {
            return text("{x}=sqrt({x1}*{x2})", values);
        }
        if (std::abs(exponent) < c_generalizedMeanSeries)
        {
            // OpenMM has no log1p, and the formula with the power 1/p loses
            // precision for a small exponent, in particular in single
            // precision. Three terms of the series of log(cosh(z))/p, with
            // z = p u and u = log(x2/x1)/2: z^2/2 - z^4/12 + z^6/45. With a
            // value of zero the result is zero, or less than 2^(-100) times
            // the other value.
            return text("{x}=select({x1}*{x2},sqrt({x1}*{x2})*exp({p}*{x}_u^2*(0.5-{x}_z^2*(1/12-{x}_z^2/45))),0);"
                        "{x}_z={p}*{x}_u;{x}_u=0.5*log({x2}/{x1})", values);
        }
        if (exponent > 0)
        {
            // A value of zero does not add to the sum
            return text("{x}=(0.5*({x1}^{p}+{x2}^{p}))^{invp}", values);
        }
        // Zero if a value is zero, the limit for a negative exponent
        return text("{x}=select({x1}*{x2},(0.5*({x1}^{p}+{x2}^{p}))^{invp},0)", values);
    case CombRule::HogervorstSigma:
        // With the epsilon of Hogervorst and the arithmetic mean of gamma,
        // whatever their own rules, see combination::hogervorstSigma. ACT
        // refuses a gamma of six or less.
        need(names.dist, "sigma or rmin");
        need(names.epsilon, "epsilon");
        need(names.gamma, "gamma");
        return text("{x}=select({x}_eps,(sqrt(abs({e1}*{g1}*{s1}^6/({g1}-6))*abs({e2}*{g2}*{s2}^6/({g2}-6)))"
                    "*abs({x}_gam-6)/({x}_gam*{x}_eps))^(1/6),0);"
                    "{x}_eps=select({e1}+{e2},2*{e1}*{e2}/({e1}+{e2}),0);"
                    "{x}_gam=0.5*({g1}+{g2})", values);
    case CombRule::WaldmanEpsilon:
    case CombRule::QiEpsilon:
        // Qi et al. use the epsilon of Waldman and Hagler
        need(names.dist, "sigma or rmin");
        need(names.epsilon, "epsilon");
        return text("{x}=select({s1}^6+{s2}^6,sqrt({e1}*{e2})*2*{s1}^3*{s2}^3/({s1}^6+{s2}^6),0)", values);
    case CombRule::MasonGamma:
        need(names.dist, "sigma or rmin");
        need(names.gamma, "gamma");
        return text("{x}=select({s1}*{s2},sqrt({s1}*{s2})*0.5*({g1}/{s1}+{g2}/{s2}),0)", values);
    case CombRule::Kronecker:
        // Only between a virtual site and an atom, see
        // generateDependentParameter: kinds 0 and 1, of which the sum is 1
        // for no other pair of kinds.
        need(names.kind, "the kind of each particle");
        return text("{x}=select({k1}+{k2}-1,0,0.5*({x1}+{x2}))", values);
    }
    GMX_THROW(gmx::InternalError(gmx::formatString("No expression for combination rule %s",
                                                   combinationRuleName(rule).c_str()).c_str()));
}

std::string combinationRuleExpressions(Potential          ftype,
                                       const CombRuleSet &combrule,
                                       const std::string &kind)
{
    const auto       pnames = potentialToParameterName(ftype);
    const auto       pc     = pairCombination(ftype);
    CombinationNames names;
    names.kind = kind;
    if (!pc.simple)
    {
        names.dist    = pc.dist    >= 0 ? pnames[pc.dist]    : "";
        names.epsilon = pc.epsilon >= 0 ? pnames[pc.epsilon] : "";
        names.gamma   = pc.gamma   >= 0 ? pnames[pc.gamma]   : "";
    }
    std::string result;
    for (const auto &pname : pnames)
    {
        if (!kind.empty() && kind == pname)
        {
            continue;
        }
        const auto crule = combrule.find(pname);
        if (combrule.end() == crule)
        {
            GMX_THROW(gmx::InvalidInputError(gmx::formatString("No combination rule for parameter %s of potential %s",
                                                               pname, potentialToString(ftype).c_str()).c_str()));
        }
        if (!result.empty())
        {
            result += "; ";
        }
        result += combinationRuleExpression(crule->second.rule(), pname,
                                            crule->second.ffplConst().value(), names);
    }
    return result;
}

} // namespace alexandria
