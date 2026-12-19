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
/*! \internal \file
 * \brief
 * Tests that updating the force field one parameter at a time, as the
 * MCMC steps of training do, gives the same results as filling all
 * parameters from scratch.
 *
 * Training only updates what depends on the parameters that changed: the
 * topology entries of their interaction types, the parameters of the
 * non-bonded pairs, the charges, and on the GPU the rows of the parameter
 * tables. Each of these keeps track of versions to know what to do again.
 * A mistake there gives energies of a mix of old and new parameters, which
 * a test of a single evaluation does not find. Here, for each kind of
 * parameter of a force field, the parameter is changed in one set of
 * molecules that was evaluated before, as in an MCMC step, and the result
 * is compared with that of another set of molecules that is evaluated for
 * the first time, with the same parameters. Then the change is undone, as
 * for a rejected step, which has to give the result from before again.
 *
 * \author David van der Spoel <david.vanderspoel@icm.uu.se>
 * \ingroup group_alexandria_tests
 */
#include "actpre.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <gtest/gtest.h>
#include <limits>
#include <map>
#include <numeric>
#include <random>
#include <set>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#include "act/alexandria/acmfitnesscomputer.h"
#include "act/alexandria/molgen.h"
#include "act/alexandria/optimizationindex.h"
#include "act/alexandria/sensitivity.h"
#include "act/alexandria/staticindividualinfo.h"
#include "act/basics/chargemodel.h"
#include "act/basics/dataset.h"
#include "act/basics/identifier.h"
#include "act/basics/interactiontype.h"
#include "act/basics/msg_handler.h"
#include "act/basics/mutability.h"
#include "act/forcefield/forcefield.h"
#include "act/forcefield/forcefield_parameterlist.h"
#include "act/forcefield/forcefield_parametername.h"
#include "act/forcefield/forcefield_xml.h"
#include "act/forcefield/parameterrecipes.h"
#include "act/forcefield/potential.h"
#include "act/forces/forcecomputer.h"
#include "act/forces/forces_gpu.h"
#include "act/gpu/gpu.h"
#include "act/molprop/molprop.h"
#include "act/molprop/molprop_xml.h"
#include "act/testutils/ga_test_helper.h"
#include "act/topology/actmol.h"
#include "act/topology/actmol_low.h"
#include "act/topology/topology.h"
#include "act/utility/timings.h"
#include "act/utility/units.h"
#include "gromacs/math/units.h"
#include "gromacs/utility/exceptions.h"
#include "gromacs/utility/gmxassert.h"
#include "gromacs/utility/stringutil.h"
#include "testutils/gputests.h"
#include "testutils/testfilemanager.h"

namespace alexandria
{

namespace
{

//! A force field with molecules to train on
struct UpdateCase
{
    //! The input files
    GaTestFiles                      files;
    //! The fitting targets
    std::vector<eRMS>                targets;
    //! If not empty, changes the force field before it is used
    std::function<void(ForceField *)> modify;
    //! If not empty, ProcessorMatchesGpu only changes the parameters whose kind starts with it, see kindOf
    std::string                      onlyKind;
};

//! The result of an evaluation
struct Evaluation
{
    //! The value of the objective function
    double                 chi2 = 0;
    //! The contribution of each target with a weight
    std::map<eRMS, double> targets;
    //! The charges of the particles of the molecules for training
    std::vector<double>    charges;
};

//! \return the path of a force field file, relative to the test data unless it is absolute
std::string ffPath(const std::string &ffFile)
{
    return ffFile[0] == '/' ? ffFile : gmx::test::TestFileManager::getInputFilePath(ffFile);
}

/*! \brief The names of all parameters of a force field that can be trained
 * \param[in] ffFile The force field, relative to the test data or absolute
 * \return The names
 */
std::vector<std::string> trainableNames(const std::string &ffFile)
{
    ForceField pd;
    readForceField(ffPath(ffFile), &pd);
    // The exponents of the combination rules, of which GeneralizedMean uses them
    std::set<std::string> names = { "exponent" };
    for (const auto &fs : pd.forcesConst())
    {
        for (const auto &fpl : fs.second.parametersConst())
        {
            for (const auto &param : fpl.second)
            {
                if (param.second.isMutable())
                {
                    names.insert(param.first);
                }
            }
        }
    }
    for (const auto &pt : pd.particleTypesConst())
    {
        for (const auto &p : pt.second.parametersConst())
        {
            if (p.second.isMutable())
            {
                names.insert(p.first);
            }
        }
    }
    return { names.begin(), names.end() };
}

/*! \brief The parameter of the force field of an optimization index
 * \param[in] sii The information shared by the individuals
 * \param[in] k   The index
 * \return The parameter
 */
ForceFieldParameter *parameter(StaticIndividualInfo *sii, size_t k)
{
    auto &oi = (*sii->optIndexPtr())[k];
    if (!oi.forceFieldParameter())
    {
        oi.findForceFieldParameter(sii->forcefield());
    }
    return oi.forceFieldParameter();
}

//! \return the values of the optimized parameters of the force field of sii
std::vector<double> parameterValues(StaticIndividualInfo *sii)
{
    std::vector<double> values;
    for (size_t k = 0; k < sii->optIndex().size(); k++)
    {
        auto p = parameter(sii, k);
        values.push_back(p ? p->value() : 0.0);
    }
    return values;
}

/*! \brief Another value of a parameter, within its bounds
 * \param[in] p The parameter
 * \return The new value
 */
double otherValue(const ForceFieldParameter &p)
{
    double v     = p.value();
    double range = p.maximum() - p.minimum();
    double d     = range > 0 ? 0.05*range : 0.05*std::abs(v) + 1e-3;
    double nv    = v + d;
    if (nv > p.maximum())
    {
        nv = v - d;
    }
    if (nv < p.minimum())
    {
        nv = 0.5*(p.minimum() + p.maximum());
    }
    return nv;
}

/*! \brief Evaluate the molecules for training with these parameters
 * As MCMCMutator::mutate, the parameters are distributed, after which the
 * deviations are computed.
 * \param[in] helper  The training components
 * \param[in] values  The values of all optimized parameters
 * \param[in] changed The parameters that changed, all if empty
 * \param[in] charges Whether to keep the charges, which the processor only
 *                    has if it generates them
 * \return The result
 */
Evaluation evaluate(GaTestHelper              *helper,
                    const std::vector<double> &values,
                    const std::set<int>       &changed,
                    bool                       charges)
{
    auto *fc = helper->fitnessComputer;
    fc->distributeParameters(helper->msghandler, &values, changed);
    Evaluation ev;
    ev.chi2 = fc->calcDeviation(helper->msghandler, CalcDev::Compute, iMolSelect::Train);
    for (const auto &t : helper->sii->fittingTargetsConst(iMolSelect::Train))
    {
        if (t.second.weight() > 0)
        {
            ev.targets[t.first] = t.second.chiSquared();
        }
    }
    if (charges)
    {
        for (const auto &mol : helper->molgen->actmols())
        {
            if (mol.datasetType() == iMolSelect::Train)
            {
                for (const auto &a : mol.atomsConst())
                {
                    ev.charges.push_back(a.charge());
                }
            }
        }
    }
    return ev;
}

/*! \brief Whether a change of a parameter changed the result
 * Terms that cancel, such as the bonded ones in an interaction energy,
 * may still change it by rounding, which does not count.
 * \param[in] a The result after the change
 * \param[in] b The result before
 * \return whether it changed
 */
bool resultChanged(const Evaluation &a, const Evaluation &b)
{
    return std::abs(a.chi2 - b.chi2) > 1e-9*std::abs(b.chi2);
}

/*! \brief The processor computes all molecules while this exists
 * It skips those whose parameters did not change, of which the topologies
 * and charges then stay as they were, see
 * ACMFitnessComputer::hostSkipCandidate. Tests of those turn it off.
 */
struct NoHostSkip
{
    NoHostSkip() { setenv("ACT_NO_HOST_SKIP", "1", 1); }
    ~NoHostSkip() { unsetenv("ACT_NO_HOST_SKIP"); }
    NoHostSkip(const NoHostSkip &)            = delete;
    NoHostSkip &operator=(const NoHostSkip &) = delete;
};

/*! \brief Compare two evaluations
 * \param[in] a         One
 * \param[in] b         The other
 * \param[in] tolerance Relative tolerance
 * \param[in] looser    Relative tolerances of targets that need another one
 */
void compare(const Evaluation &a, const Evaluation &b, double tolerance,
             const std::map<eRMS, double> &looser = {})
{
    EXPECT_NEAR(a.chi2, b.chi2, tolerance*std::abs(b.chi2)) << "objective function";
    ASSERT_EQ(a.targets.size(), b.targets.size());
    for (const auto &t : b.targets)
    {
        const auto at = a.targets.find(t.first);
        ASSERT_TRUE(at != a.targets.end());
        const auto   lt  = looser.find(t.first);
        const double tol = lt == looser.end() ? tolerance : lt->second;
        EXPECT_NEAR(at->second, t.second, tol*std::abs(t.second))
            << "target " << rmsName(t.first);
    }
    ASSERT_EQ(a.charges.size(), b.charges.size());
    for (size_t i = 0; i < b.charges.size(); i++)
    {
        EXPECT_NEAR(a.charges[i], b.charges[i], tolerance*(1 + std::abs(b.charges[i])))
            << "charge " << i;
    }
}

/*! \brief The kind of an optimized parameter
 * A kind is an interaction type with a parameter name, or a parameter
 * of the particle types.
 * \param[in] oi The optimization index of the parameter
 * \return The kind
 */
std::string kindOf(const OptimizationIndex &oi)
{
    return oi.particleType().empty() ?
        interactionTypeToString(oi.iType()) + ":" + oi.parameterType() :
        "particle:" + oi.parameterType();
}

/*! \brief Write a force field with other values of the optimized parameters
 * The force field is read from its file and written with the values, such
 * that reading it gives the parameters these values from the start,
 * independent of how training changes them.
 * \param[in] ffFile   The force field, relative to the test data or absolute
 * \param[in] optIndex The optimized parameters
 * \param[in] values   Their values
 * \param[in] fileName The file to write
 */
void writeValues(const std::string                    &ffFile,
                 const std::vector<OptimizationIndex> &optIndex,
                 const std::vector<double>            &values,
                 const std::string                    &fileName)
{
    ForceField pd;
    readForceField(ffPath(ffFile), &pd);
    for (size_t k = 0; k < optIndex.size(); k++)
    {
        OptimizationIndex mine = optIndex[k];
        mine.findForceFieldParameter(&pd);
        ASSERT_TRUE(mine.forceFieldParameter() != nullptr) << optIndex[k].name();
        mine.forceFieldParameter()->setValue(values[k]);
    }
    writeForceField(fileName, &pd, false);
}

/*! \brief Random values of the optimized parameters within their bounds, as train_ff -random_init
 * The force fields of the tests are not trained, and many parameters are
 * zero, for instance the van der Waals epsilon. With a combination rule
 * such as HogervorstEpsilon a pair then keeps a zero epsilon if one of its
 * particle types does, and changing one parameter changes nothing.
 * \param[in] sii The information shared by the individuals
 * \return The values
 */
std::vector<double> randomValues(StaticIndividualInfo *sii)
{
    std::mt19937 gen(1993);
    std::vector<double> values;
    for (size_t k = 0; k < sii->optIndex().size(); k++)
    {
        auto p = parameter(sii, k);
        std::uniform_real_distribution<double> dist(p->minimum(), p->maximum());
        values.push_back(p->maximum() > p->minimum() ? dist(gen) : p->value());
    }
    return values;
}

//! The unit and range of a van der Waals parameter
struct VdwRange
{
    //! The unit
    const char *unit;
    //! The smallest value
    double      minimum;
    //! The largest value
    double      maximum;
};

/*! \brief The unit and a plausible range of a van der Waals parameter
 * \param[in] pot  The potential
 * \param[in] name The name of the parameter
 * \return The unit and range
 */
VdwRange vdwRange(Potential pot, const std::string &name)
{
    static const std::map<std::string, VdwRange> ranges = {
        { "sigma", { "nm", 0.25, 0.38 } }, { "rmin", { "nm", 0.3, 0.42 } },
        { "epsilon", { "kJ/mol", 0.1, 1.0 } },
        { "Abh", { "kJ/mol", 1e4, 1e5 } }, { "Att", { "kJ/mol", 1e4, 1e5 } },
        { "Att2b", { "kJ/mol", 1e4, 1e5 } }, { "A", { "kJ/mol", 1e4, 1e5 } },
        { "bbh", { "1/nm", 30, 45 } }, { "btt", { "1/nm", 30, 45 } },
        { "bExchtt2b", { "1/nm", 30, 45 } }, { "bDisptt2b", { "1/nm", 30, 45 } },
        { "bExch", { "1/nm", 30, 45 } }, { "bDisp", { "1/nm", 30, 45 } },
        { "c6bh", { "kJ/mol nm6", 1e-3, 4e-3 } }, { "c6tt", { "kJ/mol nm6", 1e-3, 4e-3 } },
        { "c6tt2b", { "kJ/mol nm6", 1e-3, 4e-3 } }, { "c6", { "kJ/mol nm6", 1e-3, 4e-3 } },
        { "c8tt", { "kJ/mol nm8", 1e-5, 4e-5 } }, { "c8tt2b", { "kJ/mol nm8", 1e-5, 4e-5 } },
        { "c8", { "kJ/mol nm8", 1e-5, 4e-5 } },
        { "c10tt", { "kJ/mol nm10", 1e-7, 4e-7 } }, { "c10tt2b", { "kJ/mol nm10", 1e-7, 4e-7 } },
        { "c10", { "kJ/mol nm10", 1e-7, 4e-7 } },
        { "aexp", { "kJ/mol", 1e4, 1e5 } }, { "bexp", { "1/nm", 30, 45 } }
    };
    if (name == "gamma")
    {
        switch (pot)
        {
        case Potential::LJ14_7:   return { "", 0.05, 0.2 };
        case Potential::LJ12_6_4: return { "kJ/mol nm4", 1e-4, 5e-3 };
        default:                  return { "", 8, 15 };
        }
    }
    if (name == "delta")
    {
        return pot == Potential::LJ14_7 ? VdwRange{ "", 0.03, 0.1 } : VdwRange{ "", 4, 10 };
    }
    const auto r = ranges.find(name);
    GMX_RELEASE_ASSERT(r != ranges.end(), gmx::formatString("No range for %s", name.c_str()).c_str());
    return r->second;
}

/*! \brief Replace the van der Waals potential of a force field by another one
 * The particle types keep their identifiers, the parameters get values in
 * the middle of plausible ranges, with geometric combination rules, of which
 * the test makes random values.
 * \param[inout] pd  The force field
 * \param[in]    pot The new potential
 */
void replaceVdw(ForceField *pd, Potential pot)
{
    auto *old = pd->findForces(InteractionType::VDW);
    ForceFieldParameterList vdw(potentialToString(pot), old->canSwap());
    for (const auto &opt : old->option())
    {
        vdw.addOption(opt.first, opt.second);
    }
    for (const auto &entry : old->parametersConst())
    {
        // Only the particle types, the pairs are generated from them
        if (entry.first.atoms().size() != 1 || entry.second.empty())
        {
            continue;
        }
        unsigned int ntrain = entry.second.begin()->second.ntrain();
        for (const auto &name : potentialToParameterName(pot))
        {
            const auto r = vdwRange(pot, name);
            vdw.addParameter(entry.first, name,
                             ForceFieldParameter(r.unit, 0.5*(r.minimum + r.maximum), 0, ntrain,
                                                 r.minimum, r.maximum, Mutability::Bounded, true, true));
        }
    }
    for (const auto &name : potentialToParameterName(pot))
    {
        vdw.addCombinationRule(name, "Geometric");
    }
    (*pd->forces())[InteractionType::VDW] = vdw;
}

//! A parameter of a bonded interaction made by replaceBonded
struct NewParameter
{
    //! The name
    std::string name;
    //! The unit
    std::string unit;
    //! The value
    double      value;
    //! The smallest value
    double      minimum;
    //! The largest value
    double      maximum;
    //! Whether it is not trained
    bool        fixed = false;
};

/*! \brief Replace the potential of the bonds or angles of a force field
 * Each interaction gets the parameters that make computes from its old ones,
 * with ranges of which the test makes random values.
 * \param[inout] pd    The force field
 * \param[in]    itype The interactions
 * \param[in]    pot   The new potential
 * \param[in]    make  The new parameters from the old ones, by name
 */
void replaceBonded(ForceField *pd, InteractionType itype, Potential pot,
                   const std::function<std::vector<NewParameter>(const std::map<std::string, double> &)> &make)
{
    auto *old = pd->findForces(itype);
    ForceFieldParameterList list(potentialToString(pot), old->canSwap());
    for (const auto &opt : old->option())
    {
        list.addOption(opt.first, opt.second);
    }
    for (const auto &entry : old->parametersConst())
    {
        if (entry.second.empty())
        {
            continue;
        }
        std::map<std::string, double> values;
        for (const auto &p : entry.second)
        {
            values[p.first] = p.second.value();
        }
        unsigned int ntrain = entry.second.begin()->second.ntrain();
        for (const auto &np : make(values))
        {
            list.addParameter(entry.first, np.name,
                              ForceFieldParameter(np.unit, np.value, 0, ntrain, np.minimum, np.maximum,
                                                  np.fixed ? Mutability::Fixed : Mutability::Bounded,
                                                  true, np.minimum >= 0));
        }
    }
    (*pd->forces())[itype] = list;
}

//! A harmonic angle as a quartic angle with the same quadratic term
std::vector<NewParameter> quarticAngle(const std::map<std::string, double> &old)
{
    const double angle = old.at("angle"), kt = old.at("kt");
    return { { "angle", "degree", angle, angle - 5, angle + 5 },
             { "ct0", "kJ/mol", 0, 0, 0, true },
             { "ct1", "kJ/mol/rad", 0, 0, 0, true },
             { "ct2", "kJ/mol/rad2", kt/2, kt/4, kt },
             { "ct3", "kJ/mol/rad3", 0, -kt/4, kt/4 },
             { "ct4", "kJ/mol/rad4", kt/8, 0, kt/4 } };
}

//! A harmonic angle as a Urey-Bradley angle, with a distance of the outer atoms
std::vector<NewParameter> ureyBradleyAngle(const std::map<std::string, double> &old)
{
    const double angle = old.at("angle"), kt = old.at("kt");
    return { { "kt", "kJ/mol/rad2", kt, kt/2, 2*kt },
             { "ub_angle", "degree", angle, angle - 5, angle + 5 },
             { "r13", "nm", 0.25, 0.2, 0.3 },
             { "kub", "kJ/mol/nm2", 20000, 10000, 40000 } };
}

/*! \brief A harmonic angle as the cross terms of its bonds and the angle
 * The two bonds get different lengths, such that the order of the
 * parameters matters, and the distance of the outer atoms is that at the
 * angle. The force constants are those that allbondeds starts from.
 */
std::vector<NewParameter> crossBondAngle(const std::map<std::string, double> &old)
{
    const double theta = old.at("angle")*M_PI/180;
    const double r1 = 100, r2 = 140;
    const double r3 = std::sqrt(r1*r1 + r2*r2 - 2*r1*r2*std::cos(theta));
    return { { "r1e", "pm", r1, 0.95*r1, 1.05*r1 },
             { "r2e", "pm", r2, 0.95*r2, 1.05*r2 },
             { "r3e", "pm", r3, 0.95*r3, 1.05*r3 },
             { "krt", "kJ/mol/nm2", -10000, -20000, -5000 },
             { "krr", "kJ/mol/nm2", 50000, 25000, 100000 },
             { "kub", "kJ/mol/nm2", 30000, 15000, 60000 } };
}

//! A Fourier dihedral as a proper dihedral with multiplicity 3
std::vector<NewParameter> properDihedral(const std::map<std::string, double> &)
{
    return { { "phi0", "degree", 180, 0, 360 },
             { "kp", "kJ/mol", 5, 2.5, 10 },
             { "mult", "", 3, 3, 3, true } };
}

/*! \brief A Morse or harmonic bond as a quartic bond
 * The expansion of the Morse potential around the length, for a harmonic
 * bond that of a Morse potential with its force constant and the steepness
 * that allbondeds starts from.
 */
std::vector<NewParameter> quarticBond(const std::map<std::string, double> &old)
{
    const bool   morse  = old.count("De") > 0;
    const double length = old.at("bondlength"), beta = morse ? old.at("beta") : 20;
    const double c2     = morse ? old.at("De")*beta*beta : old.at("kb")/2;
    const double c3     = -beta*c2, c4 = 7*beta*beta*c2/12;
    return { { "bondlength", "pm", length, 0.95*length, 1.05*length },
             { "cb0", "kJ/mol", 0, 0, 0, true },
             { "cb1", "kJ/mol/nm", 0, 0, 0, true },
             { "cb2", "kJ/mol/nm2", c2, c2/2, 2*c2 },
             { "cb3", "kJ/mol/nm3", c3, 2*c3, 0 },
             { "cb4", "kJ/mol/nm4", c4, 0, 2*c4 } };
}

/*! \brief Set the combination rules of the van der Waals parameters
 * \param[inout] pd    The force field
 * \param[in]    rules The rule of each parameter
 */
void setCombinationRules(ForceField *pd, const std::map<std::string, std::string> &rules)
{
    auto *vdw = pd->findForces(InteractionType::VDW);
    for (const auto &r : rules)
    {
        // The exponent of GeneralizedMean is trained too
        const ForceFieldParameter exponent("", 1.5, 0, 1, -4, 4, Mutability::Bounded, true, false);
        vdw->addCombinationRule(r.first, r.second, exponent);
    }
}

/*! \brief The force field of a case with random values of its parameters, as train_ff -random_init
 * \param[in]  fileManager For temporary files
 * \param[in]  uc          The force field and molecules, changed by uc.modify if set
 * \param[in]  gpu         Whether to compute on the GPU
 * \param[out] fit         The names of the parameters that can be trained
 * \param[out] baseFiles   The input files, with the force field with random values
 */
void baseForceField(gmx::test::TestFileManager *fileManager,
                    const UpdateCase           &uc,
                    bool                        gpu,
                    std::vector<std::string>   *fit,
                    GaTestFiles                *baseFiles)
{
    auto files0 = uc.files;
    if (uc.modify)
    {
        ForceField pd;
        readForceField(ffPath(uc.files.forceField), &pd);
        uc.modify(&pd);
        files0.forceField = fileManager->getTemporaryFilePath("modified.xml");
        writeForceField(files0.forceField, &pd, false);
    }
    *fit = trainableNames(files0.forceField);
    ASSERT_FALSE(fit->empty());
    auto fc = new ForceComputer();
    fc->setKeepShells(false);
    fc->setGpuResident(gpu);
    *baseFiles = files0;
    const GaTestHelper original(1, *fit, uc.targets, files0, fc);
    ASSERT_FALSE(original.sii->optIndex().empty()) << "No parameters to train in " << uc.files.forceField;
    baseFiles->forceField = fileManager->getTemporaryFilePath("base.xml");
    writeValues(files0.forceField, original.sii->optIndex(), randomValues(original.sii),
                baseFiles->forceField);
}

/*! \brief Change the parameters one at a time, compared with evaluating them from scratch
 * \param[in] fileManager For temporary files
 * \param[in] label       The name of the case
 * \param[in] uc          The force field and molecules
 * \param[in] gpu         Whether to compute on the GPU
 * \param[in] tolerance   Relative tolerance
 */
void checkUpdates(gmx::test::TestFileManager *fileManager,
                  const std::string          &label,
                  const UpdateCase           &uc,
                  bool                        gpu,
                  double                      tolerance)
{
    // The shells start from the same positions each time, otherwise the
    // results depend on the evaluations before, see setKeepShells
    const auto makeForceComputer = [gpu]()
    {
        auto fc = new ForceComputer();
        fc->setKeepShells(false);
        fc->setGpuResident(gpu);
        return fc;
    };
    std::vector<std::string> fit;
    GaTestFiles              baseFiles;
    baseForceField(fileManager, uc, gpu, &fit, &baseFiles);
    ASSERT_FALSE(fit.empty());
    GaTestHelper incremental(1, fit, uc.targets, baseFiles, makeForceComputer());
    ASSERT_TRUE(incremental.msghandler->ok());
    auto *sii = incremental.sii;
    // The charges are only on the processor if it generates them, and
    // the processor updates those of all molecules
    const bool charges = !gpu;
    const NoHostSkip noSkip;
    auto values = parameterValues(sii);
    const auto before = evaluate(&incremental, values, {}, charges);
    EXPECT_GT(before.chi2, 0);
    // First each parameter is changed as in an MCMC step that is rejected,
    // which takes little time
    const auto         &optIndex = sii->optIndex();
    std::vector<double> probe(optIndex.size());
    std::vector<char>   probeChanged(optIndex.size(), 0);
    for (size_t k = 0; k < optIndex.size(); k++)
    {
        SCOPED_TRACE(gmx::formatString("parameter %zu %s", k, optIndex[k].name().c_str()));
        auto p = parameter(sii, k);
        ASSERT_TRUE(p != nullptr);
        probe[k]        = otherValue(*p);
        auto values1    = values;
        values1[k]      = probe[k];
        const auto tried      = evaluate(&incremental, values1, { static_cast<int>(k) }, charges);
        probeChanged[k] = resultChanged(tried, before);
        compare(evaluate(&incremental, values, { static_cast<int>(k) }, charges), before, tolerance);
    }
    // Then, for each kind of parameter, the first one that changed the
    // result, or the first one if none did, is compared with evaluating from
    // scratch, which takes longer. With ACT_TEST_ALL_PARAMETERS all are.
    // Since a mistake may also be that a change does not change the result,
    // whether a kind of parameter changes it is that of evaluating from scratch.
    static const bool             all = std::getenv("ACT_TEST_ALL_PARAMETERS") != nullptr;
    std::map<std::string, size_t> chosen;
    for (size_t k = 0; k < optIndex.size(); k++)
    {
        const auto kind = kindOf(optIndex[k]);
        const auto c    = chosen.find(kind);
        if (c == chosen.end())
        {
            chosen[kind] = k;
        }
        else if (!probeChanged[c->second] && probeChanged[k])
        {
            c->second = k;
        }
    }
    std::vector<size_t> toCompare;
    for (size_t k = 0; k < optIndex.size(); k++)
    {
        if (all || chosen[kindOf(optIndex[k])] == k)
        {
            toCompare.push_back(k);
        }
    }
    std::set<std::string> kinds, relevant;
    for (size_t k : toCompare)
    {
        const auto &oi = optIndex[k];
        SCOPED_TRACE(gmx::formatString("parameter %zu %s", k, oi.name().c_str()));
        kinds.insert(kindOf(oi));
        auto values1 = values;
        values1[k]   = probe[k];
        // All from scratch, with the changed force field read from a file
        auto files       = baseFiles;
        files.forceField = fileManager->getTemporaryFilePath(gmx::formatString("changed%zu.xml", k));
        writeValues(baseFiles.forceField, optIndex, values1, files.forceField);
        GaTestHelper fresh(1, fit, uc.targets, files, makeForceComputer());
        ASSERT_EQ(optIndex.size(), fresh.sii->optIndex().size());
        // The values as written in the file, of which only that of parameter k
        // differs, unless writing rounded others too
        auto changed = parameterValues(fresh.sii);
        std::set<int> which;
        for (size_t j = 0; j < changed.size(); j++)
        {
            if (changed[j] != values[j])
            {
                which.insert(j);
                EXPECT_TRUE(j == k || std::abs(changed[j] - values[j]) <= 1e-6*std::abs(values[j]))
                    << "parameter " << j << " was " << values[j] << " and is " << changed[j];
            }
        }
        ASSERT_EQ(1, which.count(k)) << "Parameter " << k << " did not change";
        const auto reference = evaluate(&fresh, changed, {}, charges);
        if (resultChanged(reference, before))
        {
            relevant.insert(kindOf(oi));
        }
        // As an MCMC step that is accepted
        compare(evaluate(&incremental, changed, which, charges), reference, tolerance);
        // The next step undoes it
        compare(evaluate(&incremental, values, which, charges), before, tolerance);
    }
    std::string irrelevant;
    for (const auto &kind : kinds)
    {
        if (relevant.count(kind) == 0)
        {
            irrelevant += " " + kind;
        }
    }
    printf("%s: %zu of %zu parameters compared with evaluating from scratch, %zu of %zu kinds change the result%s%s\n",
           label.c_str(), toCompare.size(), optIndex.size(), relevant.size(), kinds.size(),
           irrelevant.empty() ? "" : ", these do not:", irrelevant.c_str());
    // Without changes of the result nothing is tested
    EXPECT_FALSE(relevant.empty());
}

//! The force fields and molecules
std::map<std::string, UpdateCase> updateCases()
{
    const std::vector<eRMS> inter = { eRMS::Interaction, eRMS::Electrostatics, eRMS::Exchange,
                                      eRMS::Dispersion, eRMS::Induction };
    std::map<std::string, UpdateCase> cases;
    {
        // Bonded and non-bonded parameters of monomers, without shells
        UpdateCase uc;
        uc.targets = { eRMS::EPOT, eRMS::MU };
        cases["alcohols"] = uc;
    }
    {
        // Polarizable, with Wang-Buckingham and Gaussian charges, dimers
        UpdateCase uc;
        uc.files.forceField = "forcefields/alc-pol-wbh.xml";
        uc.files.molprop    = "molprop/booze-inter.xml";
        uc.files.selection  = "molprop/booze-inter.dat";
        uc.files.oneH       = false;
        uc.targets          = inter;
        cases["alc-pol-wbh"] = uc;
    }
    {
        // Lennard-Jones 14-7 with virtual sites
        UpdateCase uc;
        uc.files.forceField = "forcefields/4S-lj14-7-pg-hvdw.xml";
        uc.files.molprop    = "molprop/hf-hf.xml";
        uc.files.selection  = "molprop/hf-hf.dat";
        uc.files.oneH       = false;
        uc.targets          = inter;
        cases["hf-lj14-7-vsites"] = uc;
    }
    {
        // Polarizable, with virtual sites, with Gaussian charges and
        // Wang-Buckingham instead of the Slater charges and the generalized
        // Buckingham potential, which the GPU does not have. The charges of
        // the virtual sites are generated, such that the charge generation
        // depends on their parameters too.
        UpdateCase uc;
        uc.files.forceField = "forcefields/ACS-ps.xml";
        uc.modify           = [](ForceField *pd)
        {
            pd->setChargeDistribution(ChargeDistributionType::Gaussian);
            replaceVdw(pd, Potential::WANG_BUCKINGHAM);
            for (const std::string vs : { "v2f1", "v2f2", "v2f3" })
            {
                auto pt = pd->findParticleType(vs);
                ASSERT_TRUE(pt != nullptr) << vs;
                pt->setOption("acmtype", vs + "_z");
                pt->parameter("charge")->setMutability(Mutability::ACM);
            }
        };
        uc.files.molprop    = "molprop/hf-hf.xml";
        uc.files.selection  = "molprop/hf-hf.dat";
        uc.files.oneH       = false;
        uc.targets          = inter;
        cases["hf-pg-vsites"] = uc;
    }
    UpdateCase hf;
    hf.files.forceField = "forcefields/HF-LJ14-7.xml";
    hf.files.molprop    = "molprop/hf-hf.xml";
    hf.files.selection  = "molprop/hf-hf.dat";
    hf.files.oneH       = false;
    hf.targets          = inter;
    // The other combination rules, each with a potential for which it is
    // defined, for instance HogervorstSigma needs a gamma larger than 6
    const std::vector<std::pair<Potential, std::map<std::string, std::string>>> ruleSets = {
        { Potential::WANG_BUCKINGHAM, { { "sigma", "HogervorstSigma" }, { "epsilon", "HogervorstEpsilon" },
                                        { "gamma", "Arithmetic" } } },
        { Potential::LJ14_7, { { "sigma", "WaldmanSigma" }, { "epsilon", "WaldmanEpsilon" },
                               { "gamma", "Yang" }, { "delta", "InverseSquare" } } },
        { Potential::GENERALIZED_BUCKINGHAM, { { "rmin", "QiSigma" }, { "epsilon", "QiEpsilon" },
                                               { "gamma", "MasonGamma" }, { "delta", "Volumetric" } } },
        { Potential::LJ12_6, { { "sigma", "GeneralizedMean" }, { "epsilon", "HalgrenEpsilon" } } },
        { Potential::LJ14_7, { { "sigma", "Arithmetic" }, { "epsilon", "Geometric" },
                               { "gamma", "GeneralizedMean" }, { "delta", "Arithmetic" } } }
    };
    for (size_t i = 0; i < ruleSets.size(); i++)
    {
        UpdateCase uc = hf;
        auto pot      = ruleSets[i].first;
        const auto rules    = ruleSets[i].second;
        uc.modify     = [pot, rules](ForceField *pd)
        {
            replaceVdw(pd, pot);
            setCombinationRules(pd, rules);
        };
        cases[gmx::formatString("hf-rules%zu-%s", i, potentialToString(pot).c_str())] = uc;
    }
    // The other van der Waals potentials
    for (auto pot : { Potential::LJ12_6, Potential::LJ8_6, Potential::LJ12_6_4,
                      Potential::WANG_BUCKINGHAM, Potential::GENERALIZED_BUCKINGHAM,
                      Potential::BUCKINGHAM, Potential::TANG_TOENNIES, Potential::TT2b,
                      Potential::SLATER_ISA_TT })
    {
        UpdateCase uc = hf;
        uc.modify     = [pot](ForceField *pd) { replaceVdw(pd, pot); };
        cases["hf-" + potentialToString(pot)] = uc;
    }
    return cases;
}

/*! \brief Force fields with each of the potentials the GPU computes, see ProcessorMatchesGpu
 * The GPU trains force fields with all their potentials
 * on the GPU, so the van der Waals potentials are put into the polarizable
 * force field of alcohol dimers, and the bonded potentials into a
 * polarizable force field for alcohol monomers, replacing those of the
 * same kind.
 */
std::map<std::string, UpdateCase> gpuPotentialCases()
{
    const auto base = updateCases()["alc-pol-wbh"];
    std::map<std::string, UpdateCase> cases;
    cases["alc-pol-wbh"] = base;
    for (auto pot : { Potential::BUCKINGHAM, Potential::LJ8_6, Potential::LJ12_6_4,
                      Potential::SLATER_ISA, Potential::SLATER_ISA_TT, Potential::TT2b,
                      Potential::GENERALIZED_BUCKINGHAM })
    {
        UpdateCase uc = base;
        uc.modify     = [pot](ForceField *pd) { replaceVdw(pd, pot); };
        cases["alc-pol-" + potentialToString(pot)] = uc;
    }
    const std::vector<std::tuple<InteractionType, Potential, std::vector<NewParameter>(*)(const std::map<std::string, double> &)>> bonded = {
        { InteractionType::BONDS, Potential::QUARTIC_BONDS, quarticBond },
        { InteractionType::ANGLES, Potential::QUARTIC_ANGLES, quarticAngle },
        { InteractionType::ANGLES, Potential::UREY_BRADLEY_ANGLES, ureyBradleyAngle },
        { InteractionType::ANGLES, Potential::CROSS_BOND_ANGLES, crossBondAngle },
        { InteractionType::PROPER_DIHEDRALS, Potential::PROPER_DIHEDRALS, properDihedral }
    };
    // The bonded potentials do not change the interaction energies of rigid
    // dimers, so the monomers of the same alcohols, with the energies of
    // several conformations as target, of which only the parameters of the
    // bonded potential change
    UpdateCase monomers       = base;
    monomers.files.molprop    = "molprop/booze-mono.xml";
    monomers.files.selection  = "molprop/booze-mono.dat";
    monomers.targets          = { eRMS::EPOT };
    {
        // The forces on the atoms as a target too, which all parameters change
        UpdateCase uc = monomers;
        uc.targets    = { eRMS::EPOT, eRMS::Force2 };
        cases["alc-mono-forces"] = uc;
    }
    for (const auto &b : bonded)
    {
        UpdateCase uc    = monomers;
        const auto itype = std::get<0>(b);
        const auto pot   = std::get<1>(b);
        const auto make  = std::get<2>(b);
        uc.modify        = [itype, pot, make](ForceField *pd) { replaceBonded(pd, itype, pot, make); };
        uc.onlyKind      = interactionTypeToString(itype) + ":";
        cases["alc-mono-" + potentialToString(pot)] = uc;
    }
    {
        // A polarizable force field with virtual sites with a fixed angle
        // and distance on the hydrogens of water, instead of the symmetric
        // site in the plane of water, in dimers of water and an ion, of
        // which only the parameters of the sites change
        UpdateCase uc;
        uc.files.forceField = "forcefields/PG-pol-ions.xml";
        uc.files.molprop    = "molprop/ion-water.xml";
        uc.files.selection  = "molprop/ion-water.dat";
        uc.files.oneH       = false;
        uc.targets          = base.targets;
        uc.modify           = [](ForceField *pd)
        {
            auto      *forces = pd->forces();
            const auto old    = forces->find(InteractionType::VSITE3S);
            ASSERT_TRUE(forces->end() != old);
            ForceFieldParameterList fad(potentialToString(Potential::VSITE3FAD), CanSwap::No);
            const auto names = potentialToParameterName(Potential::VSITE3FAD);
            for (const auto &entry : old->second.parametersConst())
            {
                const Identifier id(InteractionType::VSITE3FAD, entry.first.id(), CanSwap::No);
                fad.addParameter(id, names[vsite3fadA],
                                 ForceFieldParameter("degree", 110, 0, 1, 90, 130, Mutability::Bounded, false, false));
                fad.addParameter(id, names[vsite3fadB],
                                 ForceFieldParameter("", 0.03, 0, 1, 0.01, 0.05, Mutability::Bounded, false, true));
            }
            forces->erase(old);
            (*forces)[InteractionType::VSITE3FAD] = fad;
        };
        uc.onlyKind         = interactionTypeToString(InteractionType::VSITE3FAD) + ":";
        cases["water-pg-VSITE3FAD"] = uc;    }
    {
        // Monomers with the energies of their conformations as target,
        // without dimers, of which the GPU computes the deviations too
        UpdateCase uc       = base;
        uc.files.molprop    = "molprop/booze-mono.xml";
        uc.files.selection  = "molprop/booze-mono.dat";
        uc.targets          = { eRMS::EPOT };
        cases["alc-mono-EPOT"] = uc;
    }
    {
        // A force field without shells, with energies and forces as targets
        UpdateCase uc;
        uc.targets = { eRMS::EPOT, eRMS::Force2 };
        cases["alcohols-nonpolarizable"] = uc;
    }
    return cases;
}

class ParameterUpdateTest : public ::testing::Test
{
protected:
    //! For the changed force fields
    gmx::test::TestFileManager fileManager_;
};

// Test: Changing one parameter of each kind in molecules that were
// evaluated before gives the result of evaluating them from scratch, on
// the processor. In double precision the results are the same up to
// rounding.
TEST_F(ParameterUpdateTest, OneAtATime)
{
    for (const auto &uc : updateCases())
    {
        SCOPED_TRACE(uc.first);
        checkUpdates(&fileManager_, uc.first, uc.second, false, GMX_DOUBLE ? 1e-10 : 1e-5);
    }
}

// Test: The same with the molecules on the GPU, where only the rows of the
// parameter tables that may have changed are made again
TEST_F(ParameterUpdateTest, OneAtATimeGpu)
{
    if (!gmx::test::gpuTestRuns(gpu::useGpu() && !GMX_DOUBLE, "no GPU or double precision"))
    {
        return;
    }
    // Only the polarizable force field, the GPU computes no others
    auto cases = updateCases();
    SCOPED_TRACE("alc-pol-wbh");
    checkUpdates(&fileManager_, "alc-pol-wbh", cases["alc-pol-wbh"], true, 1e-6);
}

/*! \brief Whether two sets of parameters are the same, bit for bit, where NaN equals NaN
 * Pairs of particle types with a zero epsilon get NaN from some combination
 * rules, such as 0/0 of HogervorstEpsilon, which the kernels leave out.
 * \param[in] a One
 * \param[in] b The other
 * \return whether they are the same
 */
bool sameParameters(const std::vector<double> &a, const std::vector<double> &b)
{
    if (a.size() != b.size())
    {
        return false;
    }
    for (size_t k = 0; k < a.size(); k++)
    {
        if (!(a[k] == b[k] || (std::isnan(a[k]) && std::isnan(b[k]))))
        {
            return false;
        }
    }
    return true;
}

//! \return the parameters as text, for messages
std::string parametersText(const std::vector<double> &p)
{
    std::string text;
    for (auto v : p)
    {
        text += gmx::formatString(" %.17g", v);
    }
    return text;
}

/*! \brief Compare the parameters of the topologies of the molecules with their recipes
 * Only the molecules for training, since evaluating them does not fill
 * the parameters of the others.
 * \param[in]    pd      The force field
 * \param[in]    mols    The molecules
 * \param[inout] recipes The recipes, made as needed, with the values of the force field
 * \param[inout] counts  The number of entries and type pairs compared
 */
void compareRecipes(const ForceField          *pd,
                    const std::vector<ACTMol> &mols,
                    ParameterRecipes          *recipes,
                    std::array<size_t, 2>     *counts)
{
    for (const auto &mol : mols)
    {
        if (mol.datasetType() != iMolSelect::Train)
        {
            continue;
        }
        std::vector<const Topology *> tops = { mol.topology() };
        for (const auto &ft : mol.fragmentHandler()->topologies())
        {
            tops.push_back(&ft);
        }
        for (const auto *top : tops)
        {
            for (const auto &entry : top->entries())
            {
                if (!pd->interactionPresent(entry.first))
                {
                    continue;
                }
                for (const auto &topentry : entry.second)
                {
                    int set = recipes->directSet(pd, entry.first, topentry->id());
                    ASSERT_GE(set, 0) << interactionTypeToString(entry.first) << " " << topentry->id().id();
                    const auto fromRecipe = recipes->evaluate(set);
                    EXPECT_TRUE(sameParameters(topentry->params(), fromRecipe))
                        << interactionTypeToString(entry.first) << " " << topentry->id().id()
                        << ": topology" << parametersText(topentry->params())
                        << ", recipe" << parametersText(fromRecipe);
                    (*counts)[0] += 1;
                }
            }
            for (auto itype : { InteractionType::VDW, InteractionType::VDWCORRECTION,
                                InteractionType::INDUCTIONCORRECTION })
            {
                const auto *pt = top->nonBondedPairs().pairTypes(itype);
                if (nullptr == pt)
                {
                    continue;
                }
                for (size_t t = 0; t < pt->ids.size(); t++)
                {
                    if (pt->ids[t].atoms().empty() || pt->params[t].empty())
                    {
                        continue;
                    }
                    int set = recipes->pairSet(pd, itype, pt->ids[t]);
                    ASSERT_GE(set, 0) << interactionTypeToString(itype) << " " << pt->ids[t].id();
                    const auto fromRecipe = recipes->evaluate(set);
                    EXPECT_TRUE(sameParameters(pt->params[t], fromRecipe))
                        << interactionTypeToString(itype) << " " << pt->ids[t].id()
                        << ": topology" << parametersText(pt->params[t])
                        << ", recipe" << parametersText(fromRecipe);
                    (*counts)[1] += 1;
                }
            }
        }
    }
}

// Test: The recipes of the parameters give exactly the parameters of the
// topologies, of the entries from the values of the force field and of the
// pairs of particle types from the combination rules, for all potentials
// and combination rules of the cases, also after the parameters change one
// at a time as in training. The GPU will compute the parameters with them.
TEST_F(ParameterUpdateTest, RecipesGiveTopologyParameters)
{
    for (const auto &uc : updateCases())
    {
        SCOPED_TRACE(uc.first);
        std::vector<std::string> fit;
        GaTestFiles              baseFiles;
        baseForceField(&fileManager_, uc.second, false, &fit, &baseFiles);
        auto fc = new ForceComputer();
        fc->setKeepShells(false);
        // The topologies of all molecules are updated
        const NoHostSkip noSkip;
        GaTestHelper     helper(1, fit, uc.second.targets, baseFiles, fc);
        auto            *sii    = helper.sii;
        auto             values = parameterValues(sii);
        (void) evaluate(&helper, values, {}, false);
        ParameterRecipes      recipes;
        std::array<size_t, 2> counts = { 0, 0 };
        compareRecipes(sii->forcefield(), helper.molgen->actmols(), &recipes, &counts);
        EXPECT_GT(counts[0], 0u);
        // Changes of the parameters one at a time, as accepted MCMC steps
        std::mt19937 gen(1995);
        std::uniform_int_distribution<size_t> pick(0, values.size() - 1);
        for (int step = 0; step < 10; step++)
        {
            size_t k = pick(gen);
            auto   p = parameter(sii, k);
            values[k] = otherValue(*p);
            (void) evaluate(&helper, values, { static_cast<int>(k) }, false);
            recipes.update();
            compareRecipes(sii->forcefield(), helper.molgen->actmols(), &recipes, &counts);
        }
        printf("%s: %zu entries and %zu pairs of particle types compared\n",
               uc.first.c_str(), counts[0], counts[1]);
    }
}

/*! \brief Write a force field with sigma in Angstrom and epsilon in kcal/mol
 * Only the parameters of the particle types are changed, from which those
 * of the pairs are made, with the same values in the units of the program.
 * \param[in] ffFile   The force field, with sigma in nm and epsilon in kJ/mol
 * \param[in] fileName The file to write
 */
void writeOtherUnits(const std::string &ffFile, const std::string &fileName)
{
    ForceField pd;
    readForceField(ffPath(ffFile), &pd);
    auto *vdw = pd.findForces(InteractionType::VDW);
    const std::map<std::string, std::pair<std::string, double>> units = {
        { "sigma", { "Angstrom", A2NM } }, { "epsilon", { "kcal/mol", CAL2JOULE } }
    };
    size_t nchanged = 0;
    for (auto &entry : *vdw->parametersNoRemoval())
    {
        if (entry.first.atoms().size() != 1)
        {
            continue;
        }
        for (auto &p : entry.second)
        {
            const auto u = units.find(p.first);
            if (u == units.end())
            {
                continue;
            }
            ASSERT_EQ(1.0, convertToGromacs(1.0, p.second.unit())) << p.first << " " << p.second.unit();
            double f    = u->second.second;
            p.second    = ForceFieldParameter(u->second.first, p.second.value()/f, 0, p.second.ntrain(),
                                              p.second.minimum()/f, p.second.maximum()/f,
                                              p.second.mutability(), true, p.second.nonNegative());
            nchanged += 1;
        }
    }
    ASSERT_GT(nchanged, 0u);
    writeForceField(fileName, &pd, false);
}

// Test: A force field with the van der Waals parameters of its particle
// types in other units, sigma in Angstrom and epsilon in kcal/mol, gives the
// same energies and objective function as with nm and kJ/mol. The pairs are
// made from the values in the units of the program. Before, the values as
// they are in the force field were combined, and taken to be in nm and kJ/mol.
TEST_F(ParameterUpdateTest, OtherUnitsOfVanDerWaals)
{
    // Lennard-Jones 14-7, of hydrogen fluoride dimers
    UpdateCase uc;
    uc.files.forceField = "forcefields/HF-LJ14-7.xml";
    uc.files.molprop    = "molprop/hf-hf.xml";
    uc.files.selection  = "molprop/hf-hf.dat";
    uc.files.oneH       = false;
    uc.targets          = { eRMS::Interaction, eRMS::Electrostatics, eRMS::Exchange,
                            eRMS::Dispersion, eRMS::Induction };
    const auto fit = trainableNames(uc.files.forceField);
    // Random values, such that the van der Waals energies are not zero
    auto native = uc.files;
    {
        const GaTestHelper original(1, fit, uc.targets, uc.files);
        native.forceField = fileManager_.getTemporaryFilePath("native.xml");
        writeValues(uc.files.forceField, original.sii->optIndex(), randomValues(original.sii),
                    native.forceField);
    }
    auto other       = native;
    other.forceField = fileManager_.getTemporaryFilePath("other-units.xml");
    writeOtherUnits(native.forceField, other.forceField);
    std::vector<Evaluation> results;
    for (const auto *files : { &native, &other })
    {
        auto         fc = new ForceComputer();
        fc->setKeepShells(false);
        GaTestHelper helper(1, fit, uc.targets, *files, fc);
        results.push_back(evaluate(&helper, parameterValues(helper.sii), {}, true));
    }
    EXPECT_GT(results[0].targets[eRMS::Dispersion], 0);
    EXPECT_GT(results[0].targets[eRMS::Exchange], 0);
    compare(results[1], results[0], 1e-10);
}

/*! \brief Whether the charge properties are needed for targets of a force field and molecules
 * \param[in]  files   The input files
 * \param[in]  targets The fitting targets with a weight
 * \param[out] chi2    The objective function
 * \return whether the charge properties are needed
 */
bool needChargeProperties(const GaTestFiles &files, const std::vector<eRMS> &targets, double *chi2)
{
    auto         fc = new ForceComputer();
    GaTestHelper helper(1, { "chi" }, targets, files, fc);
    auto         need = helper.fitnessComputer->needChargeProperties(helper.msghandler,
                                                                     helper.sii->fittingTargetsConst(iMolSelect::Train),
                                                                     iMolSelect::Train);
    *chi2 = evaluate(&helper, parameterValues(helper.sii), {}, false).chi2;
    return need;
}

//! \return the number of pairs of an interaction type of the molecules for training, intra- and intermolecular
size_t numberOfPairs(const std::vector<ACTMol> &mols, InteractionType itype = InteractionType::VDW)
{
    size_t n = 0;
    for (const auto &mol : mols)
    {
        if (mol.datasetType() == iMolSelect::Train)
        {
            n += mol.topology()->nonBondedPairs().range(itype).size();
        }
    }
    return n;
}

// Test: Pairs of particle types with a zero epsilon that cannot change,
// since the epsilons of both types are fixed, are left out of the pairs,
// with the same energies, as when those epsilons may be trained but are zero.
// In the polarizable force field these are the shells and the hydrogens.
TEST_F(ParameterUpdateTest, FixedZeroEpsilonLeftOut)
{
    GaTestFiles fixed;
    fixed.forceField = "forcefields/alc-pol-wbh.xml";
    fixed.molprop    = "molprop/booze-inter.xml";
    fixed.selection  = "molprop/booze-inter.dat";
    fixed.oneH       = false;
    // The same force field with the fixed epsilons bounded, but still zero
    auto   bounded = fixed;
    size_t nfixed  = 0;
    {
        ForceField pd;
        readForceField(ffPath(fixed.forceField), &pd);
        for (auto &entry : *pd.findForces(InteractionType::VDW)->parametersNoRemoval())
        {
            const auto eps = entry.second.find("epsilon");
            if (entry.first.atoms().size() == 1 && entry.second.end() != eps &&
                eps->second.mutability() == Mutability::Fixed && eps->second.value() == 0)
            {
                eps->second.setMutability(Mutability::Bounded);
                nfixed += 1;
            }
        }
        bounded.forceField = fileManager_.getTemporaryFilePath("bounded.xml");
        writeForceField(bounded.forceField, &pd, false);
    }
    ASSERT_GT(nfixed, 0u);
    const std::vector<eRMS> targets = { eRMS::Interaction, eRMS::Electrostatics, eRMS::Exchange,
                                        eRMS::Dispersion, eRMS::Induction };
    std::vector<Evaluation> results;
    std::vector<size_t>     npairs;
    for (const auto *files : { &fixed, &bounded })
    {
        auto fc = new ForceComputer();
        fc->setKeepShells(false);
        // Only the charges are trained, such that both have the same parameters
        GaTestHelper helper(1, { "chi" }, targets, *files, fc);
        results.push_back(evaluate(&helper, parameterValues(helper.sii), {}, true));
        npairs.push_back(numberOfPairs(helper.molgen->actmols()));
    }
    printf("Van der Waals pairs: %zu with fixed zero epsilons left out, %zu with them\n", npairs[0], npairs[1]);
    EXPECT_LT(npairs[0], npairs[1]);
    EXPECT_GT(npairs[0], 0u);
    compare(results[0], results[1], 0);
}

// Test: Particles whose charges are fixed at zero, such as the virtual
// sites of the hydrogen fluoride model, have no Coulomb pairs, with the same
// energies as when their charges may be trained but are zero.
TEST_F(ParameterUpdateTest, FixedZeroChargeLeftOut)
{
    GaTestFiles fixed;
    fixed.forceField = "forcefields/HF-LJ14-7.xml";
    fixed.molprop    = "molprop/hf-hf.xml";
    fixed.selection  = "molprop/hf-hf.dat";
    fixed.oneH       = false;
    auto   bounded = fixed;
    size_t nfixed  = 0;
    {
        ForceField pd;
        readForceField(ffPath(fixed.forceField), &pd);
        for (auto &pt : *pd.particleTypes())
        {
            if (pt.second.hasParameter("charge"))
            {
                auto q = pt.second.parameter("charge");
                if (q->mutability() == Mutability::Fixed && q->value() == 0)
                {
                    q->setMutability(Mutability::Bounded);
                    nfixed += 1;
                }
            }
        }
        bounded.forceField = fileManager_.getTemporaryFilePath("bounded-charges.xml");
        writeForceField(bounded.forceField, &pd, false);
    }
    ASSERT_GT(nfixed, 0u);
    const std::vector<eRMS> targets = { eRMS::Interaction, eRMS::Electrostatics, eRMS::Exchange,
                                        eRMS::Dispersion, eRMS::Induction };
    std::vector<Evaluation> results;
    std::vector<size_t>     npairs;
    for (const auto *files : { &fixed, &bounded })
    {
        auto fc = new ForceComputer();
        fc->setKeepShells(false);
        GaTestHelper helper(1, { "sigma" }, targets, *files, fc);
        results.push_back(evaluate(&helper, parameterValues(helper.sii), {}, true));
        npairs.push_back(numberOfPairs(helper.molgen->actmols(), InteractionType::ELECTROSTATICS));
    }
    printf("Coulomb pairs: %zu with fixed zero charges left out, %zu with them\n", npairs[0], npairs[1]);
    EXPECT_LT(npairs[0], npairs[1]);
    EXPECT_GT(npairs[0], 0u);
    EXPECT_GT(results[0].targets[eRMS::Electrostatics], 0);
    compare(results[0], results[1], 0);
}

/*! \brief The hydrogen fluoride dimer with its topology
 * \param[in] pd             The force field
 * \param[in] fromForceField Whether the charges will be those of the force field
 * \return The molecule
 */
ACTMol hydrogenFluoride(ForceField *pd, bool fromForceField)
{
    MsgHandler           msghandler;
    std::vector<MolProp> mps;
    MolPropRead(&msghandler, gmx::test::TestFileManager::getInputFilePath("molprop/hf-hf.xml").c_str(), &mps);
    for (auto &mp : mps)
    {
        if (mp.getMolname() == "hydrogen-fluoride#hydrogen-fluoride")
        {
            ACTMol mol;
            mol.Merge(&mp);
            mol.setChargesFromForceField(fromForceField);
            mol.GenerateTopology(&msghandler, pd, missingParameters::Error);
            EXPECT_TRUE(msghandler.ok());
            return mol;
        }
    }
    ADD_FAILURE() << "No hydrogen fluoride dimer";
    return ACTMol();
}

// Test: Charges that are given rather than taken from the force field, such
// as with -qcustom, may differ from those fixed at zero in the force field.
// Then the Coulomb pairs of those particles have to be kept, as they are if
// the molecule is told so before its topology is made, otherwise giving them
// a charge is an error rather than silently wrong energies.
TEST(ChargePropertiesTest, GivenChargesKeepCoulombPairs)
{
    ForceField pd;
    readForceField(gmx::test::TestFileManager::getInputFilePath("forcefields/HF-LJ14-7.xml"), &pd);
    auto fromForceField = hydrogenFluoride(&pd, true);
    auto given          = hydrogenFluoride(&pd, false);
    const auto &atoms   = given.atomsConst();
    ASSERT_GT(atoms.size(), 2u);
    // A charge for each particle, also for the virtual site
    std::vector<double> q(atoms.size(), 0.1);
    q[0] = -0.1*(atoms.size() - 1);
    const auto coulombPairs = [](const ACTMol &mol)
    {
        return mol.topology()->nonBondedPairs().range(InteractionType::ELECTROSTATICS).size();
    };
    EXPECT_LT(coulombPairs(fromForceField), coulombPairs(given));
    EXPECT_NO_THROW(given.setCharges(q));
    EXPECT_THROW(fromForceField.setCharges(q), gmx::InternalError);
}

// Test: The charge properties are only needed for the targets of the ESP
// and the multipoles if the molecules have data for them. Otherwise, as for
// the energies of the BFdb set with -fc_mu and -fc_quad, the targets add
// nothing, but kept the charges on the processor instead of the GPU.
TEST(ChargePropertiesTest, OnlyWithData)
{
    GaTestFiles booze;
    booze.forceField = "forcefields/alc-pol-wbh.xml";
    booze.molprop    = "molprop/booze-inter.xml";
    booze.selection  = "molprop/booze-inter.dat";
    booze.oneH       = false;
    double chi2Without = 0, chi2With = 0;
    EXPECT_FALSE(needChargeProperties(booze, { eRMS::Interaction }, &chi2Without));
    EXPECT_FALSE(needChargeProperties(booze, { eRMS::Interaction, eRMS::MU, eRMS::QUAD }, &chi2With));
    EXPECT_GT(chi2Without, 0);
    EXPECT_EQ(chi2Without, chi2With);
    // The alcohols have dipoles, quadrupoles and electrostatic potentials
    const GaTestFiles alcohols;
    double      chi2 = 0;
    EXPECT_TRUE(needChargeProperties(alcohols, { eRMS::EPOT, eRMS::MU }, &chi2));
    EXPECT_TRUE(needChargeProperties(alcohols, { eRMS::EPOT, eRMS::ESP }, &chi2));
    EXPECT_FALSE(needChargeProperties(alcohols, { eRMS::EPOT }, &chi2));
}

// Test: The rows of the parameter tables that the GPU makes from the recipes
// give the same objective function as those made on the processor, which
// ACT_GPU_RECIPE_ROWS=0 asks for, also when the parameters change. So do the
// moving shells and the virtual sites that the GPU makes from the recipes.
TEST_F(ParameterUpdateTest, RecipeRowsAsProcessorRowsGpu)
{
    if (!gmx::test::gpuTestRuns(gpu::useGpu() && !GMX_DOUBLE, "no GPU or double precision"))
    {
        return;
    }
    // With shells whose polarizabilities and charges change, and with
    // virtual sites whose parameters change
    for (const std::string label : { "alc-pol-wbh", "hf-pg-vsites" })
    {
        SCOPED_TRACE(label);
        const auto               uc = updateCases()[label];
        std::vector<std::string> fit;
        GaTestFiles              baseFiles;
        baseForceField(&fileManager_, uc, true, &fit, &baseFiles);
        std::vector<ForceComputer *> fcs;
        std::vector<GaTestHelper *>  helpers;
        for (int h = 0; h < 2; h++)
        {
            auto fc = new ForceComputer();
            fc->setKeepShells(false);
            fc->setGpuResident(true);
            fcs.push_back(fc);
            helpers.push_back(new GaTestHelper(1, fit, uc.targets, baseFiles, fc));
        }
        auto values = parameterValues(helpers[0]->sii);
        // Whether the GPU uses the recipes is decided at the first evaluation
        setenv("ACT_GPU_RECIPE_ROWS", "0", 1);
        auto onProcessor = evaluate(helpers[0], values, {}, false);
        unsetenv("ACT_GPU_RECIPE_ROWS");
        auto fromRecipes = evaluate(helpers[1], values, {}, false);
        compare(fromRecipes, onProcessor, 1e-12);
        std::mt19937 gen(1997);
        std::uniform_int_distribution<size_t> pick(0, values.size() - 1);
        // Each of a few parameters, otherwise some at random
        bool   each  = values.size() <= 20;
        size_t nstep = each ? values.size() : 10;
        for (size_t step = 0; step < nstep; step++)
        {
            SCOPED_TRACE(gmx::formatString("step %zu", step));
            size_t k  = each ? step : pick(gen);
            values[k] = otherValue(*parameter(helpers[0]->sii, k));
            onProcessor = evaluate(helpers[0], values, { static_cast<int>(k) }, false);
            fromRecipes = evaluate(helpers[1], values, { static_cast<int>(k) }, false);
            compare(fromRecipes, onProcessor, 1e-12);
        }
        EXPECT_FALSE(fcs[0]->gpuRecipeRows());
        EXPECT_TRUE(fcs[1]->gpuRecipeRows()) << "The GPU did not make the rows from the recipes";
        for (auto h : helpers)
        {
            delete h;
        }
    }
}

/*! \brief The processor and the GPU give the same objective function, see ProcessorMatchesGpu
 * \param[in] fileManager For temporary files
 * \param[in] label       The name of the case
 * \param[in] uc          The force field and molecules
 */
void processorMatchesGpu(gmx::test::TestFileManager *fileManager, const std::string &label,
                         const UpdateCase &uc)
{
    // Random values of the parameters to start from, as in checkUpdates
    std::vector<std::string> fit;
    GaTestFiles              baseFiles;
    baseForceField(fileManager, uc, false, &fit, &baseFiles);
    std::vector<ForceComputer *> fcs;
    std::vector<GaTestHelper *>  helpers;
    for (bool resident : { false, true })
    {
        auto fc = new ForceComputer();
        fc->setKeepShells(false);
        fc->setGpuResident(resident);
        // With the forces as a target the GPU computes those too
        fc->setGpuForces(resident);
        fcs.push_back(fc);
        helpers.push_back(new GaTestHelper(1, fit, uc.targets, baseFiles, fc));
    }
    const bool   forceTarget = std::find(uc.targets.begin(), uc.targets.end(), eRMS::Force2) != uc.targets.end();
    const size_t forceT      = Timings::instance().index("GPU resident forces");
    const double forceCalls  = Timings::instance().calls()[forceT];
    auto *sii    = helpers[0]->sii;
    auto  values = parameterValues(sii);
    ASSERT_EQ(values, parameterValues(helpers[1]->sii));
    // The parameters that the steps change
    std::vector<size_t> candidates;
    const auto         &optIndex = sii->optIndex();
    for (size_t k = 0; k < values.size(); k++)
    {
        if (uc.onlyKind.empty() || kindOf(optIndex[k]).rfind(uc.onlyKind, 0) == 0)
        {
            candidates.push_back(k);
        }
    }
    ASSERT_FALSE(candidates.empty()) << "No parameters of kind " << uc.onlyKind;
    std::mt19937        gen(2027);
    std::set<int>       changed;
    std::vector<double> beforeChange = values;
    size_t        nsteps = 20, ndiffer = 0;
    double        previous = 0;
    for (size_t step = 0; step <= nsteps; step++)
    {
        SCOPED_TRACE(gmx::formatString("step %zu", step));
        const auto onProcessor = evaluate(helpers[0], values, changed, false);
        const auto onGpu       = evaluate(helpers[1], values, changed, false);
        // The relaxation of the shells stops at a force tolerance, at which
        // the processor and the GPU differ a little. The induction is the
        // difference of large electrostatic energies, in which single
        // precision alone gives relative differences up to 1e-4 with
        // respect to double precision, also with relaxed shells that
        // converged to a much smaller force (water and ions with VSITE3FAD
        // sites, issue 1758). The processor and the GPU round differently.
        compare(onGpu, onProcessor, 1e-4, { { eRMS::Induction, 3e-4 } });
        if (step > 0 && onProcessor.chi2 != previous)
        {
            ndiffer += 1;
        }
        previous = onProcessor.chi2;
        // The next step undoes the last change, as when it is rejected, or
        // changes another parameter
        if (step % 2 == 1)
        {
            values = beforeChange;
        }
        else
        {
            std::uniform_int_distribution<size_t> pick(0, candidates.size() - 1);
            size_t k     = candidates[pick(gen)];
            auto   p     = parameter(sii, k);
            std::uniform_real_distribution<double> value(p->minimum(), p->maximum());
            beforeChange = values;
            values[k]    = value(gen);
            changed      = { static_cast<int>(k) };
        }
    }
    printf("%s: %zu steps compared, changing %zu%s%s parameters, the objective function changed in %zu, the GPU %s\n",
           label.c_str(), nsteps + 1, candidates.size(), uc.onlyKind.empty() ? "" : " ",
           uc.onlyKind.c_str(), ndiffer,
           fcs[1]->gpuRecipeRows() ? "computed the force field" : "did not compute the force field");
    // Without changes nothing was compared
    EXPECT_GT(ndiffer, nsteps/4);
    // The GPU computed the whole force field, all its potentials have kernels
    EXPECT_TRUE(fcs[1]->gpuRecipeRows()) << "The GPU did not compute the force field";
    if (forceTarget)
    {
        // and the forces, in every evaluation
        EXPECT_LE(forceCalls + nsteps, Timings::instance().calls()[forceT]) << "The GPU did not compute the forces";
    }
    for (auto h : helpers)
    {
        delete h;
    }
}

// Test: The processor and the GPU give the same objective function for the
// same sequence of parameters, as the MCMC steps of a training, within
// single precision. The sequence is fixed, a random walk in which half of
// the steps are undone as when they are rejected, since the Metropolis
// criterion could take other decisions on the processor and the GPU when
// two values of the objective function are nearly the same.
TEST_F(ParameterUpdateTest, ProcessorMatchesGpu)
{
    if (!gmx::test::gpuTestRuns(gpu::useGpu() && !GMX_DOUBLE, "no GPU or double precision"))
    {
        return;
    }
    for (const auto &c : gpuPotentialCases())
    {
        SCOPED_TRACE(c.first);
        processorMatchesGpu(&fileManager_, c.first, c.second);
    }
}

/*! \brief Skipping the molecules whose parameters did not change gives the same as computing all
 * On the processor, see ACMFitnessComputer::hostSkipCandidate. Steps as
 * in processorMatchesGpu: a random parameter changes, then the change is
 * undone as in a rejected Monte Carlo step, for which the deviations kept
 * of the parameters before are used.
 * \param[in] fileManager For temporary files
 * \param[in] uc          The force field and molecules
 */
void hostSkipMatches(gmx::test::TestFileManager *fileManager, const UpdateCase &uc)
{
    // The Coulomb interactions on the processor, not on the GPU if there
    // is one, for which it depends on the molecules computed together
    const size_t minimumWork = setGpuMinimumWork(std::numeric_limits<size_t>::max());
    std::vector<std::string> fit;
    GaTestFiles              baseFiles;
    baseForceField(fileManager, uc, false, &fit, &baseFiles);
    std::vector<GaTestHelper *> helpers;
    for (int h = 0; h < 2; h++)
    {
        auto fc = new ForceComputer();
        fc->setGpuResident(false);
        helpers.push_back(new GaTestHelper(1, fit, uc.targets, baseFiles, fc));
    }
    auto               *sii    = helpers[0]->sii;
    auto                values = parameterValues(sii);
    std::vector<size_t> candidates(values.size());
    std::iota(candidates.begin(), candidates.end(), 0);
    std::mt19937        gen(1756);
    std::set<int>       changed;
    std::vector<double> beforeChange = values;
    const size_t        nsteps       = 30;
    for (size_t step = 0; step <= nsteps; step++)
    {
        SCOPED_TRACE(gmx::formatString("step %zu", step));
        Evaluation all;
        {
            const NoHostSkip noSkip;
            all = evaluate(helpers[0], values, changed, false);
        }
        const auto skipping = evaluate(helpers[1], values, changed, false);
        compare(skipping, all, 0);
        if (step % 2 == 1)
        {
            changed = { };
            for (size_t k = 0; k < values.size(); k++)
            {
                if (values[k] != beforeChange[k])
                {
                    changed.insert(static_cast<int>(k));
                }
            }
            values = beforeChange;
        }
        else
        {
            std::uniform_int_distribution<size_t> pick(0, candidates.size() - 1);
            size_t k     = candidates[pick(gen)];
            auto   p     = parameter(sii, k);
            std::uniform_real_distribution<double> value(p->minimum(), p->maximum());
            beforeChange = values;
            values[k]    = value(gen);
            changed      = { static_cast<int>(k) };
        }
    }
    EXPECT_EQ(0U, helpers[0]->fitnessComputer->hostSkipped());
    EXPECT_GT(helpers[1]->fitnessComputer->hostSkipped(), 0U) << "No molecule was skipped";
    for (auto h : helpers)
    {
        delete h;
    }
    (void) setGpuMinimumWork(minimumWork);
}

// Test: The processor skips the molecules whose parameters did not change,
// with the same results as when it computes all, for monomers with their
// energies and forces, their dipoles and quadrupoles or their electrostatic
// potentials as targets and for dimers with virtual sites and several van der
// Waals potentials with their interaction energies
TEST_F(ParameterUpdateTest, HostSkipMatchesAll)
{
    auto cases = updateCases();
    {
        SCOPED_TRACE("alcohols with forces");
        auto uc    = cases["alcohols"];
        uc.targets = { eRMS::EPOT, eRMS::Force2 };
        hostSkipMatches(&fileManager_, uc);
    }
    {
        SCOPED_TRACE("alcohols with multipoles");
        auto uc    = cases["alcohols"];
        uc.targets = { eRMS::MU, eRMS::QUAD };
        hostSkipMatches(&fileManager_, uc);
    }
    {
        SCOPED_TRACE("alcohols with energies and multipoles");
        auto uc    = cases["alcohols"];
        uc.targets = { eRMS::EPOT, eRMS::MU, eRMS::QUAD };
        hostSkipMatches(&fileManager_, uc);
    }
    {
        SCOPED_TRACE("alcohols with the electrostatic potential");
        auto uc    = cases["alcohols"];
        uc.targets = { eRMS::ESP };
        hostSkipMatches(&fileManager_, uc);
    }
    {
        SCOPED_TRACE("alcohols with energies, dipoles and the electrostatic potential");
        auto uc    = cases["alcohols"];
        uc.targets = { eRMS::EPOT, eRMS::MU, eRMS::ESP };
        hostSkipMatches(&fileManager_, uc);
    }
    for (const std::string label : { "hf-lj14-7-vsites", "hf-TT2b", "hf-rules3-LJ12_6" })
    {
        SCOPED_TRACE(label);
        ASSERT_TRUE(cases.find(label) != cases.end()) << label;
        hostSkipMatches(&fileManager_, cases[label]);
    }
}

// Test: An evaluation in which a displacement of a shell is not a number
// fails without ending the program: its chi squared is infinite, which
// rejects the step (issue 1701). The parameters from before then give the
// result from before. On the processor, and on the GPU if there is one.
// The force field cannot have a parameter that is not a number, so the
// relaxation is told to fail, see ForceComputer::failNextRelaxation.
TEST_F(ParameterUpdateTest, NonFiniteEvaluationFails)
{
    const auto               uc = updateCases()["alc-pol-wbh"];
    std::vector<std::string> fit;
    GaTestFiles              baseFiles;
    baseForceField(&fileManager_, uc, false, &fit, &baseFiles);
    std::vector<bool> resident = { false };
    if (gpu::useGpu() && !GMX_DOUBLE)
    {
        resident.push_back(true);
    }
    for (bool onGpu : resident)
    {
        SCOPED_TRACE(onGpu ? "GPU" : "processor");
        ForceComputer fc;
        fc.setKeepShells(false);
        fc.setGpuResident(onGpu);
        GaTestHelper helper(1, fit, uc.targets, baseFiles, &fc);
        auto        *sii    = helper.sii;
        const auto   values = parameterValues(sii);
        size_t       k      = values.size();
        for (size_t i = 0; i < values.size() && k == values.size(); i++)
        {
            if (kindOf(sii->optIndex()[i]) == "POLARIZATION:alpha")
            {
                k = i;
            }
        }
        ASSERT_LT(k, values.size()) << "No polarizability to train";
        const std::set<int> changed = { static_cast<int>(k) };
        const auto before = evaluate(&helper, values, {}, false);
        ASSERT_TRUE(std::isfinite(before.chi2));
        EXPECT_EQ(0u, helper.fitnessComputer->numFailed());
        // A step that changes a polarizability
        auto step = values;
        step[k]   = otherValue(*parameter(sii, k));
        fc.failNextRelaxation();
        Evaluation failed;
        try
        {
            failed = evaluate(&helper, step, changed, false);
        }
        catch (const std::exception &ex)
        {
            FAIL() << "The evaluation threw: " << ex.what();
        }
        EXPECT_TRUE(std::isinf(failed.chi2) && failed.chi2 > 0) << failed.chi2;
        EXPECT_EQ(1u, helper.fitnessComputer->numFailed());
        // The parameters from before, as after a rejected step
        const auto after = evaluate(&helper, values, changed, false);
        compare(after, before, GMX_DOUBLE ? 1e-10 : 1e-5);
        EXPECT_EQ(1u, helper.fitnessComputer->numFailed());
        if (onGpu)
        {
            EXPECT_TRUE(fc.gpuRecipeRows()) << "The GPU did not compute the force field";
        }
    }
}

} // namespace

} // namespace alexandria
