/*
 * This source file is part of the Alexandria program.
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
 * Exact redundancy of force field parameters for a training set.
 *
 * Some parameters change the training observables only in a fixed
 * combination with others, see
 * https://github.com/AlexandriaChemistry/ACT/issues/1748
 * - The additive constants of the bonded potentials (bondenergy, D0, c0 of
 *   Fourier dihedrals, ...) only shift the absolute energy of a compound by
 *   the sum of the constants of its interactions. Differences of energies,
 *   such as interaction energies, do not depend on them at all.
 * - The charges of the ACM algorithms depend on the electronegativities
 *   chi and the corrections delta_chi of the bonds (SQE) only through
 *   chi_i + sum_b (+-delta_chi_b) of each atom, up to a constant for each
 *   fragment.
 * - The SQE charges depend on the hardness eta and the delta_eta of the
 *   bonds through the matrix of the bonds and its right hand side. The
 *   hardness of an atom with a single bond, for instance, appears only
 *   together with the delta_eta of its bond.
 * All three are linear in the parameters, so the redundant combinations
 * follow exactly from the topologies of the training set. This code
 * needs a light description of those topologies only, which the programs
 * make from their compounds.
 * \author David van der Spoel <david.vanderspoel@icm.uu.se>
 */

#ifndef ACT_PARAMETER_REDUNDANCY_H
#define ACT_PARAMETER_REDUNDANCY_H

#include <functional>
#include <map>
#include <set>
#include <string>
#include <utility>
#include <vector>

#include "act/basics/identifier.h"
#include "act/basics/interactiontype.h"
#include "act/utility/jsontree.h"

namespace alexandria
{

class ForceField;

//! \brief One parameter of a force field
struct ParameterKey
{
    //! The interaction type, ELECTRONEGATIVITYEQUALIZATION for chi and eta
    InteractionType itype = InteractionType::BONDS;
    //! The identifier of the parameter list
    Identifier      id;
    //! The name of the parameter, e.g. bondenergy or chi
    std::string     name;
};

//! \brief Order of parameter keys, interaction type first
bool operator<(const ParameterKey &a, const ParameterKey &b);

//! \brief Equality of parameter keys
bool operator==(const ParameterKey &a, const ParameterKey &b);

//! \return the key as text, e.g. "BONDS c3_b~h_b bondenergy"
std::string parameterKeyToString(const ParameterKey &key);

/*! \brief A fragment whose charges are generated, as the ACM algorithms see it
 * One is enough for fragments with the same topology.
 */
struct RedundancyFragment
{
    //! \brief A bond with a bond charge correction (SQE)
    struct Bond
    {
        //! The first atom
        size_t     ai   = 0;
        //! The second atom
        size_t     aj   = 0;
        //! The identifier of the bond charge correction
        Identifier bcc;
        //! The factor of delta_chi, -1 if bcc has the atoms swapped
        int        sign = 1;
    };
    //! The total charge
    int                     charge = 0;
    //! The ACM type of each atom with a generated charge
    std::vector<Identifier> acm;
    //! The bonds, empty unless the charges are made with SQE
    std::vector<Bond>       bonds;
};

/*! \brief The energy constants of a compound
 * One for each compound in the training set that has bonded interactions.
 */
struct RedundancyCompound
{
    //! The sum of the coefficients (sign times number) of each constant
    std::map<ParameterKey, double> constants;
    //! Whether its absolute energy is trained, rather than differences
    bool                           absoluteEnergy = false;
};

//! \brief What to analyse
struct RedundancyOptions
{
    //! Names of the parameters that are trained, empty for all
    std::set<std::string> fit;
    //! Relative tolerance for a linear dependence
    double                tolerance = 1e-8;
    /*! Whether an existing parameter is trained. If set, this decides
     * instead of the mutability and fit.
     */
    std::function<bool(const ParameterKey &)> trained;
};

//! \brief The kind of a redundancy
enum class RedundancyKind
{
    //! Additive constants of the bonded energies
    EnergyConstant,
    //! chi and delta_chi
    Electronegativity,
    //! eta and delta_eta
    Hardness
};

//! \return a name for the kind of a redundancy
const char *redundancyKindName(RedundancyKind kind);

/*! \brief A direction in which the observables do not change
 * Changing the parameter fixed by d and each of the others by -c d,
 * with c its coefficient, leaves all training observables the same.
 * Hence the fixed parameter can be fixed without loss.
 */
struct NullDirection
{
    //! What kind of parameters
    RedundancyKind                               kind = RedundancyKind::EnergyConstant;
    //! The parameter that can be fixed
    ParameterKey                                 fixed;
    //! The other parameters of the combination and their coefficients
    std::vector<std::pair<ParameterKey, double>> others;
    /*! Only for the hardness: the direction is exact for neutral fragments,
     * charged fragments determine it, but only through the reference
     * charge, total charge divided by the number of atoms, of SQE.
     */
    bool                                         weak = false;
};

//! \brief The result of the analysis
struct RedundancyReport
{
    //! Trained constants on which no training observable depends
    std::vector<ParameterKey>  undetermined;
    //! Redundant combinations, one parameter of each can be fixed
    std::vector<NullDirection> directions;
    //! The number of trained parameters of each kind that were analysed
    std::map<RedundancyKind, size_t> nparameters;
};

/*! \brief Find the redundant parameters
 * A parameter is trained if it is mutable and its name is in options.fit
 * or options.fit is empty. Within each kind, the parameters are taken in
 * an order of preference and one that depends on the ones before is
 * reported as redundant:
 * - bonds before angles before dihedrals, so that the c0 of Fourier
 *   dihedrals rather than the bond energies are fixed,
 * - delta_chi before chi, chi in order of increasing number of atoms,
 *   so that the chi of the most frequent type is fixed,
 * - delta_eta before eta, so that the eta of atoms with a single bond is
 *   fixed rather than the delta_eta of their bonds.
 * \param[in] pd        The force field
 * \param[in] fragments The fragments whose charges are generated
 * \param[in] compounds The compounds with bonded interactions
 * \param[in] options   What to analyse
 * \return the report
 */
RedundancyReport analyseRedundancy(const ForceField                      &pd,
                                   const std::vector<RedundancyFragment> &fragments,
                                   const std::vector<RedundancyCompound> &compounds,
                                   const RedundancyOptions               &options);

/*! \brief The key of the energy constant of an interaction
 * \param[in]  pd    The force field
 * \param[in]  itype The interaction type
 * \param[in]  id    The identifier of the interaction
 * \param[out] key   The parameter
 * \param[out] sign  Whether it is added (+1) or subtracted (-1)
 * \return whether the potential of itype has an energy constant
 */
bool energyConstantKey(const ForceField &pd,
                       InteractionType   itype,
                       const Identifier &id,
                       ParameterKey     *key,
                       int              *sign);

/*! \brief Fix the parameters that the report proposes, at their values
 * \param[inout] pd     The force field
 * \param[in]    report The report
 * \return the number of parameters that were fixed
 */
size_t fixRedundantParameters(ForceField *pd, const RedundancyReport &report);

/*! \brief Move along a null direction such that the fixed parameter gets a value
 * Nothing changes if a parameter would leave its bounds.
 * \param[inout] pd    The force field
 * \param[in]    dir   The direction
 * \param[in]    value The new value of dir.fixed
 * \return whether the parameters were changed
 */
bool moveAlongNullDirection(ForceField *pd, const NullDirection &dir, double value);

/*! \brief The report as text
 * \param[in] report The report
 * \return lines of text
 */
std::string redundancyReportToString(const RedundancyReport &report);

/*! \brief The report in JSON
 * The number of trained parameters of each kind, the undetermined ones
 * and the redundant ones with the combination they have the same effect
 * as, for programs that show it.
 * \param[in] report The report
 * \return the element "redundancy"
 */
JsonTree redundancyReportToJson(const RedundancyReport &report);

} // namespace alexandria

#endif
