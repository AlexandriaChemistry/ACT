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
 * Tests of the QM reference for the terms of the interaction energy.
 * \author David van der Spoel <david.vanderspoel@icm.uu.se>
 */

#include "actpre.h"

#include <gtest/gtest.h>
#include <initializer_list>
#include <utility>

#include "act/basics/interactiontype.h"
#include "act/topology/coords_energy.h"

namespace alexandria
{

namespace
{

//! The terms that are a QM observable each, with distinct energies
const std::initializer_list<std::pair<InteractionType, double>> allObservables = {
    { InteractionType::EPOT,                -10.0 },
    { InteractionType::ELECTROSTATICS,      -20.0 },
    { InteractionType::INDUCTION,            -3.0 },
    { InteractionType::INDUCTIONCORRECTION,  -0.5 },
    { InteractionType::DISPERSION,           -7.0 },
    { InteractionType::EXCHANGE,             20.5 }
};

//! The terms that are sums of QM observables
const std::initializer_list<InteractionType> sums = {
    InteractionType::ALLELEC, InteractionType::EXCHIND, InteractionType::EXCHDISP
};

/*! \brief QM energies of one structure
 * \param[in] without Observables to leave out
 * \return the map
 */
ACTEnergyMap qmEnergies(std::initializer_list<InteractionType> without = {})
{
    ACTEnergyMap eMap;
    for(const auto &obs : allObservables)
    {
        bool skip = false;
        for(const auto w : without)
        {
            skip = skip || (w == obs.first);
        }
        if (!skip)
        {
            eMap[obs.first].setQM(obs.second);
        }
    }
    return eMap;
}

/*! \brief Check that a term has a reference with the expected energy
 * \param[in] eMap       The QM energies
 * \param[in] itype      The term
 * \param[in] sepIndCorr Whether the induction correction is separate
 * \param[in] expected   The expected reference
 */
void expectReference(const ACTEnergyMap &eMap,
                     InteractionType     itype,
                     bool                sepIndCorr,
                     double              expected)
{
    double eqm = 1e6;
    EXPECT_TRUE(qmReference(eMap, itype, sepIndCorr, &eqm))
        << interactionTypeToString(itype) << " separate " << sepIndCorr;
    EXPECT_DOUBLE_EQ(expected, eqm)
        << interactionTypeToString(itype) << " separate " << sepIndCorr;
}

/*! \brief Check that a term has no reference
 * \param[in] eMap       The QM energies
 * \param[in] itype      The term
 * \param[in] sepIndCorr Whether the induction correction is separate
 */
void expectNoReference(const ACTEnergyMap &eMap,
                       InteractionType     itype,
                       bool                sepIndCorr)
{
    double eqm = 1e6;
    EXPECT_FALSE(qmReference(eMap, itype, sepIndCorr, &eqm))
        << interactionTypeToString(itype) << " separate " << sepIndCorr;
}

// Test: With all the observables each term has a reference. The induction
// includes the induction correction if that is not separate.
TEST(QmReferenceTest, AllObservables)
{
    const auto eMap = qmEnergies();
    for(const bool sep : { false, true })
    {
        expectReference(eMap, InteractionType::EPOT, sep, -10.0);
        expectReference(eMap, InteractionType::ELECTROSTATICS, sep, -20.0);
        expectReference(eMap, InteractionType::DISPERSION, sep, -7.0);
        expectReference(eMap, InteractionType::EXCHANGE, sep, 20.5);
        expectReference(eMap, InteractionType::INDUCTIONCORRECTION, sep, -0.5);
        expectReference(eMap, InteractionType::ALLELEC, sep, -23.5);
        expectReference(eMap, InteractionType::EXCHIND, sep, 17.0);
        expectReference(eMap, InteractionType::EXCHDISP, sep, 13.5);
    }
    expectReference(eMap, InteractionType::INDUCTION, true, -3.0);
    expectReference(eMap, InteractionType::INDUCTION, false, -3.5);
}

// Test: A structure with the interaction energy only, as in data sets
// without an energy decomposition, has no reference for any other term.
// In particular the reference is not zero.
TEST(QmReferenceTest, InteractionEnergyOnly)
{
    ACTEnergyMap eMap;
    eMap[InteractionType::EPOT].setQM(-10.0);
    for(const bool sep : { false, true })
    {
        expectReference(eMap, InteractionType::EPOT, sep, -10.0);
        for(const auto &obs : allObservables)
        {
            if (InteractionType::EPOT != obs.first)
            {
                expectNoReference(eMap, obs.first, sep);
            }
        }
        for(const auto itype : sums)
        {
            expectNoReference(eMap, itype, sep);
        }
    }
}

// Test: Without any QM energy no term has a reference
TEST(QmReferenceTest, NoObservables)
{
    const ACTEnergyMap eMap;
    for(const bool sep : { false, true })
    {
        for(const auto &obs : allObservables)
        {
            expectNoReference(eMap, obs.first, sep);
        }
        for(const auto itype : sums)
        {
            expectNoReference(eMap, itype, sep);
        }
    }
}

// Test: An energy that was not set is not a reference
TEST(QmReferenceTest, EnergyWithoutQM)
{
    auto eMap = qmEnergies({ InteractionType::ELECTROSTATICS });
    // An entry with an ACT energy only
    eMap[InteractionType::ELECTROSTATICS].setACT(-19.0);
    for(const bool sep : { false, true })
    {
        expectNoReference(eMap, InteractionType::ELECTROSTATICS, sep);
        expectNoReference(eMap, InteractionType::ALLELEC, sep);
        expectReference(eMap, InteractionType::EXCHANGE, sep, 20.5);
    }
}

// Test: The induction correction may be missing from a sum, and from the
// induction, if it is not separate. As a term of its own it has no
// reference then.
TEST(QmReferenceTest, WithoutInductionCorrection)
{
    const auto eMap = qmEnergies({ InteractionType::INDUCTIONCORRECTION });
    expectReference(eMap, InteractionType::INDUCTION, false, -3.0);
    expectReference(eMap, InteractionType::ALLELEC, false, -23.0);
    expectReference(eMap, InteractionType::EXCHIND, false, 17.5);
    expectNoReference(eMap, InteractionType::INDUCTIONCORRECTION, false);
    // If it is separate the sums need it
    expectReference(eMap, InteractionType::INDUCTION, true, -3.0);
    expectNoReference(eMap, InteractionType::ALLELEC, true);
    expectNoReference(eMap, InteractionType::EXCHIND, true);
    expectNoReference(eMap, InteractionType::INDUCTIONCORRECTION, true);
    // The sum without induction does not depend on it
    for(const bool sep : { false, true })
    {
        expectReference(eMap, InteractionType::EXCHDISP, sep, 13.5);
    }
}

// Test: No other observable may be missing from a sum, whether or not the
// induction correction is separate
TEST(QmReferenceTest, SumsNeedAllOtherObservables)
{
    for(const bool sep : { false, true })
    {
        {
            const auto eMap = qmEnergies({ InteractionType::ELECTROSTATICS });
            expectNoReference(eMap, InteractionType::ELECTROSTATICS, sep);
            expectNoReference(eMap, InteractionType::ALLELEC, sep);
            expectReference(eMap, InteractionType::EXCHIND, sep, 17.0);
            expectReference(eMap, InteractionType::EXCHDISP, sep, 13.5);
        }
        {
            const auto eMap = qmEnergies({ InteractionType::INDUCTION });
            // The induction correction alone is not the induction
            expectNoReference(eMap, InteractionType::INDUCTION, sep);
            expectNoReference(eMap, InteractionType::ALLELEC, sep);
            expectNoReference(eMap, InteractionType::EXCHIND, sep);
            expectReference(eMap, InteractionType::EXCHDISP, sep, 13.5);
        }
        {
            const auto eMap = qmEnergies({ InteractionType::EXCHANGE });
            expectNoReference(eMap, InteractionType::EXCHANGE, sep);
            expectNoReference(eMap, InteractionType::EXCHIND, sep);
            expectNoReference(eMap, InteractionType::EXCHDISP, sep);
            expectReference(eMap, InteractionType::ALLELEC, sep, -23.5);
        }
        {
            const auto eMap = qmEnergies({ InteractionType::DISPERSION });
            expectNoReference(eMap, InteractionType::DISPERSION, sep);
            expectNoReference(eMap, InteractionType::EXCHDISP, sep);
            expectReference(eMap, InteractionType::EXCHIND, sep, 17.0);
        }
        {
            // Two observables missing, of which one the induction correction
            const auto eMap = qmEnergies({ InteractionType::ELECTROSTATICS,
                                           InteractionType::INDUCTIONCORRECTION });
            expectNoReference(eMap, InteractionType::ALLELEC, sep);
        }
    }
}

// Test: A term that is not a QM observable has no reference
TEST(QmReferenceTest, TermsWithoutObservable)
{
    const auto eMap = qmEnergies();
    for(const bool sep : { false, true })
    {
        for(const auto itype : { InteractionType::BONDS, InteractionType::ANGLES,
                                 InteractionType::POLARIZATION })
        {
            expectNoReference(eMap, itype, sep);
        }
    }
}

} // namespace

} // namespace alexandria
