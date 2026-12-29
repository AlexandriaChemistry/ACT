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

#include "actpre.h"

#include <cstddef>
#include <vector>

#include "act/basics/interactiontype.h"
#include "coords_energy.h"

namespace alexandria
{

bool qmReference(const ACTEnergyMap &eMap,
                 InteractionType     itype,
                 bool                sepIndCorr,
                 double             *eqm)
{
    auto itICorr = InteractionType::INDUCTIONCORRECTION;
    std::vector<InteractionType> terms;
    switch (itype)
    {
    case InteractionType::ALLELEC:
        terms = { InteractionType::ELECTROSTATICS, InteractionType::INDUCTION, itICorr };
        break;
    case InteractionType::EXCHIND:
        terms = { InteractionType::EXCHANGE, InteractionType::INDUCTION, itICorr };
        break;
    case InteractionType::EXCHDISP:
        terms = { InteractionType::EXCHANGE, InteractionType::DISPERSION };
        break;
    case InteractionType::INDUCTION:
        if (sepIndCorr)
        {
            terms = { itype };
        }
        else
        {
            // The ACT induction includes the induction correction
            terms = { itype, itICorr };
        }
        break;
    default:
        terms = { itype };
    }
    *eqm         = 0;
    size_t found = 0;
    for(auto t : terms)
    {
        const auto ee = eMap.find(t);
        if (eMap.end() != ee && ee->second.haveQM())
        {
            *eqm  += ee->second.eqm();
            found += 1;
        }
        else if (t == itICorr && !sepIndCorr && terms.size() > 1)
        {
            // Allowed to be missing
            found += 1;
        }
    }
    return found == terms.size();
}

} // namespace alexandria
