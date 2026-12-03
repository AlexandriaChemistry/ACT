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
 * Implements the description of a training set for the analysis of
 * parameter redundancy.
 * \author David van der Spoel <david.vanderspoel@icm.uu.se>
 */

#include <map>

#include "act/basics/chargemodel.h"
#include "act/basics/interactiontype.h"
#include "act/basics/mutability.h"
#include "act/forcefield/forcefield.h"
#include "act/forcefield/forcefield_parameter.h"
#include "act/forcefield/forcefield_parameterlist.h"
#include "act/forcefield/particletype.h"
#include "act/topology/actmol.h"
#include "act/topology/fragmenthandler.h"
#include "act/topology/topology.h"
#include "gromacs/utility/stringutil.h"
#include "redundancy_input.h"

namespace alexandria
{

std::vector<RedundancyFragment> redundancyFragments(const ForceField &pd, const ACTMol &mol)
{
    const auto eem = InteractionType::ELECTRONEGATIVITYEQUALIZATION;
    const auto bcc = InteractionType::BONDCORRECTIONS;
    const bool sqe = (pd.chargeGenerationAlgorithm() == ChargeGenerationAlgorithm::SQE &&
                      pd.interactionPresent(bcc));
    std::vector<RedundancyFragment> frags;
    const auto *fh = mol.fragmentHandler();
    for (size_t f = 0; f < fh->topologies().size(); f++)
    {
        const auto        &top = fh->topologies()[f];
        RedundancyFragment frag;
        frag.charge = fh->fragmentCharge(f);
        // The index of each particle among those with a generated charge
        std::map<size_t, size_t> acmIndex;
        const auto &atoms = top.atoms();
        for (size_t i = 0; i < atoms.size(); i++)
        {
            if (!pd.hasParticleType(atoms[i].ffType()))
            {
                continue;
            }
            const auto ptype = pd.findParticleType(atoms[i].ffType());
            // As in QgenAcm
            if (ptype->hasInteractionType(eem) && ptype->hasParameter("charge") &&
                ptype->parameterConst("charge").mutability() == Mutability::ACM)
            {
                acmIndex[i] = frag.acm.size();
                frag.acm.push_back(ptype->interactionTypeToIdentifier(eem));
            }
        }
        if (sqe && top.hasEntry(InteractionType::BONDS))
        {
            const auto &fs = pd.findForcesConst(bcc);
            for (const auto &bond : top.entry(InteractionType::BONDS))
            {
                const auto &aa = bond->atomIndices();
                const auto  ai = acmIndex.find(aa[0]);
                const auto  aj = acmIndex.find(aa[1]);
                if (acmIndex.end() == ai || acmIndex.end() == aj)
                {
                    continue;
                }
                const double     bo = bond->bondOrders().empty() ? 1.0 : bond->bondOrders()[0];
                const auto      &zi = frag.acm[ai->second].id();
                const auto      &zj = frag.acm[aj->second].id();
                const Identifier forward({ zi, zj }, { bo }, fs.canSwap());
                const Identifier backward({ zj, zi }, { bo }, fs.canSwap());
                if (fs.parameterExists(forward))
                {
                    frag.bonds.push_back({ ai->second, aj->second, forward, 1 });
                }
                else if (fs.parameterExists(backward))
                {
                    frag.bonds.push_back({ ai->second, aj->second, backward, -1 });
                }
            }
        }
        frags.push_back(std::move(frag));
    }
    return frags;
}

RedundancyCompound redundancyCompound(const ForceField &pd, const ACTMol &mol, bool absoluteEnergy)
{
    RedundancyCompound comp;
    comp.absoluteEnergy = absoluteEnergy;
    for (const auto &entry : mol.topology()->entries())
    {
        for (const auto &topentry : entry.second)
        {
            ParameterKey key;
            int          sign = 0;
            if (energyConstantKey(pd, entry.first, topentry->id(), &key, &sign))
            {
                comp.constants[key] += sign;
            }
        }
    }
    return comp;
}

void RedundancyCollector::add(const ForceField &pd, const ACTMol &mol, bool absoluteEnergy)
{
    ncompounds_ += 1;
    if (absoluteEnergy)
    {
        nabsolute_ += 1;
    }
    for (auto &frag : redundancyFragments(pd, mol))
    {
        std::string key = gmx::formatString("%d", frag.charge);
        for (const auto &a : frag.acm)
        {
            key += " " + a.id();
        }
        for (const auto &b : frag.bonds)
        {
            key += gmx::formatString(" %zu-%zu:%s:%d", b.ai, b.aj, b.bcc.id().c_str(), b.sign);
        }
        if (fragmentKeys_.insert(key).second)
        {
            fragments_.push_back(std::move(frag));
        }
    }
    auto        comp = redundancyCompound(pd, mol, absoluteEnergy);
    std::string key  = absoluteEnergy ? "a" : "r";
    for (const auto &c : comp.constants)
    {
        key += gmx::formatString(" %s=%g", parameterKeyToString(c.first).c_str(), c.second);
    }
    if (compoundKeys_.insert(key).second)
    {
        compounds_.push_back(std::move(comp));
    }
}

} // namespace alexandria
