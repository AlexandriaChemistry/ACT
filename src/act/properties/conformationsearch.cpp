/*
 * This source file is part of the Alexandria Chemistry Toolkit.
 *
 * Copyright (C) 2027
 *
 * Developers:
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
 * Looks for the lowest minimum of the energy among conformations of a compound.
 * \author David van der Spoel <david.vanderspoel@icm.uu.se>
 */
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <map>
#include <random>
#include <string>
#include <utility>
#include <vector>

#include "act/alexandria/confighandler.h"
#include "act/alexandria/molhandler.h"
#include "act/basics/act_particle.h"
#include "act/basics/interactiontype.h"
#include "act/basics/msg_handler.h"
#include "act/forcefield/forcefield.h"
#include "act/forces/forcecomputer.h"
#include "act/properties/conformationgenerator.h"
#include "act/topology/topology.h"
#include "act/utility/jsontree.h"
#include "conformationsearch.h"
#include "gromacs/math/vectypes.h"
#include "gromacs/utility/stringutil.h"

namespace alexandria
{

double lowerMinimumTolerance()
{
    // Minimizations of configurations of one minimum agree within 0.001 kJ/mol
    return 0.01;
}

int lowerMinimumRounds()
{
    return 6;
}

int lowerMinimumStarts()
{
    return 3;
}

double lowerMinimumWindow()
{
    return 25;
}

LowerMinimum minimumOfConfiguration(MsgHandler                    *msghandler,
                                    const ForceField              *pd,
                                    const Topology                *topology,
                                    const ForceComputer           *forceComp,
                                    const SimulationConfigHandler &simConfig,
                                    const std::vector<gmx::RVec>  &x,
                                    const std::vector<int>        &freeze)
{
    LowerMinimum                      minimum;
    const MolHandler                  molhandler;
    auto                              coords = x;
    std::map<InteractionType, double> energies;
    const auto status = molhandler.minimizeCoordinates(msghandler, pd, topology, forceComp,
                                                       simConfig, &coords, &energies, freeze);
    if (!minimumUsable(status))
    {
        msghandler->msg(ACTStatus::Verbose,
                        gmx::formatString("Minimization of a configuration: %s", eMinimizeStatusToString(status).c_str()));
        return minimum;
    }
    // The energy as the normal mode analysis will compute it
    std::vector<gmx::RVec> forces(coords.size());
    energies.clear();
    forceComp->compute(nullptr, pd, topology, &coords, &forces, &energies);
    const auto found = energies.find(InteractionType::EPOT);
    if (energies.end() == found)
    {
        return minimum;
    }
    msghandler->msg(ACTStatus::Verbose,
                    gmx::formatString("Minimum of a configuration: %.4f kJ/mol", found->second));
    minimum.found = true;
    minimum.epot  = found->second;
    minimum.x     = std::move(coords);
    return minimum;
}

ConformationSearch searchConformations(MsgHandler                    *msghandler,
                                       const ForceField              *pd,
                                       const Topology                *topology,
                                       const ForceComputer           *forceComp,
                                       const SimulationConfigHandler &simConfig,
                                       const ConformationGenerator   &generator,
                                       int                            number,
                                       std::mt19937                  *rng,
                                       const std::vector<gmx::RVec>  &xstart,
                                       double                         epot,
                                       const std::vector<int>        &freeze)
{
    //! A minimum to make conformations of
    struct Start
    {
        //! The minimum
        LowerMinimum minimum;
        //! Whether conformations were made of it
        bool         tried = false;
    };
    ConformationSearch search;
    if (number <= 0)
    {
        return search;
    }
    // The lowest minima that differ in energy, the lowest first
    std::vector<Start> pool(1);
    pool[0].minimum.found = true;
    pool[0].minimum.epot  = epot;
    pool[0].minimum.x     = xstart;
    const double toler    = lowerMinimumTolerance();
    const size_t maxPool  = 2*lowerMinimumStarts();
    const size_t maxTotal = static_cast<size_t>(lowerMinimumRounds())*number;
    // The starts since the lowest minimum was found
    int          nwithout = 0;
    while (nwithout < lowerMinimumStarts() && search.nminimized < maxTotal)
    {
        const auto start = std::find_if(pool.begin(), pool.end(), [](const Start &s) { return !s.tried; });
        if (pool.end() == start)
        {
            break;
        }
        const double ebest         = pool[0].minimum.epot;
        auto         conformations = generator.generate(start->minimum.x, number, rng);
        start->tried = true;
        // The order of the bonds should not matter
        std::shuffle(conformations.begin(), conformations.end(), *rng);
        search.nstart += 1;
        bool lower = false;
        for(size_t i = 0; !lower && i < conformations.size() && search.nminimized < maxTotal; i++)
        {
            search.nminimized += 1;
            auto minimum = minimumOfConfiguration(msghandler, pd, topology, forceComp, simConfig,
                                                  conformations[i], freeze);
            // The minimization of a strained structure could give another isomer
            if (!minimum.found || !(minimum.epot < ebest + lowerMinimumWindow()) ||
                !generator.sameIsomer(xstart, minimum.x))
            {
                continue;
            }
            const double emin  = minimum.epot;
            const bool   known = std::any_of(pool.begin(), pool.end(), [emin, toler](const Start &s)
                                             { return std::abs(s.minimum.epot - emin) < toler; });
            if (known)
            {
                continue;
            }
            lower = emin < ebest - toler;
            Start found;
            found.minimum = std::move(minimum);
            pool.insert(std::upper_bound(pool.begin(), pool.end(), found,
                                         [](const Start &a, const Start &b)
                                         { return a.minimum.epot < b.minimum.epot; }),
                        std::move(found));
        }
        nwithout = lower ? 0 : nwithout + 1;
        // Keep what is close to the lowest minimum
        const double limit = pool[0].minimum.epot + lowerMinimumWindow();
        pool.erase(std::remove_if(pool.begin(), pool.end(),
                                  [limit](const Start &s) { return s.minimum.epot > limit; }),
                   pool.end());
        if (pool.size() > maxPool)
        {
            pool.resize(maxPool);
        }
    }
    for(auto &s : pool)
    {
        if (s.minimum.epot >= epot - toler)
        {
            break;
        }
        search.lower.push_back(std::move(s.minimum));
    }
    return search;
}

namespace
{

/*! \brief The shortest contact of a structure
 * \param[in] generator Knows the atoms and the bonds
 * \param[in] x         The coordinates of all particles
 * \param[in] heavy     Whether hydrogens are left out
 * \return the contact
 */
ShortContact shortContact(const ConformationGenerator  &generator,
                          const std::vector<gmx::RVec> &x,
                          bool                          heavy)
{
    ShortContact contact;
    contact.distance = generator.shortestContact(x, heavy, &contact.ai, &contact.aj);
    return contact;
}

/*! \brief Describe a contact
 * \param[in] topology The topology, for the elements of the atoms
 * \param[in] contact  The contact
 * \return the distance with the two atoms, numbered from one among the
 *         atoms only, without shells and virtual sites, as in an index file
 */
std::string contactText(const Topology *topology, const ShortContact &contact)
{
    if (contact.ai < 0 || contact.aj < 0)
    {
        return "none";
    }
    const auto &atoms  = topology->atoms();
    const auto  number = [&atoms](int particle)
    {
        int n = 0;
        for(int i = 0; i <= particle; i++)
        {
            n += atoms[i].pType() == ActParticle::Atom ? 1 : 0;
        }
        return n;
    };
    return gmx::formatString("%.4f nm between %s %d and %s %d", contact.distance,
                             atoms[contact.ai].element().c_str(), number(contact.ai),
                             atoms[contact.aj].element().c_str(), number(contact.aj));
}

} // namespace

LowestConformation searchLowestConformation(MsgHandler                    *msghandler,
                                            const ForceField              *pd,
                                            const Topology                *topology,
                                            const ForceComputer           *forceComp,
                                            const SimulationConfigHandler &simConfig,
                                            const std::vector<int>        &freeze,
                                            int                            number,
                                            std::vector<gmx::RVec>        *xmin)
{
    LowestConformation          result;
    const ConformationGenerator generator(topology, freeze);
    result.nrotation  = generator.rotations().size();
    result.ninversion = generator.inversions().size();
    result.number     = (0 == generator.nmoves() ? 0 : (number < 0 ? generator.defaultNumber() : number));
    {
        // The energy of the start as that of the minima
        auto                              coords = *xmin;
        std::vector<gmx::RVec>            forces(coords.size());
        std::map<InteractionType, double> energies;
        forceComp->compute(nullptr, pd, topology, &coords, &forces, &energies);
        result.epotStart = energies[InteractionType::EPOT];
    }
    result.epot         = result.epotStart;
    result.contactStart = shortContact(generator, *xmin, false);
    result.heavyStart   = shortContact(generator, *xmin, true);
    result.contact      = result.contactStart;
    result.heavy        = result.heavyStart;
    if (0 == result.number)
    {
        msghandler->write("\nNo search for a lower minimum of the energy among conformations: there is no bond to turn and no nitrogen to invert.");
        return result;
    }
    msghandler->write(gmx::formatString("\nSearch for the lowest minimum of the energy: conformations made by rotation around %zu bond%s and inversion of %zu nitrogen%s are minimized, %d of a minimum.",
                                        result.nrotation, result.nrotation == 1 ? "" : "s",
                                        result.ninversion, result.ninversion == 1 ? "" : "s",
                                        result.number));
    std::mt19937 rng(simConfig.seed() == 0 ? std::random_device()() : simConfig.seed() + 2000);
    auto         search = searchConformations(msghandler, pd, topology, forceComp, simConfig, generator,
                                              result.number, &rng, *xmin, result.epotStart, freeze);
    result.nminimized = search.nminimized;
    result.nstart     = search.nstart;
    msghandler->write(gmx::formatString("%zu conformations of %d minim%s were minimized.",
                                        result.nminimized, result.nstart, result.nstart == 1 ? "um" : "a"));
    if (search.lower.empty())
    {
        msghandler->write(gmx::formatString("None of them is lower than the minimum of the structure that was given, %.4f kJ/mol.",
                                            result.epotStart));
    }
    else
    {
        result.lower   = true;
        result.epot    = search.lower[0].epot;
        *xmin          = std::move(search.lower[0].x);
        result.contact = shortContact(generator, *xmin, false);
        result.heavy   = shortContact(generator, *xmin, true);
        msghandler->write(gmx::formatString("The lowest minimum: %.4f kJ/mol, %.4f kJ/mol below the minimum of the structure that was given, %.4f kJ/mol.",
                                            result.epot, result.epotStart - result.epot, result.epotStart));
    }
    msghandler->write(gmx::formatString("The shortest distance between atoms without a bond or an angle between them: %s (%s in the minimum of the structure that was given).",
                                        contactText(topology, result.contact).c_str(),
                                        contactText(topology, result.contactStart).c_str()));
    msghandler->write(gmx::formatString("The same without hydrogens: %s (%s).",
                                        contactText(topology, result.heavy).c_str(),
                                        contactText(topology, result.heavyStart).c_str()));
    return result;
}

void addLowestConformation(JsonTree *jtree, const LowestConformation &search)
{
    JsonTree jconf("conformations");
    jconf.addObject("bonds", static_cast<int>(search.nrotation));
    jconf.addObject("nitrogens", static_cast<int>(search.ninversion));
    jconf.addObject("number", search.number);
    jconf.addObject("minimized", static_cast<int>(search.nminimized));
    jconf.addObject("starts", search.nstart);
    jconf.addBool("lower", search.lower);
    jconf.addValueUnit("Energy first minimum", gmx::formatString("%.4f", search.epotStart), "kJ/mol");
    jconf.addValueUnit("Energy lowest minimum", gmx::formatString("%.4f", search.epot), "kJ/mol");
    jconf.addValueUnit("Energy gain", gmx::formatString("%.4f", search.epotStart - search.epot), "kJ/mol");
    const auto add = [&jconf](const char *name, const ShortContact &contact)
    {
        JsonTree jcontact(name);
        jcontact.addValueUnit("distance", gmx::formatString("%.4f", contact.distance), "nm");
        jcontact.addArray("particles", std::vector<int>{ contact.ai, contact.aj });
        jconf.addObject(jcontact);
    };
    add("Shortest contact first minimum", search.contactStart);
    add("Shortest contact lowest minimum", search.contact);
    add("Shortest contact without hydrogens first minimum", search.heavyStart);
    add("Shortest contact without hydrogens lowest minimum", search.heavy);
    jtree->addObject(jconf);
}

} // namespace alexandria
