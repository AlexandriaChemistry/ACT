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
 * Implements part of the alexandria program.
 * \author David van der Spoel <david.vanderspoel@icm.uu.se>
 */

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <functional>
#include <map>
#include <random>
#include <string>
#include <vector>

#include "act/alexandria/confighandler.h"
#include "act/alexandria/molhandler.h"
#include "act/basics/atomization_energy.h"
#include "act/basics/interactiontype.h"
#include "act/basics/msg_handler.h"
#include "act/forcefield/forcefield.h"
#include "act/forces/forcecomputer.h"
#include "act/properties/conformationgenerator.h"
#include "act/properties/pathintegralmd.h"
#include "act/properties/thermochemistry.h"
#include "act/topology/actmol.h"
#include "act/topology/topology.h"
#include "act/utility/jsontree.h"
#include "gromacs/math/units.h"
#include "gromacs/math/vectypes.h"
#include "gromacs/utility/exceptions.h"
#include "gromacs/utility/stringutil.h"
#include "pathintegralthermo.h"

namespace alexandria
{

namespace
{

//! The longest that a classical simulation at a lower temperature is, in units of the given length
const double maxLonger = 16;

//! What is said of a structure with a vibration that has no frequency
const char *notMinimumMessage = "The minimized structure is not a minimum of the energy: a vibration has no frequency. The thermochemistry cannot be computed.";

//! The largest number of steps of a simulation
const double maxSteps  = 2e9;

/*! \brief h nu / 2 k_B T
 * \param[in] frequency   The frequency in 1/ps
 * \param[in] temperature The temperature in K
 * \return the ratio
 */
double halfQuantum(double frequency, double temperature)
{
    return 0.5*PLANCK*frequency/(BOLTZ*temperature);
}

} // namespace

void gaussLegendre(int n, std::vector<double> *nodes, std::vector<double> *weights)
{
    if (n < 1)
    {
        GMX_THROW(gmx::InvalidInputError(gmx::formatString("The number of points %d of the quadrature should be one or more", n)));
    }
    nodes->assign(n, 0.0);
    weights->assign(n, 0.0);
    for(int i = 0; i < n; i++)
    {
        // A root of the Legendre polynomial between minus one and one, by
        // Newton's method from the approximation of Tricomi
        double x  = std::cos(M_PI*(i + 0.75)/(n + 0.5));
        double dp = 1;
        for(int iter = 0; iter < 100; iter++)
        {
            double p0 = 1, p1 = x;
            for(int k = 2; k <= n; k++)
            {
                double p2 = ((2*k - 1)*x*p1 - (k - 1)*p0)/k;
                p0 = p1;
                p1 = p2;
            }
            dp        = n*(x*p1 - p0)/(x*x - 1);
            double dx = p1/dp;
            x        -= dx;
            if (std::abs(dx) < 1e-15)
            {
                break;
            }
        }
        // The derivative at the root
        {
            double p0 = 1, p1 = x;
            for(int k = 2; k <= n; k++)
            {
                double p2 = ((2*k - 1)*x*p1 - (k - 1)*p0)/k;
                p0 = p1;
                p1 = p2;
            }
            dp = n*(x*p1 - p0)/(x*x - 1);
        }
        // The roots come in decreasing order
        (*nodes)[n - 1 - i]   = 0.5*(x + 1);
        (*weights)[n - 1 - i] = 1.0/((1 - x*x)*dp*dp);
    }
}

double harmonicBeadEnergy(const std::vector<double> &frequencies,
                          double                     temperature,
                          int                        nbeads,
                          double                     planckScale,
                          double                    *heatCapacity)
{
    const double kT     = BOLTZ*temperature;
    double       energy = 0, cv = 0;
    for(auto nu : frequencies)
    {
        if (nu <= 0)
        {
            continue;
        }
        const double x = planckScale*halfQuantum(nu, temperature);
        if (nbeads <= 0)
        {
            // The quantum oscillator, with the series for small x
            energy += (x < 1e-4) ? 1 + x*x/3 : x/std::tanh(x);
            cv     += (x < 1e-4) ? 1 - x*x/3 : (x/std::sinh(x))*(x/std::sinh(x));
        }
        else
        {
            for(int k = 0; k < nbeads; k++)
            {
                const double s = nbeads*std::sin(M_PI*k/nbeads);
                const double r = x*x/(x*x + s*s);
                energy += r;
                cv     += r*(2*r - 1);
            }
        }
    }
    if (heatCapacity)
    {
        *heatCapacity = BOLTZ*cv;
    }
    return kT*energy;
}

double harmonicQuantumFreeEnergy(const std::vector<double> &frequencies,
                                 double                     temperature)
{
    double sum = 0;
    for(auto nu : frequencies)
    {
        if (nu <= 0)
        {
            continue;
        }
        double x = halfQuantum(nu, temperature);
        if (x < 0.01)
        {
            sum += x*x*(1.0/6 - x*x/180);
        }
        else
        {
            // ln(sinh x / x) without overflow
            sum += x + std::log1p(-std::exp(-2*x)) - std::log(2*x);
        }
    }
    return BOLTZ*temperature*sum;
}

double HarmonicReference::classicalEnergy(double temperature) const
{
    return (nvibration() + 0.5*nrotation() + 1.5)*BOLTZ*temperature;
}

double HarmonicReference::classicalEntropy(double temperature) const
{
    double vib = 0;
    for(auto nu : frequencies)
    {
        if (nu > 0)
        {
            vib += 1 - std::log(2*halfQuantum(nu, temperature));
        }
    }
    return entropyTranslation + entropyRotation + RGAS*vib;
}

bool haveAtomicData(const AtomizationEnergy        &atomenergy,
                    const std::vector<std::string> &elements,
                    double                          temperature)
{
    for(const auto &elem : elements)
    {
        // The enthalpy of formation of every atom differs from zero,
        // the enthalpy of an element only at zero K
        if (0 == atomenergy.term(elem, 0, "exp", "DHf(T)", 0, nullptr, nullptr) ||
            (temperature > 0 &&
             0 == atomenergy.term(elem, 0, "exp", "H(0)-H(T)", temperature, nullptr, nullptr)))
        {
            return false;
        }
    }
    return !elements.empty();
}

HarmonicReference harmonicReference(MsgHandler                   *msghandler,
                                    const ForceField             *pd,
                                    const ACTMol                 *actmol,
                                    const ForceComputer          *forceComp,
                                    const std::vector<gmx::RVec> &xmin,
                                    double                        temperature,
                                    bool                          conformations)
{
    HarmonicReference ref;
    ref.natom  = actmol->NAtom();
    ref.linear = ref.natom > 1 && actmol->linearMolecule();
    auto coords = xmin;
    // The energy of the minimum
    {
        std::map<InteractionType, double> energies;
        std::vector<gmx::RVec>            forces(coords.size());
        forceComp->compute(nullptr, pd, actmol->topology(), &coords, &forces, &energies);
        ref.epot = energies[InteractionType::EPOT];
    }
    std::vector<double> frequencies;
    if (ref.natom > 1)
    {
        const MolHandler         molhandler;
        std::vector<double>      intensities;
        std::vector<std::string> output;
        molhandler.nma(pd, actmol, forceComp, &coords, &frequencies, &intensities, &output);
        for(const auto &line : output)
        {
            msghandler->msg(ACTStatus::Verbose, line);
        }
        if (static_cast<int>(frequencies.size()) != ref.nvibration())
        {
            GMX_THROW(gmx::InvalidInputError(gmx::formatString("The normal mode analysis gave %zu vibrations where %d are expected for %zu atoms, the thermochemistry cannot be computed",
                                                               frequencies.size(), ref.nvibration(), ref.natom)));
        }
        for(auto nu : frequencies)
        {
            if (!(nu > 0))
            {
                GMX_THROW(gmx::InvalidInputError(notMinimumMessage));
            }
        }
    }
    ref.frequencies = frequencies;
    AtomizationEnergy atomenergy;
    atomenergy.read(msghandler);
    const ThermoChemistry tc(msghandler, actmol, coords, atomenergy, frequencies, ref.epot,
                             temperature, 1.0, 1.0, conformations);
    ref.symmetryNumber     = tc.symmetryNumber();
    ref.rotatableBonds     = tc.rotatableBonds();
    ref.conformations      = conformations;
    ref.zeroPointEnergy    = tc.ZPE();
    std::vector<std::string> elements;
    for(const auto &a : actmol->atomsConst())
    {
        if (a.pType() == ActParticle::Atom)
        {
            elements.push_back(a.element());
        }
    }
    ref.haveEnthalpyOfFormation = haveAtomicData(atomenergy, elements, temperature);
    ref.enthalpyOfFormation     = tc.DHform();
    ref.entropyTranslation = tc.S0(TCComponent::Translation);
    ref.internalEnergy     = tc.Einternal(TCComponent::Translation) + tc.Einternal(TCComponent::Vibration);
    ref.heatCapacity       = tc.cv(TCComponent::Translation) + tc.cv(TCComponent::Vibration);
    ref.entropy            = tc.S0(TCComponent::Translation) + tc.S0(TCComponent::Vibration);
    if (ref.natom > 1)
    {
        // An atom does not rotate
        ref.entropyRotation = tc.S0(TCComponent::Rotation);
        ref.internalEnergy += tc.Einternal(TCComponent::Rotation);
        ref.heatCapacity   += tc.cv(TCComponent::Rotation);
        ref.entropy        += tc.S0(TCComponent::Rotation);
    }
    // The other conformations of a flexible compound, which neither the
    // normal modes nor the simulations around this minimum know
    ref.entropyConformation = tc.S0(TCComponent::Conformation);
    ref.entropy            += ref.entropyConformation;
    return ref;
}

PathIntegralThermo computeThermochemistry(const HarmonicReference   &harmonic,
                                          const PathIntegralResults &main,
                                          const ThermoIntegration   *integration)
{
    PathIntegralThermo thermo;
    const double       T  = main.temperature;
    const double       kT = BOLTZ*T;
    thermo.temperature    = T;
    thermo.nbeads         = main.nbeads;
    thermo.harmonic       = harmonic;
    thermo.internalEnergy         = main.etot;
    thermo.internalEnergy.average = main.etot.average - harmonic.epot;
    thermo.enthalpy               = thermo.internalEnergy;
    thermo.enthalpy.average      += kT;
    thermo.heatCapacity           = main.heatCapacity;
    thermo.heatCapacity.average  *= KILO;
    thermo.heatCapacity.error    *= KILO;
    thermo.quantumHarmonic        = harmonicQuantumFreeEnergy(harmonic.frequencies, T);
    const bool quantum            = main.nbeads > 1;
    if (quantum)
    {
        // What harmonic oscillators lack with the beads of the simulation
        double cvAll = 0, cvBeads = 0;
        thermo.beadEnergy = (harmonicBeadEnergy(harmonic.frequencies, T, 0, 1.0, &cvAll) -
                             harmonicBeadEnergy(harmonic.frequencies, T, main.nbeads, 1.0, &cvBeads));
        thermo.beadHeatCapacity        = KILO*(cvAll - cvBeads);
        thermo.internalEnergy.average += thermo.beadEnergy;
        thermo.enthalpy.average       += thermo.beadEnergy;
        thermo.heatCapacity.average   += thermo.beadHeatCapacity;
    }
    // What the simulation adds to the harmonic compound, of which the
    // translation and rotation are classical as well
    const double extra = thermo.internalEnergy.average - harmonic.internalEnergy;
    if (quantum)
    {
        // Exact if the vibrations are in their ground state, apart from
        // the quantum correction of the rotation, -B/3 for a linear
        // compound (0.08 kJ/mol for hydrogen fluoride)
        thermo.haveZeroPointEnergy     = true;
        thermo.zeroPointEnergy         = thermo.internalEnergy;
        thermo.zeroPointEnergy.average = harmonic.zeroPointEnergy + extra;
    }
    if (harmonic.haveEnthalpyOfFormation)
    {
        thermo.enthalpyOfFormation         = thermo.internalEnergy;
        thermo.enthalpyOfFormation.average = harmonic.enthalpyOfFormation + extra;
    }
    if (nullptr == integration)
    {
        return thermo;
    }
    const size_t npoint  = integration->nodes.size();
    if (integration->weights.size() != npoint || integration->classicalEpot.size() != npoint ||
        (quantum && (integration->quantumEkin.size() != npoint || integration->quantumBeads.size() != npoint)))
    {
        GMX_THROW(gmx::InvalidInputError("The simulations for the entropy are not there for all points of the integrals"));
    }
    // The anharmonicity of the classical compound, from the temperature
    // zero where it is harmonic
    double anharmonic = 0, anharmonicVar = 0;
    for(size_t i = 0; i < npoint; i++)
    {
        const double u    = integration->nodes[i];
        const double w    = integration->weights[i]/(u*u);
        const auto  &epot = integration->classicalEpot[i];
        anharmonic       -= w*(epot.average - harmonic.epot - 0.5*harmonic.nvibration()*kT*u);
        anharmonicVar    += w*w*epot.error*epot.error;
        // For the report
        auto relative     = epot;
        relative.average -= harmonic.epot;
        thermo.classicalTemperature.push_back(u*T);
        thermo.classicalEpot.push_back(relative);
        thermo.classicalHarmonic.push_back(0.5*harmonic.nvibration()*kT*u);
        // A classical compound cannot be below its lowest minimum
        if (relative.average + 3*relative.error < -lowerMinimumTolerance())
        {
            thermo.belowMinimum = true;
        }
    }
    if (thermo.belowMinimum)
    {
        // The integral has no meaning, the energy that is too low is
        // divided by the temperature squared
        return thermo;
    }
    thermo.anharmonic.average = anharmonic;
    thermo.anharmonic.error   = std::sqrt(anharmonicVar);
    thermo.anharmonic.n       = npoint;
    // From the classical to the quantum compound. With one bead the
    // simulation is classical and there is nothing to add.
    double dquantum = 0, quantumVar = 0;
    if (quantum)
    {
        dquantum = thermo.quantumHarmonic;
        const double kclassical = 1.5*harmonic.natom*kT;
        // The kinetic energy of classical oscillators
        const double hclassical = 0.5*harmonicBeadEnergy(harmonic.frequencies, T, 1, 1.0);
        for(size_t i = 0; i < npoint; i++)
        {
            const double g    = integration->nodes[i];
            const double w    = 2*integration->weights[i]/g;
            const auto  &ekin = integration->quantumEkin[i];
            // Half of the energy of a harmonic oscillator is kinetic
            const double hkin = 0.5*harmonicBeadEnergy(harmonic.frequencies, T, integration->quantumBeads[i], g);
            dquantum   += w*(ekin.average - kclassical - (hkin - hclassical));
            quantumVar += w*w*ekin.error*ekin.error;
        }
        thermo.quantum.n = npoint;
    }
    thermo.quantum.average = dquantum;
    thermo.quantum.error   = std::sqrt(quantumVar);
    // The free energy relative to the minimum, without the term of the entropy
    // of the classical rigid rotor and harmonic oscillators
    const double eclassical = harmonic.classicalEnergy(T);
    const double sclassical = harmonic.classicalEntropy(T);
    thermo.haveEntropy      = true;
    thermo.entropy.n        = main.etot.n;
    thermo.entropy.average  = (sclassical + harmonic.entropyConformation +
                               KILO*(thermo.internalEnergy.average - eclassical - anharmonic - dquantum)/T);
    thermo.entropy.error    = KILO*std::sqrt(main.etot.error*main.etot.error + anharmonicVar + quantumVar)/T;
    // In the Gibbs energy the internal energy of the simulation cancels
    thermo.gibbsEnergy.n       = main.etot.n;
    thermo.gibbsEnergy.average = (kT + eclassical - T*(sclassical + harmonic.entropyConformation)/KILO +
                                  anharmonic + dquantum);
    thermo.gibbsEnergy.error   = std::sqrt(anharmonicVar + quantumVar);
    return thermo;
}

double lowerMinimumTolerance()
{
    // Minimizations of configurations of one minimum agree within 0.001 kJ/mol
    return 0.01;
}

int lowerMinimumSnapshots()
{
    return 10;
}

namespace
{

/*! \brief Minimize configurations
 * \param[in] msghandler For output and warnings
 * \param[in] pd         The force field
 * \param[in] actmol     The compound
 * \param[in] forceComp  The force computer
 * \param[in] simConfig  The settings of the minimizer
 * \param[in] snapshots  The configurations of all particles in nm
 * \param[in] below      Only minima with an energy below this in kJ/mol
 * \return the minima, the lowest first
 */
std::vector<LowerMinimum> minimaOfSnapshots(MsgHandler                                *msghandler,
                                            const ForceField                          *pd,
                                            const ACTMol                              *actmol,
                                            const ForceComputer                       *forceComp,
                                            const SimulationConfigHandler             &simConfig,
                                            const std::vector<std::vector<gmx::RVec>> &snapshots,
                                            double                                     below)
{
    std::vector<LowerMinimum> minima;
    const MolHandler          molhandler;
    for(const auto &snapshot : snapshots)
    {
        auto                              coords = snapshot;
        std::map<InteractionType, double> energies;
        const auto status = molhandler.minimizeCoordinates(msghandler, pd, actmol->topology(), forceComp,
                                                           simConfig, &coords, &energies, {});
        if (!minimumUsable(status))
        {
            msghandler->msg(ACTStatus::Verbose,
                            gmx::formatString("Minimization of a configuration: %s", eMinimizeStatusToString(status).c_str()));
            continue;
        }
        // The energy as the normal mode analysis will compute it
        std::vector<gmx::RVec> forces(coords.size());
        energies.clear();
        forceComp->compute(nullptr, pd, actmol->topology(), &coords, &forces, &energies);
        const auto found = energies.find(InteractionType::EPOT);
        if (energies.end() == found)
        {
            continue;
        }
        msghandler->msg(ACTStatus::Verbose,
                        gmx::formatString("Minimum of a configuration: %.4f kJ/mol", found->second));
        if (found->second < below)
        {
            LowerMinimum minimum;
            minimum.found = true;
            minimum.epot  = found->second;
            minimum.x     = coords;
            minima.push_back(std::move(minimum));
        }
    }
    std::sort(minima.begin(), minima.end(),
              [](const LowerMinimum &a, const LowerMinimum &b) { return a.epot < b.epot; });
    return minima;
}

} // namespace

LowerMinimum lowerMinimum(MsgHandler                                *msghandler,
                          const ForceField                          *pd,
                          const ACTMol                              *actmol,
                          const ForceComputer                       *forceComp,
                          const SimulationConfigHandler             &simConfig,
                          const std::vector<std::vector<gmx::RVec>> &snapshots,
                          double                                     epot,
                          double                                     toler)
{
    if (toler < 0)
    {
        toler = lowerMinimumTolerance();
    }
    const auto minima = minimaOfSnapshots(msghandler, pd, actmol, forceComp, simConfig, snapshots, epot - toler);
    return minima.empty() ? LowerMinimum() : minima.front();
}

bool takeLowerMinimum(MsgHandler             *msghandler,
                      const ForceField       *pd,
                      const ACTMol           *actmol,
                      const ForceComputer    *forceComp,
                      double                  temperature,
                      const LowerMinimum     &lower,
                      std::vector<gmx::RVec> *xmin,
                      HarmonicReference      *harmonic)
{
    if (!lower.found)
    {
        return false;
    }
    try
    {
        const auto reference = harmonicReference(msghandler, pd, actmol, forceComp, lower.x, temperature,
                                                 harmonic->conformations);
        msghandler->write(gmx::formatString("A lower minimum of the energy: %.4f kJ/mol, was %.4f kJ/mol. The thermochemistry starts from there.",
                                            reference.epot, harmonic->epot));
        *harmonic = reference;
        *xmin     = lower.x;
    }
    catch (const gmx::InvalidInputError &)
    {
        msghandler->msg(ACTStatus::Warning,
                        gmx::formatString("A structure with a lower energy, %.4f kJ/mol where the start has %.4f kJ/mol, has a vibration without frequency and cannot be used for the thermochemistry.",
                                          lower.epot, harmonic->epot));
        return false;
    }
    return true;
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

double lowerMinimumTemperature()
{
    return 1000;
}

namespace
{

/*! \brief Look for a lower minimum among conformations made by rotation around bonds
 *
 * Conformations of the reference are minimized one by one. As soon as
 * one is lower the search goes on from that minimum, and it ends when
 * none of the conformations of the lowest minimum is lower, nor any of
 * those of the next minima up to lowerMinimumStarts() in total, which
 * are within lowerMinimumWindow() of the lowest: a minimum from which
 * no single step leads down need not be the lowest. At most
 * lowerMinimumRounds() times the number of conformations are minimized.
 * Then the lowest of the minima that is a minimum, see takeLowerMinimum,
 * becomes the reference.
 * \param[in]    msghandler For output and warnings
 * \param[in]    pd         The force field
 * \param[in]    actmol     The compound, one fragment
 * \param[in]    forceComp  The force computer
 * \param[in]    simConfig  The settings of the minimizer
 * \param[in]    generator  Makes the conformations
 * \param[in]    number     The number of conformations of a minimum
 * \param[in]    rng        The random number generator
 * \param[inout] xmin       The coordinates of the reference
 * \param[inout] harmonic   Its normal mode analysis
 * \return whether a lower minimum became the reference
 */
bool searchConformations(MsgHandler                    *msghandler,
                         const ForceField              *pd,
                         const ACTMol                  *actmol,
                         const ForceComputer           *forceComp,
                         const SimulationConfigHandler &simConfig,
                         const ConformationGenerator   &generator,
                         int                            number,
                         std::mt19937                  *rng,
                         std::vector<gmx::RVec>        *xmin,
                         HarmonicReference             *harmonic)
{
    //! A minimum to make conformations of
    struct Start
    {
        //! The minimum
        LowerMinimum minimum;
        //! Whether conformations were made of it
        bool         tried = false;
    };
    // The lowest minima that differ in energy, the lowest first
    std::vector<Start> pool(1);
    pool[0].minimum.found = true;
    pool[0].minimum.epot  = harmonic->epot;
    pool[0].minimum.x     = *xmin;
    const double toler      = lowerMinimumTolerance();
    const size_t maxPool    = 2*lowerMinimumStarts();
    const size_t maxTotal   = static_cast<size_t>(lowerMinimumRounds())*number;
    size_t       nminimized = 0;
    int          nstart     = 0;
    // The starts since the lowest minimum was found
    int          nwithout   = 0;
    while (nwithout < lowerMinimumStarts() && nminimized < maxTotal)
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
        nstart += 1;
        bool lower = false;
        for(size_t i = 0; !lower && i < conformations.size() && nminimized < maxTotal; i++)
        {
            nminimized += 1;
            auto minima = minimaOfSnapshots(msghandler, pd, actmol, forceComp, simConfig,
                                            { conformations[i] }, ebest + lowerMinimumWindow());
            // The minimization of a strained structure could give another isomer
            if (minima.empty() || !generator.sameIsomer(*xmin, minima[0].x))
            {
                continue;
            }
            const double epot  = minima[0].epot;
            const bool   known = std::any_of(pool.begin(), pool.end(), [epot, toler](const Start &s)
                                             { return std::abs(s.minimum.epot - epot) < toler; });
            if (known)
            {
                continue;
            }
            lower = epot < ebest - toler;
            Start found;
            found.minimum = std::move(minima[0]);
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
    msghandler->write(gmx::formatString("%zu conformations of %d minim%s were minimized.",
                                        nminimized, nstart, nstart == 1 ? "um" : "a"));
    // A structure that the minimizer stops at need not be a minimum
    int ntaken = 0;
    for(const auto &s : pool)
    {
        if (s.minimum.epot >= harmonic->epot - toler || ntaken >= 5)
        {
            break;
        }
        ntaken += 1;
        if (takeLowerMinimum(msghandler, pd, actmol, forceComp, simConfig.temperature(), s.minimum,
                             xmin, harmonic))
        {
            return true;
        }
    }
    return false;
}

} // namespace

int searchLowestMinimum(MsgHandler                    *msghandler,
                        const ForceField              *pd,
                        const ACTMol                  *actmol,
                        const ForceComputer           *forceComp,
                        const SimulationConfigHandler &simConfig,
                        int                            maxLower,
                        bool                           haveReference,
                        std::vector<gmx::RVec>        *xmin,
                        HarmonicReference             *harmonic)
{
    int nlower = 0;
    if (maxLower <= 0 || actmol->NAtom() < 3 || simConfig.nsteps() <= 0)
    {
        // An atom or a compound of two atoms has one minimum
        if (!haveReference)
        {
            GMX_THROW(gmx::InvalidInputError(notMinimumMessage));
        }
        return nlower;
    }
    if (!haveReference)
    {
        // The energy of the start, any minimum below it will do
        auto                              coords = *xmin;
        std::map<InteractionType, double> energies;
        std::vector<gmx::RVec>            forces(coords.size());
        forceComp->compute(nullptr, pd, actmol->topology(), &coords, &forces, &energies);
        harmonic->epot = energies[InteractionType::EPOT];
    }
    const std::vector<size_t>   atomStart = { 0, xmin->size() };
    // Conformations by rotation around bonds, which a simulation seldom finds
    const ConformationGenerator generator(actmol->topology());
    const int                   nconf = (0 == generator.nmoves() ? 0 :
                                         (simConfig.nconf() < 0 ? generator.defaultNumber() : simConfig.nconf()));
    std::mt19937                rng(simConfig.seed() == 0 ? std::random_device()() : simConfig.seed() + 2000);
    // A hot simulation crosses the barriers between the conformations of a ring
    const double                tsearch = std::max(simConfig.temperature(), lowerMinimumTemperature());
    if (nconf > 0)
    {
        msghandler->write(gmx::formatString("\nSearch for the lowest minimum of the energy: conformations made by rotation around %zu bond%s and inversion of %zu nitrogen%s are minimized, %d of a minimum, and %d configurations of a classical simulation at %g K.",
                                            generator.rotations().size(), generator.rotations().size() == 1 ? "" : "s",
                                            generator.inversions().size(), generator.inversions().size() == 1 ? "" : "s",
                                            nconf, lowerMinimumSnapshots(), tsearch));
    }
    else
    {
        msghandler->write(gmx::formatString("\nSearch for the lowest minimum of the energy: %d configurations of a classical simulation at %g K are minimized.",
                                            lowerMinimumSnapshots(), tsearch));
    }
    // Whether the conformations of the reference were tried
    bool conformationsDone = false;
    while (nlower < maxLower)
    {
        if (haveReference && nconf > 0 && !conformationsDone)
        {
            conformationsDone = true;
            if (searchConformations(msghandler, pd, actmol, forceComp, simConfig, generator, nconf, &rng,
                                    xmin, harmonic))
            {
                nlower++;
                if (nlower >= maxLower)
                {
                    break;
                }
            }
        }
        auto sch = simConfig;
        // Other random numbers than the simulations that follow, unless they are random anyway
        const int seed = simConfig.seed() == 0 ? 0 : simConfig.seed() + 1000 + nlower;
        sch.setSimulation(simConfig.nsteps(), simConfig.deltat(), tsearch, seed, 0, 0);
        sch.setBeads(1, simConfig.tau(), simConfig.nequil());
        const auto res    = pathIntegralMD(msghandler, pd, actmol->topology(), atomStart, *xmin,
                                           forceComp, sch, sch.seed(), PathIntegralFiles(), nullptr, 1.0,
                                           lowerMinimumSnapshots());
        // Without a minimum to start from each minimum is tried, the lowest first
        auto       minima = minimaOfSnapshots(msghandler, pd, actmol, forceComp, simConfig, res.snapshots,
                                              harmonic->epot - (haveReference ? lowerMinimumTolerance() : 0.0));
        if (tsearch > simConfig.temperature())
        {
            // What the compound does not do at its own temperature is left out
            minima.erase(std::remove_if(minima.begin(), minima.end(),
                                        [&generator, xmin](const LowerMinimum &m)
                                        { return !generator.sameIsomer(*xmin, m.x); }),
                         minima.end());
        }
        bool       taken  = false;
        for(size_t i = 0; !taken && i < minima.size() && (0 == i || !haveReference); i++)
        {
            taken = takeLowerMinimum(msghandler, pd, actmol, forceComp, simConfig.temperature(), minima[i],
                                     xmin, harmonic);
        }
        if (!taken)
        {
            break;
        }
        haveReference     = true;
        conformationsDone = false;
        nlower++;
    }
    if (!haveReference)
    {
        GMX_THROW(gmx::InvalidInputError(notMinimumMessage));
    }
    if (0 == nlower)
    {
        msghandler->write("No lower minimum was found.");
    }
    return nlower;
}

PathIntegralThermo pathIntegralThermochemistry(MsgHandler                         *msghandler,
                                               const ForceField                   *pd,
                                               const ACTMol                       *actmol,
                                               const std::vector<gmx::RVec>       &xmin,
                                               const ForceComputer                *forceComp,
                                               const SimulationConfigHandler      &simConfig,
                                               const HarmonicReference            &harmonic,
                                               const PathIntegralResults          &main,
                                               const std::function<void(int, int)> &progress,
                                               LowerMinimum                       *lower)
{
    const int nquad = simConfig.nquad();
    if (nquad <= 0 || !main.finished || 0 == main.etot.n)
    {
        return computeThermochemistry(harmonic, main, nullptr);
    }
    ThermoIntegration integration;
    gaussLegendre(nquad, &integration.nodes, &integration.weights);
    const bool                quantum   = simConfig.nbeads() > 1;
    const int                 ntotal    = quantum ? 2*nquad : nquad;
    const std::vector<size_t> atomStart = { 0, xmin.size() };
    const double              T         = simConfig.temperature();
    int                       ndone     = 0;
    const auto seed = [&simConfig](int number)
    {
        // Other random numbers for each simulation, unless they are random anyway
        return simConfig.seed() == 0 ? 0 : simConfig.seed() + 100 + number;
    };
    msghandler->write(gmx::formatString("\nEntropy: %d classical simulation%s at lower temperatures for the anharmonicity%s.",
                                        nquad, nquad == 1 ? "" : "s",
                                        quantum ? gmx::formatString(", and %d with %d beads and a smaller constant of Planck for the quantum effects",
                                                                    nquad, simConfig.nbeads()).c_str() : ""));
    // From the highest temperature down: there a lower minimum is found
    // soonest, and the simulations at the lowest temperatures are the longest
    integration.classicalEpot.resize(nquad);
    for(int i = nquad - 1; i >= 0; i--)
    {
        const double u      = integration.nodes[i];
        const double longer = std::min(maxLonger, 1/u);
        auto         sch    = simConfig;
        sch.setSimulation(static_cast<int>(std::min(maxSteps, longer*simConfig.nsteps())),
                          simConfig.deltat(), u*T, seed(i), 0, 0);
        sch.setBeads(1, simConfig.tau(),
                     static_cast<int>(std::min(maxSteps, longer*simConfig.nequil())));
        const auto res = pathIntegralMD(msghandler, pd, actmol->topology(), atomStart, xmin,
                                        forceComp, sch, sch.seed(), PathIntegralFiles(), nullptr, 1.0,
                                        lower ? lowerMinimumSnapshots() : 0);
        integration.classicalEpot[i] = res.epot;
        if (lower)
        {
            *lower = lowerMinimum(msghandler, pd, actmol, forceComp, simConfig, res.snapshots, harmonic.epot);
            if (lower->found)
            {
                // The integral needs the lowest minimum, the caller starts again
                return computeThermochemistry(harmonic, main, nullptr);
            }
        }
        ndone++;
        if (progress)
        {
            progress(ndone, ntotal);
        }
    }
    for(int i = 0; quantum && i < nquad; i++)
    {
        // Atoms that are heavier need fewer beads
        const double g      = integration.nodes[i];
        const int    nbeads = std::max(1, static_cast<int>(std::floor(g*simConfig.nbeads())));
        integration.quantumBeads.push_back(nbeads);
        if (1 == nbeads)
        {
            // Classical, of which the kinetic energy is known
            AverageError classical;
            classical.average = 1.5*harmonic.natom*BOLTZ*T;
            integration.quantumEkin.push_back(classical);
        }
        else
        {
            auto sch = simConfig;
            sch.setSimulation(simConfig.nsteps(), simConfig.deltat(), T, seed(nquad + i), 0, 0);
            sch.setBeads(nbeads, simConfig.tau(), simConfig.nequil());
            msghandler->write(gmx::formatString("\nThe constant of Planck is %.4f times its value.", g));
            const auto res = pathIntegralMD(msghandler, pd, actmol->topology(), atomStart, xmin,
                                            forceComp, sch, sch.seed(), PathIntegralFiles(), nullptr, g);
            integration.quantumEkin.push_back(res.ekin);
        }
        ndone++;
        if (progress)
        {
            progress(ndone, ntotal);
        }
    }
    return computeThermochemistry(harmonic, main, &integration);
}

void reportThermochemistry(MsgHandler               *msghandler,
                           const PathIntegralThermo &thermo,
                           JsonTree                 *jtree)
{
    const auto  &h  = thermo.harmonic;
    const double T  = thermo.temperature;
    const double kT = BOLTZ*T;
    msghandler->write(gmx::formatString("\nThermochemistry at %g K and 1 bar from simulations with %d bead%s, next to the rigid rotor and harmonic oscillators of the normal mode analysis.",
                                        T, thermo.nbeads, thermo.nbeads == 1 ? "" : "s"));
    msghandler->write(gmx::formatString("The energies are relative to the minimum of %.4f kJ/mol. The rotational symmetry number is %d.",
                                        h.epot, h.symmetryNumber));
    if (1 == thermo.nbeads)
    {
        msghandler->write("With one bead the simulation is classical, while the harmonic oscillators are quantum mechanical.");
    }
    JsonTree tree("Thermochemistry");
    tree.addValueUnit("Temperature", T, "K");
    tree.addValueUnit("Pressure", 1.0, "bar");
    tree.addObject("Beads", thermo.nbeads);
    tree.addObject("Symmetry number", h.symmetryNumber);
    tree.addObject("Rotatable bonds", h.rotatableBonds);
    tree.addValueUnit("Conformational entropy", h.entropyConformation, "J/mol K");
    if (h.rotatableBonds > 0)
    {
        if (h.conformations)
        {
            msghandler->write(gmx::formatString("There %s %d rotatable bond%s. The standard entropy and the Gibbs energy, both of the normal mode analysis and of the simulation, include %.3f J/mol K for the other conformations, the gas constant for each rotatable bond.",
                                                h.rotatableBonds == 1 ? "is" : "are", h.rotatableBonds,
                                                h.rotatableBonds == 1 ? "" : "s", h.entropyConformation));
        }
        else
        {
            msghandler->write(gmx::formatString("There %s %d rotatable bond%s, the entropy of the other conformations is not added (-nosconf).",
                                                h.rotatableBonds == 1 ? "is" : "are", h.rotatableBonds,
                                                h.rotatableBonds == 1 ? "" : "s"));
        }
    }
    tree.addValueUnit("Minimum energy", h.epot, "kJ/mol");
    if (thermo.nlower > 0)
    {
        msghandler->write(gmx::formatString("The simulations found a lower minimum %d time%s, the first minimum had %.4f kJ/mol.",
                                            thermo.nlower, thermo.nlower == 1 ? "" : "s", thermo.epotFirst));
        tree.addValueUnit("First minimum energy", thermo.epotFirst, "kJ/mol");
    }
    tree.addObject("Lower minima", thermo.nlower);
    if (thermo.nbeads > 1)
    {
        msghandler->write(gmx::formatString("The values of the simulation include what harmonic oscillators lack with %d beads: %.3f kJ/mol in the energy and %.3f J/mol K in the heat capacity.",
                                            thermo.nbeads, thermo.beadEnergy, thermo.beadHeatCapacity));
        JsonTree btree("Bead correction");
        btree.addValueUnit("Energy", thermo.beadEnergy, "kJ/mol");
        btree.addValueUnit("Heat capacity", thermo.beadHeatCapacity, "J/mol K");
        tree.addObject(btree);
    }
    msghandler->write(gmx::formatString("  %-28s %12s %12s", "", "Harmonic", "Simulation"));
    const auto add = [&](const std::string &name, const char *unit, double harmonic,
                         const AverageError *simulation)
    {
        const auto label = gmx::formatString("%s (%s)", name.c_str(), unit);
        JsonTree   sub(name);
        sub.addObject("Harmonic", harmonic);
        if (simulation)
        {
            msghandler->write(gmx::formatString("  %-28s %12.3f %12.3f +/- %.3f", label.c_str(), harmonic,
                                                simulation->average, simulation->error));
            sub.addObject("Average", simulation->average);
            sub.addObject("Standard error", simulation->error);
        }
        else
        {
            msghandler->write(gmx::formatString("  %-28s %12.3f", label.c_str(), harmonic));
        }
        sub.addObject("Unit", std::string(unit));
        tree.addObject(sub);
    };
    add("Zero point energy", "kJ/mol", h.zeroPointEnergy,
        thermo.haveZeroPointEnergy ? &thermo.zeroPointEnergy : nullptr);
    add("Internal energy", "kJ/mol", h.internalEnergy, &thermo.internalEnergy);
    add("Enthalpy", "kJ/mol", h.internalEnergy + kT, &thermo.enthalpy);
    if (h.haveEnthalpyOfFormation)
    {
        add("Enthalpy of formation", "kJ/mol", h.enthalpyOfFormation, &thermo.enthalpyOfFormation);
    }
    add("Heat capacity cV", "J/mol K", h.heatCapacity, &thermo.heatCapacity);
    auto cp     = thermo.heatCapacity;
    cp.average += RGAS;
    add("Heat capacity cP", "J/mol K", h.heatCapacity + RGAS, &cp);
    const double gharmonic = h.internalEnergy + kT - T*h.entropy/KILO;
    if (thermo.haveEntropy)
    {
        add("Standard entropy", "J/mol K", h.entropy, &thermo.entropy);
        add("Gibbs energy", "kJ/mol", gharmonic, &thermo.gibbsEnergy);
        msghandler->write("Contributions to the free energy of the simulations:");
        msghandler->write(gmx::formatString("  %-28s %12s %12.4f +/- %.4f", "Anharmonicity (kJ/mol)", "",
                                            thermo.anharmonic.average, thermo.anharmonic.error));
        JsonTree ftree("Free energy");
        JsonTree atree("Anharmonicity");
        atree.addObject("Average", thermo.anharmonic.average);
        atree.addObject("Standard error", thermo.anharmonic.error);
        ftree.addObject(atree);
        if (thermo.nbeads > 1)
        {
            msghandler->write(gmx::formatString("  %-28s %12.4f %12.4f +/- %.4f", "Quantum effects (kJ/mol)",
                                                thermo.quantumHarmonic, thermo.quantum.average, thermo.quantum.error));
            JsonTree qtree("Quantum effects");
            qtree.addObject("Harmonic", thermo.quantumHarmonic);
            qtree.addObject("Average", thermo.quantum.average);
            qtree.addObject("Standard error", thermo.quantum.error);
            ftree.addObject(qtree);
        }
        ftree.addObject("Unit", std::string("kJ/mol"));
        tree.addObject(ftree);
    }
    else
    {
        add("Standard entropy", "J/mol K", h.entropy, nullptr);
        add("Gibbs energy", "kJ/mol", gharmonic, nullptr);
    }
    if (!thermo.classicalEpot.empty())
    {
        msghandler->write("Potential energy of the classical simulations for the anharmonicity, relative to the minimum (kJ/mol):");
        msghandler->write(gmx::formatString("  %-28s %12s %12s", "Temperature (K)", "Harmonic", "Simulation"));
        std::vector<double> temperatures, averages, errors;
        for(size_t i = 0; i < thermo.classicalEpot.size(); i++)
        {
            msghandler->write(gmx::formatString("  %-28.3f %12.4f %12.4f +/- %.4f", thermo.classicalTemperature[i],
                                                thermo.classicalHarmonic[i], thermo.classicalEpot[i].average,
                                                thermo.classicalEpot[i].error));
            temperatures.push_back(thermo.classicalTemperature[i]);
            averages.push_back(thermo.classicalEpot[i].average);
            errors.push_back(thermo.classicalEpot[i].error);
        }
        JsonTree ctree("Classical simulations");
        ctree.addArray("Temperature", temperatures);
        // Not "Harmonic": programs take an object with that key for a quantity
        ctree.addArray("Harmonic oscillators", thermo.classicalHarmonic);
        ctree.addArray("Potential energy", averages);
        ctree.addArray("Standard error", errors);
        ctree.addObject("Unit", std::string("kJ/mol"));
        tree.addObject(ctree);
    }
    if (thermo.belowMinimum)
    {
        msghandler->msg(ACTStatus::Warning,
                        "A classical simulation has a potential energy below the minimum that the thermochemistry starts from. That is not the lowest minimum that the simulations visit, and the entropy and the Gibbs energy, which need it, are not given.");
    }
    if (thermo.lowerUnused)
    {
        msghandler->msg(ACTStatus::Warning,
                        gmx::formatString("A simulation found a minimum of %.4f kJ/mol, below the %.4f kJ/mol that the thermochemistry starts from, which was not taken as the new start (see -nlower). The entropy and the Gibbs energy need the lowest minimum and are not given.",
                                          thermo.epotUnused, h.epot));
    }
    tree.addBool("Lowest minimum", !thermo.belowMinimum && !thermo.lowerUnused);
    if (thermo.haveZeroPointEnergy)
    {
        msghandler->write("The zero point energy of the simulation is the harmonic one plus what the internal energy of the simulation differs from the harmonic one. It is exact if the vibrations are in their ground state and the rotation is classical.");
    }
    if (h.haveEnthalpyOfFormation)
    {
        msghandler->write("The enthalpy of formation takes the energy of the minimum relative to the separated atoms, which holds only for a force field that has an energy of zero for them, for instance with bond energies trained on atomization energies.");
    }
    else
    {
        msghandler->write(gmx::formatString("There is no enthalpy of formation: atomization-energies.csv lacks experimental data for an atom of the compound at %g K.", T));
    }
    if (jtree)
    {
        jtree->addObject(tree);
    }
}

} // namespace alexandria
