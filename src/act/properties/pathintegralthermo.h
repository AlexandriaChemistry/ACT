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

#ifndef ACT_PATHINTEGRALTHERMO_H
#define ACT_PATHINTEGRALTHERMO_H

#include <cstddef>
#include <functional>
#include <string>
#include <vector>

#include "act/properties/pathintegralmd.h"
#include "gromacs/math/vectypes.h"

namespace alexandria
{

class ACTMol;
class AtomizationEnergy;
class ForceComputer;
class ForceField;
class JsonTree;
class MsgHandler;
class SimulationConfigHandler;

/*! \brief The points and weights of Gauss-Legendre quadrature between zero and one
 * \param[in]  n       The number of points
 * \param[out] nodes   The points, in increasing order
 * \param[out] weights Their weights, which add up to one
 * \throws gmx::InvalidInputError if n is less than one
 */
void gaussLegendre(int n, std::vector<double> *nodes, std::vector<double> *weights);

/*! \brief The energy of harmonic oscillators, as ring polymers of beads give it
 *
 * For P beads the energy of an oscillator with the frequency \f$\nu\f$ is
 * \f[ E_P = k_BT\sum_{k=0}^{P-1} r_k,\quad
 * r_k = \frac{(gh\nu)^2}{(gh\nu)^2 + (4\pi P k_BT\sin(\pi k/P))^2} \f]
 * with the constant of Planck scaled by g, half of it kinetic and half
 * potential, and its heat capacity is \f$k_B\sum_k r_k(2r_k-1)\f$. For
 * infinitely many beads these are the energy
 * \f$\frac{gh\nu}{2}\coth x\f$ and the heat capacity
 * \f$k_B(x/\sinh x)^2\f$ of the quantum oscillator, with
 * \f$x = gh\nu/2k_BT\f$. One bead gives the classical oscillator.
 * \param[in]  frequencies  The frequencies in 1/ps, those that are not positive are left out
 * \param[in]  temperature  The temperature in K
 * \param[in]  nbeads       The number of beads, zero for infinitely many
 * \param[in]  planckScale  The factor g for the constant of Planck
 * \param[out] heatCapacity The heat capacity in kJ/mol K, may be nullptr
 * \return the sum of the energies in kJ/mol
 */
double harmonicBeadEnergy(const std::vector<double> &frequencies,
                          double                     temperature,
                          int                        nbeads,
                          double                     planckScale,
                          double                    *heatCapacity = nullptr);

/*! \brief The quantum part of the free energy of harmonic oscillators
 *
 * \f[ k_BT\sum_i \ln\frac{\sinh x_i}{x_i},\quad x_i = \frac{h\nu_i}{2k_BT} \f]
 * the free energy minus the classical one.
 * \param[in] frequencies The frequencies in 1/ps
 * \param[in] temperature The temperature in K
 * \return the free energy in kJ/mol
 */
double harmonicQuantumFreeEnergy(const std::vector<double> &frequencies,
                                 double                     temperature);

/*! \brief What the normal mode analysis of the minimized compound gives
 *
 * The thermochemistry of the rigid rotor and harmonic oscillators, see
 * ThermoChemistry, which is what the simulations are compared to and
 * where the integrals for the entropy start.
 */
struct HarmonicReference
{
    //! The potential energy of the minimized structure in kJ/mol
    double              epot               = 0;
    //! The frequencies of the vibrations in 1/ps
    std::vector<double> frequencies;
    //! The number of atoms
    size_t              natom              = 0;
    //! Whether the compound is linear
    bool                linear             = false;
    //! The rotational symmetry number
    int                 symmetryNumber     = 1;
    //! The entropy of translation at 1 bar in J/mol K
    double              entropyTranslation = 0;
    //! The entropy of rotation of the classical rigid rotor in J/mol K
    double              entropyRotation    = 0;
    //! The zero point energy in kJ/mol
    double              zeroPointEnergy    = 0;
    //! The internal energy in kJ/mol relative to the minimum, with the zero point energy
    double              internalEnergy     = 0;
    //! The heat capacity at constant volume in J/mol K
    double              heatCapacity       = 0;
    //! The standard entropy in J/mol K, with the entropy of the conformations
    double              entropy            = 0;
    //! The number of rotatable bonds, see numberOfRotatableBonds()
    int                 rotatableBonds     = 0;
    //! Whether the entropy of the conformations is added to the standard entropy
    bool                conformations      = true;
    //! The empirical entropy of the conformations of a flexible compound in
    //! J/mol K, see conformationalEntropy(), zero if it is not added
    double              entropyConformation = 0;
    //! Whether there are atomic data for the enthalpy of formation
    bool                haveEnthalpyOfFormation = false;
    //! The enthalpy of formation in kJ/mol, from the energy of the
    //! minimum relative to the separated atoms
    double              enthalpyOfFormation     = 0;

    //! \return the number of rotations: none for an atom, two for a linear compound
    int nrotation() const { return natom < 2 ? 0 : (linear ? 2 : 3); }

    //! \return the number of vibrations
    int nvibration() const { return 3*static_cast<int>(natom) - 3 - nrotation(); }

    /*! \brief The internal energy of the classical rigid rotor and harmonic oscillators
     * \param[in] temperature The temperature in K
     * \return the energy in kJ/mol relative to the minimum, with the translation
     */
    double classicalEnergy(double temperature) const;

    /*! \brief The entropy of the classical rigid rotor and harmonic oscillators
     * \param[in] temperature The temperature in K, the one of the entropy
     *                        of translation and rotation
     * \return the standard entropy in J/mol K
     */
    double classicalEntropy(double temperature) const;
};

/*! \brief Whether the enthalpy of formation can be computed
 * The atoms need their enthalpy of formation at zero K and the
 * enthalpy of their elements at the temperature, in the experimental
 * data of atomization-energies.csv.
 * \param[in] atomenergy  The atomic data
 * \param[in] elements    The elements of the atoms
 * \param[in] temperature The temperature in K
 * \return true if all atoms have both
 */
bool haveAtomicData(const AtomizationEnergy        &atomenergy,
                    const std::vector<std::string> &elements,
                    double                          temperature);

/*! \brief Normal mode analysis of a minimized compound for the thermochemistry
 * \param[in] msghandler  For output and warnings
 * \param[in] pd          The force field
 * \param[in] actmol      The compound
 * \param[in] forceComp   The force computer
 * \param[in] xmin        The minimized coordinates
 * \param[in] temperature The temperature in K
 * \param[in] conformations Whether to add the empirical entropy of the
 *                        conformations of a flexible compound, the gas
 *                        constant for each rotatable bond, to the entropy
 * \return the reference
 * \throws gmx::InvalidInputError if the structure is not a minimum, that
 * is if a vibration has no frequency
 */
HarmonicReference harmonicReference(MsgHandler                   *msghandler,
                                    const ForceField             *pd,
                                    const ACTMol                 *actmol,
                                    const ForceComputer          *forceComp,
                                    const std::vector<gmx::RVec> &xmin,
                                    double                        temperature,
                                    bool                          conformations = true);

//! A minimum of the energy below the one that the thermochemistry started from, see lowerMinimum
struct LowerMinimum
{
    //! Whether there is one
    bool                   found = false;
    //! Its potential energy in kJ/mol
    double                 epot  = 0;
    //! The minimized coordinates of all particles in nm
    std::vector<gmx::RVec> x;
};

/*! \brief Look for a minimum of the energy below the reference
 *
 * The entropy is integrated from the harmonic oscillators of a minimum,
 * see computeThermochemistry, which has to be the lowest minimum that
 * the simulations visit: at low temperature the classical compound is in
 * that minimum, and an energy below the reference is divided by the
 * temperature squared. Each of the configurations is minimized, and the
 * lowest of the minima is returned if its energy is below the reference.
 * \param[in] msghandler For output and warnings
 * \param[in] pd         The force field
 * \param[in] actmol     The compound
 * \param[in] forceComp  The force computer
 * \param[in] simConfig  The settings of the minimizer
 * \param[in] snapshots  Configurations of all particles in nm, see
 *                       PathIntegralResults::snapshots
 * \param[in] epot       The potential energy of the reference in kJ/mol
 * \param[in] toler      How much lower in kJ/mol the energy of a minimum
 *                       has to be, negative for lowerMinimumTolerance()
 * \return the lowest minimum, found is false if none is below the reference
 */
LowerMinimum lowerMinimum(MsgHandler                                *msghandler,
                          const ForceField                          *pd,
                          const ACTMol                              *actmol,
                          const ForceComputer                       *forceComp,
                          const SimulationConfigHandler             &simConfig,
                          const std::vector<std::vector<gmx::RVec>> &snapshots,
                          double                                     epot,
                          double                                     toler = -1);

//! \return how much lower in kJ/mol a minimum has to be than the reference to replace it
double lowerMinimumTolerance();

//! \return the number of configurations of a simulation that are minimized in the search for a lower minimum
int lowerMinimumSnapshots();

//! \return how many times the number of conformations of a minimum is minimized at most in the search for a lower minimum
int lowerMinimumRounds();

//! \return the number of minima of which the conformations are minimized without finding a lower one before the search ends
int lowerMinimumStarts();

//! \return how far in kJ/mol above the lowest minimum a minimum may be for the search to make conformations of it
double lowerMinimumWindow();

//! \return the temperature in K of the classical simulation that looks for a lower minimum, if that of the settings is not higher
double lowerMinimumTemperature();

/*! \brief The simulations of the two integrals that give the entropy
 *
 * Both integrals use the same points and weights between zero and one.
 */
struct ThermoIntegration
{
    //! The points of the quadrature
    std::vector<double>       nodes;
    //! Their weights
    std::vector<double>       weights;
    //! The potential energy in kJ/mol of classical simulations, with one
    //! bead, at the temperature times each point
    std::vector<AverageError> classicalEpot;
    //! The kinetic energy in kJ/mol of simulations with beads at the
    //! temperature, with the constant of Planck times each point
    std::vector<AverageError> quantumEkin;
    //! The number of beads of each of these simulations
    std::vector<int>          quantumBeads;
};

//! The thermochemistry of a compound from simulations with beads, see pathIntegralThermochemistry
struct PathIntegralThermo
{
    //! The temperature in K
    double            temperature     = 0;
    //! The number of beads
    int               nbeads          = 0;
    //! The harmonic values
    HarmonicReference harmonic;
    //! The internal energy in kJ/mol relative to the minimum
    AverageError      internalEnergy;
    //! The enthalpy in kJ/mol relative to the minimum, the internal energy plus k_B T
    AverageError      enthalpy;
    //! The heat capacity at constant volume in J/mol K
    AverageError      heatCapacity;
    //! Whether there is a zero point energy, only with more than one bead
    bool              haveZeroPointEnergy = false;
    /*! The zero point energy in kJ/mol: the harmonic one plus the
     * difference of the internal energy of the simulation from the
     * harmonic one, which is exact if the vibrations are in their
     * ground state and the rotation is classical
     */
    AverageError      zeroPointEnergy;
    //! The enthalpy of formation in kJ/mol, if the harmonic reference has one
    AverageError      enthalpyOfFormation;
    //! Whether there is an entropy
    bool              haveEntropy     = false;
    //! The standard entropy in J/mol K
    AverageError      entropy;
    //! The Gibbs energy in kJ/mol relative to the minimum, the enthalpy minus T times the entropy
    AverageError      gibbsEnergy;
    //! The change of the free energy in kJ/mol due to the anharmonicity of the classical compound
    AverageError      anharmonic;
    //! The free energy in kJ/mol of the quantum compound minus that of the classical one
    AverageError      quantum;
    //! The same for harmonic oscillators with the frequencies of the normal modes
    double            quantumHarmonic = 0;
    //! The correction in kJ/mol of the internal energy for the finite number of beads, which is included
    double            beadEnergy       = 0;
    //! The correction in J/mol K of the heat capacity for the finite number of beads, which is included
    double            beadHeatCapacity = 0;
    //! The temperatures in K of the classical simulations for the anharmonicity
    std::vector<double>       classicalTemperature;
    //! Their potential energies in kJ/mol relative to the minimum
    std::vector<AverageError> classicalEpot;
    //! The same for classical harmonic oscillators, half k_B T for each vibration
    std::vector<double>       classicalHarmonic;
    /*! Whether a classical simulation has a potential energy below the
     * minimum, which cannot be: the minimum is not the lowest one that
     * the simulations visit, and there is no entropy
     */
    bool              belowMinimum     = false;
    //! The number of times that a simulation found a lower minimum, from which the thermochemistry started again
    int               nlower           = 0;
    //! The potential energy in kJ/mol of the minimum that the first of these started from
    double            epotFirst        = 0;
    /*! Whether a simulation found a lower minimum that could not be
     * used as the reference, in which case there is no entropy either
     */
    bool              lowerUnused      = false;
    //! The potential energy in kJ/mol of that minimum
    double            epotUnused       = 0;
};

/*! \brief Thermochemistry from the averages of simulations with beads
 *
 * The internal energy \f$E\f$ and the heat capacity are those of the
 * simulation at the temperature \f$T\f$, corrected for the finite number
 * of beads: the difference between harmonic oscillators with infinitely
 * many beads and with the beads of the simulation is added, see
 * harmonicBeadEnergy. For water at room temperature with 32 beads this is
 * 1.8 kJ/mol and -11 J/mol K, what remains is the effect of the number of
 * beads on the anharmonicity. The entropy is
 * \f[ S = S_{cl}^{RRHO} + \frac{E - E_{cl}^{RRHO} - \Delta F_{anh} - \Delta F_q}{T} \f]
 * where RRHO is the classical rigid rotor with harmonic oscillators,
 * \f[ \Delta F_{anh} = -T\int_0^T \frac{E_{cl}(T') - E_{cl}^{RRHO}(T')}{T'^2}dT' \f]
 * is the change due to the anharmonicity of the classical compound, from
 * classical simulations at lower temperatures, where the compound becomes
 * harmonic, and
 * \f[ \Delta F_q = \int_0^1 \frac{2}{g}\left(\langle K\rangle_g - \frac{3N}{2}k_BT\right)dg \f]
 * is the change from the classical to the quantum compound, from
 * simulations in which the constant of Planck is \f$g\f$ times its value,
 * which is the same as atoms that are heavier by \f$1/g^2\f$ and needs
 * fewer beads by the factor \f$g\f$. Of the second integrand the value
 * for harmonic oscillators with the same beads is taken off and the
 * integral for infinitely many beads, which is known, added, such that
 * few points are needed and the number of beads is corrected for here as
 * well.
 *
 * The integral of the anharmonicity holds only if the minimum of the
 * normal mode analysis is the lowest minimum that the simulations
 * visit. If the potential energy of a classical simulation is below
 * that minimum, by more than three times its standard error and
 * lowerMinimumTolerance(), there is no entropy and belowMinimum is set.
 * \param[in] harmonic    The normal mode analysis
 * \param[in] main        The simulation at the temperature with all beads
 * \param[in] integration The simulations of the integrals, nullptr for no entropy
 * \return the thermochemistry, with standard errors from those of the simulations
 * \throws gmx::InvalidInputError if the simulations of the integrals are
 * not there for all points
 */
PathIntegralThermo computeThermochemistry(const HarmonicReference   &harmonic,
                                          const PathIntegralResults &main,
                                          const ThermoIntegration   *integration);

/*! \brief Thermochemistry of a compound from simulations with beads
 *
 * Does the simulations of the two integrals of the entropy, see
 * computeThermochemistry, without files. The classical simulations at a
 * lower temperature are longer by the ratio of the temperatures, at most
 * sixteen times, since their energies are divided by that temperature
 * squared. A simulation in which the constant of Planck is g times its
 * value has g times the beads, rounded down, and is left out if that is
 * one bead, which is classical.
 *
 * With lower, configurations of each classical simulation are minimized,
 * see lowerMinimum, from the highest temperature down. If a minimum
 * below the one of the normal mode analysis is found the simulations
 * stop there, it is returned in lower, and the result has no entropy.
 * \param[in] msghandler For output and warnings
 * \param[in] pd         The force field
 * \param[in] actmol     The compound, one fragment
 * \param[in] xmin       The minimized coordinates of all particles
 * \param[in] forceComp  The force computer
 * \param[in] simConfig  The settings of the simulation with beads, with
 *                       the number of simulations for each integral
 * \param[in] harmonic   The normal mode analysis of the minimized compound
 * \param[in] main       The simulation at the temperature with all beads
 * \param[in] progress   Called after each simulation with the number done
 *                       and the total number, may be empty
 * \param[out] lower     A lower minimum that a classical simulation
 *                       found, may be nullptr for no search
 * \return the thermochemistry
 */
PathIntegralThermo pathIntegralThermochemistry(MsgHandler                         *msghandler,
                                               const ForceField                   *pd,
                                               const ACTMol                       *actmol,
                                               const std::vector<gmx::RVec>       &xmin,
                                               const ForceComputer                *forceComp,
                                               const SimulationConfigHandler      &simConfig,
                                               const HarmonicReference            &harmonic,
                                               const PathIntegralResults          &main,
                                               const std::function<void(int, int)> &progress = {},
                                               LowerMinimum                       *lower = nullptr);

/*! \brief Take a lower minimum as the reference of the thermochemistry
 *
 * Does the normal mode analysis of the lower minimum. If that fails, since
 * a vibration has no frequency, nothing changes.
 * \param[in]    msghandler  For output and warnings
 * \param[in]    pd          The force field
 * \param[in]    actmol      The compound
 * \param[in]    forceComp   The force computer
 * \param[in]    temperature The temperature in K
 * \param[in]    lower       The lower minimum
 * \param[inout] xmin        The coordinates of the reference
 * \param[inout] harmonic    Its normal mode analysis
 * \return whether the lower minimum is the reference now
 */
bool takeLowerMinimum(MsgHandler             *msghandler,
                      const ForceField       *pd,
                      const ACTMol           *actmol,
                      const ForceComputer    *forceComp,
                      double                  temperature,
                      const LowerMinimum     &lower,
                      std::vector<gmx::RVec> *xmin,
                      HarmonicReference      *harmonic);

/*! \brief Look for the lowest minimum of the energy
 *
 * First conformations of the minimum are made by rotation around its
 * bonds and inversion of its amines, see ConformationGenerator, as many
 * as the settings say, and minimized one by one. As soon as one is
 * lower the search goes on from that minimum. It ends when none of the
 * conformations of the lowest minimum is lower, nor any of those of the
 * next minima, lowerMinimumStarts() in total and within
 * lowerMinimumWindow() of the lowest, and after lowerMinimumRounds()
 * times that number of conformations at most. The lowest minimum
 * becomes the reference. A simulation at room temperature seldom crosses
 * the barriers between conformations, and without this the minimum that
 * is found depends on the random numbers.
 *
 * Then a classical simulation, with one bead and without files, starts
 * from the reference, for what is no rotation around a bond, such as
 * the conformations of a ring. Its temperature is
 * lowerMinimumTemperature(), or that of the settings if that is higher:
 * at room temperature the barriers in a ring are seldom crossed either.
 * Configurations of it are minimized, see lowerMinimum, and if one of
 * them is lower it becomes the reference and the search starts again
 * from there, with its conformations. At the higher temperature a
 * minimum has to be the same isomer, see
 * ConformationGenerator::sameIsomer(). This is cheap compared to the
 * simulations with beads, which would otherwise have to be done again.
 *
 * The start may be a structure that is not a minimum, one for which
 * harmonicReference() throws, such as a saddle point that the minimizer
 * does not leave since it is symmetric. Then the lowest of the minima of
 * the configurations that is a minimum becomes the reference.
 * \param[in]    msghandler For output and warnings
 * \param[in]    pd         The force field
 * \param[in]    actmol     The compound, one fragment
 * \param[in]    forceComp  The force computer
 * \param[in]    simConfig  The settings of the simulation with beads
 * \param[in]    maxLower   The largest number of lower minima to take
 * \param[in]    haveReference Whether the start is a minimum, of which
 *                          harmonic is the normal mode analysis
 * \param[inout] xmin       The coordinates of the reference
 * \param[inout] harmonic   Its normal mode analysis, on return its energy
 *                          is that of the start if that is not a minimum
 *                          and no minimum was taken
 * \return the number of times that a lower minimum became the reference,
 *         where the conformations of one reference count as once
 * \throws gmx::InvalidInputError if the start is not a minimum and no
 * minimum was found
 */
int searchLowestMinimum(MsgHandler                    *msghandler,
                        const ForceField              *pd,
                        const ACTMol                  *actmol,
                        const ForceComputer           *forceComp,
                        const SimulationConfigHandler &simConfig,
                        int                            maxLower,
                        bool                           haveReference,
                        std::vector<gmx::RVec>        *xmin,
                        HarmonicReference             *harmonic);

/*! \brief Write the thermochemistry from simulations with beads
 * \param[in]    msghandler For the log file
 * \param[in]    thermo     The thermochemistry
 * \param[inout] jtree      It is added to it, may be nullptr
 */
void reportThermochemistry(MsgHandler               *msghandler,
                           const PathIntegralThermo &thermo,
                           JsonTree                 *jtree);

} // namespace alexandria

#endif
