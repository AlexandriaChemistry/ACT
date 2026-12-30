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
 * \author Mohammad Mehdi Ghahremanpour <mohammad.ghahremanpour@icm.uu.se>
 * \author David van der Spoel <david.vanderspoel@icm.uu.se>
 * \author Julian Ramon Marrades Furquet <julian@marrad.es>
 * \author Oskar Tegby <oskar.tegby@it.uu.se>
 */

#ifndef ALEXANDRIA_DEVCOMPUTER_H
#define ALEXANDRIA_DEVCOMPUTER_H

#include <map>
#include <string>
#include <vector>

#include "act/alexandria/confighandler.h"
#include "act/alexandria/loss_function.h"
#include "act/alexandria/molgen.h"
#include "act/alexandria/molhandler.h"
#include "act/alexandria/optimizationindex.h"
#include "act/forcefield/forcefield.h"
#include "act/forces/forcecomputer.h"
#include "act/forces/gpusystem.h"
#include "act/molprop/molpropobservable.h"

namespace gmx
{
class TextWriter;
}

namespace alexandria
{

class ActMol;

/*! \brief The Boltzmann weight of a conformation
 * \param[in] earg The energy above the lowest one, divided by kT
 * \return exp(-earg), and exp(-708) for arguments above 708, such that
 *         the weight is never zero and never increases with the energy
 */
double boltzmannWeight(double earg);

/*! \brief Add the weight and the loss of one molecule to a fitting target
 * Both are multiplied by the weight of the molecule in the selection, see
 * ACTMol::weight, such that the molecule counts as if it were in the data
 * set that many times. All deviations of a molecule are added to their
 * targets like this, on the processor and on the GPU, see
 * gpu::ChainMolecule::weight, such that both give the same sums. What is
 * kept of a molecule for another evaluation is without its weight.
 * \param[inout] target    The fitting target
 * \param[in]    molWeight The weight of the molecule
 * \param[in]    weight    The weight of its deviations, e.g. their number
 * \param[in]    loss      The sum of their losses
 */
void addMoleculeIncrease(FittingTarget *target, double molWeight, double weight, double loss);

/*!
 * Abstract class for chi-squared deviation computation
 * Each DevComputer handles a particular component of chi-squared
 */
class DevComputer
{

protected:
    //! My name
    std::string name_;
    /*! \brief Create a new DevComputer
     * @param name My name
     */
    DevComputer(const std::string  name) : name_(name)
    {}

public:
    //! \brief Destructor
    virtual ~DevComputer() = default;

    /*! \brief Computes a component of the chi-squared deviation.
     * Put the value into the appropriate FittingTarget.
     * @param msghandler    For status and output
     * @param forceComputer The utility to compute forces and energies
     * @param actmols       The molecules to compute the deviation for
     * @param targets       Map between different components of chi-squared and their fitting targets
     * @param forcefield    Pointer to ForceField structure, that should contain the newest parameters
     * @param lossFunction  What functional form to use for the loss function
     */
    virtual void calcDeviation(MsgHandler                    *msghandler,
                               const ForceComputer           *forceComputer,
                               const std::vector<ACTMol *>   &actmols,
                               std::map<eRMS, FittingTarget> *targets,
                               const ForceField              *forcefield,
                               LossFunction                   lossFunction) = 0;
    //! \return my name
    const std::string name() const { return name_; }
};


/*!
 * DevComputer that penalizes parameters out of bounds -> eRMS::BOUNDS
 */
class BoundsDevComputer : public DevComputer
{

private:

    //! Information about each force field parameter
    const std::vector<OptimizationIndex> *optIndex_;
public:
    //! An atom whose charge has bounds, see chargeBounds
    struct ChargeBound
    {
        //! The atom
        int                 atom;
        //! The bounds of its charge
        double              minimum;
        //! The bounds of its charge
        double              maximum;
        //! Its shells and the virtual sites with only this parent
        std::vector<int>    extra;
    };
private:
    //! The atoms with bounds of each molecule, see cachedBounds
    std::map<const ACTMol *, std::vector<ChargeBound>> bounds_;
    //! The force field of those
    const ForceField                                  *boundsForceField_ = nullptr;
public:

    /*! \brief Create a new BoundsDevComputer
     * @param optIndex  pointer to vector containing information about each force field parameter
     */
    BoundsDevComputer(const std::vector<OptimizationIndex> *optIndex)
        : DevComputer("Bounds")
    {
        optIndex_ = optIndex;
    }

    /*! \brief The penalty of each conformation whose shells did not converge
     * Energies of shells that stopped at the maximum number of iterations
     * depend on where the relaxation started, which -shell_keep changes,
     * so parameters for which the shells do not converge are penalized
     * rather than judged by such energies, see ACTMol::shellFailures.
     */
    static constexpr double shellFailurePenalty = 1.0;

    /*! \brief Add the penalty for total atomic charges (including shells and vsites)
     * outside the bounds of their ACM charge parameter to the eRMS::BOUNDS target,
     * and that of the conformations whose shells did not converge, see shellFailurePenalty
     * \param[in]    msghandler    Not used
     * \param[in]    forceComputer Not used
     * \param[in]    actmols       The molecules to compute the deviation for
     * \param[inout] targets       Map of fitting targets, the eRMS::BOUNDS entry is increased if present
     * \param[in]    forcefield    The force field containing the newest parameters
     * \param[in]    lossFunction  Functional form of the loss function
     */
    void calcDeviation(MsgHandler                    *msghandler,
                       const ForceComputer           *forceComputer,
                       const std::vector<ACTMol *>   &actmols,
                       std::map<eRMS, FittingTarget> *targets,
                       const ForceField              *forcefield,
                       LossFunction                   lossFunction) override;

    /*! \brief The penalty of one molecule, as calcDeviation adds it
     * \param[in] mol          The molecule, with its charges
     * \param[in] forcefield   The force field
     * \param[in] lossFunction Functional form of the loss function
     * \return The penalty
     */
    static double moleculeBound(const ACTMol     *mol,
                                const ForceField *forcefield,
                                LossFunction      lossFunction);

    /*! \brief The atoms of a molecule whose charges have bounds
     * Those of the ACM charge parameters with a range. Training does not
     * change them, nor the mutability, therefore they can be kept.
     * \param[in] mol        The molecule
     * \param[in] forcefield The force field
     * \return The atoms, in their order
     */
    static std::vector<ChargeBound> chargeBounds(const ACTMol     *mol,
                                                 const ForceField *forcefield);

    /*! \brief The penalty of one molecule from its atoms with bounds
     * \param[in] mol          The molecule, with its charges
     * \param[in] bounds       Its atoms with bounds, see chargeBounds
     * \param[in] lossFunction Functional form of the loss function
     * \return The penalty, the same as moleculeBound
     */
    static double moleculeBound(const ACTMol                   *mol,
                                const std::vector<ChargeBound> &bounds,
                                LossFunction                    lossFunction);

    /*! \brief The atoms with bounds of a molecule, made once
     * \param[in] mol        The molecule
     * \param[in] forcefield The force field
     * \return The atoms, see chargeBounds
     */
    const std::vector<ChargeBound> &cachedBounds(const ACTMol     *mol,
                                                 const ForceField *forcefield);
};

/*!
 * DevComputer that penalizes frequencies or intensities out of bounds ->
 * eRMS::FREQUENCY or eRMS::INTENSITY
 */
class HarmonicsDevComputer : public DevComputer
{
private:
    //! The MolPropObservable, e.g. quadrupole
    MolPropObservable       mpo_;
    //! Molecule handler for running frequency calculations
    MolHandler              handler_;
    //! Config handler for options
    SimulationConfigHandler simConfig_;
public:

    /*! \brief Create a new FrequencyDevComputer
     * @param mpo     indicating which of the two observables are being used
     */
    HarmonicsDevComputer(MolPropObservable  mpo);

    /*! \brief Minimize each molecule with an optimized reference structure,
     * perform a normal mode analysis and add the deviation of the
     * frequencies or intensities from the reference values to
     * the eRMS::FREQUENCY or eRMS::INTENSITY target
     * \param[in]    msghandler    For status and output
     * \param[in]    forceComputer The utility to compute forces and energies
     * \param[in]    actmols       The molecules to compute the deviation for
     * \param[inout] targets       Map of fitting targets, the frequency or intensity entry is increased
     * \param[in]    forcefield    The force field containing the newest parameters
     * \param[in]    lossFunction  Functional form of the loss function
     */
    void calcDeviation(MsgHandler                    *msghandler,
                       const ForceComputer           *forceComputer,
                       const std::vector<ACTMol *>   &actmols,
                       std::map<eRMS, FittingTarget> *targets,
                       const ForceField              *forcefield,
                       LossFunction                   lossFunction) override;
};

//! An increase of a fitting target by one molecule, see FittingTarget::increase
struct TargetIncrease
{
    //! The target
    eRMS   rms;
    //! The weight
    double weight;
    //! The loss
    double loss;
};

/*!
 * DevComputer that computes the deviation of the electrostatic potential -> eRMS::ESP
 */
class EspDevComputer : public DevComputer
{
public:

    //! Create an ESP deviation computer with current charge-distribution widths.
    EspDevComputer()
        : DevComputer("ESP")
    {
    }

    /*! \brief Compute the electrostatic potential for all molecules and add
     * the squared RMS deviation from the reference ESP to the eRMS::ESP target
     * \param[in]    msghandler    For status and debug output
     * \param[in]    forceComputer The utility to compute forces and energies, used to relax shells and vsites
     * \param[in]    actmols       The molecules to compute the deviation for
     * \param[inout] targets       Map of fitting targets, the eRMS::ESP entry is increased
     * \param[in]    forcefield    The force field containing the newest parameters
     * \param[in]    lossFunction  Not used
     */
    void calcDeviation(MsgHandler                    *msghandler,
                       const ForceComputer           *forceComputer,
                       const std::vector<ACTMol *>   &actmols,
                       std::map<eRMS, FittingTarget> *targets,
                       const ForceField              *forcefield,
                       LossFunction                   lossFunction) override;

    /*! \brief Compute the electrostatic potential of one molecule
     * \param[in] msghandler    For status and debug output
     * \param[in] forceComputer The utility to compute forces and energies, used to relax shells and vsites
     * \param[in] actmol        The molecule
     * \param[in] forcefield    The force field containing the newest parameters
     * \return The number of ESP points and the sum of the squared deviations,
     *         which calcDeviation adds to the eRMS::ESP target
     */
    TargetIncrease moleculeIncrease(MsgHandler          *msghandler,
                                    const ForceComputer *forceComputer,
                                    ACTMol              *actmol,
                                    const ForceField    *forcefield) const;
};

/*!
 * DevComputer that computes the deviation of the polarizability components -> eRMS::POLAR
 */
class PolarDevComputer : public DevComputer
{
private:
    //! Conversion from internal to external units
    //! to make the deviation more comprehensible.
    double convert_ = 1;
public:

    /*! \brief Create a new PolarDevComputer
     */
    PolarDevComputer();

    /*! \brief Compute the polarizability tensor for all molecules and add
     * the deviation from the reference tensor to the eRMS::Polar target
     * \param[in]    msghandler    For status and output
     * \param[in]    forceComputer The utility to compute forces and energies
     * \param[in]    actmols       The molecules to compute the deviation for
     * \param[inout] targets       Map of fitting targets, the eRMS::Polar entry is increased
     * \param[in]    forcefield    The force field containing the newest parameters
     * \param[in]    lossFunction  Functional form of the loss function
     */
    void calcDeviation(MsgHandler                    *msghandler,
                       const ForceComputer           *forceComputer,
                       const std::vector<ACTMol *>   &actmols,
                       std::map<eRMS, FittingTarget> *targets,
                       const ForceField              *forcefield,
                       LossFunction                   lossFunction) override;

};

/*!
 * DevComputer that computes the deviation of the molecular multipole -> 
 * eRMS::DIPOLE, eRMS::QUAD etc.
 */
class MultiPoleDevComputer : public DevComputer
{
private:
    //! The MolPropObservable, e.g. quadrupole
    MolPropObservable mpo_;
    //! Whether the moments of the charge properties are those of the current charges, see setMomentsComputed
    bool              momentsComputed_ = false;
public:

    /*! \brief Create a new MultiPoleDevComputer
     * @param mpo      The MolPropObservable, e.g. quadrupole
     */
    MultiPoleDevComputer(MolPropObservable mpo)
        : DevComputer(mpo_name(mpo)), mpo_(mpo)
    {
    }

    /*! \brief Compute the multipole moment for all molecules and add the
     * deviation from the reference to the corresponding target
     * (eRMS::MU, eRMS::QUAD, eRMS::OCT or eRMS::HEXADEC)
     * \param[in]    msghandler    For status and output
     * \param[in]    forceComputer The utility to compute forces and energies, used to relax shells and vsites
     * \param[in]    actmols       The molecules to compute the deviation for
     * \param[inout] targets       Map of fitting targets, the multipole entry is increased
     * \param[in]    forcefield    The force field containing the newest parameters
     * \param[in]    lossFunction  Functional form of the loss function
     */
    void calcDeviation(MsgHandler                    *msghandler,
                       const ForceComputer           *forceComputer,
                       const std::vector<ACTMol *>   &actmols,
                       std::map<eRMS, FittingTarget> *targets,
                       const ForceField              *forcefield,
                       LossFunction                   lossFunction) override;


    /*! \brief The increase of the target by one molecule
     * As calcDeviation does for each molecule, such that adding it with
     * FittingTarget::increase gives the same target.
     * \param[in]  msghandler    For status and output
     * \param[in]  forceComputer The utility to compute forces and energies, used to place shells and vsites
     * \param[in]  actmol        The molecule
     * \param[in]  forcefield    The force field containing the newest parameters
     * \param[in]  lossFunction  Functional form of the loss function
     * \return The increase
     */
    TargetIncrease moleculeIncrease(MsgHandler          *msghandler,
                                    const ForceComputer *forceComputer,
                                    ACTMol              *actmol,
                                    const ForceField    *forcefield,
                                    LossFunction         lossFunction) const;

    /*! \brief Whether the caller computed the moments of the charge properties
     * With the charges of the atoms, as ACMFitnessComputer::computeMultipoles
     * does, such that they are used as they are for molecules without shells
     * and virtual sites. Otherwise each DevComputer computes them, on a copy
     * of the charge properties.
     * \param[in] computed Whether they are computed
     */
    void setMomentsComputed(bool computed) { momentsComputed_ = computed; }

    //! \return The multipole
    MolPropObservable observable() const { return mpo_; }

    //! \return The fitting target of the multipole
    eRMS target() const;
};

/*!
 * DevComputer the computes the deviation of the molecular energy -> eRMS::EPOT
 * and of the forces, depending on command line options.
 */
class ForceEnergyDevComputer : public DevComputer
{
private:
    //! Whether or not to use Boltzmann weighting of energies and forces
    std::map<eRMS, double> boltzmannTemperature_;

    //! Whether to split off induction correction from induction
    bool        separateInductionCorrection_ = true;

    //! Whether calcDeviation computes the energies, otherwise the caller did, see energyTask
    bool        computeEnergies_ = true;

    /*! \brief Compute Boltzmann weighting factor for this eRMS
     * \param[in] ermsi Which energy or force
     * \return The corresponding beta or zero if no temperature was given
     */
    double computeBeta(eRMS ermsi);
public:

    /*! \brief Set internal variable
     * \param[in] sepIndCorr The new value
     */
    void setSeparateInductionCorrection(bool sepIndCorr) { separateInductionCorrection_ = sepIndCorr; }

    //! \return Internal variable
    bool separateInductionCorrection() const { return separateInductionCorrection_; }

    //! The energy calculation that calcDeviation needs
    struct EnergyTask
    {
        //! Whether energies are needed at all
        bool compute                     = false;
        //! Whether the induction correction is separate, see ForceComputer::computeRelaxedEnergies
        bool separateInductionCorrection = true;
        //! Whether forces are needed
        bool forces                      = false;
    };

    /*! \brief The energy calculation that calcDeviation needs for these targets
     * Such that the caller can compute the energies of several sets of
     * molecules at once, see setComputeEnergies.
     * \param[in] targets The fitting targets
     * \return what to compute
     */
    EnergyTask energyTask(const std::map<eRMS, FittingTarget> &targets) const;

    /*! \brief The deviations of the energies from the energies as the GPU gives them
     * As calcDeviation after ForceComputer::computeRelaxedEnergies on the
     * GPU, without the energies of the conformation data: from
     * ForceComputer::gpuTypeEnergies, with the post-processing of the
     * energies done here. The losses are added to the targets in the same
     * order, such that the results are the same. The deviations of the
     * forces, if they are a target and the GPU computes them, see
     * ForceComputer::setGpuForces, are those of the forces that it copied
     * to the conformations.
     * \param[in]    forceComputer The force computer, with the energies kept, see
     *                             ForceComputer::setKeepGpuEnergies
     * \param[in]    actmols       The molecules
     * \param[inout] targets       The fitting targets
     * \param[in]    lossFunction  The loss function
     * \return false if this cannot be done for these targets or molecules,
     *         then the targets may have changed
     */
    bool calcDeviationCompact(const ForceComputer           *forceComputer,
                              const std::vector<ACTMol *>   &actmols,
                              std::map<eRMS, FittingTarget> *targets,
                              LossFunction                   lossFunction);

    /*! \brief Let the GPU compute the deviations of the energy targets, as calcDeviationCompact
     * In the evaluations of the molecules from now on, see
     * ForceComputer::setGpuDeviations and calcDeviationGpu. Those of the
     * forces on the atoms as well, if they are a target and the GPU
     * computes them, see ForceComputer::setGpuForces: the sums over the
     * conformations of each molecule, in single precision as the forces.
     * \param[in]    forceComputer The force computer, with the molecules on the GPU
     * \param[in]    actmols       The molecules
     * \param[in]    targets       The fitting targets
     * \param[in]    lossFunction  The loss function
     * \return false if the GPU cannot compute them
     */
    bool setupGpuDeviations(const ForceComputer                 *forceComputer,
                            const std::vector<ACTMol *>         &actmols,
                            const std::map<eRMS, FittingTarget> &targets,
                            LossFunction                         lossFunction);

    /*! \brief Add the deviations that the GPU computed in the last evaluation to the targets
     * As calcDeviationCompact, see setupGpuDeviations.
     * \param[in]    forceComputer The force computer
     * \param[inout] targets       The fitting targets
     * \return false if there are none
     */
    bool calcDeviationGpu(const ForceComputer           *forceComputer,
                          std::map<eRMS, FittingTarget> *targets) const;

    /*! \brief The targets the GPU computes the deviations of, in its order
     * As setupGpuDeviations: the targets of the dimers, then whether the
     * potential energy is one.
     * \param[in]  targets The fitting targets
     * \param[out] rms     The targets of the dimers
     * \param[out] epot    Whether the potential energy is a target
     */
    static void gpuTargets(const std::map<eRMS, FittingTarget> &targets,
                           std::vector<eRMS>                   *rms,
                           bool                                *epot);

    /*! \brief Add the deviations of the molecules to the targets
     * As calcDeviationGpu, from the deviations of each molecule, computed
     * on the GPU now or before, in the order of the molecules.
     * \param[in]    molecules  The deviations of each molecule
     * \param[in]    molWeights The weight of each molecule, see addMoleculeIncrease
     * \param[inout] targets    The fitting targets
     */
    void addGpuDeviations(const std::vector<const GpuMoleculeDeviations *> &molecules,
                          const std::vector<double>                        &molWeights,
                          std::map<eRMS, FittingTarget>                    *targets) const;

    /*! \brief Whether calcDeviation computes the energies
     * \param[in] compute If false, the caller computed them as energyTask
     *                    says, with ForceComputer::computeRelaxedEnergies
     */
    void setComputeEnergies(bool compute) { computeEnergies_ = compute; }

    //! An increase of a fitting target, see FittingTarget::increase
    using TargetIncrease = alexandria::TargetIncrease;

    /*! \brief The increases of the targets by one molecule, from its energies and forces
     * As calcDeviation does for each molecule, in the same order, such that
     * adding them with addIncreases gives the same targets. The energies
     * and forces must have been computed.
     * \param[in]  msghandler   For messages
     * \param[in]  actmol       The molecule
     * \param[in]  targets      The fitting targets, only their weights are used
     * \param[in]  lossFunction The loss function
     * \param[out] increases    The increases are appended to this
     */
    void moleculeIncreases(MsgHandler                          *msghandler,
                           ACTMol                              *actmol,
                           const std::map<eRMS, FittingTarget> &targets,
                           LossFunction                         lossFunction,
                           std::vector<TargetIncrease>         *increases);

    /*! \brief Replace successive increases of the same target by their sum
     * Such that adding the increases of a molecule kept from an evaluation
     * before takes little time, see ACMFitnessComputer::finishHostDeviation.
     * Adding the sums gives the targets of the increases one by one up to
     * the rounding of the sums.
     * \param[inout] increases The increases, see moleculeIncreases
     */
    static void sumIncreases(std::vector<TargetIncrease> *increases);

    /*! \brief Add increases to the targets, in their order
     * \param[in]    increases The increases of a molecule, see moleculeIncreases
     * \param[in]    molWeight The weight of the molecule, see addMoleculeIncrease
     * \param[inout] targets   The fitting targets
     */
    static void addIncreases(const std::vector<TargetIncrease> &increases,
                             double                             molWeight,
                             std::map<eRMS, FittingTarget>     *targets);

    /*! \brief Create a new ForceEnergyDevComputer
     * \param[in] boltzmannTemperature Map from the different eRMS terms to a number
     *                                 indicating whether (>0) or not (0) Boltzmann weighting
     *                                 of energies and forces should be done.
     */
    ForceEnergyDevComputer(std::map<eRMS, double>  boltzmannTemperature);

    /*! \brief Compute the relaxed energies, and forces if needed, for all
     * molecules and add the deviation from the reference to the
     * eRMS::EPOT, eRMS::Force2 and interaction energy component targets
     * that have a non-zero weight
     * \param[in]    msghandler    For status and output
     * \param[in]    forceComputer The utility to compute forces and energies
     * \param[in]    actmols       The molecules to compute the deviation for
     * \param[inout] targets       Map of fitting targets, entries with non-zero weight are increased
     * \param[in]    forcefield    The force field containing the newest parameters
     * \param[in]    lossFunction  Functional form of the loss function
     */
    void calcDeviation(MsgHandler                    *msghandler,
                       const ForceComputer           *forceComputer,
                       const std::vector<ACTMol *>   &actmols,
                       std::map<eRMS, FittingTarget> *targets,
                       const ForceField              *forcefield,
                       LossFunction                   lossFunction) override;

};

} // namespace alexandria

#endif //ALEXANDRIA_DEVCOMPUTER_H
