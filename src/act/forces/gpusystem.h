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
 * The topologies and conformations of all molecules of a process resident
 * on the GPU, for computing the energies of relaxed shells, see
 * ForceComputer::computeRelaxedEnergies, with little communication: per
 * evaluation the parameters go to the GPU and the energies come back.
 * \author David van der Spoel <david.vanderspoel@icm.uu.se>
 */
#ifndef ACT_FORCES_GPUSYSTEM_H
#define ACT_FORCES_GPUSYSTEM_H

#include <cstddef>
#include <cstdint>
#include <memory>
#include <string>
#include <utility>
#include <vector>

#include "act/basics/interactiontype.h"
#include "act/gpu/gpu.h"
#include "gromacs/math/vectypes.h"

namespace alexandria
{

class ACTMol;
class ForceComputer;
class ForceField;
class ForceFieldParameter;
struct DeviationReference;
struct ForceReference;

/*! \brief The deviations of one molecule of one replica, see GpuTrainingSystem::moleculeDeviations
 * The caller adds those of all molecules in their order, as
 * ForceEnergyDevComputer::calcDeviationGpu, each times the weight of the
 * molecule, see ACTMol::weight: the values here are without that weight.
 */
struct GpuMoleculeDeviations
{
    //! Whether it is a dimer with interaction energy targets
    bool                dimer = false;
    //! For each target, the sum of the weights and that of the losses over the conformations
    std::vector<double> targets;
    //! Whether its first topology has the potential energy target
    bool                epot  = false;
    //! For each conformation, the weight and the loss of the potential energy
    std::vector<double> epotTerms;
    /*! Whether the GPU computed its dipoles and quadrupoles, see
     * GpuTrainingSystem::setMultipoles: the number of structures and the
     * sum of the losses of the dipoles, and the same of the quadrupoles
     */
    bool                multipole = false;
    std::vector<double> multipoles;
    /*! Whether it has the force target: the number of force components
     * and the sum of their losses over its conformations
     */
    bool                force       = false;
    double              forceWeight = 0;
    double              forceLoss   = 0;
};

/*! \brief The energy targets that GpuTrainingSystem::computeDeviations computes
 * As ForceEnergyDevComputer::calcDeviationCompact, with the induction
 * correction not separate.
 */
struct GpuDeviationSetup
{
    //! The interaction energy targets of the dimers, in the order of the fitting targets
    std::vector<InteractionType>            targets;
    //! The molecules
    std::vector<const ACTMol *>             mols;
    //! The reference interaction energies of each molecule, nullptr if it is no dimer
    std::vector<const DeviationReference *> interaction;
    //! The number of conformations with a loss of each molecule
    std::vector<size_t>                     interactionConfs;
    //! Whether there is a potential energy target, of the first topology of each molecule
    bool                                    epot = false;
    //! The reference potential energies of each molecule, and the number of conformations with a loss
    std::vector<const DeviationReference *> epotReference;
    std::vector<size_t>                     epotConfs;
    //! Whether there is a force target, of the forces on the atoms after relaxing the shells
    bool                                    force = false;
    /*! The reference forces of each molecule, and the topology of the
     * molecule whose forces they are: the dimer (2) or else the first one
     * (0), as ForceEnergyDevComputer::calcDeviation. The GPU has to
     * compute the forces then, see ForceComputer::setGpuForces.
     */
    std::vector<const ForceReference *>     forceReference;
    std::vector<int>                        forceWhat;
    //! The loss function, as LossFunction
    int                                     lossFunction = 0;
};

//! The energies of one interaction type of a topology, see GpuTrainingSystem::typeEnergies
struct GpuTypeEnergies
{
    //! The interaction type
    InteractionType     type = InteractionType::EPOT;
    //! The energy of each conformation after relaxing the shells
    std::vector<double> act;
    //! The energy of each conformation before relaxing, with the shells on their parents
    std::vector<double> before;
};

/*! \brief All topologies of the molecules of a process on the GPU
 * There is a block for each topology of each molecule: the monomers and,
 * for dimers, the dimer, as computeEnergies computes them.
 *
 * With several replicas, all blocks are there once for each replica, each
 * with its own parameters, charges and shells, to compute the molecules
 * for several sets of force field parameters at once: stageParameters
 * takes the parameters of each replica, uploadParameters sends them all,
 * and after computing, selectReplica puts the energies and charges of one
 * replica in the molecules.
 */
//! The bound of the charge of a particle, as BoundsDevComputer::ChargeBound
struct GpuChainBound
{
    //! The particle in the molecule
    int              atom    = 0;
    double           minimum = 0;
    double           maximum = 0;
    //! The particles whose charges are added
    std::vector<int> extra;
};

/*! \brief What the Monte Carlo chain on the GPU needs, see GpuTrainingSystem::setChain
 * The molecules are those of prepare, in their order.
 */
struct GpuChainSetup
{
    //! For each molecule the parameters it depends on
    std::vector<std::vector<int>>           deps;
    //! For each molecule the bounds of its charges
    std::vector<std::vector<GpuChainBound>> bounds;
    //! For each molecule whether it may be skipped
    std::vector<char>                       skippable;
    //! The terms of the total chi squared, in the order of the targets
    std::vector<gpu::ChainTerm>             terms;
    //! The number of parameters
    size_t                                  nparam       = 0;
    //! The parameter of the force field of each, nparam
    std::vector<const ForceFieldParameter *> params;
    //! The loss function, as GpuDeviationSetup
    int                                     lossFunction = 0;
    //! The bound of each conformation whose shells did not converge, see shellFailures
    double                                  shellFailurePenalty = 0;
};

class GpuTrainingSystem
{
public:
    GpuTrainingSystem();
    ~GpuTrainingSystem();
    GpuTrainingSystem(const GpuTrainingSystem &) = delete;
    GpuTrainingSystem &operator=(const GpuTrainingSystem &) = delete;

    /*! \brief Make the system for these molecules, unless it was made already
     * \param[in] pd               The force field
     * \param[in] allmols          The molecules
     * \param[in] maxShellDistance Largest distance of a shell from its parent, 0 for none
     * \param[in] charges          Whether to generate the charges with SQE on the GPU,
     *                             for the molecules that FragmentHandler::sqeOnGpu allows
     * \param[in] fc               To construct the virtual sites of the structures the
     *                             charges are generated for
     * \param[in] nreplica         The number of replicas, at least 1
     * \return false if the GPU cannot compute these molecules, then nothing
     *         else may be called
     */
    bool prepare(const ForceField *pd, const std::vector<ACTMol *> &allmols, double maxShellDistance,
                 bool charges, const ForceComputer *fc, size_t nreplica = 1);

    //! \return the number of replicas, see prepare
    size_t nreplica() const;

    //! \return the memory that the molecules take on the GPU in bytes, see gpu::systemBytes
    size_t bytes() const;

    /*! \brief Make the buffers on the GPU that the evaluations make when they first need them
     * After prepare, such that bytes counts what the molecules take while
     * they are computed, see gpu::reserveEvaluation: the shells kept, the
     * state of the relaxation, and either the energies before and after it
     * for the deviations, with the shells at its start for the steps of
     * the Monte Carlo chain, or the coordinates of the dimers that the
     * induction correction saves. The tables of setDeviations and setChain
     * are not made, they are small.
     * \param[in] keepShells          Whether the shells are kept, see keepShells
     * \param[in] relaxIterations     The most iterations of relax
     * \param[in] inductionCorrection Whether the induction correction is computed, see saveDimers,
     *                                without deviations and chain on the GPU
     */
    void reserveEvaluation(bool keepShells, int relaxIterations, bool inductionCorrection);

    /*! \brief Copy the parameters of the topologies to the GPU, and generate the charges there
     * All replicas get the same parameters.
     * \param[in] pd The force field
     * \param[in] fc To construct the virtual sites of the structures the charges are generated for
     */
    void updateParameters(const ForceField *pd, const ForceComputer *fc);

    /*! \brief Collect the parameters of one replica, for uploadParameters
     * The parameters are those of the force field and of the topologies of
     * the molecules, and the charges those of their atoms, now.
     * \param[in] replica The replica
     * \param[in] pd      The force field
     * \param[in] fc      To construct the virtual sites of the structures the charges are generated for
     */
    void stageParameters(size_t replica, const ForceField *pd, const ForceComputer *fc);

    /*! \brief Copy the parameters that stageParameters collected to the GPU,
     * and generate the charges there
     * \param[in] pd The force field, for the dielectric constant
     */
    void uploadParameters(const ForceField *pd);

    /*! \brief Put the energies and the charges of a replica in the molecules
     * The energies of the other replicas are kept here, compute stores
     * the energies of each replica where they are.
     * \param[in] replica The replica
     */
    void selectReplica(size_t replica);

    /*! \brief The largest difference between the charges on the GPU and those of the molecules
     * \return the difference and the charge, for ACT_GPU_RESIDENT_CHECK
     */
    std::pair<double, double> chargeDifference() const;

    /*! \brief Copy the charges generated on the GPU to the molecules and their fragments,
     * for the processor, for instance for BoundsDevComputer, those of the
     * replica of selectReplica
     */
    void copyChargesToMolecules();

    //! Put the shells on their parents, as ForceComputer::computeRelaxedEnergies
    void resetShells();

    //! Start counting the conformations whose shells do not converge anew, see shellFailures
    void resetShellFailures();

    /*! \brief Keep the shells of all topologies, for restoreShells
     * Nothing is kept when a displacement was not finite since the last call.
     */
    void keepShells();

    /*! \brief Put back the shells that keepShells kept, to start the relaxation there
     * \param[in] what As for compute
     * \return whether there were shells kept
     */
    bool restoreShells(int what);

    //! Forget the shells that keepShells kept, the next relaxation starts from the parents
    void forgetShells();

    //! Construct the virtual sites
    void constructVsites();

    /*! \brief Keep the energies of the calculations as the GPU gives them, for typeEnergies
     * \param[in] keep Whether to keep them
     */
    void setKeepEnergies(bool keep);

    /*! \brief The energies of each interaction type of a topology of a molecule
     * As compute stores them in the conformation data, for the replica of
     * selectReplica: those after relaxing are from the last calculation, those
     * before relaxing from the last one with backup. Needs setKeepEnergies.
     * \param[in]  mol      The molecule
     * \param[in]  what     0 or 1 for a monomer, 2 for the dimer
     * \param[out] energies The interaction types, in increasing order
     * \return false if there are no energies of this topology
     */
    bool typeEnergies(const ACTMol *mol, int what, std::vector<GpuTypeEnergies> *energies) const;

    /*! \brief Set what computeDeviations computes, the energy targets and their reference data
     * The reference data are copied to the GPU, unless they are those of the
     * last call. The energies are kept on the GPU from then on.
     * \param[in] setup The targets
     * \return false if the GPU cannot compute these, then computeDeviations does nothing
     */
    bool setDeviations(const GpuDeviationSetup &setup);

    //! \return whether computeDeviations computes deviations, see setDeviations
    bool deviationsReady() const;

    //! \return whether those include the forces, which have to be computed then, see GpuDeviationSetup::force
    bool deviationForces() const;

    /*! \brief Keep the energies of compute on the GPU only, for computeDeviations
     * Then compute does not copy the energies to the molecules, nor wait for the GPU.
     * \param[in] only Whether to do so, needs setDeviations
     */
    void setDeviationsOnly(bool only);

    /*! \brief Compute the deviations of the energies of all replicas on the GPU
     * From the energies of the last calculations, as typeEnergies.
     */
    void computeDeviations();

    /*! \brief The deviations of computeDeviations of the replica of selectReplica
     * Of all molecules, which must all have been active, see setActiveMolecules.
     * \param[out] sums For each target of setDeviations, then for the potential
     *                  energy and then for the forces: the sum of the weights
     *                  and that of the losses, those of each molecule times
     *                  the weight of the molecule, see ACTMol::weight
     * \return false if there are none
     */
    bool deviationSums(std::vector<std::pair<double, double>> *sums) const;

    /*! \brief The deviations of one molecule of the replica of selectReplica
     * From the last computeDeviations, in which the molecule was active.
     * \param[in]  mol The molecule, its index in the molecules of prepare
     * \param[out] dev The deviations
     * \return false if there are none
     */
    bool moleculeDeviations(size_t mol, GpuMoleculeDeviations *dev) const;

    /*! \brief Compute only some molecules of a replica in the next evaluation
     * Until the end of computeRelaxedEnergies, after which all are active
     * again. The others keep their shells and are not staged, see stageParameters.
     * \param[in] replica The replica, or -1 for all
     * \param[in] active  Whether each molecule of prepare is computed
     */
    void setActiveMolecules(int replica, const std::vector<char> &active);

    /*! \brief A signature of the parameters of each molecule as they go to the GPU
     * Stages the parameters of all molecules of the first replica, from the
     * force field and the molecules now. Molecules with the same signature
     * get the same results.
     * \param[in] pd The force field
     * \param[in] fc To construct the virtual sites of the structures the charges are generated for
     * \param[in] changed  If not nullptr, for each molecule whether its
     *                     parameters may have changed since \p previous was made
     * \param[in] previous The signatures of before, which the molecules that
     *                     did not change keep. Without these all are made.
     * \return a hash of the parameters of each molecule
     */
    std::vector<uint64_t> moleculeSignatures(const ForceField            *pd,
                                             const ForceComputer         *fc,
                                             const std::vector<char>     *changed  = nullptr,
                                             const std::vector<uint64_t> *previous = nullptr);

    //! \return a number that changes when the system is made again, see prepare
    size_t version() const;

    /*! \return whether the GPU makes the rows of the parameter tables from
     * recipes, see gpu::createRowRecipes, and the moving shells, the virtual
     * sites and the structures of the charge generation as well
     */
    bool recipeRows() const;

    /*! \return whether the GPU makes the fixed parts of the charges as
     * well, see gpu::createChargeRecipes, such that the processor need not
     * update them, see FragmentHandler::updateFixedCharges
     */
    bool chargeRecipes() const;

    //! \return why prepare failed, empty if it did not
    const std::string &whyNot() const;

    //! \return a number that changes when the system or the deviations are made again, see setDeviations
    size_t deviationsVersion() const;

    /*! \brief Compute all interactions, the energies go to the conformation data
     * \param[in] what   0 or 1 for a monomer, -2 for both, 2 for the dimers, -1 for all
     * \param[in] forces Whether to compute the forces too, needed before relax
     * \param[in] backup Whether the energies of all molecules of all replicas
     *                   are backed up as well, as the energies before relaxing
     * \param[in] shellsOnly With the deviations only, see setDeviationsOnly:
     *                   whether nothing but shells moved since the last call for
     *                   these molecules, such that only the energies of the
     *                   interactions with shells are computed again
     */
    void compute(int what, bool forces = true, bool backup = false, bool shellsOnly = false);

    /*! \brief Compute only the forces, for relax, without the energies
     * Does not wait for the GPU, the energies of the molecules do not change.
     * \param[in] what As for compute
     */
    void computeForces(int what);

    /*! \brief Spread the forces on the virtual sites over their parents
     * After compute with forces, once, as VsiteHandler::distributeForces:
     * the forces on the sites become zero.
     * \param[in] what As for compute
     */
    void spreadVsiteForces(int what);

    /*! \brief Copy the forces of a replica to the conformation data of the molecules
     * Those of the monomers and the dimers of the molecules that are
     * computed, see setActiveMolecules, as they are on the GPU after
     * compute with forces and spreadVsiteForces. Waits for the GPU.
     * \param[in] replica The replica
     */
    void downloadForces(size_t replica);

    //! \return whether keepShells kept shells that restoreShells can put back
    bool haveKeptShells() const;

    /*! \brief Whether relax can start from the forces on the shells alone, see gpu::RelaxSettings::shellStart
     * \return whether the forces on the shells follow from their interactions with shells
     */
    bool shellStart() const;

    /*! \brief How often relax passed over all conformations for the forces on the atoms of those that stalled
     * Since the last call, see gpu::relaxAtomForcePasses: when it did, the
     * relaxation would have taken less time without gpu::RelaxSettings::shellStart.
     */
    size_t relaxAtomForcePasses();

    /*! \brief Relax the shells
     * \param[in]  what         -2 for both monomers, 2 for the dimers, -1 for all together
     * \param[in]  relaxMonomer For dimers, whether to relax the shells of each monomer
     * \param[in]  settings     The settings
     * \param[out] nFailed      The number of conformations whose shells did not converge
     * \return the number of conformations computed in all iterations
     */
    size_t relax(int what, const bool relaxMonomer[2], const gpu::RelaxSettings &settings,
                 size_t *nFailed);

    /*! \brief The statistics of the relaxations that did not poll the GPU
     * See gpu::RelaxSettings::poll. Waits for the GPU. As relax, a
     * displacement that was not finite means the shells are not kept.
     * \param[out] nFailed The number of slots whose shells did not converge
     * \return The number of slots computed in all iterations
     */
    size_t relaxStatistics(size_t *nFailed);

    /*! \brief The conformations of the monomers and the dimer of a molecule
     * whose shells did not converge in their last relaxation, as
     * ACTMol::shellFailures, in the relaxations since resetShellFailures.
     * Waits for the GPU after a relaxation.
     * \param[in] mol     The molecule
     * \param[in] replica The replica
     * \param[in] what    0 or 1 for a monomer, 2 for the dimer, -1 for all three
     * \return The number of conformations
     */
    size_t shellFailures(size_t mol, size_t replica, int what = -1);

    /*! \brief Whether prepare makes blocks of the structures of the multipoles
     * The structures of the charge properties with a dipole or quadrupole
     * of reference, see ACTMol::setMultipoleConformations, whose shells are
     * relaxed with the monomers, for the moments on the GPU.
     * \param[in] multipoles Whether to make them
     */
    void setMultipoleBlocks(bool multipoles);

    /*! \brief Copy the structures and the references of the multipoles to the GPU
     * Needs prepare with setMultipoleBlocks first.
     * \param[in] lossFunction The loss function, as GpuDeviationSetup
     * \return Whether there are any
     */
    bool setMultipoles(int lossFunction);

    //! \return Whether the GPU has the multipoles, see setMultipoles
    bool multipolesReady() const;

    /*! \brief The deviations of the dipoles and quadrupoles of the molecules computed last
     * See gpu::computeMultipoles, the molecules of the monomers used last,
     * after their relaxation. Waits for the GPU.
     * \param[out] sums Four values for each molecule
     * \return Whether the GPU has the multipoles, see setMultipoles
     */
    bool multipoleSums(std::vector<double> *sums);

    /*! \brief For developers, print the structure of the multipoles of a molecule on the GPU and the processor
     * \param[in] mol   The molecule
     * \param[in] hostX The structure as the processor computes it
     */
    void multipoleDebug(size_t mol, const std::vector<gmx::RVec> &hostX);

    /*! \brief Prepare the Monte Carlo chain on the GPU, see gpu::createChain
     * Needs setDeviations first. The sets kept are empty. Each replica runs
     * a chain of its own, the molecules of the chain are those of all
     * replicas, replica 0 first, see gpu::ChainSystem.
     * \param[in] setup The molecules, bounds and terms
     * \return Whether the GPU can do it, it needs the charges of the
     *         molecules with bounds
     */
    bool setChain(const GpuChainSetup &setup);

    //! \return Whether there is a chain, see setChain
    bool haveChain() const;

    /*! \brief The number of values of a set kept of a molecule, see gpu::chainEntrySize
     * \param[in] mol The molecule of the chain, replica*nmol + molecule
     * \return The number
     */
    size_t chainEntrySize(size_t mol) const;

    /*! \brief The layout of a set kept of a molecule, see gpu::chainEntrySize
     * \param[in]  mol     The molecule
     * \param[out] ndimer  The number of sums of its dimer, 0 if it has none
     * \param[out] nepot   The number of terms of its potential energy, 0 if none
     * \param[out] nmultipole The number of deviations of its multipoles, 0 if none
     * \param[out] nforce  If not nullptr, the number of sums of its forces, which
     *                     follow those of the multipoles, 0 if none
     * \return Whether it has a dimer and potential energy terms, as GpuMoleculeDeviations
     */
    std::pair<bool, bool> chainLayout(size_t mol, size_t *ndimer, size_t *nepot, size_t *nmultipole,
                                      size_t *nforce = nullptr) const;

    /*! \brief Set or get the sets kept, see gpu::chainSetCache
     * \param[inout] values For each molecule of each replica two sets, replica 0 first
     * \param[inout] valid  For each molecule of each replica whether each is valid
     * \param[in]    set    Whether to set them, otherwise get them
     */
    void chainCache(std::vector<double> *values, std::vector<char> *valid, bool set);

    /*! \brief The values of the parameters, see gpu::chainSetParameters
     * \param[in] params The values of each replica, replica 0 first
     */
    void chainParameters(const std::vector<double> &params);

    /*! \brief Which molecules to compute on the GPU, see gpu::chainSkip
     * \param[in] canSkip Whether molecules may be skipped
     */
    void chainSkip(bool canSkip);

    /*! \brief Which molecules are computed, see gpu::chainActive
     * \param[out] active For each molecule of each replica whether it is computed
     * \param[out] hit    For each molecule of each replica the set kept with its values, -1 if none
     */
    void chainActive(std::vector<char> *active, std::vector<int> *hit);

    /*! \brief The chi squared on the GPU, see gpu::chainComputeChi2 and gpu::chainChi2
     * \param[in] keep Whether to keep the deviations
     * \return The chi squared of replica 0, waits for the GPU
     */
    double chainChi2(bool keep);

    /*! \brief For developers, whether the GPU makes the values that the processor would upload
     * The values of the parameters on the GPU, see chainParameters, are
     * copied to those of the recipes and the charge generation, see
     * gpu::chainApply, and compared with those of the force field now.
     * \return The number of values that differ, -1 if the GPU does not
     *         make them from the recipes
     */
    int chainCheckValues();

    /*! \brief Whether the steps of the chain can run on the GPU alone
     * \param[in] nreplica The replicas that run a chain, all those of the system
     * \return Whether all that the evaluations need follows from the parameters there
     */
    bool chainCapable(size_t nreplica = 1) const;

    /*! \brief Start the steps of the chain, see gpu::chainSetSteps
     * The parameters on the GPU must be those of chi2, see chainParameters,
     * and the sets kept those of the processor, see chainCache. The
     * evaluations use the masks of the chain, see gpu::chainMask, until chainEnd.
     * \param[in] steps    The steps of each replica, replica 0 first, as many for each
     * \param[in] chi2     For each replica the chi squared of its parameters
     * \param[in] haveBest For each replica whether there is a best one
     * \param[in] bestChi2 For each replica the chi squared of the best
     */
    void chainBegin(const std::vector<gpu::ChainStep> &steps,
                    const std::vector<double>         &stepSize,
                    const std::vector<double>         &lower,
                    const std::vector<double>         &upper,
                    const std::vector<char>           &bounded,
                    const std::vector<double>         &temperature,
                    const std::vector<double>         &chi2,
                    const std::vector<char>           &haveBest,
                    const std::vector<double>         &bestChi2);

    /*! \brief Change the parameter of a step and prepare its evaluation
     * The values on the GPU follow, as uploadParameters, and the molecules
     * whose parameters did not change are skipped.
     * \param[in] step   The step
     * \param[in] params The parameter it changes, of each replica
     * \param[in] pd     The force field, for the dielectric constant
     */
    void chainPropose(size_t step, const std::vector<int> &params, const ForceField *pd);

    /*! \brief Whether the steps of the chain can run over the molecules that depend on the parameter of each step only
     * See gpu::chainNarrow: for systems without moving shells and without
     * dimers. The chain then starts with chainPrimeBegin, an evaluation as
     * that of a step, see ForceComputer::chainEvaluateGpu, and chainPrimeEnd.
     */
    bool chainNarrow() const;

    //! Whether the steps run over these molecules only, after chainPrimeEnd
    bool chainNarrowSteps() const;

    /*! \brief Prepare the evaluation at the parameters at the start of the chain, after chainBegin, see chainNarrow
     * \param[in] pd The force field, for the dielectric constant
     */
    void chainPrimeBegin(const ForceField *pd);

    //! Keep the deviations of that evaluation, see gpu::chainPrime
    void chainPrimeEnd();

    //! Evaluate the step that chainPropose made over the molecules that depend on its parameter, if chainNarrowSteps
    void chainEvaluateNarrow();

    /*! \brief The chi squared of the evaluation of a step and the Metropolis criterion
     * \param[in] step   The step
     * \param[in] params The parameter it changed, of each replica
     * \param[in] failed Whether the evaluation failed, see gpu::chainStepAfter
     */
    void chainFinish(size_t step, const std::vector<int> &params, bool failed = false);

    /*! \brief The results of the steps, waits for the GPU
     * What the processor kept of the charges and the values on the GPU is
     * made again in the next evaluation.
     * \param[out] results The results of each replica
     */
    void chainEnd(std::vector<gpu::ChainResults> *results);

    //! Copy the shells of the relaxed monomers to the dimers, as copyRelaxedMonomerShells
    void copyRelaxedMonomerShells();

    //! Keep the coordinates of the dimers
    void saveDimers();

    //! Restore the coordinates of the dimers kept by saveDimers
    void restoreDimers();

private:
    class Impl;
    std::unique_ptr<Impl> impl_;
};

} // namespace alexandria

#endif
