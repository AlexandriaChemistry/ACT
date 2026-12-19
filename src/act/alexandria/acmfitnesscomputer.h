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

#ifndef ALEXANDRIA_ACMFITNESSCOMPUTER_H
#define ALEXANDRIA_ACMFITNESSCOMPUTER_H

#include <array>
#include <cstddef>
#include <cstdint>
#include <map>
#include <set>
#include <string>
#include <utility>
#include <vector>

#include "act/alexandria/loss_function.h"
#include "act/alexandria/staticindividualinfo.h"
#include "act/basics/chargemodel.h"
#include "act/basics/dataset.h"
#include "act/basics/interactiontype.h"
#include "act/forces/forcecomputer.h"
#include "act/forces/gpusystem.h"
#include "act/ga/fitness_computer.h"
#include "act/ga/genome.h"
#include "act/gpu/gpu.h"
#include "act/molprop/molpropobservable.h"
#include "act/topology/actmol.h"
#include "devcomputer.h"
#include "molgen.h"
#include "sensitivity.h"

namespace gmx
{
class TextWriter;
}

namespace alexandria
{


/*!
 * \brief Computes \f$ \chi^2 \f$ of an individual as its fitness
 */
class ACMFitnessComputer : public ga::FitnessComputer
{

private: 
    //! A vector of devComputers.
    std::vector<DevComputer*>  devComputers_;
    //! StaticIndividualInfo pointer
    StaticIndividualInfo      *sii_ = nullptr;
    //! The force computer
    ForceComputer             *forceComp_;
    //! MolGen pointer
    MolGen *molgen_;
    //! Whether or not to remove molecules that fail to converge in the shell minimization
    bool removeMol_;
    //! Charge generation algorithm
    ChargeGenerationAlgorithm  algorithm_;
    //! Amount of times calcDeviation() has been called
    int numberCalcDevCalled_ = 0;
    /*! For each molecule, the version of the parameters of each interaction
     * type that its topologies were filled with, see
     * StaticIndividualInfo::parameterVersion.
     */
    std::vector<std::map<InteractionType, size_t>> filledVersion_;
    /*! For each molecule and interaction type whose parameters are
     * identified, see StaticIndividualInfo::identifiedParameters, the
     * indices of the trained identifiers of its interactions, made when
     * needed, see parametersChanged
     */
    std::vector<std::map<InteractionType, std::vector<int>>> molIdentifiers_;
    //! For each molecule, the parameter version that its charges were generated with
    std::vector<size_t>                            chargeVersion_;
    //! The parameter version for which only the fixed charges were set, as the GPU generates the others
    std::vector<size_t>                            fixedChargeVersion_;
    //! The timer of each DevComputer, see Timings
    std::vector<size_t>                            devTimers_;
    //! The evaluations compared and those that differed, see ACT_GPU_DEVIATION_CHECK in finishDeviation
    int                                            compactChecks_ = 0, compactDiffer_ = 0;
    //! The same for the deviations computed on the GPU
    int                                            gpuChecks_ = 0, gpuDiffer_ = 0;
    //! The optimized parameters that each molecule on the GPU depends on, see buildDependencies
    std::vector<std::vector<int>>                  molDeps_;
    //! The molecules of molDeps_ and the version of the GPU system, see ForceComputer::gpuVersion
    std::vector<const ACTMol *>                    depsMols_;
    size_t                                         depsVersion_ = 0;
    /*! \brief The dependencies found for each set of molecules and number of parameters
     * These are found again when the molecules on the GPU are made again
     * for a set, as when the datasets alternate.
     */
    std::map<std::pair<std::vector<const ACTMol *>, size_t>, std::vector<std::vector<int>>> depsKept_;
    //! The deviations of a molecule for a set of the parameters it depends on
    struct MolCacheEntry
    {
        bool                  valid = false;
        std::vector<double>   key;
        GpuMoleculeDeviations dev;
        //! The penalty of the charges, see BoundsDevComputer::moleculeBound
        double                bound = 0;
    };
    //! For each replica and molecule, the deviations of the last two sets of its parameters
    std::vector<std::vector<std::array<MolCacheEntry, 2>>> molCache_;
    //! The version of the deviations on the GPU of molCache_, see ForceComputer::gpuDeviationsVersion
    size_t                                         cacheVersion_ = 0;
    //! The evaluations the chain on the GPU was compared with and those that differed, see checkChain
    int                                            chainChecks_ = 0, chainDiffer_ = 0;

    //! The number of molecules computed and skipped, for the log
    size_t                                         nComputedMol_ = 0, nSkippedMol_ = 0;
    /*! \brief The molecules the processor computes and the parameters each depends on
     * For a dataset, see buildHostDependencies. Molecules whose parameters
     * did not change are not computed again, see prepareDeviation.
     */
    struct HostDependencies
    {
        //! The molecules, in the order in which they are computed
        std::vector<const ACTMol *>  mols;
        //! For each the optimized parameters it depends on
        std::vector<std::vector<int>> deps;
        //! For each optimized parameter the molecules that depend on it
        std::vector<std::vector<int>> molecules;
        /*! \brief The parameters of the evaluation before, if it finished
         * Each molecule then has its deviations for these first in
         * hostCache_, such that only the molecules that depend on a
         * parameter with another value have to be looked up, see
         * prepareDeviation. Empty if there are none.
         */
        std::vector<double>           lastValues;
    };
    //! The dependencies of each dataset
    std::map<iMolSelect, HostDependencies>         hostDeps_;
    //! The increases of the targets by a molecule for a set of the parameters it depends on
    struct HostCacheEntry
    {
        bool                                                valid = false;
        std::vector<double>                                 key;
        //! For each DevComputer, see devComputers_
        std::vector<std::vector<TargetIncrease>>            increases;
        //! The penalty of the charges, see BoundsDevComputer::moleculeBound
        double                                              bound = 0;
    };
    //! For each dataset and molecule, the increases of the last two sets of its parameters
    std::map<iMolSelect, std::vector<std::array<HostCacheEntry, 2>>> hostCache_;
    //! The number of molecules the processor computed and skipped
    size_t                                         nHostComputed_ = 0, nHostSkipped_ = 0;
    //! The molecules compared with the cache and those that differed, see ACT_HOST_SKIP_CHECK in finishHostDeviation
    size_t                                         hostChecks_ = 0, hostDiffer_ = 0;
    //! Whether ForceComputer::gpuResidentWhyNot was written to the log
    bool                                           gpuWhyNotReported_ = false;
    //! For each dataset, whether its molecules have data of the targets of the charge properties, see needChargeProperties
    std::map<iMolSelect, std::map<eRMS, bool>>     qPropsData_;
    //! The evaluations that failed, in all and since the last that did not, see evaluationDone
    size_t                                         nFailed_ = 0, nFailedInRow_ = 0;
    //! The failures that are reported each, the others are only counted
    static constexpr size_t                        maxFailureWarnings_ = 10;
    //! The failures in a row after which training stops, since the parameters cannot be evaluated
    static constexpr size_t                        maxFailedInRow_ = 100;

    /*! \brief Count an evaluation, report it if it failed, see sumChiSquared
     * Stops after maxFailedInRow_ failures in a row, which the master and
     * the middlemen decide, as their helpers wait for them.
     * \param[in] msghandler For messages
     * \param[in] failed     Whether it failed
     * \param[in] why        Why, if this process knows, see DeviationTask
     */
    void evaluationDone(MsgHandler *msghandler, bool failed, const std::string &why);

    //! The evaluations in training, for ACT_FAIL_RELAXATION, see armFailure
    size_t nEvaluationsArmed_ = 0;

    /*! \brief For developers and tests, let the n-th evaluation in training fail
     * With ACT_FAIL_RELAXATION=n, the relaxation of the n-th evaluation in
     * training of this process fails, see ForceComputer::failNextRelaxation,
     * which is each one of the task CalcDev::Compute, as in a step of the
     * Monte Carlo chain, or a step of the chain on the GPU. With n:rank only
     * in the process of that rank. It is read each time, such that a test
     * can set it.
     * \param[in] arm Whether to count this evaluation, false after it, which
     *                takes back a request that no relaxation used
     */
    void armFailure(bool arm);


    /*! \brief Make the charges of a molecule on the processor
     * Generated from its structure, or copied from those of its compounds,
     * see MolGen::compoundChargeMap.
     * \param[in]    msghandler For messages
     * \param[inout] actmol     The molecule
     * \param[in]    imol       Its index, see chargeVersion_
     * \param[in]    needQProps Whether the charge properties are needed
     */
    void makeHostCharges(MsgHandler *msghandler,
                         ACTMol     *actmol,
                         size_t      imol,
                         bool        needQProps);

    /*! \brief Whether parameters of a molecule may have changed
     * For the interaction types whose parameters are identified only those
     * of the identifiers of its interactions matter, see
     * StaticIndividualInfo::identifierVersion, for others any change.
     * \param[in] actmol  The molecule
     * \param[in] imol    Its index in the molecules of MolGen
     * \param[in] itype   The interaction type
     * \param[in] since   The parameter version that its topologies were filled with
     * \return true if the topologies may have to be filled again
     */
    bool parametersChanged(const ACTMol *actmol, size_t imol, InteractionType itype, size_t since);

    /*! \brief Update the topology and the charges of a molecule for the parameters now
     * As in prepareDeviation.
     * \param[in]    msghandler Message Handler
     * \param[inout] actmol     The molecule
     * \param[in]    imol       Its index in the molecules of MolGen
     * \param[in]    itUpdate   The interaction types that are optimized
     * \param[in]    gpuCharges Whether the GPU generates the charges, see prepareDeviation
     * \param[in]    needQProps Whether the charge properties are needed
     * \param[in]    allTypes   Whether to fill the parameters of all interaction
     *                          types in the topology, or only of those that the
     *                          processor needs when the GPU makes the rows of
     *                          its parameter tables, see hostNeedsParameters.
     *                          The others then keep their version, such that
     *                          they are filled the next time all are.
     * \return whether the parameters of its topologies were filled or its
     *         charges were generated, see buildHostDependencies
     */
    bool updateMolecule(MsgHandler                      *msghandler,
                        ACTMol                          *actmol,
                        size_t                           imol,
                        const std::set<InteractionType> &itUpdate,
                        bool                             gpuCharges,
                        bool                             needQProps,
                        bool                             allTypes = true);

    /*! \brief Find which molecules on the GPU each optimized parameter changes
     * Each parameter is changed in turn, and the molecules of which the
     * parameters on the GPU change depend on it, see
     * ForceComputer::gpuMoleculeSignatures. Only those molecules have to be
     * computed again when it changes. The parameters and molecules are
     * restored.
     * \param[in] msghandler Message Handler
     * \param[in] selected   The molecules on the GPU
     * \param[in] itUpdate   The interaction types that are optimized
     * \param[in] needQProps Whether the charge properties are needed
     */
    void buildDependencies(MsgHandler                      *msghandler,
                           const std::vector<ACTMol *>     &selected,
                           const std::set<InteractionType> &itUpdate,
                           bool                             needQProps);

    /*! \brief Whether the processor can skip molecules whose parameters did not change
     * Only the energies, the forces and the bounds of the charges are
     * targets, which the processor computes, see finishDeviation, without
     * shells, of which the relaxation may start from where it ended
     * before, see ForceComputer::setKeepShells.
     * \param[in] task       The task
     * \param[in] gpuCharges Whether the GPU computes the charges and energies
     * \return whether it can
     */
    bool hostSkipCandidate(CalcDev task, bool gpuCharges) const;

    /*! \brief Find which molecules each optimized parameter changes, on the processor
     * As buildDependencies, but from the parameters of the topologies of
     * the molecules and their fragments and the charges of their
     * particles, see hostSignature.
     * \param[in] msghandler Message Handler
     * \param[in] ims        The dataset
     * \param[in] selected   The molecules the processor computes
     * \param[in] itUpdate   The interaction types that are optimized
     * \param[in] needQProps Whether the charge properties are needed
     */
    void buildHostDependencies(MsgHandler                      *msghandler,
                               iMolSelect                       ims,
                               const std::vector<ACTMol *>     &selected,
                               const std::set<InteractionType> &itUpdate,
                               bool                             needQProps);

    /*! \brief A hash of everything of a molecule that its energies depend on
     * The parameters of the interactions of its topology and those of its
     * fragments, and the charges and widths of their particles.
     * \param[in] actmol The molecule
     * \return The hash
     */
    static uint64_t hostSignature(const ACTMol *actmol);

    //! \return the values of the optimized parameters in the force field now
    std::vector<double> parameterValues();
    //! The loss function
    LossFunction lossFunction_;

    /*! \brief Compute multipole moments (if needed), for a given molecule
     * @param targets   pointer to a map between the components of chi-squared and the fitting targets
     * @param actmol     the molecule
     */
    void computeMultipoles(std::map<eRMS, FittingTarget> *targets,
                           ACTMol                        *actmol);

    /*!
     * \brief Fill the devComputers vector according to the needs of the user
     * \param[in] msghandler                  Message Handler
     * \param[in] haveInductionCorrectionData Whether or not this energy term is present in the input data
     */
    void fillDevComputers(MsgHandler *msghandler,
                          bool        haveInductionCorrectionData);

public:
    //! \return The number of molecules the processor did not compute since their parameters did not change, see hostSkipCandidate
    size_t hostSkipped() const { return nHostSkipped_; }


    /*! \brief Whether to compare ForceEnergyDevComputer::calcDeviationCompact with calcDeviation
     * For developers, with the environment variable ACT_GPU_DEVIATION_CHECK.
     */
    static bool compactCheck();

    /*! \brief Whether the GPU is to compute the dipoles and quadrupoles
     * If they are targets with a weight and the ESP is not, which needs the
     * charges on the processor anyway, see ForceComputer::setGpuMultipoles.
     * The molecules then take more GPU memory.
     * \param[in] sii The information with the targets of the training set
     * \return whether it is
     */
    static bool gpuMultipolesWanted(StaticIndividualInfo *sii);

    /*! \brief Whether the GPU is to compute the training
     * For a polarizable force field always, if it can, see
     * ForceComputer::gpuTrainable. Without shells, only if energies or
     * forces are a target: the dipoles, quadrupoles and the ESP alone are
     * then computed on the processor, which skips the molecules whose
     * parameters did not change, see hostSkipCandidate.
     * \param[in] pd  The force field
     * \param[in] sii The information with the targets of the training set
     * \return whether it is
     */
    static bool gpuWanted(const ForceField *pd, StaticIndividualInfo *sii);

    /*! \brief Whether the charge properties of the molecules are needed
     * They are needed for the targets of the ESP and the multipoles that
     * have a weight, if the molecules of the dataset have data for them. A
     * target without data adds nothing to the objective function, but would
     * keep the charges on the processor, see prepareDeviation, which is said
     * once.
     * \param[in] msghandler For the warning
     * \param[in] targets    The fitting targets of the dataset
     * \param[in] ims        The dataset
     * \return whether they are needed
     */
    bool needChargeProperties(MsgHandler                          *msghandler,
                              const std::map<eRMS, FittingTarget> &targets,
                              iMolSelect                           ims);

    //! \brief Constructor
    ACMFitnessComputer() = default;

    //! \brief Destructor
    ~ACMFitnessComputer() override;

    /*! Initalize stuff
     * \param[in] msghandler   Message Handler
     * \param[in] sii          pointer to StaticIndividualInfo
     * \param[in] molgen       pointer to molgen
     * \param[in] removeMol    Whether or not to remove molecules that fail to converge in the shell minimization
     * \param[in] forceComp    Pointer to ForceComputer
     * \param[in] algorithm    Charge generation algorithm
     * \param[in] lossFunction The loss function to use
     */
    void init(MsgHandler                *msghandler,
              StaticIndividualInfo      *sii,
              MolGen                    *molgen,
              const bool                 removeMol,
              ForceComputer             *forceComp,
              ChargeGenerationAlgorithm  algorithm,
              LossFunction               lossFunction)
    {
        sii_          = sii;
        forceComp_    = forceComp;
        if (compactCheck())
        {
            forceComp_->setKeepGpuEnergies(true);
        }
        molgen_       = molgen;
        removeMol_    = removeMol;
        algorithm_    = algorithm;
        lossFunction_ = lossFunction;
        if (molgen)
        {
            fillDevComputers(msghandler,
                             molgen->hasMolPropObservable(MolPropObservable::INDUCTIONCORRECTION));
        }
    }

    /*! \brief Do the actual computation
     * \param[in] msghandler Message Handler
     * \param[in] genome    The genome
     * \param[in] trgtFit   The selection to compute
     */
    void compute(MsgHandler                *msghandler,
                 ga::Genome                *genome,
                 iMolSelect                 trgtFit) override;

    /*! \brief The components of the training function of the last evaluation
     * The table that compute writes to the log file, from the fitting
     * targets of the dataset after calcDeviation or calcDeviations. A
     * middleman that computes individuals from the queue sends it with
     * their fitness, such that the master can write it, see
     * TrainFFMiddlemanMode::FITNESS.
     * \param[in] ims The dataset
     * \return The table, empty if there are no components
     */
    std::string components(iMolSelect ims) const;

    /*! \brief Distributes the parameters from middlemen to helpers
     * \param[in] msghandler Message Handler
     * \param[in] params   The force field parameters
     * \param[in] changed  Indication of which parameters have changed and for which
     *                     the forcefield should be updated. If empty, all parameters will
     *                     be updated.
     */
    void distributeParameters(MsgHandler                *msghandler,
                              const std::vector<double> *params,
                              const std::set<int>       &changed);
                     
    /*! \brief Distribute the work
     * \param[in] task Tell the middlemen what task to distribute
     * \return what a poor helper is to do    
     */
    CalcDev distributeTasks(CalcDev task);
    
    /*! \brief Whether the steps of the Monte Carlo chain can run on the GPU
     * After an evaluation of the training set on this node alone, whose
     * deviations the GPU computed and whose molecules may be skipped, see
     * runChain. ACT_NO_GPU_CHAIN turns it off, and so does ACT_GPU_CHAIN_CHECK.
     */
    bool chainReady() const { return chainOk_; }

    /*! \brief Whether the steps of the Monte Carlo chains of several sets can run on the GPU
     * After calcDeviations of new sets, at most as many as there are
     * replicas, see runChains and MCMCMutator::mutateLockstep. With fewer
     * sets the other replicas compute the last set once more.
     * \param[in] nset The number of sets
     */
    bool chainsReady(size_t nset) const { return chainsOk_ && nset == chainsSets_; }

    /*! \brief Whether the same evaluation once more may allow the chain on the GPU
     * The first evaluation of the molecules on the GPU finds which
     * parameters each depends on, see buildDependencies, which the chain
     * needs. The molecules are made again each time another dataset was
     * computed, as the test set after the steps of each individual.
     * \return whether the dependencies were found in the evaluation before,
     *         and the chain was not turned off
     */
    bool chainRetry() const;

    /*! \brief Run steps of the Monte Carlo chain on the GPU, see MCMCMutator::mutate
     * Each step changes a parameter, evaluates the training set as
     * calcDeviation and applies the Metropolis criterion, all on the GPU. The
     * force field gets the parameters at the end.
     * \param[in]  msghandler For messages
     * \param[in]  params     The parameters, of chi2
     * \param[in]  steps      The steps, with their random numbers
     * \param[in]  chi2       The chi squared of params, from the evaluation before
     * \param[in]  haveBest   Whether there is a lowest chi squared
     * \param[in]  bestChi2   The lowest chi squared
     * \param[out] results    The results of the steps
     */
    void runChain(MsgHandler                         *msghandler,
                  const std::vector<double>          &params,
                  const std::vector<gpu::ChainStep>  &steps,
                  double                              chi2,
                  bool                                haveBest,
                  double                              bestChi2,
                  gpu::ChainResults                  *results);

    /*! \brief Run the steps of the Monte Carlo chains of several sets on the GPU, see runChain
     * Each set has a replica on the GPU, which runs its own chain. All
     * have as many steps. The force field gets the parameters of the last
     * set at the end.
     * \param[in]  msghandler For messages
     * \param[in]  params     The parameters of each set
     * \param[in]  steps      The steps of each set
     * \param[in]  chi2       The chi squared of each set
     * \param[in]  haveBest   For each set whether there is a lowest chi squared
     * \param[in]  bestChi2   For each set the lowest chi squared
     * \param[out] results    The results of each set
     */
    void runChains(MsgHandler                                    *msghandler,
                   const std::vector<const std::vector<double> *> &params,
                   const std::vector<std::vector<gpu::ChainStep>> &steps,
                   const std::vector<double>                      &chi2,
                   const std::vector<char>                        &haveBest,
                   const std::vector<double>                      &bestChi2,
                   std::vector<gpu::ChainResults>                 *results);

    /*! \brief The deviation for each of a list of values of single parameters
     * Each point is the parameters with one of them at another value, as
     * the sensitivity analysis takes. For the training set on the GPU the
     * points are steps of the Monte Carlo chains that only compute, see
     * gpu::ChainStep::beta, a chain for each replica, such that a point
     * computes the molecules that depend on its parameter only, see
     * runChains. Otherwise, and for a point whose step failed, as
     * distributeParameters and calcDeviation for each point. The force
     * field and the helpers have the parameters afterwards.
     * \param[in] msghandler Message Handler
     * \param[in] params     The parameters, the same on return
     * \param[in] points     For each point the parameter and its value
     * \param[in] ims        The dataset to do computations on
     * \return the deviation of each point
     */
    std::vector<double> calcPointDeviations(MsgHandler                                   *msghandler,
                                            std::vector<double>                          *params,
                                            const std::vector<std::pair<size_t, double>> &points,
                                            iMolSelect                                    ims);

    /*! \brief Computes deviation from target
     * As prepareDeviation, computeEnergies and finishDeviation. If a
     * displacement of a shell is not a number in any of the processes, the
     * evaluation fails: its deviation is infinite, which rejects the step of
     * the Monte Carlo chain, and the molecule is reported, see NonFiniteError.
     * \param[in] msghandler   Message Handler
     * \param[in] task         The task at hand
     * \param[in] ims          The dataset to do computations on
     * \return the deviation
     */
    double calcDeviation(MsgHandler   *msghandler,
                         CalcDev       task,
                         iMolSelect    ims);

    //! The state of a deviation calculation between its steps, see calcDeviation
    struct DeviationTask
    {
        //! The task at hand
        CalcDev                        task    = CalcDev::Compute;
        //! The dataset
        iMolSelect                     ims     = iMolSelect::Train;
        //! The fitting targets of the dataset
        std::map<eRMS, FittingTarget> *targets = nullptr;
        //! The molecules of the dataset that this node computes
        std::vector<ACTMol *>          selected;
        //! The number of molecules in the dataset
        int                            ntrain  = 0;
        //! The number of these computed here
        int                            nlocal  = 0;
        //! Whether the GPU computes the energies and the charges, see ForceComputer::gpuChargesOnly
        bool                           gpuCharges = false;
        //! Whether the GPU computed the deviations of the energies, and not the energies of the molecules
        bool                           gpuDeviations = false;
        //! The replica, for several sets of parameters at once, see calcDeviations
        size_t                         replica = 0;
        //! Whether molecules whose parameters did not change are skipped, see prepareDeviation
        bool                           skipping = false;
        //! Whether the processor skips molecules whose parameters did not change, see hostSkipCandidate
        bool                           hostSkipping = false;
        //! For each molecule: whether it is computed, the values of the parameters
        //! it depends on, and the entry of molCache_ with its deviations if it is not computed
        std::vector<char>                active;
        //! Empty for a molecule skipped by the processor whose parameters are those of the evaluation before
        std::vector<std::vector<double>> keys;
        //! The parameters of this evaluation if the processor skips molecules, see HostDependencies::lastValues
        std::vector<double>              hostValues;
        std::vector<int>                 hit;
        //! Whether the keys are known, such that the deviations can be kept
        bool                             haveKeys = false;
        //! Whether the chain on the GPU checks this evaluation, see checkChain
        bool                             chainCheck = false;
        //! Whether the evaluation failed in this process, since a displacement
        //! of a shell was not a number, and why, see calcDeviation
        bool                             failed = false;
        std::string                      failure;
    };

    /*! \brief Make the Monte Carlo chain on the GPU for the molecules of the dependencies
     * \param[in] dt The evaluation, after prepareDeviation
     * \return Whether the GPU has it
     */
    bool setupChain(const DeviationTask &dt);

    /*! \brief Add the deviations of the molecules, those that were skipped from the cache
     * See prepareDeviation and hostSkipCandidate.
     * \param[in] msghandler For messages
     * \param[in] dt         The evaluation
     */
    void finishHostDeviation(MsgHandler *msghandler, DeviationTask *dt);

    /*! \brief The cache of a replica as the chain on the GPU has it, see GpuTrainingSystem::chainCache
     * \param[in]  replica The replica
     * \param[out] values  The values of the sets
     * \param[out] valid   Whether each is valid
     */
    void chainCacheOf(size_t replica, std::vector<double> *values, std::vector<char> *valid) const;

    /*! \brief For developers, compare the chain on the GPU with this evaluation
     * With ACT_GPU_CHAIN_CHECK set: after prepareDeviation the molecules
     * skipped, after finishDeviation the chi squared and the sets kept.
     * \param[in] msghandler For messages
     * \param[in] dt         The evaluation
     * \param[in] chi2       The chi squared, after finishDeviation, otherwise negative
     */
    void checkChain(MsgHandler *msghandler, DeviationTask *dt, double chi2);

    /*! \brief The sets kept of a replica from those of the chain on the GPU, see chainCacheOf
     * \param[in] replica The replica
     * \param[in] values  The values of the sets
     * \param[in] valid   Whether each is valid
     */
    void chainCacheTo(size_t replica, const std::vector<double> &values, const std::vector<char> &valid);

    //! The sets kept of all replicas to the chain on the GPU, see chainCacheOf
    void chainCacheSet();

    //! The sets kept of all replicas from the chain on the GPU, see chainCacheTo
    void chainCacheGet();

    //! The multipoles compared and those that differed, see checkMultipoles
    int multipoleChecks_ = 0, multipoleDiffer_ = 0;

    /*! \brief For developers, compare the multipoles of the GPU with those of the processor
     * With ACT_GPU_MULTIPOLE_CHECK set, for each molecule computed.
     * \param[in] msghandler For messages
     * \param[in] dt         The evaluation
     */
    void checkMultipoles(MsgHandler *msghandler, const DeviationTask *dt);

    //! Whether the evaluation before allows the steps of the chain on the GPU, see chainReady
    bool                  chainOk_ = false;
    //! Whether the evaluation before found the dependencies of the molecules on the GPU, see chainRetry
    bool                  depsFound_ = false;
    //! Whether the evaluation of several sets before allows the chains of the replicas, and of how many, see chainsReady
    bool                  chainsOk_   = false;
    size_t                chainsSets_ = 0;
    //! The molecules of that evaluation
    std::vector<ACTMol *> chainMols_;

    /*! \brief Whether an evaluation allows the steps of the chain on the GPU
     * \param[in] dt       The evaluation, after finishDeviation
     * \param[in] nreplica The number of replicas that run a chain, 1 for
     *                     replica 0 alone, otherwise each that of dt
     * \return Whether it does
     */
    bool chainAllowed(const DeviationTask &dt, size_t nreplica = 1);

    /*! \brief Compute the deviations of several sets of parameters
     * As distributeParameters and calcDeviation for each set, at once on
     * the GPU if the force computer has a replica for each, see
     * ForceComputer::setGpuReplicas, and only energies are needed. The
     * force field has the parameters of one of the sets afterwards.
     * \param[in] msghandler Message Handler
     * \param[in] params     The parameters of each set, all of them
     * \param[in] ims        The dataset to do computations on
     * \param[in] newSets    Whether the sets are new individuals, whose
     *                       relaxation starts from the shells on their parents
     *                       rather than from shells kept before, see forgetKeptShells
     * \param[out] components If not nullptr, the components of the
     *                        training function of each set, see components
     * \return the deviation of each set
     */
    std::vector<double> calcDeviations(MsgHandler                               *msghandler,
                                       const std::vector<const std::vector<double> *> &params,
                                       iMolSelect                                ims,
                                       bool                                      newSets = false,
                                       std::vector<std::string>                 *components = nullptr);

    /*! \brief Forget the shells that the previous evaluations kept
     * With -shell_keep the relaxation starts from the shells of the previous
     * evaluation, so the next one starts from the shells on their parents,
     * for instance for another individual, see ForceComputer::forgetKeptShells.
     * The master and the middlemen also tell their helpers, which compute
     * part of the molecules, with CalcDev::ForgetShells, such that all of
     * them start alike. It is called by the master or a middleman while its
     * helpers wait for a task.
     */
    void forgetKeptShells();

    /*! \brief Forget the shells kept in the molecules of this process only
     * What a helper does for CalcDev::ForgetShells, see forgetKeptShells.
     */
    void forgetLocalKeptShells();

    /*! \brief The first step of calcDeviation, before computing energies
     * Receives or sends the dataset, resets the chi squared, updates the
     * topologies and charges of the molecules with the newest parameters
     * and computes their multipoles.
     * \param[in]  msghandler Message Handler
     * \param[in]  task       The task at hand
     * \param[in]  ims        The dataset to do computations on
     * \param[out] dt         The state for the next steps
     * \return false if there are no targets for the dataset, the deviation is zero then
     */
    bool prepareDeviation(MsgHandler    *msghandler,
                          CalcDev        task,
                          iMolSelect     ims,
                          DeviationTask *dt);

    /*! \brief The energy calculation that finishDeviation needs
     * \param[in] dt The state of prepareDeviation
     * \return what to compute for the molecules of dt, nothing without energy targets
     */
    ForceEnergyDevComputer::EnergyTask energyTask(const DeviationTask &dt) const;

    /*! \brief The second step of calcDeviation, the energies of the molecules
     * Energies of the molecules of several calculations can be computed at
     * once with ForceComputer::computeRelaxedEnergies, as energyTask says,
     * instead of this.
     * \param[in]    msghandler Message Handler
     * \param[inout] dt         The state of prepareDeviation, which tells whether the
     *                          GPU computed only the deviations, see useGpuDeviations
     */
    void computeEnergies(MsgHandler *msghandler, DeviationTask *dt);

    /*! \brief Whether the GPU can compute the deviations of the energies of these molecules
     * Instead of the energies of the molecules, see
     * ForceEnergyDevComputer::setupGpuDeviations, for evaluations in
     * training, not for ACT_GPU_DEVIATION_CHECK, which compares them, nor
     * with ACT_NO_GPU_DEVIATIONS, for developers.
     * \param[in] dt The state of prepareDeviation
     * \return whether the deviations are set up on the GPU
     */
    bool useGpuDeviations(const DeviationTask &dt);

    /*! \brief For developers, let the GPU compute the energy deviations of these molecules
     * With ACT_GPU_DEVIATION_CHECK, see ForceEnergyDevComputer::setupGpuDeviations.
     * \param[in] dt The state of prepareDeviation
     */
    void setupGpuDeviations(const DeviationTask &dt);

    /*! \brief The last step of calcDeviation, from the energies computed
     * \param[in]    msghandler Message Handler
     * \param[inout] dt         The state of prepareDeviation
     * \return the deviation
     */
    double finishDeviation(MsgHandler *msghandler, DeviationTask *dt);
    
    //! \return the number of devComputers
    size_t numDevComputers() const { return devComputers_.size(); }

    //! \return the number of evaluations, or steps of chains on the GPU, that failed
    size_t numFailed() const { return nFailed_; }

    /*! \brief Write how many evaluations failed, if any, see evaluationDone
     * \param[in] msghandler For messages
     */
    void reportFailures(MsgHandler *msghandler) const;

    //! \return forceComputer
    const ForceComputer *forceComputer() const { return forceComp_; }
};


} // namespace alexandria


#endif // ALEXANDRIA_ACMFITNESSCOMPUTER_H
