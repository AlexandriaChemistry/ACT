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
 */

#ifndef ALEXANDRIA_TRAIN_FF_H
#define ALEXANDRIA_TRAIN_FF_H

#include <cstdio>
#include <map>
#include <memory>
#include <string>
#include <vector>

#include "act/alexandria/acmfitnesscomputer.h"
#include "act/alexandria/acminitializer.h"
#include "act/alexandria/confighandler.h"
#include "act/alexandria/molgen.h"
#include "act/alexandria/queuebalance.h"
#include "act/alexandria/sensitivity.h"
#include "act/alexandria/staticindividualinfo.h"
#include "act/alexandria/train_progress.h"
#include "act/basics/chargemodel.h"
#include "act/basics/dataset.h"
#include "act/basics/msg_handler.h"
#include "act/forces/forcecomputer.h"
#include "act/ga/gene_pool.h"
#include "act/ga/genetic_algorithm.h"
#include "act/ga/genome.h"
#include "act/ga/mutator.h"
#include "act/ga/npointcrossover.h"
#include "act/ga/penalizer.h"
#include "act/ga/probability_computer.h"
#include "act/ga/selector.h"
#include "act/ga/terminator.h"
#include "act/utility/communicationrecord.h"
#include "gromacs/commandline/filenm.h"
#include "gromacs/commandline/pargs.h"

namespace alexandria
{

class JsonTree;

/*! \brief Wrapper for closing a file
 * Will print a warning if something is wrong when closing.
 * \param[in] fp The file pointer
 */
void my_fclose(FILE *fp);

/*! \brief The class that does all the optimization work.
 * This class inherits the MolGen class that holds molecule data and
 * properties, and the Bayes class, that does the Monte Carlo steps.
 *
 * The class can run as a Master process or as a Helper process.
 */
class OptACM : public ConfigHandler
{

private:
    //! Whether or not to remove molecules that fail to converge in the shell minimization
    bool bRemoveMol_ = true;
    //! ACT Communication data structure
    CommunicationRecord   commRec_;
    //! GROMACS output environment
    gmx_output_env_t     *oenv_ = nullptr;
    //! Message handler
    MsgHandler            msghandler_;
    //! MolGen instance
    MolGen                mg_;
    //! BayesConfigHandler instance
    BayesConfigHandler    bch_;
    //! GAConfigHandler instance
    GAConfigHandler       gach_;
    //! StaticIndividualInfo instance
    StaticIndividualInfo *sii_;
    //! Base names for FF output
    std::map<iMolSelect, std::string> outputFileName_;

    // This is for MASTER node
    //! GeneticAlgorithm instance
    ga::GeneticAlgorithm    *ga_           = nullptr;

    //! Pointer to ForceComputer
    ForceComputer           *forceComp_    = nullptr;
    //! The file options, for finishLayout
    std::vector<t_filenm>    filenames_;
    //! The node of each process, see placeRanks
    std::vector<int>         nodeOfRank_;
    //! The GPU of each process, numbered from 0 over all nodes
    std::vector<int>         gpuOfRank_;
    //! The GPUs that train with -lockstep 0, see countGpus
    int                      gpus_           = 0;
    //! What is known about these GPUs and the memory of the molecules on them
    GpuLimits                gpuLimits_;
    //! Whether the processes get their tasks in layoutAfterRead
    bool                     layoutDeferred_ = false;
    //! Pointer to ACMFitnessComputer since it will be initialized later
    ACMFitnessComputer      *fitComp_      = nullptr;
    //! Storing the mutator used
    ga::Mutator             *mutator_      = nullptr;
    //! Probability
    ga::ProbabilityComputer *probComputer_ = nullptr;
    //! Initializer
    ACMInitializer          *initializer_  = nullptr;
    //! Selector
    ga::RouletteSelector    *selector_     = nullptr;
    //! CrossOver
    ga::NPointCrossover     *crossover_    = nullptr;
    //! Terminators
    std::vector<ga::Terminator*> terminators_;
    //! Penalizers
    std::vector<ga::Penalizer*>  penalizers_;
    //! Reports the training for a program that follows it, with -progress only
    std::unique_ptr<TrainProgress> progress_;
    /*!
     * \brief Print to log file (if it exists), the estimated number of times
     * we will call calcDeviation per dataset
     */
    void printNumCalcDevEstimate();

    /*!
     * \brief Print a table about the parameters in a best genome(s) and a population
     *        to the logfile, if it exists
     * \param[in] genome the best Genome object (for different datasets)
     * \param[in] pop    the population to define summary statistics
     * \param[in] jtree  for machine readable output
     */
    void printGenomeTable(const std::map<iMolSelect, ga::Genome> &genome,
                          const ga::GenePool                     &pop,
                          JsonTree                               *jtree);

public:

    //! Constructor
    OptACM() : mg_(&commRec_)
    {
        sii_ = new StaticIndividualInfo(&commRec_);
    }

    //! Destructor
    ~OptACM();

    /*! \brief Add my options to the command line
     * \param[inout] pargs   Flags
     * \param[inout] fnms  File names
     */
    void add_options(std::vector<t_pargs>  *pargs,
                     std::vector<t_filenm> *fnms) override;
    
    /*! \brief Evaluate arguments after parsing.
     */
    void check_pargs(MsgHandler *msghandler) override;

    /*! \brief Routine to be called after processing options
     * \param[in] filenames The file names
     */
    void optionsFinished(const std::vector<t_filenm> &filenames);

    /*! \brief Whether the processor computes the molecules because of the forces
     * The GPU computes the forces of the atoms too when they are a
     * target, see ForceComputer::setGpuForces, unless a developer turned
     * that off with ACT_NO_GPU_FORCES. Then the processor computes the
     * molecules, one individual at a time, see chooseLockstep.
     * \return whether -fc_force is larger than zero and the GPU does not compute the forces
     */
    bool forcesOnProcessor();

    /*! \brief Whether the middlemen compute the individuals of a group together on the GPU
     * As ForceComputer::gpuCharges tells for the GPU of the master. With
     * -nogpu_master the master has none, and tells from the build, the
     * options, the force field and the device files of its node.
     * \return whether they do, see balanceQueue
     */
    bool middlemenTrainOnGpu();

    /*! \brief Tell whether the GPU or the processor computes the training
     * By default the GPU, if there is one, for force fields with and
     * without shells, see ForceComputer::gpuTrainable and
     * ACMFitnessComputer::gpuWanted. If not, the note gives the reason.
     * For the master, when the force field and the targets are known.
     * \return a line for the log file
     */
    std::string gpuTrainingNote();

    /*! \brief Count the GPUs that train, for -lockstep 0
     * The master finds out whether the GPU trains the force field, and
     * what is known about the GPUs, see GpuLimits, and tells the others.
     * It also decides whether the processes get their tasks after the
     * molecules were read, see layoutAfterRead. Called by all processes.
     * \param[in] filenames The file options, for the force field
     */
    void countGpus(const std::vector<t_filenm> &filenames);

    /*! \brief Choose -lockstep and the number of processes, for -lockstep 0
     * See planLockstep. Called by all processes, after countGpus and before
     * the roles of the processes are set, see CommunicationRecord::init.
     * \param[out] working   Whether each process works, see spreadOverGpus
     * \return the number of processes that work, 0 if all
     */
    int chooseLockstep(std::vector<char> *working);

    /*! \brief Give the processes their tasks, see CommunicationRecord::init
     * \param[in] working Whether each process works
     * \param[in] nactive The number of processes that work, 0 if all
     */
    void finishLayout(const std::vector<char> &working, int nactive);

    /*! \brief Give the processes their tasks when the master has read the molecules
     * With -lockstep 0 on GPUs, the master measures the GPU memory that
     * the molecules of the training set take, see
     * ForceComputer::measureGpuMemory, such that the middlemen are planned
     * for what fits, see planLockstep. Until then the other processes
     * prepare as middlemen without starting their GPU, which the working
     * ones do here. Called by all processes from MolGen::Read; does
     * nothing if the tasks were given in optionsFinished.
     */
    void layoutAfterRead();

    //! \return the message handler
    MsgHandler *msgHandler() { return &msghandler_; }

    /*! \brief Initialize the force computer.
     * This must be done only after reading the force field file
     */
    void initForceComputer();

    /*! \brief Check how the master hands out the individuals from a queue
     * Sets -lockstep to 1 if the GPU cannot compute several individuals at
     * once, and notes if the middlemen share the individuals unevenly,
     * with numbers of processes that share them evenly.
     * \param[in] tw To write the notes to, as well as to stderr, may be nullptr
     */
    void balanceQueue(gmx::TextWriter *tw);

    /*! \brief Initialize charge generation
     * \param[in] ims The data set to do the work for
     */
    void initChargeGeneration(iMolSelect ims);

    /*! \brief Do the actual optimization.
     * Afterwards, a sensitivity analysis is done as selected with
     * the -sensitivity option, see GAConfigHandler::sensitivity.
     * \param[in] optimize        If true an optimization will be done
     * \param[in] sensitivityFile JSON file for the results of the
     *                            sensitivity analysis
     * \param[in] jtree           for machine readable output, gets a
     *                            summary of the sensitivity analysis
     * \return true if better parameters were found.
     */
    bool runMaster(bool               optimize,
                   const std::string &sensitivityFile,
                   JsonTree          *jtree);

    /* * * * * * * * * * * * * * * * * * * * * *
    * BEGIN: Initializing stuff                *
    * * * * * * * * * * * * * * * * * * * * * */

    /*! \brief Initialize the main components of the
     * Genetic Algorithm, just on the master.
     * \param[in] fnm       Names of files selected by user
     * \param[in] algorithm Will be passed on to mutator
     * \return 1 of all is well, 0 otherwise
     */
    int initMaster(const std::vector<t_filenm> &fnm,
                   ChargeGenerationAlgorithm    algorithm);

    /* * * * * * * * * * * * * * * * * * * * * *
    * END: Initializing stuff                  *
    * * * * * * * * * * * * * * * * * * * * * */

    /* * * * * * * * * * * * * * * * * * * * * *
    * BEGIN: Getters and setters               *
    * * * * * * * * * * * * * * * * * * * * * */

    //! \return whether or not we remove problematic compounds
    bool removeMol() const { return bRemoveMol_; }

    //! \return The communication record
    const CommunicationRecord *commRec() const { return &commRec_; }

    /*! \brief Set the output environment pointer \p oenv_
     * \param[in] oenv the reference pointer
     */
    void setOenv(gmx_output_env_t *oenv) { oenv_ = oenv; }

    //! \brief Get the output environment \p oenv_ pointer
    gmx_output_env_t *oenv() { return oenv_; }

    //! \brief Get the MolGen \p mg_ pointer
    MolGen *mg() { return &mg_; }

    //! \brief Get the BayesConfigHandler \p bch_ pointer
    BayesConfigHandler *bch() { return &bch_; }

    //! \brief Get the GAConfigHandler \p gach_ pointer
    GAConfigHandler *gach() { return &gach_; }

    //! \brief Get the StaticIndividualInfo \p sii_ pointer
    StaticIndividualInfo *sii() { return sii_; }

    //! \brief return the force computer
    const ForceComputer *forceComp() const { return forceComp_; }

    //! \brief Get the GeneticAlgorithm \p ga_ pointer
    ga::GeneticAlgorithm *ga() { return ga_; }

    /* * * * * * * * * * * * * * * * * * * * * *
    * END: Getters and setters                 *
    * * * * * * * * * * * * * * * * * * * * * */

};

}


#endif //ALEXANDRIA_TRAIN_EEM_H
