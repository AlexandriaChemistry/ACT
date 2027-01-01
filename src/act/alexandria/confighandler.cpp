/*
 * This source file is part of the Alexandria Chemistry Toolkit.
 *
 * Copyright (C) 2020-2026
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

#include <algorithm>
#include <cmath>
#include <cstring>
#include <ctime>
#include <map>
#include <string>
#include <vector>

#include "act/alexandria/loss_function.h"
#include "act/alexandria/sensitivity.h"
#include "act/basics/msg_handler.h"
#include "act/constraints/shake.h"
#include "act/properties/velocityhandler.h"
#include "confighandler.h"
#include "gromacs/commandline/filenm.h"
#include "gromacs/commandline/pargs.h"
#include "gromacs/utility/arraysize.h"
#include "gromacs/utility/basedefinitions.h"
#include "gromacs/utility/exceptions.h"
#include "gromacs/utility/gmxassert.h"
#include "gromacs/utility/stringutil.h"

namespace alexandria
{

//! \brief Map OptimizerAlg to string
std::map<OptimizerAlg, std::string> opt2str =
    {
        { OptimizerAlg::MCMC,   "MCMC"   },
        { OptimizerAlg::GA,     "GA"     },
        { OptimizerAlg::HYBRID, "HYBRID" }
    };
    
OptimizerAlg stringToOptimizerAlg(const std::string &str)
{
    for(auto &o2s : opt2str)
    {
        if (str == o2s.second)
        {
            return o2s.first;
        }
    }
    GMX_THROW(gmx::InvalidInputError(gmx::formatString("No such Optimizer %s",
                                                       str.c_str()).c_str()));
    // To satisfy the compiler
    return OptimizerAlg::GA;
}

const std::string &optimizerAlgToString(OptimizerAlg opt)
{
    return opt2str[opt];
}

//! \brief Map ProbabilityComputerAlg to string
std::map<ProbabilityComputerAlg, std::string> prob2str =
    {
        { ProbabilityComputerAlg::pcRANK,      "RANK"      },
        { ProbabilityComputerAlg::pcFITNESS,   "FITNESS"   },
        { ProbabilityComputerAlg::pcBOLTZMANN, "BOLTZMANN" }
    };
    
ProbabilityComputerAlg stringToProbabilityComputerAlg(const std::string &str)
{
    for(auto &o2s : prob2str)
    {
        if (str == o2s.second)
        {
            return o2s.first;
        }
    }
    GMX_THROW(gmx::InvalidInputError(gmx::formatString("No such ProbabilityComputer %s",
                                                       str.c_str()).c_str()));
    // To satisfy the compiler
    return ProbabilityComputerAlg::pcRANK;
}

const std::string &probabilityComputerAlgToString(ProbabilityComputerAlg opt)
{
    return prob2str[opt];
}

/* * * * * * * * * * * * * * * * * * * * * *
* BEGIN: BayesConfigHandler                *
* * * * * * * * * * * * * * * * * * * * * */

void BayesConfigHandler::add_options(std::vector<t_pargs>             *pargs,
                                     gmx_unused std::vector<t_filenm> *fnms)
{
    std::vector<t_pargs> pa = {
        { "-max_iter", FALSE, etINT, {&maxiter_},
          "Max number of iterations for MCMC optimization. Also applies for the mutation step in the HYBRID optimization algoroithm." },
        { "-temp",    FALSE, etREAL, {&temperature_},
          "'Temperature' for the Monte Carlo simulation." },
        { "-tweight", FALSE, etBOOL, {&tempWeight_},
          "Weight the temperature in the MC/MC algorithm for each parameter by the square root of its number of copies in the training set, relative to the parameter with most copies, which has the temperature given by [TT]-temp[tt]. This gives a lower probability of accepting a step in the wrong direction for parameters of which there are few copies." },
        { "-anneal_begin", FALSE, etREAL, {&anneal_begin_},
          "Use annealing in Monte Carlo simulation, starting from this fraction of the simulation. Value should be between 0 and 1." },
        { "-anneal_end", FALSE, etREAL, {&anneal_end_},
          "End annealing in Monte Carlo simulation at this fraction of the simulation after which the temperature will be zero. Value should be between the numer given for the [TT]-anneal[tt] flag and 1." },
        { "-anneal_global_begin", FALSE, etREAL, {&anneal_global_begin_},
          "Control annealing in HYBRID optimizationa. Value < 1 means annealing will start at this fraction of the generations." },
        { "-anneal_global_end", FALSE, etREAL, {&anneal_global_end_},
          "Where to stop annealing as a fraction of the number of generations, see manual for more details." },
        { "-seed",   FALSE, etINT,  {&seed_},
          "Random number seed. If zero, a seed will be generated." },
        { "-step",  FALSE, etREAL, {&step_},
          "Step size for the MCMC parameter optimization. Is used as fraction of the available range per parameter which depends on the parameter type." },
        { "-adaptive_steps", FALSE, etBOOL, {&adaptiveStep_},
          "Use adaptive step sizes for each parameter in the training. Not implemented yet: the option has no effect." },
        { "-checkpoint", FALSE, etBOOL, {&checkPoint_},
		 "Turn on regular checkpointing, i.e. write out intermediate force field files. Expensive." },
        { "-mcmc_evaltest", FALSE, etBOOL, {&evaluate_testset_},
          "Evaluate the parameters on the test set during MCMC." },
        { "-shellTolerance", FALSE, etREAL, {&shellToler_},
          "Tolerance on the mean square force on the shells, in (kJ/mol nm)^2, for minimizing shell positions" },
        { "-shell_max_iter", FALSE, etINT, {&shellMaxIter_},
          "Max number of iterations for minimizing shell positions" },
        { "-gpu_resident", FALSE, etBOOL, {&gpuResident_},
          "With a GPU, in single precision builds, keep the molecules on the GPU and compute the energies, the charges and the shell positions there, for force fields with SQE charges of which the GPU supports the potentials, and the forces on the atoms too if they are a target ([TT]-fc_force[tt] > 0). Without shells, only if energies or forces are a target: the dipoles, quadrupoles and ESP alone are computed on the processor. Otherwise the processor computes them." },
        { "-gpu_master", FALSE, etBOOL, {&gpuMaster_},
          "Use the GPU also in the master process, which computes the evaluations for the output at the start and the end. With -nogpu_master and more than one process, the master computes those on the processor, which takes longer, but it then takes no place among the processes that a GPU takes (48 or 60 with the NVIDIA multi-process service) and none of its memory, some hundreds of MB." },
        { "-shell_keep", FALSE, etBOOL, {&shellKeep_},
          "Start minimizing the shell positions from those of the previous evaluation instead of from their cores, which needs far fewer iterations. With poor parameters, such as random initial ones, shells held at the maximum distance from their core can end in different minima depending on where they started, such that the results depend slightly on the order of the evaluations. With a population larger than the number of cores/threads, the shells are kept only between the MCMC steps of each individual, which starts from the cores when a core/thread gets it, such that the results do not depend on the number of cores/threads, but may depend slightly on -lockstep." },
    };
    for (size_t i = 0; i < pa.size(); i++)
    {
        pargs->push_back(pa[i]);
    }
}

void BayesConfigHandler::check_pargs(MsgHandler *)
{
    // Check seed
    GMX_RELEASE_ASSERT(seed_ >= 0, "-seed must be nonnegative.");
    if (seed_ == 0)  // Randomize seed if 0 is provided
    {
      seed_ = ::time(nullptr);
    }
    // maxiter_
    GMX_RELEASE_ASSERT(maxiter_ >= 0, "-maxiter must be nonnegative.");
    // step_
    GMX_RELEASE_ASSERT(step_ >= 0, "-step must be nonnegative.");
    // temperature_
    GMX_RELEASE_ASSERT(temperature_ >= 0, "-temp must be nonnegative.");
    // anneal_
    GMX_RELEASE_ASSERT(anneal_begin_ >= 0 && anneal_begin_ <= 1, "-anneal_begin_ must be in range [0, 1].");
    GMX_RELEASE_ASSERT(anneal_global_begin_ >= 0, "-anneal_global_begin_ must be >= 0.");
}

/*! \brief Compute an annealed temperature that decreases linearly
 * from T0 at iteration begin*maxiter to zero at end*maxiter, clamped
 * to the range [1e-6, T0].
 * \param[in] begin   Fraction of maxiter at which annealing starts
 * \param[in] end     Fraction of maxiter at which annealing ends
 * \param[in] iter    Current iteration
 * \param[in] maxiter Maximum number of iterations
 * \param[in] T0      Initial temperature
 * \return the temperature at this iteration
 */
static double TTT(double begin,
                  double end,
                  int    iter,
                  int    maxiter, 
                  double T0)
{
    return std::min(T0, std::max(1e-6, T0*(1-(iter-begin*maxiter)/((end-begin)*maxiter))));
}

double BayesConfigHandler::computeBeta(int generation,
                                       int max_generation,
                                       int iter)
{
    double temp = temperature_;
    if (anneal_global_begin_ >= 1)
    {
        // Local temperature coupling
        temp = TTT(anneal_begin_, anneal_end_, iter, maxiter_, temperature_);
    }
    else
    {
        // Mixed global/local annealing
        double myT0 = temp;
        if (generation > anneal_global_begin_*max_generation)
        {
            myT0 = TTT(anneal_global_begin_, anneal_global_end_,
                       generation, max_generation, temp);
        }
        int myiter  = generation*maxiter_ + iter;
        int totiter = max_generation*maxiter_;
        if (myiter < anneal_global_begin_ * totiter)
        {
            temp = myT0;
        }
        else if (myiter >= anneal_global_end_ * totiter)
        {
            temp = 1e-6;
        }
        else
        {
            temp = TTT(anneal_begin_, anneal_end_, iter, maxiter_, myT0);
        }
    }
    return 1/temp;
}

/* * * * * * * * * * * * * * * * * * * * * *
* END: BayesConfigHandler                  *
* * * * * * * * * * * * * * * * * * * * * */

/* * * * * * * * * * * * * * * * * * * * * *
* BEGIN: GAConfigHandler                   *
* * * * * * * * * * * * * * * * * * * * * */

//! \brief Couple of string to use in cmdline option for the algorithm
static const char *optimizerStr[5] = {nullptr, "MCMC", "GA", "HYBRID", nullptr};
//! \brief Couple of string to use in cmdline option for the probabilityComputer
static const char *probStr[5] = {nullptr, "RANK", "FITNESS", "BOLTZMANN", nullptr};
static const char *lossFunctionStr[6] = { nullptr, "MSE", "MAE", "Huber", "Asinh", nullptr };
//! \brief Strings for the cmdline option for the sensitivity analysis, the first is the default
static const char *sensitivityStr[5] = { nullptr, "1D", "No", "2D", nullptr };

void GAConfigHandler::add_options(std::vector<t_pargs>             *pargs,
                                  gmx_unused std::vector<t_filenm> *fnms)
{
    // The parser stores the choice in the first element of an enum, which
    // would otherwise become the default when the options are parsed again.
    optimizerStr[0]    = nullptr;
    probStr[0]         = nullptr;
    lossFunctionStr[0] = nullptr;
    sensitivityStr[0]  = nullptr;
    t_pargs pa[] = {
        { "-ga_evaltest", FALSE, etBOOL, {&evaluateTestset_},
          "Evaluate the paramters on the test set during GA." },
        { "-optimizer", FALSE, etENUM, {optimizerStr},
          "Optimization method (see above)." },
        { "-loss_function", FALSE, etENUM, {lossFunctionStr},
          "Loss function to use" },
        { "-pop_size", FALSE, etINT, {&popSize_},
          "Population size for the GA and HYBRID algorithms (must be even) alternatively number of parallel MCMC calculations that will be performed (can be any integer number > 0 in this case). For GA and HYBRID it may be larger than the number of cores/threads, then each core/thread computes the next individual when it is done with one." },
        { "-lockstep", FALSE, etINT, {&lockstep_},
          "The number of individuals that each core/thread computes at once. With -gpu_resident and a force field that the GPU trains, with or without shells, the GPU computes the MCMC steps of these individuals together, which uses it better with fewer processes per GPU. With 0, the default, train_ff chooses the value and how many processes to use from the population and the number of GPUs, if the GPU trains the force field, and leaves the processes left over idle, with a note that says how many to start. Without a GPU that trains the force field, each core/thread computes one individual at a time and all of them work, whatever the value. A value larger than 1 has an effect only with a population larger than the number of cores/threads. Each individual gets the same result as by itself, except for where the relaxation of the shells starts, see -shell_keep." },
        { "-n_elites", FALSE, etINT, {&nElites_},
          "Amount of top individuals to be moved, unchanged, to the next generation." },
        { "-random_init", FALSE, etBOOL, {&randomInit_},
          "Initialize the individuals randomly, within the given bounds." },  
        { "-n_crossovers", FALSE, etINT, {&nCrossovers_},
          "Order of the crossover operator. That is, amount of crossover points." },
        { "-sort", FALSE, etBOOL, {&sort_},
          "Whether we sort the genomes in the population based on their fitness. Will be automatically enabled if needed." },
        { "-prob_computer", FALSE, etENUM, {probStr},
          "Probability computation algorithm, see also the two flags below." },
        { "-ga_boltz_temp", FALSE, etREAL, {&boltzTemp_},
          "Initial temperature for Boltzmann probability computing in the genetic algorithm (applies to both the GA and HYBRID optimizers)." },
        { "-ga_boltz_anneal", FALSE, etREAL, {&boltzAnneal_},
          "Starting from this fraction of the total number of generations, the Boltzmann temperature will be linearly lowered until it reaches 0 at the last generation." },
        { "-pr_cross", FALSE, etREAL, {&prCross_},
          "Probability of a crossover event." },
        { "-pr_mut", FALSE, etREAL, {&prMut_},
          "Probability of a mutation to happen in the GA algorithm." },
        { "-percent", FALSE, etREAL, {&percent_},
          "When GA optimizer is selected, -percent denotes the maximum allowed change in a parameter as a fraction of its allowed range." },
        { "-max_generations", FALSE, etINT, {&maxGenerations_},
          "Maximum number of generations before terminating the Genetic Algorithm." },
        { "-max_test_generations", FALSE, etINT, {&maxTestGenerations_},
          "Generation limit for the test fitness to improve in Genetic Algorithm. -1 stands for disabled, otherwise if the test fitness does not improve within this number of generations, the optimization will stop to prevent over-fitting." },
        { "-max_local_minimum_generations", FALSE, etINT, {&maxLocalMinimumGenerations_},
          "Generation limit for the best genome to stay in a local minimum. If the genome remains more than this number of generation in a local minimum, the evolution is assumed to be converged. The genome is in a local minimum if, according to the sensitivity analysis, the chi2 of each parameter curves upwards and the parameter is within 5% of its range of the minimum. With -sensitivity 2D every pair of parameters has to be in a minimum as well." },
        { "-sensitivity", FALSE, etENUM, {sensitivityStr},
          "Sensitivity analysis of the parameters after training (only MCMC and HYBRID): No, 1D for each parameter on its own or 2D for each parameter and every pair of parameters. The choice of 1D or 2D also applies to the local minimum test of -max_local_minimum_generations, which uses 1D if this is No. See the help text." },
        { "-log_volume", FALSE, etBOOL, {&logVolume_},
          "Compute the (hyper)volume in logarithmic scale." },
        { "-vfp_vol_frac_limit", FALSE, etREAL, {&vfpVolFracLimit_},
          "Limit [0, 1] of the population_volume/total_volume to trigger the VolumeFractionPenalizer. -1 stands for disabled." },
        { "-vfp_pop_frac", FALSE, etREAL, {&vfpPopFrac_},
          "Fraction [0, 1] of the worst genomes to randomize when VolumeFractionPenalizer is triggered." },
        { "-cp_gen_interval", FALSE, etINT, {&cpGenInterval_},
          "Interval (in number of generations) between triggering the CatastrophePenalizer." },
        { "-gpout_interval", FALSE, etINT, {&gpoutInterval_},
          "Number of generations between writing the gene pool (-gpout). The file holds the population of the last generation that found a better individual for the training set, as written when it was found, and is also written at the end of the training. With 1 it is written in each generation that finds a better individual." },
        { "-maxh", FALSE, etREAL, {&maxHours_},
          "Stop the training after this number of hours since the program started, and end as after a complete training: the best force field, the gene pool and the other output are written, without the sensitivity analysis. The Monte Carlo iteration or the generation that is going on is finished first, and evaluating the result takes time as well, so leave a margin below the time limit of a queue. With the Monte Carlo steps on the GPU, the time is checked after each block of iterations of at least 256 steps. 0 means no limit." },
        { "-cp_pop_frac", FALSE, etREAL, {&cpPopFrac_},
          "Fraction [0, 1] of the genomes to randomize when the CatastrophePenalizer is triggered." },
        { "-nstfitness", FALSE, etINT, {&nstFitness_},
          "Number of fitness evaluations per individual between writing the fitness of the population to the fitness files. A generation of GA has one evaluation, of HYBRID max_iter times the number of parameters, so to compare the two, use the same value for both. For MCMC and HYBRID this is also the number of steps between writing to the convergence files. The last population is always written." }
    };
    for (int i = 0; i < asize(pa); i++)
    {
        pargs->push_back(pa[i]);
    }

}

void GAConfigHandler::check_pargs(MsgHandler *msghandler)
{
    optAlg_       = stringToOptimizerAlg(optimizerStr[0]);
    pcAlg_        = stringToProbabilityComputerAlg(probStr[0]);
    lossFunction_ = stringToLossFunction(lossFunctionStr[0]);
    sensitivity_  = stringToSensitivityMode(sensitivityStr[0]);

    GMX_RELEASE_ASSERT(popSize_ > 0, "-pop_size must be positive.");
    GMX_RELEASE_ASSERT(lockstep_ >= 0, "-lockstep must not be negative.");
    if (popSize_ % 2 != 0)  // If popSize is odd
    {
        GMX_RELEASE_ASSERT(OptimizerAlg::MCMC == optAlg_, "With odd population sizes, only the MCMC optimizer will work.");
    }

    // If MCMC is selected, change the probability of mutation to 1
    if (optAlg_ == OptimizerAlg::MCMC)
    {
        prMut_ = 1;
    }
    
    GMX_RELEASE_ASSERT(nElites_ >= 0 && nElites_ % 2 == 0, "-n_elites must be nonnegative and even.");

    GMX_RELEASE_ASSERT(nElites_ < popSize_, "-n_elites must be less than -pop_size.");

    GMX_RELEASE_ASSERT(nCrossovers_ > 0, "-n_crossovers must be nonnegative.");
    
    GMX_RELEASE_ASSERT(boltzTemp_ >= 0, "-boltz_temp must be nonnegative.");
    
    GMX_RELEASE_ASSERT(boltzAnneal_ >= 0 && boltzAnneal_ <= 1, "-boltz_anneal must be in range [0, 1].");

    GMX_RELEASE_ASSERT(prCross_ >= 0 && prCross_ <= 1, "-pr_cross must be in [0,1].");
    
    GMX_RELEASE_ASSERT(prMut_ >= 0 && prMut_ <= 1, "-pr_mut must be in [0,1].");
    
    GMX_RELEASE_ASSERT(percent_ >= 0 && percent_ <= 1, "-percent must be in [0,1].");
    
    GMX_RELEASE_ASSERT(maxGenerations_ > 0, "-max_generations must be positive.");
    
    if (maxTestGenerations_ != -1)
    {
        GMX_RELEASE_ASSERT(maxTestGenerations_ > 0, "-max_test_generations must be positive or -1 (disabled).");
    }

    if (vfpVolFracLimit_ != -1)
    {
        GMX_RELEASE_ASSERT(vfpVolFracLimit_ >= 0 && vfpVolFracLimit_ <= 1,
                           "-vfp_vol_frac_limit must be in [0, 1] when enabled.");
    }
    GMX_RELEASE_ASSERT(vfpPopFrac_ >= 0 && vfpPopFrac_ <= 1,
                       "-vfp_pop_frac must be in [0, 1].");

    if (cpGenInterval_ != -1)
    {
        GMX_RELEASE_ASSERT(cpGenInterval_ > 0,
                           "When enabled (!= -1), -cp_gen_interval must be positive.");
    }
    GMX_RELEASE_ASSERT(cpPopFrac_ >= 0 && cpPopFrac_ <= 1,
                       "-cp_pop_frac must be in [0, 1].");
    if (gpoutInterval_ < 1)
    {
        msghandler->fatal("-gpout_interval must be at least 1");
    }
    if (maxHours_ < 0)
    {
        msghandler->fatal("-maxh cannot be negative, use 0 for no limit");
    }

    GMX_RELEASE_ASSERT(nstFitness_ > 0, "-nstfitness must be positive.");

    // Enable test loss if needed
    if (maxTestGenerations_ > 0)
    {
        if (!evaluateTestset_)
        {
            msghandler->write("Enabling test fitness computation in GA...");
        }
        evaluateTestset_ = true;
    }

    // Enable sorting if needed
    if (nElites_ > 0 || pcAlg_ == ProbabilityComputerAlg::pcRANK || vfpVolFracLimit_ != -1)
    {
        if (!sort_)
        {
            msghandler->write("Enabling genome sorting...");
        }
        sort_ = true;
    }

}

/* * * * * * * * * * * * * * * * * * * * * *
* END: GAConfigHandler                     *
* * * * * * * * * * * * * * * * * * * * * */

/* * * * * * * * * * * * * * * * * * * * * *
* BEGIN: SimulationConfigHandler           *
* * * * * * * * * * * * * * * * * * * * * */

//! \brief Map from enum to string
std::map<eMinimizeAlgorithm, std::string> eMinAlg2String = {
    { eMinimizeAlgorithm::LBFGS,  "LBFGS"  },
    { eMinimizeAlgorithm::Steep,  "Steep"  },
    { eMinimizeAlgorithm::Newton, "Newton" }
};

const std::string &eMinimizeAlgorithmToString(eMinimizeAlgorithm e)
{
    return eMinAlg2String[e];
}

eMinimizeAlgorithm stringToEMinimizeAlgorithm(const std::string &str)
{
    for(const auto &m : eMinAlg2String)
    {
        if (str == m.second)
        {
            return m.first;
        }
    }
    GMX_THROW(gmx::InvalidInputError("Unknown minimization algorithm " + str));
}

void SimulationConfigHandler::add_options(std::vector<t_pargs>             *pargs,
                                          gmx_unused std::vector<t_filenm> *fnms)
{
    const std::vector<t_pargs> extra = {
        { "-sp", FALSE, etBOOL, {&singlePoint_},
          "Do a single point energy calculation and call it a day." },
        { "-minimize", FALSE, etBOOL, {&minimize_},
          "Minimize the energy with respect to input coordinates. With simulate, MD only follows if the minimization converges or no lower minimum can be found, see -maxiter and -toler." }
    };
    for(auto &i : extra)
    {
        pargs->push_back(i);
    }
    add_minimize_options(pargs, false);
}

void SimulationConfigHandler::add_minimize_options(std::vector<t_pargs> *pargs,
                                                   bool                  writeShells)
{
    // The parser stores the choice in the first element of an enum, which
    // would otherwise become the default when the options are parsed again.
    minAlgChoice_[0]    = nullptr;
    constrainChoice_[0] = nullptr;
    std::vector<t_pargs> extra = {
        { "-minalg",   FALSE, etENUM, {minAlgChoice_.data()}, 
          "Algorithm to use for minimization. LBFGS is usually the fastest. Newton uses the Hessian, computed from the forces, and converges in few steps, which are expensive for large molecules. Steep is steepest descent, which needs thousands of steps for molecules with stiff bonds." },
        { "-maxiter",FALSE, etINT,  {&maxIter_},
          "Maximum number of iterations of the minimizers, 0 is until convergence (see -toler). The structure with the lowest energy is written also if the minimization does not converge." },
        { "-shell_max_iter", FALSE, etINT, {&shellMaxIter_},
          "Maximum number of iterations for relaxing the shells in each energy calculation." },
        { "-maxretries", FALSE, etINT, {&minimizeRetries_},
          "Number of retries for minimizing (LBFGS only)" },
        { "-maxdisplacement", FALSE, etREAL, {&minimizeDisplacement_},
          "Max random displacement (nm) before re-trying to minize a structure (LBFGS only)" },
        { "-forcereminimize", FALSE, etBOOL, {&forceReminimize_},
          "Force using displacement and reminimize even if converged in an attempt to overcome local minima (LBFGS only)" },
        { "-toler",  FALSE, etREAL, {&forceToler_},
          "Convergence tolerance on the mean square atom force for the energy minimizer. If too small, energy minimization may not converge." },
        { "-overrelax", FALSE, etREAL, {&overRelax_},
          "Factor for the Newton steps. Larger than one may speed up minimization, but the steps are limited to a trust radius." },
        { "-kfbpr", FALSE, etREAL, {&kFBPR_},
          "Force constant (kJ/mol/nm2) for flat-bottom position restraints, zero means no restraints" },
        { "-r0fbpr", FALSE, etREAL, {&r0FBPR_},
          "Radius (nm) for flat-bottom position restraints, around the center of mass of the starting structure. The motion of the center of mass is not removed with position restraints." },
        { "-constrain", FALSE, etENUM, {constrainChoice_.data()},
          "Constrain bond lengths, or bond lengths and angles, in energy minimization and MD simulations. Angle constraints keep the distance between the outer atoms of each angle constant." },
        { "-constr_maxiter", FALSE, etINT, {&constraintMaxIter_},
          "Max number of iterations for SHAKE" },
        { "-constr_toler", FALSE, etREAL, {&constraintTolerance_},
          "Relative tolerance for the constrained distances" }
    };
    if (writeShells)
    {
        extra.push_back({ "-ws", FALSE, etBOOL, {&writeShells_},
                          "Write coordinates of shell particles to the final coordinates as well." });
    }
    for(auto &i : extra)
    {
        pargs->push_back(i);
    }
}

void SimulationConfigHandler::add_MD_options(std::vector<t_pargs> *pargs)
{
    commChoice_[0] = nullptr;
    const std::vector<t_pargs> MDextra = {
        { "-nsteps", FALSE, etINT, {&nsteps_},
          "Number of integration steps." },
        { "-deltat", FALSE, etREAL, {&deltat_},
          "Integration time step (ps)." },
        { "-ws",     FALSE, etBOOL, {&writeShells_},
          "Write coordinates of shell particles to trajectory and final coordinates as well." },
        { "-temp",    FALSE, etREAL, {&temperature_},
          "Initial simulation temperature (K). If larger than zero, initial velocites will be generated from a Maxwellian distribution at the given temperature. With [TT]-nbeads[tt] it is the temperature of the whole simulation." },
        { "-seed",    FALSE, etINT, {&seed_},
          "Random number seed for generating velocities, 0 to make a new one each time." },
        { "-nstxout", FALSE, etINT, {&nstxout_},
          "Number of steps between writing coordinates." },
        { "-nstvout", FALSE, etINT, {&nstvout_},
          "Number of steps between writing velocities." },
        { "-nstener", FALSE, etINT, {&nstener_},
          "Number of steps between writing energies. With shells, the induction energy that is written needs one more energy calculation, with the shells on their parent particles, in the steps in which the energies are written." },
        { "-comm",    FALSE, etENUM, {commChoice_.data()},
          "Motion of the center of mass to remove: angular removes the translation of and the rotation around the center of mass, linear only the translation." },
        { "-nstcomm", FALSE, etINT, {&nstcomm_},
          "Number of steps between removing the motion of the center of mass. It is always removed from the initial velocities, 0 means only then." }
    };
    for(auto &i : MDextra)
    {
        pargs->push_back(i);
    }
}

void SimulationConfigHandler::add_bead_options(std::vector<t_pargs> *pargs)
{
    const std::vector<t_pargs> beads = {
        { "-nbeads", FALSE, etINT, {&nbeads_},
          "Number of beads for a simulation at the constant temperature [TT]-temp[tt]. With 0 the simulation is at constant energy. With 1 it is classical dynamics with a Langevin thermostat. With more beads it is path integral molecular dynamics, in which each atom is a ring polymer of this number of beads, which gives the nuclear quantum effects on energies and structures. For water at room temperature 32 beads are needed, and more at lower temperatures." },
        { "-anneal_time", FALSE, etSTR, {&annealTime_},
          "Times (ps) of the points of a simulated annealing schedule with [TT]-nbeads[tt], separated by spaces and in quotes, starting at 0. The temperature of the thermostat changes linearly between the points and stays at the last temperature after the last point. [TT]-temp[tt] is not used with annealing, the simulation starts at the first temperature." },
        { "-anneal_temp", FALSE, etSTR, {&annealTemp_},
          "Temperatures (K) of the points of the annealing schedule, one for each time of [TT]-anneal_time[tt]. Zero kelvin is possible with one bead only. The averages are over the steps after both [TT]-equil[tt] and the last point, at the last temperature." },
        { "-anneal_periodic", FALSE, etBOOL, {&annealPeriodic_},
          "Repeat the annealing schedule, with the last point as the first of the next period. There are no averages then." },
        { "-tau", FALSE, etREAL, {&tau_},
          "Time constant (ps) of the thermostat of the centroids of the beads, with [TT]-nbeads[tt]. The other modes of the ring polymers are critically damped." },
        { "-equil", FALSE, etINT, {&nequil_},
          "Number of steps at the start that are left out of the averages, with [TT]-nbeads[tt]. With -1 this is a tenth of the steps." },
        { "-rwall", FALSE, etREAL, {&rwall_},
          "Radius (nm) of a wall that keeps the compounds together, with [TT]-nbeads[tt]. With two compounds it acts on the distance between their centers of mass, with more on the distance of each compound to the center of mass of all. 0 means no wall." },
        { "-kwall", FALSE, etREAL, {&kwall_},
          "Force constant (kJ/mol nm^2) of the wall, which is harmonic beyond [TT]-rwall[tt]." },
        { "-monomers", FALSE, etBOOL, {&monomers_},
          "With [TT]-nbeads[tt], simulate each compound alone as well and print the binding energy, the energy of all compounds together minus those of the separate compounds." },
        { "-thermo", FALSE, etBOOL, {&thermo_},
          "With [TT]-nbeads[tt], compute the thermochemistry of one compound at the temperature [TT]-temp[tt]: the internal energy, the enthalpy, the heat capacity and the standard entropy, next to the values of the normal mode analysis. The compound is minimized first. The entropy needs 2 x [TT]-nquad[tt] more simulations." },
        { "-nquad", FALSE, etINT, {&nquad_},
          "Number of simulations for each of the two integrals that give the entropy with [TT]-thermo[tt]: classical simulations at lower temperatures, and simulations with beads in which the constant of Planck is scaled down. With 0 there is no entropy and only one simulation." },
        { "-nlower", FALSE, etINT, {&nlower_},
          "With [TT]-thermo[tt], the largest number of times that the thermochemistry starts again from a lower minimum of the energy. The entropy is computed from the minimum of the compound, which has to be the lowest one that the simulations visit. Conformations that the program makes, see [TT]-nconf[tt], configurations of a classical simulation at 1000 K before the others, and of the simulations themselves, are minimized, and if one of them is lower than the minimum that the simulations started from it replaces that. With 0 there is no search, and no entropy if a simulation finds a lower minimum." },
        { "-nconf", FALSE, etINT, {&nconf_},
          "With [TT]-thermo[tt], the number of conformations that the search for the lowest minimum makes of a minimum. A simulation seldom crosses the barrier of a rotation around a bond, and the program therefore turns one side of the compound around the single bonds outside rings, also those of hydroxyl and amine groups and of amides: each bond alone by steps of 60 degrees, and two to five bonds together by random angles. The nitrogen of an amine is put at the other side of its neighbors as well. Each conformation is minimized, and as soon as one is lower the search goes on from there, until none of the conformations of the lowest minimum or of the two minima above it is lower. With -1 the number is 15 for each such bond and nitrogen, at most 300 and fewer for a compound of more than 35 atoms, of which a minimization takes long. With 0 only the classical simulation looks for a lower minimum." }
    };
    for(auto &i : beads)
    {
        pargs->push_back(i);
    }
}

void SimulationConfigHandler::add_conformation_options(std::vector<t_pargs> *pargs)
{
    const std::vector<t_pargs> extra = {
        { "-nconf", FALSE, etINT, {&minimizeConformations_},
          "Look for the lowest minimum of the energy among conformations of the compound: without this the minimization ends in the minimum next to the structure that was given. The number is that of the conformations made of a minimum. The program turns one side of the compound around the single bonds outside rings, also those of hydroxyl and amine groups and of amides: each bond alone by steps of 60 degrees, and two to five bonds together by random angles. The nitrogen of an amine is put at the other side of its neighbors as well. Each conformation is minimized, and as soon as one is lower the search goes on from there, until none of the conformations of the lowest minimum or of the two minima above it is lower. With -1 the number is 15 for each such bond and nitrogen, at most 300 and fewer for a compound of more than 35 atoms, of which a minimization takes long. With 0 there is no search. Frozen atoms do not move, and the conformations of rings are not searched. The energy below the first minimum and the shortest distance between atoms without a bond or an angle between them are written: a force field without enough repulsion has its lowest minimum in a structure that is folded onto itself." },
        { "-seed", FALSE, etINT, {&seed_},
          "Random number seed for the conformations of [TT]-nconf[tt], 0 to make a new one each time." }
    };
    for(auto &i : extra)
    {
        pargs->push_back(i);
    }
}

void SimulationConfigHandler::add_thermo_options(std::vector<t_pargs> *pargs)
{
    pargs->push_back({ "-sconf", FALSE, etBOOL, {&sconf_},
                       "Add an empirical entropy of the conformations to the standard entropy, and with it to the Gibbs energy. The thermochemistry is that of one conformation, also when it comes from simulations, which makes the entropy of a flexible compound too low. The correction is the gas constant for each rotatable bond: a single bond outside a ring between two atoms that both have another heavy atom, that is not the C-N bond of an amide and not next to a linear atom, and around which no symmetric group such as trifluoromethyl, tert-butyl or nitro turns." });
}

void SimulationConfigHandler::check_pargs(MsgHandler *msghandler)
{
    // A schedule of setAnnealing stays without these options
    const std::string annealTime(annealTime_ ? annealTime_ : "");
    const std::string annealTemp(annealTemp_ ? annealTemp_ : "");
    if (!annealTime.empty() || !annealTemp.empty() || annealPeriodic_)
    {
        annealing_ = AnnealingSchedule::fromStrings(annealTime, annealTemp, annealPeriodic_);
    }
    if (annealing_.active() && temperature_ > 0 && msghandler)
    {
        msghandler->msg(ACTStatus::Warning,
                        gmx::formatString("-temp %g is not used with annealing, the simulation starts at the first temperature of -anneal_temp, %g K",
                                          temperature_, annealing_.temperature(0)));
    }
    // Without a command line that was parsed, the choices are not set
    if (minAlgChoice_[0])
    {
        minAlg_    = stringToEMinimizeAlgorithm(minAlgChoice_[0]);
    }
    if (constrainChoice_[0])
    {
        constrain_ = stringToConstraintType(constrainChoice_[0]);
    }
    if (commChoice_[0])
    {
        commRemoval_ = stringToCOMMRemoval(commChoice_[0]);
    }
    validate();
}

void SimulationConfigHandler::validate() const
{
    // Each setting with its option, and whether it may be zero
    struct Limit
    {
        const char *option;
        double      value;
        bool        zeroAllowed;
    };
    const std::vector<Limit> limits = {
        { "-nsteps", static_cast<double>(nsteps_), true },
        { "-seed", static_cast<double>(seed_), true },
        { "-deltat", deltat_, false },
        { "-temp", temperature_, true },
        { "-nstxout", static_cast<double>(nstxout_), true },
        { "-nstvout", static_cast<double>(nstvout_), true },
        { "-nstener", static_cast<double>(nstener_), true },
        { "-nstcomm", static_cast<double>(nstcomm_), true },
        { "-maxiter", static_cast<double>(maxIter_), true },
        { "-shell_max_iter", static_cast<double>(shellMaxIter_), true },
        { "-maxretries", static_cast<double>(minimizeRetries_), true },
        { "-maxdisplacement", minimizeDisplacement_, true },
        { "-toler", forceToler_, false },
        { "-overrelax", overRelax_, false },
        { "-kfbpr", kFBPR_, true },
        { "-r0fbpr", r0FBPR_, true },
        { "-constr_maxiter", static_cast<double>(constraintMaxIter_), true },
        { "-constr_toler", constraintTolerance_, false },
        { "-nbeads", static_cast<double>(nbeads_), true },
        { "-tau", tau_, false },
        { "-rwall", rwall_, true },
        { "-kwall", kwall_, true }
    };
    for (const auto &limit : limits)
    {
        if (!std::isfinite(limit.value) || limit.value < 0 || (!limit.zeroAllowed && limit.value == 0))
        {
            GMX_THROW(gmx::InvalidInputError(gmx::formatString("The value %g of %s should be %s", limit.value,
                                                               limit.option,
                                                               limit.zeroAllowed ? "zero or more" : "more than zero")));
        }
    }
    if (nequil_ < -1)
    {
        GMX_THROW(gmx::InvalidInputError(gmx::formatString("The value %d of -equil should be zero or more, or -1 for a tenth of the steps", nequil_)));
    }
    if (nquad_ < 0 || nquad_ > 16)
    {
        GMX_THROW(gmx::InvalidInputError(gmx::formatString("The value %d of -nquad should be between 0 and 16", nquad_)));
    }
    if (nconf_ < -1 || nconf_ > 100000)
    {
        GMX_THROW(gmx::InvalidInputError(gmx::formatString("The value %d of -nconf should be between -1 and 100000", nconf_)));
    }
    if (minimizeConformations_ < -1 || minimizeConformations_ > 100000)
    {
        GMX_THROW(gmx::InvalidInputError(gmx::formatString("The value %d of -nconf should be between -1 and 100000", minimizeConformations_)));
    }
    if (nlower_ < 0 || nlower_ > 1000)
    {
        GMX_THROW(gmx::InvalidInputError(gmx::formatString("The value %d of -nlower should be between 0 and 1000", nlower_)));
    }
    if (thermo_ && (rwall_ > 0 || monomers_))
    {
        GMX_THROW(gmx::InvalidInputError("The thermochemistry (-thermo) is that of one compound, it cannot be combined with a wall (-rwall) or the binding energy (-monomers)"));
    }
    if (annealing_.active())
    {
        if (0 == nbeads_)
        {
            GMX_THROW(gmx::InvalidInputError("Simulated annealing (-anneal_time) needs the thermostat of a simulation at constant temperature, please use -nbeads as well"));
        }
        if (thermo_ || monomers_)
        {
            GMX_THROW(gmx::InvalidInputError("The thermochemistry (-thermo) and the binding energy (-monomers) are at one temperature, they cannot be combined with simulated annealing (-anneal_time)"));
        }
        if (annealing_.maxTemperature() <= 0)
        {
            GMX_THROW(gmx::InvalidInputError("All temperatures of the annealing (-anneal_temp) are zero"));
        }
        const auto &temps = annealing_.temperatures();
        if (nbeads_ > 1 && std::find(temps.begin(), temps.end(), 0.0) != temps.end())
        {
            GMX_THROW(gmx::InvalidInputError(gmx::formatString("Zero kelvin in the annealing (-anneal_temp) is only possible with one bead, not %d", nbeads_)));
        }
    }
    if (0 == nbeads_)
    {
        // What needs beads
        if (thermo_)
        {
            GMX_THROW(gmx::InvalidInputError("The thermochemistry (-thermo) needs simulations at constant temperature, please use -nbeads as well"));
        }
        if (rwall_ > 0)
        {
            GMX_THROW(gmx::InvalidInputError("The wall (-rwall) is only there in simulations at constant temperature, please use -nbeads as well"));
        }
        if (monomers_)
        {
            GMX_THROW(gmx::InvalidInputError("The binding energy (-monomers) needs a simulation at constant temperature, please use -nbeads as well"));
        }
    }
    else if (nsteps_ > 0)
    {
        // What a simulation with beads needs and cannot do
        if (temperature_ <= 0 && !annealing_.active())
        {
            GMX_THROW(gmx::InvalidInputError(gmx::formatString("The value %g of -temp should be more than zero with -nbeads", temperature_)));
        }
        if (ConstraintType::No != constrain_)
        {
            GMX_THROW(gmx::InvalidInputError("Constraints (-constrain) cannot be combined with -nbeads"));
        }
        if (nstvout_ > 0)
        {
            GMX_THROW(gmx::InvalidInputError("Velocities (-nstvout) are not written with -nbeads, since they are those of the thermostat"));
        }
        if (nequil() >= nsteps_)
        {
            GMX_THROW(gmx::InvalidInputError(gmx::formatString("The value %d of -equil should be less than the number of steps %d (-nsteps)", nequil(), nsteps_)));
        }
    }
}

double SimulationConfigHandler::shellTolerance(double requested, MsgHandler *msghandler) const
{
    if (requested < forceToler_)
    {
        return requested;
    }
    const double tolerance = forceToler_/10;
    if (msghandler)
    {
        msghandler->msg(ACTStatus::Warning,
                        gmx::formatString("Shell tolerance larger than atom tolerance, changing it to %g", tolerance));
    }
    return tolerance;
}

/* * * * * * * * * * * * * * * * * * * * * *
* END: SimulationConfigHandler             *
* * * * * * * * * * * * * * * * * * * * * */

} //namespace alexandria
