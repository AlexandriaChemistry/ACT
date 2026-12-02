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
 * How evenly the middlemen of train_ff share the individuals of a
 * generation when the master hands them out from a queue, see
 * HybridGAMC and -lockstep.
 * \author David van der Spoel <david.vanderspoel@icm.uu.se>
 */
#ifndef ACT_ALEXANDRIA_QUEUEBALANCE_H
#define ACT_ALEXANDRIA_QUEUEBALANCE_H

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <vector>

namespace alexandria
{

/*! \brief The number of individuals that the middlemen compute in a generation
 * The elites keep their parameters and their fitness, so the master hands
 * out the others only, see HybridGAMC::evolve. The groups and the middlemen
 * are planned for these, see queueBalance and planLockstep.
 * \param[in] population The number of individuals
 * \param[in] nElites    The number of elites, may be negative or too large
 * \return the number of individuals that are handed out, at least one
 */
inline size_t queuedIndividuals(size_t population, int nElites)
{
    const size_t elites = nElites > 0 ? static_cast<size_t>(nElites) : 0;
    return elites < population ? population - elites : std::min<size_t>(population, 1);
}

//! How the groups of individuals of a generation are spread over the middlemen
struct QueueBalance
{
    //! The number of groups of at most -lockstep individuals
    size_t groups = 0;
    //! The number of groups that the busiest middleman computes in a generation
    size_t rounds = 0;
    //! The fraction of the time of a generation that the middlemen wait, on average
    double idle = 0;
    //! The largest number of middlemen below the given one with no waiting, 0 if none
    size_t fewer = 0;
    //! The smallest number of middlemen above the given one with no waiting
    size_t more = 0;
};

/*! \brief How evenly the middlemen share the individuals of a generation
 * The master hands out groups of lockstep individuals, a next group to the
 * first middleman that is done. If the groups take equally long, a
 * generation takes as many group times as the busiest middleman computes
 * groups, while the others wait for it.
 * \param[in] population The number of individuals that are handed out, see queuedIndividuals
 * \param[in] lockstep   The number of individuals in a group
 * \param[in] nmiddlemen The number of middlemen
 * \return the balance
 */
inline QueueBalance queueBalance(size_t population, size_t lockstep, size_t nmiddlemen)
{
    QueueBalance qb;
    if (population == 0 || lockstep == 0 || nmiddlemen == 0)
    {
        return qb;
    }
    qb.groups = (population + lockstep - 1)/lockstep;
    qb.rounds = (qb.groups + nmiddlemen - 1)/nmiddlemen;
    qb.idle   = 1.0 - static_cast<double>(qb.groups)/(qb.rounds*nmiddlemen);
    // With m middlemen nobody waits if m divides the number of groups, or
    // if there are at least as many middlemen as groups
    for (size_t m = nmiddlemen - 1; m > 0 && qb.fewer == 0; m--)
    {
        if (qb.groups % m == 0)
        {
            qb.fewer = m;
        }
    }
    for (size_t m = nmiddlemen + 1; qb.more == 0; m++)
    {
        if (qb.groups % m == 0 || m >= qb.groups)
        {
            qb.more = m;
        }
    }
    return qb;
}

//! What limits the number of middlemen on a GPU with -lockstep 0, see middlemenOnGpu
enum class GpuLimit
{
    //! Nothing
    None,
    //! The number of processes that a GPU takes, see GpuLimits::limitedProcesses
    Processes,
    //! The memory of the GPU
    Memory
};

//! The settings that -lockstep 0 chooses, see planLockstep
struct LockstepPlan
{
    //! The number of individuals that a middleman computes at once
    size_t lockstep   = 1;
    //! The number of middlemen
    size_t middlemen  = 0;
    //! The number of processes that work, the middlemen and the master
    size_t processes  = 0;
    //! The number of processes that are left idle
    size_t idle       = 0;
    //! The number of groups that each middleman computes in a generation
    size_t rounds     = 0;
    //! The number of processes with which each middleman would compute one group, 0 if that is the plan
    size_t better     = 0;
    //! What kept the middlemen below the number that the population asks for, see middlemenOnGpu
    GpuLimit limit    = GpuLimit::None;
    //! The most middlemen on a GPU if something limited them, see limit
    size_t mostPerGpu = 0;
    //! Whether the GPU memory holds the plan, false if not even one individual fits in a process, see individualsInGpuMemory
    bool   fits       = true;
};

//! The largest number of individuals that a middleman computes at once with -lockstep 0
constexpr size_t maxAutoLockstep = 16;

//! The number of middlemen per GPU that -lockstep 0 aims for at least
constexpr size_t minMiddlemenPerGpu = 2;

/*! \brief The number of middlemen per GPU that -lockstep 0 never exceeds on GPUs that take a limited number of processes
 * Below the 48 processes that the NVIDIA multi-process service takes. Used
 * for all GPUs as long as their memory is not known.
 */
constexpr size_t maxMiddlemenPerGpu = 40;

//! The GPU memory in bytes that a process takes for its context, before it puts any molecule there, an estimate
constexpr double gpuContextBytes = 350e6;

//! The part of the memory of a GPU that the processes on it share, the rest is kept free
constexpr double gpuMemoryFraction = 0.9;

//! What -lockstep 0 knows about the GPUs, which are taken to be the same, see middlemenOnGpu
struct GpuLimits
{
    //! Whether a GPU takes a limited number of processes, as with the NVIDIA multi-process service
    bool   limitedProcesses = true;
    //! The memory of a GPU in bytes, 0 if not known
    double memory           = 0;
    //! The GPU memory in bytes that the molecules take in a process that computes one individual, 0 if not measured
    double first            = 0;
    //! The GPU memory in bytes for each further individual that the process computes at once
    double replica          = 0;
};

/*! \brief The most middlemen that -lockstep 0 puts on a GPU
 * As many as the memory of the GPU holds, if that is known: each process
 * on a GPU gets a share of gpuMemoryFraction of its memory that is at least
 * twice gpuContextBytes, for its context and as much for its molecules, and
 * one of the processes may be the master. How many individuals of a group
 * fit into that share at once is found when the molecules are there, see
 * ForceComputer::setGpuMemoryBudget. And at most maxMiddlemenPerGpu, on
 * GPUs that take a limited number of processes or of which the memory is
 * not known.
 * \param[in]  limits What is known about the GPUs
 * \param[out] limit  Which of the two it is, may be nullptr
 * \return the number of middlemen, at least 1
 */
inline size_t middlemenOnGpu(const GpuLimits &limits, GpuLimit *limit = nullptr)
{
    size_t   most = std::numeric_limits<size_t>::max();
    GpuLimit what = GpuLimit::None;
    if (limits.limitedProcesses || limits.memory <= 0)
    {
        most = maxMiddlemenPerGpu;
        what = GpuLimit::Processes;
    }
    if (limits.memory > 0)
    {
        const double processes = std::floor(gpuMemoryFraction*limits.memory/(2*gpuContextBytes));
        const size_t fit       = processes > 2 ? static_cast<size_t>(std::min(processes, 1e9)) - 1 : 1;
        if (fit < most)
        {
            most = fit;
            what = GpuLimit::Memory;
        }
    }
    if (limit)
    {
        *limit = what;
    }
    return most;
}

/*! \brief The individuals that a process computes at once in its share of the GPU memory
 * With the memory that the molecules were measured to take, see
 * GpuLimits::first: the middlemen and the master are spread evenly over the
 * GPUs, the processes on a GPU share gpuMemoryFraction of its memory
 * equally, and each needs gpuContextBytes for its context, as a middleman
 * counts when it puts its molecules on the GPU, see
 * ForceComputer::setGpuMemoryBudget.
 * \param[in] limits    The memory of a GPU and of the molecules
 * \param[in] middlemen The number of middlemen on all GPUs
 * \param[in] gpus      The number of GPUs, not 0
 * \return the number of individuals, 0 if not even one fits
 */
inline size_t individualsInGpuMemory(const GpuLimits &limits, size_t middlemen, size_t gpus)
{
    const size_t onGpu = (middlemen + 1 + gpus - 1)/gpus;
    const double room  = gpuMemoryFraction*limits.memory/onGpu - gpuContextBytes - limits.first;
    if (room < 0)
    {
        return 0;
    }
    if (limits.replica <= 0)
    {
        return std::numeric_limits<size_t>::max();
    }
    return 1 + static_cast<size_t>(std::min(std::floor(room/limits.replica), 1e9));
}

/*! \brief Choose -lockstep and the number of middlemen for training on GPUs
 * The middlemen aim for at least minMiddlemenPerGpu per GPU, and as many as
 * needed for groups of at most maxAutoLockstep individuals, but at most
 * as many per GPU as its memory and the processes that it takes allow, see
 * middlemenOnGpu, and at most the processes there are minus the master.
 * If the memory of the molecules was measured, see GpuLimits::first, that
 * replaces the estimate of middlemenOnGpu: the middlemen and the size of
 * their groups are those that compute the most individuals at once in
 * their shares of the GPU memory, see individualsInGpuMemory, with the
 * most middlemen if several numbers do. More middlemen have smaller
 * shares, which hold smaller groups. LockstepPlan::fits tells if not even
 * one individual fits. The individuals are divided into groups of equal size, and the
 * middlemen are the fewest that compute them in the same number of rounds;
 * the processes left over are idle. On the computers of the benchmarks in
 * the manual this gives the settings that were the fastest there, for
 * instance for a population of 128: groups of 16 on 8 middlemen with 4
 * GPUs, and of 8 on 16 middlemen with 8 GPUs.
 * \param[in] population The number of individuals that are handed out, see queuedIndividuals
 * \param[in] processes  The number of processes
 * \param[in] gpus       The number of GPUs of all nodes
 * \param[in] limits     What is known about the GPUs, by default nothing
 * \return the plan, with lockstep 1 and all processes working if there is
 *         no GPU or no more than one process
 */
inline LockstepPlan planLockstep(size_t population, size_t processes, size_t gpus,
                                 const GpuLimits &limits = GpuLimits())
{
    LockstepPlan plan;
    plan.processes = processes;
    plan.middlemen = processes > 1 ? processes - 1 : 0;
    if (population == 0 || processes < 2 || gpus == 0)
    {
        return plan;
    }
    // The middlemen of a plan with at most m middlemen, and groups of at most largest
    const auto make = [population](size_t m, size_t largest = maxAutoLockstep)
    {
        LockstepPlan p;
        p.lockstep  = std::min(largest, (population + m - 1)/m);
        size_t groups = (population + p.lockstep - 1)/p.lockstep;
        p.rounds    = (groups + m - 1)/m;
        p.middlemen = (groups + p.rounds - 1)/p.rounds;
        p.processes = p.middlemen + 1;
        return p;
    };
    size_t wanted = std::max((population + maxAutoLockstep - 1)/maxAutoLockstep,
                             minMiddlemenPerGpu*gpus);
    // What the GPUs take: for some a number of processes, and their
    // memory, by the estimate of middlemenOnGpu unless that of the
    // molecules was measured
    const bool measured  = limits.memory > 0 && limits.first > 0;
    GpuLimit   limit     = GpuLimit::None;
    size_t     perGpu    = std::numeric_limits<size_t>::max();
    if (!measured)
    {
        perGpu = middlemenOnGpu(limits, &limit);
    }
    else if (limits.limitedProcesses)
    {
        perGpu = maxMiddlemenPerGpu;
        limit  = GpuLimit::Processes;
    }
    const size_t most    = perGpu < std::numeric_limits<size_t>::max()/gpus ? perGpu*gpus : std::numeric_limits<size_t>::max();
    const bool   limited = wanted > most;
    wanted               = std::min(wanted, most);
    // The plan with at most cap middlemen
    const auto choose = [&](size_t cap)
    {
        if (!measured)
        {
            return make(cap);
        }
        // The middlemen that compute the most individuals at once in their
        // shares of the GPU memory, and the most middlemen if several do:
        // if the memory limits nothing, that is all of them
        size_t bestM = 0, bestGroup = 0, bestAtOnce = 0;
        for (size_t m = 1; m <= cap; m++)
        {
            const size_t group = std::min(std::min(maxAutoLockstep, (population + m - 1)/m),
                                          individualsInGpuMemory(limits, m, gpus));
            // No more at once than there are
            const size_t atOnce = std::min(m*group, population);
            if (group > 0 && atOnce >= bestAtOnce)
            {
                bestM      = m;
                bestGroup  = group;
                bestAtOnce = atOnce;
            }
        }
        if (bestM == 0)
        {
            // Not even one individual fits
            auto p       = make(1, 1);
            p.limit      = GpuLimit::Memory;
            p.mostPerGpu = 1;
            p.fits       = false;
            return p;
        }
        auto p = make(bestM, bestGroup);
        if (bestM < cap || bestGroup < std::min(maxAutoLockstep, (population + cap - 1)/cap))
        {
            p.limit      = GpuLimit::Memory;
            p.mostPerGpu = (bestM + gpus - 1)/gpus;
        }
        return p;
    };
    plan          = choose(std::min(wanted, processes - 1));
    plan.idle     = processes - plan.processes;
    if (limited && plan.limit == GpuLimit::None)
    {
        plan.limit      = limit;
        plan.mostPerGpu = perGpu;
    }
    if (wanted > processes - 1)
    {
        const auto ideal = choose(wanted);
        if (ideal.rounds < plan.rounds)
        {
            plan.better = ideal.processes;
        }
    }
    return plan;
}

/*! \brief Choose the processes that work, spread over the GPUs
 * The master, rank 0, always works. The others are taken one at a time
 * from the GPU with the fewest working processes so far, the lowest ranks
 * first, such that the working processes are spread evenly over the GPUs
 * however the processes were bound to them, for instance with
 * srun --gpu-bind=single:32 ranks 0-31 on the first GPU.
 * \param[in] gpuOfRank The GPU of each process, numbered from 0
 * \param[in] nworking  The number of processes that work
 * \return for each process whether it works
 */
inline std::vector<char> spreadOverGpus(const std::vector<int> &gpuOfRank, size_t nworking)
{
    const size_t      n = gpuOfRank.size();
    std::vector<char> working(n, 0);
    if (n == 0)
    {
        return working;
    }
    int ngpu = 0;
    for (auto g : gpuOfRank)
    {
        ngpu = std::max(ngpu, g + 1);
    }
    std::vector<size_t> count(ngpu, 0);
    working[0] = 1;
    count[gpuOfRank[0]]++;
    for (size_t chosen = 1; chosen < std::min(nworking, n); chosen++)
    {
        // The first rank not working yet on the GPU with the fewest
        size_t best = n;
        for (size_t r = 1; r < n; r++)
        {
            if (!working[r] && (best == n || count[gpuOfRank[r]] < count[gpuOfRank[best]]))
            {
                best = r;
            }
        }
        working[best] = 1;
        count[gpuOfRank[best]]++;
    }
    return working;
}

} // namespace alexandria

#endif
