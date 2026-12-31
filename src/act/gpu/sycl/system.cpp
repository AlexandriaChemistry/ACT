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
 * Topologies and their conformations resident on the GPU, see
 * createSystem in gpu.h. They are copied once, after which only changed
 * parameters are copied to the GPU and energies back, such that the
 * communication between the processor and the GPU is small.
 *
 * The energy of each interaction in each slot is computed by one
 * work-item, then summed for each list of interactions in the order of the
 * interactions. The forces of each particle in each slot are computed by
 * one work-item from all its interactions, in the order of the lists and of
 * the interactions, separately for the interactions without shells, which
 * are the fixed forces when relaxing the shells. No atomic operations are
 * used, such that the results are the same in every run.
 *
 * What follows from the parameters is made again where something changed
 * only: the parameters of Coulomb of the blocks whose charges changed, see
 * System::chargesChanged_, and in the steps of a chain the charges of the
 * molecules whose parameters changed, see System::acmKeys_.
 * \author David van der Spoel <david.vanderspoel@icm.uu.se>
 */
#include <algorithm>
#include <cfloat>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <map>
#include <memory>
#include <numeric>
#include <stdexcept>
#include <string>
#include <sycl/sycl.hpp>
#include <tuple>
#include <vector>

// No multiplication is fused with an addition in the kernels of the GPU,
// also not in the potentials of the headers below. A compiler that fuses
// them in some kernels and not in others gives different results for two
// kernels that do the same operations, as on an MI250X the forces on the
// shells at the start of the relaxation in the chain and those on all
// particles did, see RelaxSettings::shellStart.
#if defined(__clang__)
#pragma clang fp contract(off)
#endif

#include "act/forcefield/setrecipe.h"
#include "act/gpu/pairrows.h"
#include "gpu.h"
#include "slater1s.h"
#include "sycl/bondedkernels.h"
#include "sycl/context.h"
#include "sycl/pairkernels.h"

namespace alexandria
{

namespace gpu
{

namespace
{

/*! \brief The work items of a wavefront on AMD, a multiple of a warp on NVIDIA
 * The work items of each range of this size share a hint, see makeRangeHints.
 * The shell rows of the forces on the shells are padded to the width of the
 * device instead, see System::shellGroup_.
 */
constexpr uint32_t wavefrontSize = 64;

/*! \brief The number of interactions whose energies one work item sums
 * The energies of each chunk of a list in each slot are summed in order in
 * double precision, and then those of the chunks in order, such that the
 * energies do not depend on how the work items are scheduled, without
 * storing the energy of each interaction in each slot.
 */
constexpr uint32_t energyChunk = 32;

//! A block in the device arrays
struct DeviceSystemBlock
{
    //! Start of the coordinates and forces, rows of stride
    uint64_t xOffset;
    //! Start of the particles in the arrays of all particles of all blocks, such as the charges
    uint64_t atomOffset;
    //! Start of the particles in atomStart and shellStart, that of the block whose
    //! interactions this block shares, see SystemBlock::topologyOf
    uint64_t entryAtomOffset;
    //! What to add to the list of an interaction (pairList, bondList) for the list of this block
    uint32_t listShift;
    //! Start of the particles times slots
    uint64_t atomWorkOffset;
    //! Start of the slots of all blocks
    uint64_t slotOffset;
    //! Start of the force and moving shells times slots
    uint64_t shellWorkOffset;
    //! Start of the force shells times slots
    uint64_t forceShellPartOffset;
    //! Start of the moving shells times slots
    uint64_t movingShellPartOffset;
    //! Start of the shell-parent pairs times slots
    uint64_t resetWorkOffset;
    //! The first force shell, moving shell, fragment and shell row
    uint32_t firstForceShell, nforceShell, firstMovingShell, nmovingShell;
    uint32_t firstFragment, nfragment, firstShellRow, nshellRow;
    //! The first shell-parent pair and their number
    uint32_t firstReset, nreset;
    //! Number of particles
    uint32_t natom;
    //! Distance between the rows
    uint32_t stride;
    //! Number of slots
    uint32_t nslot;
    //! Number of energy arrays
    uint32_t nenergy;
    //! What to add to AtomRecord::row for the row of this block in the tables and in the own parameters
    uint64_t tableShift, paramShift;
};

/*! \brief An interaction of a particle, with what its force on that particle needs
 *
 * The force kernels compute the interactions of a particle one after the
 * other. From the code of an interaction, see atomEntries, that takes its
 * pair, the list of the pair, the list itself and the row of its
 * parameters, each loaded after the one before, for every interaction of
 * every particle in every slot. The record of a pair has the result of
 * these, the same for all blocks that share the interactions, see
 * SystemBlock::topologyOf, apart from the shift of the rows of a block.
 */
struct AtomRecord
{
    //! The other particle of a pair, the interaction for a bonded one
    uint32_t partner;
    //! The row of the parameters of a pair in the block whose interactions are shared, the role for a bonded one
    uint32_t row;
    //! The potential of a pair
    uint32_t kernel;
    //! See the flags below
    uint32_t flags;
};

//! The flags of AtomRecord: a bonded interaction, one of a list with shells, a pair with own parameters
enum : uint32_t
{
    recordBonded    = 1,
    recordShells    = 2,
    recordOwnParams = 4
};

/*! \brief Blocks whose forces on the shells are computed side by side in relaxBlocks
 * The blocks share their interactions, see SystemBlock::topologyOf, and have
 * the same shell rows and number of slots: the replicas of a compound. The
 * work items of a shell row are the slots of all those blocks, one block
 * after the other, padded to System::shellGroup_ once for all of them
 * instead of once for each block.
 */
struct DeviceShellGroup
{
    //! Start of its work items, shell rows times lanes
    uint64_t workOffset;
    //! Its first block in System::shellMembers_, and the number of blocks
    uint32_t firstMember, nmember;
    //! The slots of each of its blocks
    uint32_t nslot;
    //! The work items of a shell row: the slots of all its blocks, rounded up to System::shellGroup_
    uint32_t lanes;
};

/*! \brief A slot left in a relaxation, see relaxBlocks
 * After a poll, the kernels of an iteration run over these slots only:
 * the slots that are done stay done. Where the work items of the squared
 * forces and step products and of the moves of each start, one after the
 * other.
 */
struct ActiveSlot
{
    uint32_t block, slot;
    uint64_t shellWork, moveWork;
};

/*! \brief What a poll of a relaxation counts of the slots, see pollCount
 * The GPU counts them for each part of pollPartSlots slots, the host adds
 * the parts, and the GPU then lists the slots of each part from where
 * those of the part start, see pollList. So the host does not look at
 * the slots.
 */
enum PollSum : int
{
    //! The slots that are not done
    pollActive = 0,
    //! Their work items of the squared forces and step products, see ActiveSlot
    pollShellWork,
    //! Their work items of the moves, see ActiveSlot
    pollMoveWork,
    //! Their shell rows, see SplitUnit
    pollShellUnits,
    //! The interactions of their shell rows
    pollShellEntries,
    //! The slots that wait for the forces on their atoms
    pollWant,
    //! The particles of those slots
    pollAtomUnits,
    //! The interactions of those particles
    pollAtomEntries,
    //! The number of sums
    pollSumCount
};

//! The slots that one work item of a poll counts and lists, see PollSum
constexpr uint64_t pollPartSlots = 512;

//! No slot, see DeviationConf
constexpr uint32_t noSlot = 0xffffffff;

/*! \brief A conformation of a dimer with a loss, see computeDeviations
 * What a work item would otherwise find from the dimers and the
 * conformations of the blocks: its dimer, its number in the dimer, and
 * its slot in the dimer and in each monomer, noSlot if the monomer has
 * none or not that many conformations.
 */
struct DeviationConf
{
    uint32_t dimer;
    uint32_t conf;
    uint32_t slot[3];
};

/*! \brief The interactions of one particle in one slot, of which the forces are computed one per work item
 * See relaxBlocks: when few slots are left in a relaxation, the forces of
 * the interactions of each of their particles are computed side by side
 * instead of one after the other by a single work item, and then summed in
 * the same order, such that the result is the same.
 */
struct SplitUnit
{
    //! Its first interaction in atomStart_ or shellStart_ order, and its first work item
    uint64_t entryStart, workStart;
    //! The block, the slot within the block, the particle and the number of interactions
    uint32_t block, slot, atom, n;
};

//! A list of interactions in the device arrays
struct DeviceList
{
    //! Start of the chunks of energyChunk interactions times slots
    uint64_t workOffset;
    //! Start of the lists times slots, for the sums of the energies
    uint64_t listSlotOffset;
    //! Start of the interactions in the pair or bonded arrays
    uint64_t entryOffset;
    //! Start of the parameter table in the tables of all lists, see updateParameters
    uint64_t tableOffset;
    //! Start of the parameters of its interactions in params_, if ownParams,
    //! otherwise where those of the next list start, see entryParams
    uint64_t paramOffset;
    //! Number of interactions
    uint64_t n;
    //! The block
    uint32_t block;
    //! The potential
    uint32_t kernel;
    //! Whether bonded
    uint32_t bonded;
    //! Whether with shells
    uint32_t shells;
    //! The energy array
    uint32_t energyIndex;
    //! Number of energy terms, the others are zero
    uint32_t nterm;
    //! Whether its parameters are in params_, otherwise in its parameter table
    uint32_t ownParams;
};

//! A virtual site in the device arrays
struct DeviceVsite
{
    //! Start of the sites times slots
    uint64_t workOffset;
    //! The block
    uint32_t block;
    //! The site
    VsiteEntry entry;
};

//! The virtual sites of a block in the device arrays, see spreadVsiteForces
struct DeviceVsiteBlock
{
    //! Start of the slots of the blocks with virtual sites
    uint64_t workOffset;
    //! The block
    uint32_t block;
    //! The first of its virtual sites in the virtual sites of all blocks
    uint32_t first;
    //! The number of its virtual sites
    uint32_t count;
};

//! The particles of a pair interaction, its parameters are elsewhere, see entryParams
struct DevicePair
{
    uint32_t i, j;
};

//! The particles of a bonded interaction, three for angles, see entryParams
struct DeviceBond
{
    uint32_t a[4];
};

//! A parameter of the key of a molecule of the charge generation, see System::acmKeys_
struct AcmKeyItem
{
    //! The molecule of the charge generation
    uint32_t molecule;
    //! The parameter, in the parameters the molecule depends on, see ChainMolecule
    uint32_t dep;
};

//! No molecule, see System::chainBoundMol_
static constexpr uint32_t chainNoMolecule = 0xffffffff;

//! A pair of weight and loss of the chain, see System::chainGatherItems_
struct ChainGatherItem
{
    uint32_t molecule;
    uint32_t term;
    //! The pair among those of the molecule for the term
    uint32_t index;
};

//! A value of the set of deviations kept of a molecule of the chain, see System::chainKeepItems_
struct ChainKeepItem
{
    uint32_t molecule;
    //! The value in the set
    uint32_t entry;
};

//! A particle of a fragment of the charge generation, see System::acmAtomItems_
struct AcmAtomItem
{
    uint32_t molecule;
    uint32_t fragment;
    //! The particle in its fragment
    uint32_t atom;
};

/*! \brief The particles of a molecule of the charge generation with the same symmetry, if more than one
 * Their charges are made equal as apply_symmetrized_charges does, see
 * generateAcmCharges.
 */
struct AcmSymClass
{
    uint32_t molecule;
    //! The first of its particles, in order, in System::acmSymAtoms_, which are in the charges of all molecules
    uint32_t first;
    //! The number of its particles
    uint32_t n;
};

/*! \brief The interactions of a system, which the blocks of the replicas share
 * The lists of each block have their own parameters: a row of their table,
 * or for Coulomb, which follows from the charges, their own for each pair.
 */
struct EntryData
{
    const DevicePair *pairs;
    const DeviceBond *bonds;
    const DeviceList *lists;
    //! The list of each interaction, of the block whose interactions are shared
    const uint32_t   *pairList;
    const uint32_t   *bondList;
    //! The row of each interaction in the parameter table of its list
    const uint32_t   *pairIndex;
    const uint32_t   *bondIndex;
    const float      *tables;
    const float      *params;
};

//! The eight parameters of interaction idx of list l, with the rows of index
inline const float *entryParams(const EntryData &d, const DeviceList &l, uint64_t idx, const uint32_t *index)
{
    return l.ownParams
        ? d.params + 8*(l.paramOffset + idx - l.entryOffset)
        : d.tables + 8*(l.tableOffset + index[idx]);
}

//! The element whose range holds index, by bisection
template <typename T>
inline uint32_t findRange(const T *a, uint32_t n, uint64_t index, uint64_t T::*start)
{
    uint32_t lo = 0, hi = n;
    while (hi - lo > 1)
    {
        uint32_t mid = (lo + hi)/2;
        if (a[mid].*start <= index)
        {
            lo = mid;
        }
        else
        {
            hi = mid;
        }
    }
    return lo;
}

/*! \brief As findRange, starting from the range of the first of each wavefrontSize work items
 * Most of those work items are in the same range, so this needs one
 * or a few loads instead of a binary search, see makeRangeHints.
 * The hint is the range of a work item at or before index, so any index
 * finds its range, whatever the size of the work-groups of the kernel.
 * \param[in] a     The ranges
 * \param[in] n     Their number
 * \param[in] index The work item
 * \param[in] start The start of each range
 * \param[in] hint  The range of the first of each wavefrontSize work items
 * \return The last range that starts at or before index
 */
template <typename T>
inline uint32_t findRangeFrom(const T *a, uint32_t n, uint64_t index, uint64_t T::*start, const uint32_t *hint)
{
    uint32_t lo = hint[index/wavefrontSize];
    while (lo + 1 < n && a[lo + 1].*start <= index)
    {
        lo++;
    }
    return lo;
}

/*! \brief As findRangeFrom, by bisection between the hints of two neighbouring groups of work items
 * For ranges that may be shorter than wavefrontSize, such as those of the
 * virtual sites of blocks with few slots, where findRangeFrom would step
 * through up to wavefrontSize ranges: the range of index is at or after
 * that of the first work item of its group and at or before that of the
 * first of the next group, which makeRangeHints also holds for the last.
 * \param[in] a     The ranges
 * \param[in] n     Their number
 * \param[in] index The work item
 * \param[in] start The start of each range
 * \param[in] hint  The range of the first of each wavefrontSize work items
 * \return The last range that starts at or before index
 */
template <typename T>
inline uint32_t findRangeBetween(const T *a, uint32_t n, uint64_t index, uint64_t T::*start, const uint32_t *hint)
{
    uint64_t g  = index/wavefrontSize;
    uint32_t lo = hint[g];
    uint32_t hi = sycl::min(hint[g + 1] + 1, n);
    while (hi - lo > 1)
    {
        uint32_t mid = (lo + hi)/2;
        if (a[mid].*start <= index)
        {
            lo = mid;
        }
        else
        {
            hi = mid;
        }
    }
    return lo;
}

//! A coordinate difference in nm, the exact difference of the integers rounded once
inline float differenceNm(int64_t a, int64_t b)
{
    return static_cast<float>(a - b)*static_cast<float>(coordinateUnitNm);
}

//! The interaction of a particle in the forces, as atomEntries holds them
enum : uint64_t
{
    //! The role of the particle in the interaction, in the lowest two bits
    roleMask   = 3,
    //! Bonded instead of pair, in the third bit
    bondedFlag = 4,
    //! The interaction, from the fourth bit on
    indexShift = 3
};

//! The state of the relaxation of the shells of a fragment in a slot, as in relaxation.cpp
struct FragmentState
{
    double step;
    double msPrev;
    double dxfPrev;
    int    moving;
    double fmaxRest;
    //! The mean square force against which progress is measured, see shellStallIterations
    double reference;
    //! Steps since the mean square force was halved
    int    stall;
    //! Iterations in which the slot waited for the forces on its atoms, in the state of its first fragment, see relaxBlocks
    int    waited;
};

//! The difference of two coordinates with wrap-around, see coordinateDifference
inline int64_t difference(int64_t a, int64_t b)
{
    return static_cast<int64_t>(static_cast<uint64_t>(a) - static_cast<uint64_t>(b));
}

//! The coordinate in nm, rounded to float as gmx::RVec stores it
inline float toNm(int64_t c)
{
    return static_cast<float>(static_cast<double>(c)*coordinateUnitNm);
}

//! A coordinate in nm in integer units, without the range check
inline int64_t toUnits(double x)
{
    return static_cast<int64_t>(sycl::rint(x*coordinateScaleNm));
}

//! Move a coordinate, see moveCoordinate in coordinate.h, valid is false for a displacement that is not finite
inline int64_t move(int64_t c, double d, bool *valid)
{
    if (!sycl::isfinite(d))
    {
        *valid = false;
        return c;
    }
    const double limit = 0.999*128.0;
    int64_t step = (sycl::fabs(d) < 1) ? toUnits(d) : toUnits(sycl::clamp(d, -limit, limit));
    int64_t big  = toUnits(limit);
    if (step > 0 && c > INT64_MAX - step)
    {
        return big;
    }
    if (step < 0 && c < INT64_MIN - step)
    {
        return -big;
    }
    return c + step;
}

//! The displacement factor along the force of a shell with a quartic spring, see calc_fscale
inline double fscale(double k1, double k2, double F0)
{
    if (F0 == 0)
    {
        return 0;
    }
    if (k2 == 0)
    {
        return -1/k1;
    }
    const double third = 1.0/3.0;
    const double three = sycl::pow(3.0, third);
    const double sqrt3 = sycl::sqrt(3.0);
    double k12    = k1*k2;
    double F0k22  = F0*k2*k2;
    double throot = sycl::pow(-9*F0k22 + sqrt3*sycl::sqrt(k12*k12*k12 + 27*F0k22*F0k22), third);
    double k      = (-three*three*k12 + three*throot*throot)/(6*k2*throot);
    return k/F0;
}

/*! \brief The force of one interaction on one of its particles
 * \param[in]  code  The interaction and the role of the particle, see atomEntries
 * \param[in]  x     The coordinates of the slot
 * \param[in]  st    The stride
 * \param[in]  d     The interactions
 * \param[in]  listShift The DeviceSystemBlock::listShift of the block
 * \param[out] fa    The force
 * \return whether the interaction has shells
 */
inline bool entryForce(uint64_t code, const int64_t *x, uint64_t st, const EntryData &d,
                       uint32_t listShift, float *fa)
{
    uint64_t idx  = code >> indexShift;
    uint32_t role = code & roleMask;
    if (code & bondedFlag)
    {
        const DeviceBond &be = d.bonds[idx];
        const DeviceList &l  = d.lists[d.bondList[idx] + listShift];
        float r[3][3], f[4][3];
        for (int k = 1; k < 4; k++)
        {
            for (int m = 0; m < 3; m++)
            {
                r[k-1][m] = differenceNm(x[(3*be.a[k]+m)*st], x[(3*be.a[0]+m)*st]);
            }
        }
        (void) bondedInteraction(static_cast<BondedKernel>(l.kernel), entryParams(d, l, idx, d.bondIndex), r, f);
        for (int m = 0; m < 3; m++)
        {
            fa[m] = f[role][m];
        }
        return l.shells != 0;
    }
    const DevicePair &pe = d.pairs[idx];
    const DeviceList &l  = d.lists[d.pairList[idx] + listShift];
    float dx[3], rsq = 0;
    for (int m = 0; m < 3; m++)
    {
        dx[m] = differenceNm(x[(3*pe.i+m)*st], x[(3*pe.j+m)*st]);
        rsq += dx[m]*dx[m];
    }
    float eu[pairEnergyTerms];
    float fscal = pairInteraction(static_cast<PairKernel>(l.kernel), entryParams(d, l, idx, d.pairIndex), rsq, eu);
    for (int m = 0; m < 3; m++)
    {
        // As the force of the pair on its first particle
        float fp = rsq > 0 ? fscal*dx[m] : 0.0f;
        fa[m] = role == 0 ? fp : -fp;
    }
    return l.shells != 0;
}

/*! \brief The force of an interaction on one of its particles, as entryForce,
 * with the coordinates of that particle given
 *
 * For pairs only the coordinates of the other particle are loaded. The
 * difference is exact before it is rounded once, so the value is that of
 * entryForce. The force kernels use this one, not entryForce, for the same
 * operations as recordForce: entryForce gave different energies than the
 * records on an MI250X, as a compiler that fuses the multiplication of a
 * force with the sum over the interactions in one of the two forms only
 * would, see AtomRecord.
 * \return whether the interaction has shells
 */
inline bool entryForceOn(uint64_t code, const int64_t own[3], const int64_t *x, uint64_t st,
                         const EntryData &d, uint32_t listShift, float *fa)
{
    if (code & bondedFlag)
    {
        return entryForce(code, x, st, d, listShift, fa);
    }
    uint64_t          idx     = code >> indexShift;
    uint32_t          role    = code & roleMask;
    const DevicePair &pe      = d.pairs[idx];
    const DeviceList &l       = d.lists[d.pairList[idx] + listShift];
    uint32_t          partner = role == 0 ? pe.j : pe.i;
    float dx[3], rsq = 0;
    for (int m = 0; m < 3; m++)
    {
        // The difference from the partner, which is that of entryForce for role 0
        dx[m] = differenceNm(own[m], x[(3*partner+m)*st]);
        rsq += dx[m]*dx[m];
    }
    float eu[pairEnergyTerms];
    float fscal = pairInteraction(static_cast<PairKernel>(l.kernel), entryParams(d, l, idx, d.pairIndex), rsq, eu);
    for (int m = 0; m < 3; m++)
    {
        // For role 1, entryForce gives -(fscal*(-d)), which is the same
        fa[m] = rsq > 0 ? fscal*dx[m] : 0.0f;
    }
    return l.shells != 0;
}

/*! \brief The force of an interaction of a particle on that particle, from its record
 *
 * As entryForceOn, with the same result: the difference of the coordinates
 * is that from the partner and the parameters are those of the list.
 * \param[in]  r   The record
 * \param[in]  own The coordinates of the particle
 * \param[in]  x   The coordinates of the slot
 * \param[in]  st  The stride
 * \param[in]  d   The interactions
 * \param[in]  b   The block
 * \param[out] fa  The force
 * \return whether the interaction has shells
 */
inline bool recordForce(const AtomRecord &r, const int64_t own[3], const int64_t *x, uint64_t st,
                        const EntryData &d, const DeviceSystemBlock &b, float *fa)
{
    if (r.flags & recordBonded)
    {
        uint64_t code = (static_cast<uint64_t>(r.partner) << indexShift) | bondedFlag | r.row;
        return entryForce(code, x, st, d, b.listShift, fa);
    }
    float dx[3], rsq = 0;
    for (int m = 0; m < 3; m++)
    {
        dx[m] = differenceNm(own[m], x[(3*r.partner+m)*st]);
        rsq  += dx[m]*dx[m];
    }
    const float *p = (r.flags & recordOwnParams) ? d.params + 8*(b.paramShift + r.row)
                                                 : d.tables + 8*(b.tableShift + r.row);
    float eu[pairEnergyTerms];
    float fscal = pairInteraction(static_cast<PairKernel>(r.kernel), p, rsq, eu);
    for (int m = 0; m < 3; m++)
    {
        fa[m] = rsq > 0 ? fscal*dx[m] : 0.0f;
    }
    return (r.flags & recordShells) != 0;
}

} // namespace

class System
{
public:
    explicit System(sycl::queue *queue) : queue_(queue) {}

    ~System()
    {
        for (void *p : allocations_)
        {
            sycl::free(p, *queue_);
        }
    }

    //! The interactions and their parameters, for the kernels
    EntryData entryData() const
    {
        return { pairs_, bonds_, lists_, pairList_, bondList_, pairIndex_, bondIndex_, tables_, params_ };
    }

    /*! \brief Allocate device memory of n elements, freed with the system
     * \throws OutOfMemory if the GPU has no memory left, since the
     *         allocation then returns no memory, which the operations on
     *         the GPU would write to
     */
    template <typename T>
    T *allocate(size_t n)
    {
        size_t bytes = std::max<size_t>(n, 1)*sizeof(T);
        T     *p     = sycl::malloc_device<T>(std::max<size_t>(n, 1), *queue_);
        if (!p)
        {
            auto        device = queue_->get_device();
            std::string name   = device.get_info<sycl::info::device::name>();
            double      total  = device.get_info<sycl::info::device::global_mem_size>();
            throw OutOfMemory(name, total, allocatedBytes_, bytes);
        }
        allocations_.push_back(p);
        allocationBytes_.push_back(bytes);
        allocatedBytes_ += bytes;
        return p;
    }

    //! Free memory of allocate before destroySystem, and set the pointer to nullptr
    template <typename T>
    void release(T *&p)
    {
        auto a = std::find(allocations_.begin(), allocations_.end(), static_cast<void *>(p));
        if (p && a != allocations_.end())
        {
            sycl::free(p, *queue_);
            size_t i         = a - allocations_.begin();
            allocatedBytes_ -= allocationBytes_[i];
            allocationBytes_.erase(allocationBytes_.begin() + i);
            allocations_.erase(a);
        }
        p = nullptr;
    }

    /* The buffers that an operation makes when it first needs them. Each
     * is made in one place here, such that reserveEvaluation makes the same
     * ones ahead, for systemBytes to count them.
     */

    //! The shells kept, see keepShells
    void needKeptShells()
    {
        if (!keptShells_ && nresetWork_ > 0)
        {
            keptShells_ = allocate<int64_t>(nx_);
        }
    }

    //! The saved coordinates of a block, see saveCoordinates
    void needSaved(size_t block)
    {
        if (!saved_[block])
        {
            const auto &b = blocksHost_[block];
            saved_[block] = allocate<int64_t>(3*b.natom*b.stride);
        }
    }

    /*! \brief The state of each fragment and the history of each slot in relaxBlocks
     * \param[in] maxIter The number of iterations, those that slots may wait included
     * \return whether there is anything to relax
     */
    bool needRelaxState(int maxIter)
    {
        // Without shells that move there is nothing to relax, as for a force
        // field without polarization
        if (nslotAll_ == 0 || nmovingPart_ == 0)
        {
            return false;
        }
        if (!state_)
        {
            state_ = allocate<FragmentState>(2*nslotAll_);
        }
        if (maxIter > maxIterAllocated_)
        {
            doneHistory_      = allocate<char>(maxIter*nslotAll_);
            maxIterAllocated_ = maxIter;
        }
        return true;
    }

    //! The shells at the start of relaxBlocks, see RelaxSettings::shellStart
    void needStartShells()
    {
        if (!startShells_)
        {
            startShells_ = allocate<int64_t>(3*std::max<uint64_t>(nmovingPart_, 1));
        }
    }

    //! The slots left after a poll in relaxBlocks, see ActiveSlot, and what counts and lists them, see PollSum
    void needActiveSlots()
    {
        if (relaxActive_ && !activeSlots_)
        {
            activeSlots_ = allocate<ActiveSlot>(nslotAll_);
        }
        if (pollLists_ && !pollSums_)
        {
            npollPart_   = static_cast<uint32_t>((nslotAll_ + pollPartSlots - 1)/pollPartSlots);
            pollSums_    = allocate<uint64_t>(static_cast<size_t>(pollSumCount)*npollPart_);
            pollStarts_  = allocate<uint64_t>(static_cast<size_t>(pollSumCount)*npollPart_);
            relaxCounts_ = allocate<uint64_t>(3);
        }
    }

    //! The energies after and before the relaxation at fixed places, see createDeviations
    void needFixedEnergies()
    {
        if (fixedStart_)
        {
            return;
        }
        std::vector<uint64_t> start(nblock_ + 1, 0);
        for (uint32_t b = 0; b < nblock_; b++)
        {
            const auto &db = blocksHost_[b];
            start[b+1] = start[b] + static_cast<uint64_t>(db.nenergy)*pairEnergyTerms*db.stride;
        }
        fixedStart_     = allocate<uint64_t>(nblock_ + 1);
        energiesAfter_  = allocate<double>(start[nblock_]);
        energiesBefore_ = allocate<double>(start[nblock_]);
        upload(fixedStart_, start.data(), nblock_ + 1);
        queue_->wait_and_throw();
    }

    //! Copy n elements to the device
    template <typename T>
    void upload(T *d, const T *h, size_t n)
    {
        if (n > 0)
        {
            queue_->memcpy(d, h, n*sizeof(T));
        }
    }

    /*! \brief A copy of a mask on the device, such as which blocks to compute
     * Each mask is copied once and then used again, since a system has
     * only a few, such that no copy is needed for each operation, and the
     * operations need not wait for a copy from host memory.
     * \param[in] h The mask on the host
     * \param[in] n Its length
     * \return the mask on the device
     */
    const char *deviceMask(const char *h, size_t n)
    {
        // The masks the GPU made, see chainMask
        if (chainMasks_ && h >= chainMasks_ && h < chainMasks_ + 3*nblock_)
        {
            return h;
        }
        std::string key(h, n);
        auto        found = masks_.find(key);
        if (found != masks_.end())
        {
            return found->second;
        }
        char *d = allocate<char>(std::max<size_t>(n, 1));
        if (n > 0)
        {
            queue_->memcpy(d, h, n).wait();
        }
        masks_.emplace(key, d);
        return d;
    }

    //! The masks on the device, see deviceMask
    std::map<std::string, char *>   masks_;

    sycl::queue                    *queue_;
    std::vector<void *>             allocations_;
    //! The size of each allocation in bytes, and their sum, see allocate
    std::vector<size_t>             allocationBytes_;
    size_t                          allocatedBytes_ = 0;
    std::vector<DeviceSystemBlock>  blocksHost_;
    std::vector<DeviceList>         listsHost_;
    //! The first list of each block
    std::vector<size_t>             firstList_;
    uint32_t                        nblock_ = 0, nlist_ = 0, nvsite_ = 0;
    uint64_t                        nx_ = 0, npair_ = 0, nbond_ = 0, natomWork_ = 0;
    uint64_t                        nwork_ = 0, nlistSlot_ = 0, nenergyAll_ = 0, nvsiteWork_ = 0;
    DeviceSystemBlock              *blocks_   = nullptr;
    DeviceList                     *lists_    = nullptr;
    DeviceVsite                    *vsites_   = nullptr;
    //! The blocks with virtual sites, their number and their slots, see spreadVsiteForces
    DeviceVsiteBlock               *vsiteBlocks_      = nullptr;
    uint32_t                        nvsiteBlock_      = 0;
    uint64_t                        nvsiteBlockWork_  = 0;
    int64_t                        *x_        = nullptr;
    float                          *f_        = nullptr;
    float                          *fFixed_   = nullptr;
    DevicePair                     *pairs_    = nullptr;
    DeviceBond                     *bonds_    = nullptr;
    //! The parameters of the interactions of the lists without parameter table, see entryParams
    float                          *params_   = nullptr;
    uint64_t                        nparam_   = 0;
    //! The parameter tables of all lists and their row for each interaction, see updateParameters
    float                          *tables_     = nullptr;
    uint32_t                       *pairIndex_  = nullptr;
    uint32_t                       *bondIndex_  = nullptr;
    uint64_t                        ntable_     = 0;
    //! The charges and widths of all particles, four each
    double                         *charges_    = nullptr;
    uint64_t                        ncharge_    = 0;
    //! The rows of the charge and the second charge of all particles, or nullptr, see setChargeRows
    unsigned char                  *chargeRows_ = nullptr;
    /*! \brief Whether the charges of each block changed since its parameters of Coulomb were made
     * Set where charges are written to a block, see computeChargeRecipes
     * and generateAcmCharges, and for all blocks where they are uploaded.
     * updateParameters makes the parameters of these blocks only.
     */
    char                           *chargesChanged_    = nullptr;
    //! The block of the particle of each charge recipe
    uint32_t                       *chargeRecipeBlock_ = nullptr;
    //! For developers: all parameters of Coulomb and all charges are made in each update, see createSystem
    bool                            updateAll_ = false;
    //! The recipes of the rows of the tables, see createRowRecipes
    SetRecipe                      *recipes_       = nullptr;
    RowRecipe                      *rowRecipes_    = nullptr;
    double                         *recipeFactors_ = nullptr;
    double                         *recipeValues_  = nullptr;
    //! The parameters of the sets of each replica, maxSetParameters each
    double                         *setValues_     = nullptr;
    uint64_t                        nset_ = 0, nrowRecipe_ = 0, nrecipeValue_ = 0, nrecipeReplica_ = 0;
    /*! \brief Where the row recipes of each set of each replica start, see computeRecipeRows
     * createRowRecipes sorts the recipes by set, those of replica 0 first,
     * and puts those of Polarization last, in one more range: these rows
     * also follow the charges of the shells. nset_*nrecipeReplica_ + 2
     * values, nullptr if all rows are made in each update.
     */
    uint64_t                       *setRowStart_ = nullptr;
    /*! \brief Whether the values of each set of each replica changed, see computeRecipeSets
     * A step of a chain changes one parameter of each replica, and with it
     * the values of the few sets that use it. computeRecipeRows then makes
     * only the rows of those sets and of Polarization: the others hold what
     * it would write. For developers, ACT_NO_GPU_ROW_SKIP makes all rows,
     * see createRowRecipes.
     */
    char                           *setChanged_  = nullptr;
    //! Whether the next computeRecipeRows makes all rows: the first, and after the host uploaded tables
    bool                            rowsAll_     = true;
    //! The sets whose rows are made, see compactRanges
    uint32_t                       *changedSets_     = nullptr, *changedSetHint_ = nullptr;
    uint32_t                       *changedSetCount_ = nullptr;
    uint64_t                       *changedSetStart_ = nullptr;
    //! The recipes of the moving shells and the virtual sites, see createShellVsiteRecipes
    ShellRecipe                    *shellRecipes_  = nullptr;
    VsiteRecipe                    *vsiteRecipes_  = nullptr;
    uint64_t                        nshellRecipe_ = 0, nvsiteRecipe_ = 0;
    //! Whether updateRecipeValues gave values of which the rows were not made yet
    bool                            recipeValuesChanged_ = false;
    /*! \brief Whether the charges of a block may have changed since updateParameters made the parameters of Coulomb
     * Known on the host, such that the kernels of these parameters are not
     * started when chargesChanged_ is zero for all blocks, as in the steps
     * of a chain that change no charge.
     */
    bool                            chargesMaybe_ = true;
    /*! \brief Whether a value of the recipes of the charges may have changed since they were made, see computeChargeRecipes
     * In the steps of a chain only if the parameter of a replica is such
     * a value, see chainChargeRecipes, or if chainMarkChanged says so.
     */
    bool                            chargeRecipesDue_ = true;
    //! For each value of the recipes of a replica whether a recipe of a charge uses it, on the host, see createChargeRecipes
    std::vector<char>               chargeSlotUsedHost_;
    //! For each parameter of the chain its value of the recipes, on the host, see ChainSystem::recipeSlot
    std::vector<int32_t>            chainRecipeSlotHost_;
    //! The virtual sites, as on the device
    std::vector<DeviceVsite>        vsitesHost_;
    //! The charge generation, see createAcm
    AcmMolecule                    *acmMolecules_ = nullptr;
    AcmFragment                    *acmFragments_ = nullptr;
    uint32_t                       *acmParticles_ = nullptr;
    uint32_t                       *acmBonds_     = nullptr;
    int32_t                        *acmSymmetry_  = nullptr;
    double                         *acmValues_    = nullptr;
    double                         *acmX_         = nullptr;
    uint32_t                       *acmParticleValues_ = nullptr;
    uint32_t                       *acmBondValues_     = nullptr;
    double                         *acmBondFactors_    = nullptr;
    uint32_t                       *acmFixedValues_    = nullptr;
    AcmAssigned                    *acmAssigned_       = nullptr;
    uint64_t                        nacmValue_ = 0;
    //! Whether the values or coordinates changed since the charges were generated
    bool                            acmChanged_ = false;
    //! The structures and virtual sites of the charge generation, see createAcmVsites
    int64_t                        *acmRefX_       = nullptr;
    uint32_t                       *acmVsiteStart_ = nullptr;
    AcmVsite                       *acmVsites_     = nullptr;
    uint64_t                        nacmVsite_     = 0;
    //! The recipes of the fixed parts of the charges, see createChargeRecipes
    ChargeRecipe                   *chargeRecipes_ = nullptr;
    uint64_t                        nchargeRecipe_ = 0;
    //! Whether the coordinates of the charge generation are to be constructed, see acmVsitesChanged
    bool                            acmVsitesChanged_ = false;
    /*! \brief The charges are generated for the molecules whose parameters changed only
     * During a chain the values change through the parameters of the
     * chain, see chainMarkChanged, and those each molecule depends on are
     * known, see ChainMolecule. acmKeys_ holds their values at the last
     * generation of each molecule of the charge generation, starting at
     * acmKeyStart_, and acmChainMol_ its molecule of the chain, -1 for one
     * that is generated each time. The steps of the chain change a
     * parameter and its value on the GPU together, see chainStepBefore, so
     * a molecule whose parameters are those of its key has the charges of
     * the values on the GPU. Any other change of what the charges are
     * generated from makes the keys invalid, see acmInputChanged, and then
     * all charges are generated.
     */
    double                         *acmKeys_     = nullptr;
    uint64_t                       *acmKeyStart_ = nullptr;
    int32_t                        *acmChainMol_ = nullptr;
    //! Whether to generate the charges of each molecule and of each fragment
    char                           *acmStale_ = nullptr, *acmStaleFragment_ = nullptr;
    /*! \brief The work of the charge generation outside the SQE, one work item each, see generateAcmCharges
     * Instead of a work item for each molecule, which goes over its
     * particles and parameters one after the other: the parameters of
     * the keys, each fragment, each particle of a fragment and each class
     * of particles with the same symmetry. For developers,
     * ACT_NO_GPU_CHARGE_SPLIT keeps a work item for each molecule.
     */
    bool                            acmSplit_            = true;
    AcmKeyItem                     *acmKeyItems_         = nullptr;
    uint64_t                        nacmKeyItem_         = 0;
    uint32_t                       *acmFragmentMolecule_ = nullptr;
    AcmAtomItem                    *acmAtomItems_        = nullptr;
    uint64_t                        nacmAtomItem_        = 0;
    AcmSymClass                    *acmSymClasses_       = nullptr;
    uint32_t                       *acmSymAtoms_         = nullptr;
    uint64_t                        nacmSymClass_        = 0;
    //! Whether the values changed through the chain only, whether the keys are those of the charges, and whether they were set up
    bool                            acmFromChain_ = false, acmKeysValid_ = false, acmKeysReady_ = false;
    //! The molecules and fragments of the charge generation and those of the chain, for the keys
    std::vector<AcmMolecule>        acmMoleculesHost_;
    std::vector<AcmFragment>        acmFragmentsHost_;
    std::vector<ChainMolecule>      chainMolsHost_;
    std::vector<int32_t>            chainBlockMolHost_;
    //! Work space: the charges of each molecule and the matrices of each fragment
    double                         *acmCharges_   = nullptr;
    char                           *acmDone_      = nullptr;
    double                         *acmWork_      = nullptr;
    uint64_t                       *acmWorkStart_ = nullptr;
    /*! \brief The fragments in the order of the work-groups of the elimination of the SQE
     * The costliest fragments come first, so that they do not start last
     * and leave a multiprocessor working alone at the end. Only the order in
     * which the work-groups start changes, not the results. For developers,
     * ACT_NO_GPU_SQE_ORDER keeps the order of the fragments, see createAcm.
     */
    uint32_t                       *acmOrder_     = nullptr;
    uint32_t                        nacmMolecule_ = 0;
    //! The most bonds of a fragment, for the local memory of the SQE, see acmSqeMemory_
    uint32_t                        acmMaxBond_   = 0;
    /*! \brief Where the elimination of the SQE is: 0 all in acmWork_, 1 (the
     * default) the reductions over the work-group in local memory, 2 also
     * the matrix of the bonds and the vectors, if those of the largest
     * fragment fit
     * Local memory is shared with the L1 cache of a multiprocessor, which
     * keeps as much of it as the kernel that runs needs. The other kernels
     * use none, so the multiprocessors change for this kernel and back, and
     * then the kernels of other processes on the same GPU run more slowly
     * if it needs much: with 2 the gain of the SQE is lost that way, the
     * few bytes of 1 cost nothing. For developers, ACT_NO_GPU_SQE_LOCAL
     * sets 0 and ACT_GPU_SQE_LOCAL_ALL 2, see createAcm.
     */
    int                             acmSqeMemory_ = 1;
    /*! \brief The work items of the elimination of the SQE of a fragment, a warp, at most acmGroupSize
     * The elimination is a series of small steps with a barrier after each.
     * A barrier within a warp costs little, one over more warps makes them
     * wait for each other, see warpWidth.
     */
    uint32_t                        acmGroup_     = wavefrontSize;
    //! Number of particles of the molecules
    uint64_t                        nacmAtom_ = 0;
    uint64_t                        nacm_ = 0, nacmBond_ = 0, nacmFragment_ = 0;
    bool                            acmGaussian_ = false;
    bool                            acmSlater_   = false;
    double                          acmCoulomb_ = 0, acmElectronVolt_ = 1;
    //! The list of each pair and each bonded interaction
    uint32_t                       *pairList_ = nullptr;
    uint32_t                       *bondList_ = nullptr;
    //! The first list of each block, and the number of lists at the end
    uint32_t                       *firstListDev_ = nullptr;
    //! Start of the energy arrays times terms times slots of each block
    uint64_t                       *energyWork_ = nullptr;
    uint64_t                        nenergyWork_ = 0;
    uint64_t                       *atomStart_ = nullptr;
    uint64_t                       *atomEntries_ = nullptr;
    /*! \brief The particle of each work item of the forces, for each particle of atomStart_
     * The work items that execute together, a warp or a wavefront, take the
     * same path through the potentials when their particles have the same
     * lists of interactions. The particles of a block are therefore
     * computed in the order of their lists, those with most interactions
     * first, which does not change the force on any of them.
     */
    uint32_t                       *atomOrder_ = nullptr;
    //! The records of atomEntries_ and of shellEntries_, which then are not stored, or nullptr, see AtomRecord
    AtomRecord                     *atomRecords_  = nullptr;
    AtomRecord                     *shellRecords_ = nullptr;
    //! The energy sums of each chunk of energyChunk interactions in each slot
    double                         *eChunk_   = nullptr;
    double                         *eList_    = nullptr;
    //! The energies of the blocks computed last, one after the other, see computeBlocks
    double                         *energies_ = nullptr;
    HostArray<double>               energiesHost_;
    //! Where the energies of each block computed start in energies_, see computeBlocks
    uint64_t                       *energyStart_ = nullptr;
    std::vector<uint64_t>           energyStartHost_;
    //! The shells, see SystemBlock
    ForceShell                     *forceShells_  = nullptr;
    MovingShell                    *movingShells_ = nullptr;
    ShellFragment                  *fragments_    = nullptr;
    //! The fragment of each moving shell in its block
    uint32_t                       *movingFrag_   = nullptr;
    //! The shells of each block, of which the forces are computed when relaxing
    uint32_t                       *shellRows_    = nullptr;
    //! The block or list of the first of each wavefrontSize work items of the kernels, see findRangeFrom
    uint32_t                       *hintListWork_ = nullptr, *hintListSlot_ = nullptr, *hintAtomWork_ = nullptr;
    //! As hintListWork_ for the lists of the own parameters, see updateParameters
    uint32_t                       *hintParam_ = nullptr;
    uint32_t                       *hintSlot_ = nullptr, *hintShellWork_ = nullptr, *hintMovingPart_ = nullptr;
    uint32_t                       *hintShellRow_ = nullptr;
    //! As hintListWork_ for the virtual sites and their blocks, see constructVsites and spreadVsiteForces
    uint32_t                       *hintVsiteWork_ = nullptr, *hintVsiteBlockWork_ = nullptr;
    //! The shell-parent pairs
    uint32_t                       *resets_       = nullptr;
    //! The interactions with shells of each particle, as atomStart_ and atomEntries_
    uint64_t                       *shellStart_   = nullptr;
    uint64_t                       *shellEntries_ = nullptr;
    uint64_t                        nslotAll_ = 0, nshellRowWork_ = 0, nshellWork_ = 0;
    /*! \brief The work items that a shell row of the forces on the shells is padded to, see warpWidth
     * The work items that execute together then have the same shell and the
     * same interactions. Padded to a wavefront, a row with fewer slots than
     * a warp would be two warps on an NVIDIA GPU, of which the second only
     * holds padding and still takes the place of a warp that computes.
     */
    uint32_t                        shellGroup_ = wavefrontSize;
    //! The blocks whose forces on the shells are computed side by side, and the blocks of each
    DeviceShellGroup               *shellGroups_  = nullptr;
    uint32_t                       *shellMembers_ = nullptr;
    uint32_t                        nshellGroup_  = 0;
    /*! \brief The groups of blocks with blocks in use, and the blocks of each in use, see relaxBlocks
     * The work items of a shell row are then the slots of the blocks in use
     * only, padded once for those, such that the replicas not in use leave
     * no lanes without work. In the same places as shellMembers_ the blocks
     * in use, and the number of those of each group. Without them, for
     * developers, with ACT_NO_GPU_SHELL_PACK.
     */
    uint32_t                       *shellPackMembers_ = nullptr, *shellPackUsed_ = nullptr;
    uint32_t                       *shellPackN_ = nullptr, *shellPackCount_ = nullptr, *shellPackHint_ = nullptr;
    uint64_t                       *shellPackStart_ = nullptr;
    uint64_t                        nforcePart_ = 0, nmovingPart_ = 0, nresetWork_ = 0;
    /*! \brief Whether all interactions of the particles of the shell rows are in lists with shells
     * Then shellEntries_ give the whole force on them and their forces
     * without shells are zero, see relaxBlocks and RelaxSettings::shellStart.
     */
    bool                            shellRowsComplete_ = true;
    //! For each slot whether its relaxation waits for the forces on its atoms, see relaxBlocks
    char                           *wantAtomForces_ = nullptr;
    //! The coordinates of the moving shells of each slot at the start of relaxBlocks, see RelaxSettings::shellStart
    int64_t                        *startShells_ = nullptr;
    HostArray<char>                 wantHost_;
    //! The slots for which the forces on the atoms were computed in relaxBlocks, see relaxAtomForceSlots, and all of them
    uint64_t                        relaxAtomForceSlots_ = 0, relaxAtomForceSlotsAll_ = 0;
    //! The times that these were computed, the relaxations that started from the forces on the shells, and all
    uint64_t                        relaxAtomForceRounds_ = 0, relaxShellStarts_ = 0, relaxations_ = 0;
    //! The times that these took a pass over all slots, see relaxAtomForcePasses, and all of them
    uint64_t                        relaxAtomForcePasses_ = 0, relaxAtomForcePassesAll_ = 0;
    //! The state of the relaxation of each fragment in each slot, two per slot
    void                           *state_ = nullptr;
    char                           *done_  = nullptr;
    char                           *doneHistory_ = nullptr;
    HostArray<char>                 doneHost_;
    float                          *dx_    = nullptr;
    double                         *partF2_ = nullptr, *partAfter_ = nullptr, *partDxF_ = nullptr;
    int                            *valid_ = nullptr;
    //! The number of slots whose shells did not converge, see relaxBlocks
    uint64_t                       *nfailed_ = nullptr;
    //! The statistics of the relaxations without polling, see relaxStatistics: computed, failed, not finite
    uint64_t                       *relaxStats_ = nullptr;
    //! Whether each particle of all blocks is a shell
    char                           *isShell_ = nullptr;
    //! The kept coordinates of each block, see saveCoordinates
    std::vector<int64_t *>          saved_;
    //! The kept shell coordinates of all blocks, in the layout of x_, see keepShells
    int64_t                        *keptShells_ = nullptr;
    //! Whether the shells of each slot converged in the last relaxation, see keepShells
    char                           *converged_ = nullptr;
    //! The slots of each block whose shells did not converge since resetBlockShellFailures
    uint32_t                       *blockFailed_ = nullptr;
    //! The energies of all blocks after and before relaxing, at fixedStart_, see keepEnergies
    double                         *energiesAfter_  = nullptr;
    double                         *energiesBefore_ = nullptr;
    uint64_t                       *fixedStart_     = nullptr;
    //! The deviations, see createDeviations
    DeviationSystem                 dev_;
    DeviationType                  *devTypes_          = nullptr;
    uint32_t                       *devBlockFirstType_ = nullptr;
    uint32_t                       *devSlotOfConf_     = nullptr;
    uint64_t                       *devBlockFirstConf_ = nullptr;
    DeviationDimer                 *devDimers_         = nullptr;
    int32_t                        *devMatches_        = nullptr;
    int32_t                        *devTargets_        = nullptr;
    double                         *devWeights_        = nullptr;
    double                         *devEqm_            = nullptr;
    char                           *devHave_           = nullptr;
    DeviationMonomer               *devMonomers_       = nullptr;
    double                         *devEpotWeights_    = nullptr;
    double                         *devEpotEqm_        = nullptr;
    char                           *devEpotHave_       = nullptr;
    //! The weight and loss of each target of each conformation of the dimers, and of the topologies
    double                         *devTerms_          = nullptr;
    double                         *devEpotTerms_      = nullptr;
    uint64_t                        devNDimerConf_     = 0, devNMonoConf_ = 0;
    //! Each conformation of the dimers, and the topology and the molecule with forces of each of theirs
    DeviationConf                  *devConfs_          = nullptr;
    uint32_t                       *devMonoOfConf_     = nullptr;
    uint32_t                       *devForceOfConf_    = nullptr;
    //! The molecules with reference forces and their data, see DeviationSystem
    DeviationForce                 *devForces_         = nullptr;
    float                          *devForceReference_ = nullptr;
    char                           *devForceHave_      = nullptr;
    uint32_t                       *devForceAtoms_     = nullptr;
    //! The number of force components and their loss of each conformation, and their sums of each molecule
    double                         *devForceTerms_     = nullptr;
    double                         *devForceSums_      = nullptr;
    uint64_t                        devNForceConf_     = 0;
    //! The sums of each dimer, and the results of computeDeviations
    double                         *devDimerSums_      = nullptr;
    /*! \brief Whether a work-group sums the conformations of each target of each dimer, see computeDeviations
     * The pairs of weight and loss are then loaded into local memory by all
     * work items of the group, and added in order by the first. For
     * developers, ACT_NO_GPU_DIMER_LOCAL sums them with a work item each,
     * see createDeviations.
     */
    bool                            dimerLocal_        = true;
    HostArray<double>               devSumsHost_;
    int                             maxIterAllocated_ = 0;
    //! The Monte Carlo chain, see createChain
    ChainMolecule                  *chainMols_      = nullptr;
    size_t                          nchainMol_      = 0;
    uint32_t                       *chainDeps_      = nullptr;
    ChainBound                     *chainBounds_    = nullptr;
    uint64_t                       *chainExtras_    = nullptr;
    ChainTerm                      *chainTerms_     = nullptr;
    uint32_t                        nchainTerm_     = 0;
    int                             chainLoss_      = 0;
    //! See ChainSystem::shellFailurePenalty
    double                          chainShellPenalty_ = 0;
    //! The first value of the first set kept of each molecule, and the size of a set
    uint64_t                       *chainEntry_     = nullptr;
    std::vector<uint64_t>           chainEntryHost_;
    /*! \brief Each value of the sets kept of each molecule, for chainStepAfter
     * A work item for each value instead of one for each molecule, which
     * goes over its values one after the other. For developers,
     * ACT_NO_GPU_KEEP_SPLIT keeps one for each molecule, see createChain.
     */
    ChainKeepItem                  *chainKeepItems_  = nullptr;
    uint64_t                        nchainKeepItem_  = 0;
    /*! \brief Each parameter that each molecule depends on, for chainSkip
     * A work item for each compares it with both sets kept and marks those
     * it differs from in chainDiffer_, two for each molecule.
     */
    ChainKeepItem                  *chainDepItems_   = nullptr;
    uint64_t                        nchainDepItem_   = 0;
    char                           *chainDiffer_     = nullptr;
    /*! \brief Each pair of weight and loss of chainGather_, for chainSums
     * A work item for each pair gathers it, after a work item for each
     * bound of the charges (chainBoundLoss_, of the molecule chainBoundMol_)
     * and one for each molecule that adds those. For developers,
     * ACT_NO_GPU_GATHER_SPLIT gathers with one work item for each molecule.
     */
    ChainGatherItem                *chainGatherItems_ = nullptr;
    /*! \brief Whether a work-group sums each term of the chain, see ChainView::termSumLocal
     * The pairs are then loaded by all work items of the group instead of
     * by the one that adds them. For developers, ACT_NO_GPU_TERM_LOCAL sums
     * each term with a single work item, see ChainView::termSum.
     */
    bool                            termLocal_        = true;
    uint64_t                        nchainGatherItem_ = 0;
    uint32_t                       *chainBoundMol_    = nullptr;
    double                         *chainBoundLoss_   = nullptr;
    uint64_t                        nchainBound_      = 0;
    std::vector<uint64_t>           chainSizeHost_;
    uint64_t                        chainCacheSize_ = 0;
    double                         *chainCache_     = nullptr;
    char                           *chainValid_     = nullptr;
    double                         *chainParams_    = nullptr;
    size_t                          nchainParam_    = 0;
    int32_t                        *chainHit_       = nullptr;
    char                           *chainActive_    = nullptr;
    double                         *chainBoundNow_  = nullptr;
    //! The masks of the blocks, for all, the monomers and the dimers, see chainMask
    char                           *chainMasks_     = nullptr;
    //! How often each block was computed in the chain, for each kind of chainCountBlocks
    uint64_t                       *chainBlockCount_ = nullptr;
    int32_t                        *chainBlockMol_  = nullptr;
    int32_t                        *chainBlockWhat_ = nullptr;
    double                         *chainChi2_      = nullptr;
    //! The replicas of the chain and the values of the recipes and the charge generation of each, see ChainSystem
    size_t                          nchainReplica_      = 1;
    size_t                          nchainRecipeValue_  = 0;
    size_t                          nchainAcmValue_     = 0;
    //! For each term and molecule where its pairs of weight and loss go in chainGather_, see chainSums
    uint64_t                       *chainPos_       = nullptr;
    //! The first pair of each term in chainGather_, and the number of pairs at the end
    uint64_t                       *chainTermStart_ = nullptr;
    double                         *chainGather_    = nullptr;
    //! The weighted chi squared of each term
    double                         *chainTermChi2_  = nullptr;
    //! The structures of the multipoles, see createMultipoles
    MultipoleStructure             *mpStructures_   = nullptr;
    size_t                          nmpStructure_   = 0;
    int32_t                        *mpAtomNumbers_  = nullptr;
    double                         *mpReferences_   = nullptr;
    //! For each molecule, the number and the loss of the dipoles and the quadrupoles
    double                         *mpSums_         = nullptr;
    size_t                          nmpMol_         = 0;
    int                             mpLoss_         = 0;
    //! For each parameter its value of the recipes and of the charge generation, see ChainSystem
    int32_t                        *chainRecipeSlot_ = nullptr;
    int32_t                        *chainAcmIndex_   = nullptr;
    //! The steps of the chain, see chainSetSteps
    ChainStep                      *chainSteps_      = nullptr;
    size_t                          nchainStep_      = 0;
    double                         *chainStepSize_   = nullptr, *chainLower_ = nullptr, *chainUpper_ = nullptr;
    double                         *chainTemp_       = nullptr;
    char                           *chainBounded_    = nullptr;
    //! The chi squared now, the lowest, whether there is one, the value before the change
    double                         *chainState_      = nullptr;
    char                           *chainAccepted_   = nullptr, *chainNewBest_ = nullptr;
    double                         *chainStepChi2_   = nullptr, *chainTrial_ = nullptr;
    double                         *chainBest_       = nullptr;
    /*! \brief The candidates of the steps of a chain: the molecules that depend on each parameter
     * A step changes one parameter of each replica, and the molecules that
     * do not depend on it keep their deviations. With these lists the
     * kernels of a step run over the work of the candidates of the step
     * only, instead of over that of all molecules of all replicas, most of
     * which would stop at once: the time of a step then follows the
     * molecules that a parameter changes instead of the size of the system.
     * The lists are those of replica 0, the molecules of the other
     * replicas follow from them. For each parameter chainCandRow_ has
     * where its molecules start in chainCandMol_, with one more entry after
     * the last molecule of each row for the totals. chainCandCum_ has, for
     * each kind of work (see CandidateKind) one after the other, the work
     * of the molecules of the row before each entry, such that a work item
     * finds its molecule by bisection, see CandidateView::find. Of each
     * step chainCandStart_ has where the work of each replica starts, for
     * each kind, made on the GPU by chainNarrowBefore; those of the even
     * and the odd steps apart, such that a step can go over the
     * candidates of the step before it too. Used if chainNarrow_, for
     * systems without moving shells and without dimers, see createChain;
     * for developers, ACT_NO_GPU_CHAIN_NARROW runs the kernels over all
     * molecules as before.
     */
    bool                            chainNarrow_      = false;
    //! Whether the sets kept were made those of the parameters at the start of the chain, see chainPrime
    bool                            chainPrimed_      = false;
    uint32_t                       *chainCandRow_     = nullptr;
    uint32_t                       *chainCandMol_     = nullptr;
    uint32_t                       *chainCandCum_     = nullptr;
    uint64_t                       *chainCandStart_   = nullptr;
    size_t                          nchainCandEntry_  = 0;
    //! The molecules of a replica of the chain
    size_t                          nchainMolReplica_ = 0;
    //! The work of each kind of the candidates of each parameter, on the host, for the number of work items of the kernels
    std::vector<uint64_t>           chainCandTotalHost_;
    //! The parameter of each step of each replica, on the host, see chainSetSteps
    std::vector<uint32_t>           chainStepParamHost_;
    //! The parameters of the replicas at the start of the chain, on the host, see chainResults
    std::vector<double>             chainStartHost_;
    //! The work items of each kind of the step last made by chainNarrowBefore, and those of the molecules of the step before it
    std::vector<uint64_t>           chainCandWork_;
    uint64_t                        chainCandMolBefore_ = 0;
    //! The blocks of each molecule of the chain, four each: the monomers, the dimer and the structures of the multipoles, -1 if none
    int32_t                        *chainMolBlocks_   = nullptr;
    //! Where the chunks of the lists of each block start among those of all, and after the last those of all, see DeviceList::workOffset
    uint64_t                       *chainBlockWork_   = nullptr;
    //! The conformations of each molecule with reference forces, on the host, see createDeviations
    std::vector<uint32_t>           devForceConfHost_;
    /*! \brief The lists and the blocks in use, one after the other, see compactRanges
     * The energy kernel and the force kernel of computeBlocksLow run over
     * the work items of these only, instead of over those of all lists or
     * blocks, of which in the chain most are often not computed. For
     * developers, ACT_NO_GPU_COMPACT runs them over all, see createSystem.
     */
    bool                            compact_          = true;
    uint32_t                       *activeList_       = nullptr, *activeListHint_ = nullptr;
    uint32_t                       *activeListCount_  = nullptr, *activeBlockCount_ = nullptr;
    //! As activeList_, the lists of Coulomb whose parameters updateParameters makes
    uint32_t                       *paramList_        = nullptr, *paramListHint_ = nullptr, *paramListCount_ = nullptr;
    uint64_t                       *paramListStart_   = nullptr;
    /*! \brief The number of work items of the parameter kernel of updateParameters over paramList_
     * The lists whose parameters it makes are known on the GPU only, so
     * that otherwise it would start a work item for each parameter of all
     * lists, of which most would stop at once. Instead this many work
     * items, as many as the GPU holds at a time, each go over the
     * parameters this many apart. For developers, ACT_NO_GPU_PARAM_STRIDE
     * starts one for each parameter, and ACT_GPU_PARAM_ITEMS sets their
     * number, see createSystem.
     */
    uint64_t                        paramItems_       = std::numeric_limits<uint64_t>::max();
    uint64_t                       *activeListStart_  = nullptr;
    uint32_t                       *activeBlock_      = nullptr, *activeBlockHint_ = nullptr;
    uint64_t                       *activeBlockStart_ = nullptr;
    /*! \brief As activeBlock_, the slots whose relaxation stalled, see relaxBlocks
     * The force kernel then runs over the particles of these slots only,
     * not over all slots of the blocks in use. For developers,
     * ACT_NO_GPU_STALLED runs it over the blocks in use, see createSystem.
     */
    bool                            stalledSlots_     = true;
    uint32_t                       *stalledSlot_      = nullptr, *stalledSlotHint_ = nullptr;
    uint32_t                       *stalledSlotCount_ = nullptr;
    uint64_t                       *stalledSlotStart_ = nullptr;
    /*! \brief The interactions of the particles of the slots left in a relaxation, see SplitUnit
     * For developers, ACT_NO_GPU_SPLIT computes them one after the other
     * for each particle, see createSystem. Host copies of shellRows_,
     * shellStart_ and atomStart_ list the units.
     */
    bool                            split_           = true;
    /*! \brief Whether a relaxation asks the GPU whether all slots are done before the shells move
     * Then the moves and forces of that iteration are those of the slots left
     * only, see makeSplitUnits, and none if none are. For developers,
     * ACT_NO_GPU_EARLY_POLL asks after the forces, see relaxBlocks.
     */
    bool                            earlyPoll_       = true;
    /*! \brief The slots left at the last poll of a relaxation, see ActiveSlot
     * For developers, ACT_NO_GPU_RELAX_ACTIVE runs the kernels of each
     * iteration over all slots, see relaxBlocks.
     */
    bool                            relaxActive_     = true;
    ActiveSlot                     *activeSlots_     = nullptr;
    HostArray<ActiveSlot>           activeSlotsHost_;
    /*! \brief Whether the GPU counts and lists the slots left at a poll of a relaxation, see PollSum
     * For developers, ACT_NO_GPU_POLL_LISTS copies what each slot is doing
     * to the host, which counts and lists them, see relaxBlocks.
     */
    bool                            pollLists_       = true;
    /*! \brief Whether a relaxation that starts from the forces on the shells computes those on the atoms once
     * When slots wait for the forces on their atoms at a poll, these are
     * computed for all slots that are not done, such that none waits
     * later, see relaxBlocks. For developers, ACT_NO_GPU_FORCES_ONCE
     * computes them for the slots that wait only, at each poll with any.
     */
    bool                            atomForcesOnce_  = true;
    //! The parts of pollPartSlots slots
    uint32_t                        npollPart_       = 0;
    //! The sums of each part, and where the slots of each part start in the lists
    uint64_t                       *pollSums_        = nullptr, *pollStarts_ = nullptr;
    HostArray<uint64_t>             pollSumsHost_;
    //! Of a slot of each block the interactions of its shell rows and those of all its particles, see SplitUnit
    uint64_t                       *splitSlotWork_   = nullptr;
    //! Of a relaxation with polls: the slots computed, those that failed and whether a move was not finite
    uint64_t                       *relaxCounts_     = nullptr;
    std::vector<uint32_t>           shellRowsHost_;
    std::vector<uint64_t>           shellStartHost_, atomStartHost_;
    //! The units of the shells and of the atoms, see makeSplitUnits
    SplitUnit                      *splitUnits_[2]   = { nullptr, nullptr };
    float                          *splitForce_      = nullptr;
    char                           *splitShells_     = nullptr;
    HostArray<SplitUnit>            splitUnitsHost_[2];
    //! For developers: the calls and the work items in use of the energy, force, row and Coulomb parameter kernels, see destroySystem
    uint64_t                       *compactStats_     = nullptr;
    /*! \brief Whether the energy sums of each list must be made again, see computeBlocksLow
     * A list whose parameters, charges and coordinates did not change since
     * its sums were made keeps those. A table row that computeRecipeRows
     * changes, a change of the charges of a list with its own parameters and
     * a change of a virtual site of its block set it, as does anything the
     * host uploads; the sums of the list clear it. Lists without shells that
     * did not change are then not computed before the relaxation in the
     * chain, see computeBlocksKeep. For developers, ACT_NO_GPU_LIST_REUSE
     * computes them all, see createSystem.
     */
    char                           *listDirty_        = nullptr;
    /*! \brief Whether the virtual sites of each block are to be constructed again, see constructVsites
     * Set when their parameters change, see computeRecipeRows and
     * updateVsites, and when the coordinates of the block are copied or
     * restored, and cleared by constructVsites, which skips the blocks of
     * which they are not set: their sites are where it put them, since
     * their parents are atoms, which do not move. Not used if a site has a
     * shell as parent, and for developers ACT_NO_GPU_VSITE_SKIP constructs
     * them all each time, see createSystem.
     */
    char                           *vsiteDirty_       = nullptr;
    /*! \brief Whether the deviations use the energies of each list before the relaxation, see createDeviations
     * Only those of the electrostatic types are, see computeDeviations, so the
     * other lists with shells are not computed before the relaxation in the
     * chain. For developers, ACT_NO_GPU_ELEC_BEFORE computes them all.
     */
    char                           *listBefore_       = nullptr;
};

//! The most interactions and particles of the slots left in a relaxation computed side by side, see SplitUnit
constexpr uint64_t splitMaxWork  = 1 << 20;
constexpr uint64_t splitMaxUnits = 1 << 16;

//! The work items of the one work-group of compactRanges
constexpr uint32_t compactGroupSize = 1024;

//! The ranges that one work item of compactRanges counts and lists
constexpr uint32_t compactChunk = 16;

/*! \brief The size of the work space of compactRanges for n ranges, in uint32_t
 * The count of each range, then the number of ranges in use of each chunk
 * of compactChunk ranges, then, at an even place such that they are
 * aligned, the work items of each chunk.
 */
static size_t compactSpaceSize(size_t n)
{
    size_t m = (n + compactChunk - 1)/compactChunk;
    return std::max<size_t>((n + m + 1)/2*2 + 2*m, 1);
}

/*! \brief List the ranges of work items in use, one after the other, on the device
 * Nothing goes to the host. Each work item of the first kernel counts the
 * work items of the compactChunk ranges of its chunk, one work-group
 * sums those of all chunks in local memory, and each work item of the
 * last kernel then lists the ranges in use of its chunk. Only the
 * work-group uses local memory, of which there is one. A kernel then finds
 * the range of its work item k with the hint of k/wavefrontSize and
 * start, and stops at once if k is not below start[n].
 * \tparam Count     Callable on the device: the work items of a range, 0 if it is not in use
 * \param[in]  queue The queue
 * \param[in]  n     The number of ranges
 * \param[in]  count The work items of each range, less than 2^32
 * \param[out] space Work space of compactSpaceSize(n)
 * \param[out] used  The ranges in use, in order
 * \param[out] start Where the work items of each range in used start, and
 *                   after the last as well as in start[n] the number of all
 * \param[out] hint  For each wavefrontSize work items the range in used of the first
 * \param[in,out] stats If not nullptr, one more call and the work items in use are added
 */
template <typename Count>
static void compactRanges(sycl::queue *queue, uint32_t n, Count count, uint32_t *space, uint32_t *used,
                          uint64_t *start, uint32_t *hint, uint64_t *stats)
{
    if (n == 0)
    {
        return;
    }
    const uint32_t S           = compactChunk;
    const uint32_t m           = (n + S - 1)/S;
    uint32_t      *counts      = space;
    uint32_t      *chunkRanges = space + n;
    auto          *chunkWork   = reinterpret_cast<uint64_t *>(space + (n + m + 1)/2*2);
    // The counts of the ranges and the sums of each chunk
    queue->parallel_for(sycl::range<1>(m), [=](sycl::id<1> id)
    {
        uint32_t t  = id[0];
        uint32_t hi = sycl::min(t*S + S, n);
        uint64_t w  = 0;
        uint32_t r  = 0;
        for (uint32_t i = t*S; i < hi; i++)
        {
            uint64_t c = count(i);
            counts[i]  = static_cast<uint32_t>(c);
            w         += c;
            r         += c > 0 ? 1 : 0;
        }
        chunkWork[t]   = w;
        chunkRanges[t] = r;
    });
    // Where each chunk starts
    queue->submit([&](sycl::handler &h)
    {
        sycl::local_accessor<uint64_t, 1> work(sycl::range<1>(compactGroupSize), h);
        sycl::local_accessor<uint32_t, 1> ranges(sycl::range<1>(compactGroupSize), h);
        h.parallel_for(sycl::nd_range<1>(compactGroupSize, compactGroupSize), [=](sycl::nd_item<1> it)
        {
            const uint32_t G   = compactGroupSize;
            uint32_t       lid = it.get_local_id(0);
            uint32_t       per = (m + G - 1)/G;
            uint32_t       lo  = sycl::min(lid*per, m);
            uint32_t       hi  = sycl::min(lo + per, m);
            uint64_t       myWork   = 0;
            uint32_t       myRanges = 0;
            for (uint32_t t = lo; t < hi; t++)
            {
                myWork   += chunkWork[t];
                myRanges += chunkRanges[t];
            }
            work[lid]   = myWork;
            ranges[lid] = myRanges;
            sycl::group_barrier(it.get_group());
            // The sums up to and including each work item, in log2(G)
            // steps: integers, so the order of the additions does not matter
            for (uint32_t off = 1; off < G; off *= 2)
            {
                uint64_t aw = lid >= off ? work[lid - off] : 0;
                uint32_t ar = lid >= off ? ranges[lid - off] : 0;
                sycl::group_barrier(it.get_group());
                work[lid]   += aw;
                ranges[lid] += ar;
                sycl::group_barrier(it.get_group());
            }
            if (lid == G - 1)
            {
                uint64_t w = work[lid];
                start[ranges[lid]] = w;
                start[n]           = w;
                if (stats)
                {
                    stats[0] += 1;
                    stats[1] += w;
                }
            }
            uint64_t w = work[lid] - myWork;
            uint32_t k = ranges[lid] - myRanges;
            for (uint32_t t = lo; t < hi; t++)
            {
                uint64_t tw = chunkWork[t];
                uint32_t tr = chunkRanges[t];
                chunkWork[t]   = w;
                chunkRanges[t] = k;
                w += tw;
                k += tr;
            }
        });
    });
    // The ranges in use of each chunk
    queue->parallel_for(sycl::range<1>(m), [=](sycl::id<1> id)
    {
        uint32_t t  = id[0];
        uint32_t hi = sycl::min(t*S + S, n);
        uint64_t w  = chunkWork[t];
        uint32_t k  = chunkRanges[t];
        for (uint32_t i = t*S; i < hi; i++)
        {
            uint64_t c = counts[i];
            if (c == 0)
            {
                continue;
            }
            used[k]  = i;
            start[k] = w;
            // The wavefronts whose first work item is in this range
            for (uint64_t g = (w + wavefrontSize - 1)/wavefrontSize; g*wavefrontSize < w + c; g++)
            {
                hint[g] = k;
            }
            w += c;
            k++;
        }
    });
}

/*! \brief The range in use of a work item, see compactRanges
 * The work item is taken by value, and the caller subtracts start[k] for
 * its number within the range: with its address taken, the compiler kept
 * it in local memory, stored at the start of every work item.
 * \param[in] start As compactRanges made it
 * \param[in] hint  As compactRanges made it
 * \param[in] w     The work item
 * \return The index k of the range in used
 */
inline uint32_t compactRange(const uint64_t *start, const uint32_t *hint, uint64_t w)
{
    uint32_t k = hint[w/wavefrontSize];
    while (start[k + 1] <= w)
    {
        k++;
    }
    return k;
}

//! The kinds of work of the candidates of a step of the chain, see System::chainCandRow_
enum CandidateKind : int
{
    //! The molecules
    candMol = 0,
    //! The chunks of interactions times slots of the lists of their blocks, see DeviceList::workOffset
    candChunk,
    //! The slots of their blocks
    candSlot,
    //! The particles times slots of their blocks
    candAtom,
    //! The conformations of their potential energy
    candEpot,
    //! The conformations of their reference forces
    candForce,
    //! The values of a set kept
    candKeep,
    //! The number of kinds
    candKinds
};

//! A work item of a candidate of a step of the chain, see CandidateView::find
struct CandidateItem
{
    //! The molecule, of all replicas, or the block
    uint64_t index;
    //! The work item among those of the molecule or the block
    uint32_t local;
};

//! The candidates of a step of the chain on the device, for its kernels, see System::chainCandRow_
struct CandidateView
{
    const ChainStep         *steps;
    const uint32_t          *row;
    const uint32_t          *mol;
    const uint32_t          *cum;
    //! Where the work of each replica starts in this step, for each kind
    const uint64_t          *start;
    const int32_t           *molBlocks;
    const uint64_t          *blockWork;
    const DeviceSystemBlock *blocks;
    size_t                   nstep;
    size_t                   nentry;
    size_t                   nrep;
    //! The molecules of a replica
    size_t                   nmol0;
    //! The step
    size_t                   step;

    //! The parameter that the step changes of a replica
    uint32_t parameter(size_t r) const
    {
        return steps[r*nstep + step].param;
    }

    /*! \brief The molecule of a work item of the step
     * The result is returned by value: with the address of a variable of
     * the kernel taken, the compiler may keep it in local memory.
     * \param[in]  kind  The kind of work
     * \param[in]  w     The work item, below the number of work items of the kind of the step
     * \return The molecule, of all replicas, and the work item among those of the molecule
     */
    CandidateItem find(int kind, uint64_t w) const
    {
        // The last replica that starts at or before the work item: one
        // without work starts where the next one does
        const uint64_t *p  = start + kind*(nrep + 1);
        uint32_t        lo = 0, hi = static_cast<uint32_t>(nrep);
        while (hi - lo > 1)
        {
            uint32_t mid = (lo + hi)/2;
            if (p[mid] <= w)
            {
                lo = mid;
            }
            else
            {
                hi = mid;
            }
        }
        const size_t    r = lo;
        const uint32_t  j = parameter(r);
        const uint32_t  t = static_cast<uint32_t>(w - p[r]);
        const uint32_t *c = cum + kind*nentry;
        // The last molecule of the row that starts at or before it, the
        // entry after the last molecule has the total
        lo = row[j];
        hi = row[j + 1] - 1;
        while (hi - lo > 1)
        {
            uint32_t mid = (lo + hi)/2;
            if (c[mid] <= t)
            {
                lo = mid;
            }
            else
            {
                hi = mid;
            }
        }
        return { r*nmol0 + mol[lo], t - c[lo] };
    }

    //! Whether a molecule is a candidate of the step
    bool has(size_t m) const
    {
        const uint32_t j  = parameter(m/nmol0);
        const uint32_t m0 = static_cast<uint32_t>(m % nmol0);
        uint32_t       lo = row[j], hi = row[j + 1] - 1;
        if (hi == lo)
        {
            return false;
        }
        while (hi - lo > 1)
        {
            uint32_t mid = (lo + hi)/2;
            if (mol[mid] <= m0)
            {
                lo = mid;
            }
            else
            {
                hi = mid;
            }
        }
        return mol[lo] == m0;
    }

    /*! \brief The block of a work item of the chunks, the slots or the particles of the step
     * \param[in] kind candChunk, candSlot or candAtom
     * \param[in] w    The work item, below the number of work items of the kind of the step
     * \return The block and the work item among those of the block
     */
    CandidateItem block(int kind, uint64_t w) const
    {
        const CandidateItem it    = find(kind, w);
        uint32_t            found = 0;
        uint32_t            l     = it.local;
        bool                done  = false;
        for (int what = 0; what < 4; what++)
        {
            int32_t b = molBlocks[4*it.index + what];
            if (b < 0 || done)
            {
                continue;
            }
            uint32_t n = 0;
            if (kind == candChunk)
            {
                n = static_cast<uint32_t>(blockWork[b + 1] - blockWork[b]);
            }
            else if (kind == candSlot)
            {
                n = blocks[b].nslot;
            }
            else
            {
                n = blocks[b].natom*blocks[b].nslot;
            }
            if (l < n)
            {
                found = static_cast<uint32_t>(b);
                done  = true;
            }
            else
            {
                l -= n;
            }
        }
        return { found, l };
    }
};

/*! \brief The range of the first of each wavefrontSize work items, for findRangeFrom
 * \param[in] sys   The system, which owns the device memory
 * \param[in] a     The ranges on the host
 * \param[in] total The number of work items
 * \param[in] start The start of each range
 * \return The device array
 */
template <typename T>
static uint32_t *makeRangeHints(System *sys, const std::vector<T> &a, uint64_t total, uint64_t T::*start)
{
    // One more than the groups, as findRangeBetween reads that of the next group
    std::vector<uint32_t> hint(total/wavefrontSize + 2, 0);
    for (size_t g = 0; g < hint.size() && !a.empty(); g++)
    {
        hint[g] = findRange(a.data(), a.size(), g*wavefrontSize, start);
    }
    auto *d = sys->allocate<uint32_t>(hint.size());
    sys->upload(d, hint.data(), hint.size());
    sys->queue_->wait_and_throw();
    return d;
}

System *createSystem(const SystemBlock *blocks, size_t nblock)
{
    sycl::queue *queue = gpuQueue();
    if (!queue)
    {
        return nullptr;
    }
    // The system is freed if the GPU has no memory left for it
    std::unique_ptr<System> holder(new System(queue));
    auto *sys = holder.get();
    {
        auto device      = queue->get_device();
        sys->shellGroup_ = warpWidth(device.get_info<sycl::info::device::vendor>(),
                                     device.get_info<sycl::info::device::name>());
    }
    std::vector<int64_t>     x;
    std::vector<DevicePair>  pairs;
    std::vector<DeviceBond>  bonds;
    // The parameter tables and the parameters of lists without table, from
    // the interactions, which updateParameters changes
    std::vector<float>       tables, params;
    uint64_t                 natomAll = 0;
    std::vector<uint32_t>    pairList, bondList, firstList;
    std::vector<uint32_t>    pairIndex, bondIndex;
    std::vector<uint64_t>    energyWork;
    std::vector<uint64_t>    atomStart(1, 0);
    std::vector<uint64_t>    atomEntries;
    std::vector<DeviceVsite> vsites;
    std::vector<DeviceVsiteBlock> vsiteBlocks;
    std::vector<ForceShell>    forceShells;
    std::vector<MovingShell>   movingShells;
    std::vector<ShellFragment> fragments;
    std::vector<uint32_t>      movingFrag, shellRows, resets;
    std::vector<uint64_t>      shellStart(1, 0), shellEntries;
    std::vector<char>          isShell;
    // Whether a virtual site has a shell as parent, see System::vsiteDirty_
    bool                       vsiteFromShell = false;
    // The blocks whose forces on the shells are computed side by side, see
    // DeviceShellGroup: those with the same interactions, slots and shell
    // rows. For developers, ACT_NO_GPU_PACK leaves every block by itself.
    const bool                 noPack = std::getenv("ACT_NO_GPU_PACK") != nullptr;
    // For developers and tests: everything is made again in each update,
    // see System::chargesChanged_ and System::acmKeys_
    sys->updateAll_ = std::getenv("ACT_NO_GPU_UPDATE_SKIP") != nullptr;
    std::map<std::tuple<size_t, size_t, std::vector<uint32_t>>, size_t> shellGroupOf;
    std::vector<std::vector<uint32_t>> shellGroupBlocks;
    for (size_t b = 0; b < nblock; b++)
    {
        const auto        &sb   = blocks[b];
        // The block whose interactions this one shares, itself if none
        size_t             base = sb.topologyOf >= 0 ? static_cast<size_t>(sb.topologyOf) : b;
        if (base != b)
        {
            const auto &bb = blocks[base];
            bool same = base < b && bb.topologyOf < 0 && bb.natom == sb.natom && bb.nlist == sb.nlist;
            for (size_t l = 0; same && l < sb.nlist; l++)
            {
                same = (bb.lists[l].n == sb.lists[l].n && bb.lists[l].bonded == sb.lists[l].bonded &&
                        bb.lists[l].kernel == sb.lists[l].kernel && bb.lists[l].shells == sb.lists[l].shells &&
                        bb.lists[l].ntable == sb.lists[l].ntable &&
                        (bb.lists[l].index == nullptr) == (sb.lists[l].index == nullptr));
            }
            if (!same)
            {
                throw std::runtime_error("createSystem: a block does not have the interactions of the block it shares them with");
            }
        }
        DeviceSystemBlock  db;
        db.xOffset         = sys->nx_;
        db.atomOffset      = natomAll;
        db.entryAtomOffset = base == b ? atomStart.size() - 1 : sys->blocksHost_[base].entryAtomOffset;
        db.listShift       = base == b ? 0 : sys->listsHost_.size() - sys->firstList_[base];
        natomAll          += sb.natom;
        db.atomWorkOffset = sys->natomWork_;
        db.natom          = sb.natom;
        db.stride         = sb.stride;
        db.nslot          = sb.nslot;
        db.nenergy        = sb.nenergy;
        sys->blocksHost_.push_back(db);
        sys->firstList_.push_back(sys->listsHost_.size());
        firstList.push_back(sys->listsHost_.size());
        energyWork.push_back(sys->nenergyWork_);
        sys->nenergyWork_ += sb.nenergy*pairEnergyTerms*sb.nslot;
        x.insert(x.end(), sb.x, sb.x + 3*sb.natom*sb.stride);
        // The shells and fragments, with their indices in the arrays of all blocks
        auto &dbr = sys->blocksHost_.back();
        dbr.slotOffset            = sys->nslotAll_;
        dbr.firstForceShell       = forceShells.size();
        dbr.firstMovingShell      = movingShells.size();
        dbr.firstFragment         = fragments.size();
        dbr.nfragment             = sb.nfragment;
        dbr.firstReset            = resets.size()/2;
        dbr.nreset                = sb.nshellParent;
        dbr.resetWorkOffset       = sys->nresetWork_;
        std::vector<uint32_t> rows;
        for (size_t fi = 0; fi < sb.nfragment; fi++)
        {
            auto fr = sb.fragments[fi];
            for (uint32_t k = 0; k < fr.nforceShell; k++)
            {
                forceShells.push_back(sb.forceShells[fr.firstForceShell + k]);
                rows.push_back(sb.forceShells[fr.firstForceShell + k].shell);
            }
            for (uint32_t k = 0; k < fr.nmovingShell; k++)
            {
                movingShells.push_back(sb.movingShells[fr.firstMovingShell + k]);
                movingFrag.push_back(fi);
                rows.push_back(sb.movingShells[fr.firstMovingShell + k].shell);
            }
            fr.firstForceShell  = forceShells.size() - fr.nforceShell;
            fr.firstMovingShell = movingShells.size() - fr.nmovingShell;
            fragments.push_back(fr);
        }
        dbr.nforceShell  = forceShells.size() - dbr.firstForceShell;
        dbr.nmovingShell = movingShells.size() - dbr.firstMovingShell;
        std::sort(rows.begin(), rows.end());
        rows.erase(std::unique(rows.begin(), rows.end()), rows.end());
        dbr.firstShellRow         = shellRows.size();
        dbr.nshellRow             = rows.size();
        shellRows.insert(shellRows.end(), rows.begin(), rows.end());
        if (!rows.empty())
        {
            const auto key = std::make_tuple(noPack ? b : base, static_cast<size_t>(sb.nslot), rows);
            auto       it  = shellGroupOf.find(key);
            if (it == shellGroupOf.end())
            {
                it = shellGroupOf.emplace(key, shellGroupBlocks.size()).first;
                shellGroupBlocks.emplace_back();
            }
            shellGroupBlocks[it->second].push_back(b);
        }
        dbr.shellWorkOffset       = sys->nshellWork_;
        dbr.forceShellPartOffset  = sys->nforcePart_;
        dbr.movingShellPartOffset = sys->nmovingPart_;
        resets.insert(resets.end(), sb.shellParents, sb.shellParents + 2*sb.nshellParent);
        {
            std::vector<char> shellFlag(sb.natom, 0);
            for (auto r : rows)
            {
                shellFlag[r] = 1;
            }
            isShell.insert(isShell.end(), shellFlag.begin(), shellFlag.end());
        }
        sys->nslotAll_      += sb.nslot;
        sys->nshellWork_    += (dbr.nforceShell + dbr.nmovingShell)*sb.nslot;
        sys->nforcePart_    += dbr.nforceShell*sb.nslot;
        sys->nmovingPart_   += dbr.nmovingShell*sb.nslot;
        sys->nresetWork_    += sb.nshellParent*sb.nslot;
        sys->nx_        += 3*sb.natom*sb.stride;
        sys->natomWork_ += sb.natom*sb.nslot;
        sys->nenergyAll_ += sb.nenergy*pairEnergyTerms*sb.stride;
        // The interactions of each particle, of all lists in their order,
        // and those of the lists with shells only
        std::vector<std::vector<uint64_t>> perAtom(base == b ? sb.natom : 0), perAtomShells(base == b ? sb.natom : 0);
        for (size_t l = 0; l < sb.nlist; l++)
        {
            const auto &il = sb.lists[l];
            DeviceList  dl;
            dl.workOffset     = sys->nwork_;
            dl.listSlotOffset = sys->nlistSlot_;
            dl.entryOffset    = base == b ? (il.bonded ? bonds.size() : pairs.size())
                                          : sys->listsHost_[sys->firstList_[base] + l].entryOffset;
            dl.tableOffset    = sys->ntable_;
            sys->ntable_     += il.ntable;
            dl.paramOffset    = sys->nparam_;
            dl.ownParams      = il.index ? 0 : 1;
            if (!il.index)
            {
                sys->nparam_ += il.n;
            }
            dl.n              = il.n;
            dl.block          = b;
            dl.kernel         = il.kernel;
            dl.bonded         = il.bonded ? 1 : 0;
            dl.shells         = il.shells ? 1 : 0;
            dl.energyIndex    = il.energyIndex;
            dl.nterm          = il.nterm;
            uint32_t listIndex = sys->listsHost_.size();
            sys->listsHost_.push_back(dl);
            sys->nwork_     += (il.n + energyChunk - 1)/energyChunk*sb.nslot;
            sys->nlistSlot_ += sb.nslot;
            tables.resize(8*sys->ntable_, 0.0f);
            for (size_t e = 0; e < il.n; e++)
            {
                const float *p = il.bonded ? il.bonds[e].p : il.pairs[e].p;
                if (il.index)
                {
                    std::copy(p, p + 8, tables.begin() + 8*(dl.tableOffset + il.index[e]));
                }
                else
                {
                    params.insert(params.end(), p, p + 8);
                }
                if (base != b)
                {
                    continue;
                }
                if (il.bonded)
                {
                    const auto &be  = il.bonds[e];
                    uint64_t    idx = bonds.size();
                    int         na  = (il.kernel == static_cast<uint32_t>(BondedKernel::FourierDihedral) ||
                                       il.kernel == static_cast<uint32_t>(BondedKernel::HarmonicDihedral) ||
                                       il.kernel == static_cast<uint32_t>(BondedKernel::ProperDihedral)) ? 4 : 3;
                    for (int k = 0; k < na; k++)
                    {
                        perAtom[be.a[k]].push_back((idx << indexShift) | bondedFlag | k);
                        if (il.shells)
                        {
                            perAtomShells[be.a[k]].push_back((idx << indexShift) | bondedFlag | k);
                        }
                    }
                    bonds.push_back({ { be.a[0], be.a[1], be.a[2], be.a[3] } });
                    bondList.push_back(listIndex);
                    bondIndex.push_back(il.index ? il.index[e] : 0);
                }
                else
                {
                    const auto &pe  = il.pairs[e];
                    uint64_t    idx = pairs.size();
                    perAtom[pe.i].push_back((idx << indexShift) | 0);
                    perAtom[pe.j].push_back((idx << indexShift) | 1);
                    if (il.shells)
                    {
                        perAtomShells[pe.i].push_back((idx << indexShift) | 0);
                        perAtomShells[pe.j].push_back((idx << indexShift) | 1);
                    }
                    pairs.push_back({ pe.i, pe.j });
                    pairList.push_back(listIndex);
                    pairIndex.push_back(il.index ? il.index[e] : 0);
                }
            }
        }
        for (size_t a = 0; a < perAtom.size(); a++)
        {
            atomEntries.insert(atomEntries.end(), perAtom[a].begin(), perAtom[a].end());
            atomStart.push_back(atomEntries.size());
            shellEntries.insert(shellEntries.end(), perAtomShells[a].begin(), perAtomShells[a].end());
            shellStart.push_back(shellEntries.size());
        }
        for (uint32_t a : rows)
        {
            // See System::shellRowsComplete_
            if (a < perAtom.size() && perAtom[a].size() != perAtomShells[a].size())
            {
                sys->shellRowsComplete_ = false;
            }
        }
        if (sb.nvsite > 0)
        {
            DeviceVsiteBlock vb;
            vb.workOffset = sys->nvsiteBlockWork_;
            vb.block      = b;
            vb.first      = vsites.size();
            vb.count      = sb.nvsite;
            vsiteBlocks.push_back(vb);
            sys->nvsiteBlockWork_ += sb.nslot;
        }
        for (size_t v = 0; v < sb.nvsite; v++)
        {
            DeviceVsite dv;
            dv.workOffset = sys->nvsiteWork_;
            dv.block      = b;
            dv.entry      = sb.vsites[v];
            vsites.push_back(dv);
            sys->nvsiteWork_ += sb.nslot;
            // See System::vsiteDirty_: a site with a parent that the
            // relaxation or the reset of the shells moves
            for (uint32_t k = 0; k < dv.entry.nparent; k++)
            {
                uint32_t p = dv.entry.parent[k];
                bool moves = std::find(rows.begin(), rows.end(), p) != rows.end();
                for (size_t r = 0; r < sb.nshellParent && !moves; r++)
                {
                    moves = sb.shellParents[2*r] == p;
                }
                vsiteFromShell = vsiteFromShell || moves;
            }
        }
    }
    sys->nblock_ = nblock;
    sys->nlist_  = sys->listsHost_.size();
    sys->nvsite_ = vsites.size();
    sys->npair_  = pairs.size();
    sys->nbond_  = bonds.size();
    // The order of the particles in the forces, see System::atomOrder_, that
    // of the particles for developers and tests with ACT_NO_GPU_ORDER
    {
        const bool            noOrder = std::getenv("ACT_NO_GPU_ORDER") != nullptr;
        std::vector<uint32_t> order(atomStart.size() - 1, 0);
        for (size_t b = 0; b < nblock; b++)
        {
            if (blocks[b].topologyOf >= 0)
            {
                // It has the order of the block whose interactions it shares
                continue;
            }
            const auto &db = sys->blocksHost_[b];
            // The lists of the interactions of each particle
            std::vector<std::vector<uint32_t>> lists(db.natom);
            for (uint32_t a = 0; a < db.natom && !noOrder; a++)
            {
                for (uint64_t k = atomStart[db.entryAtomOffset + a]; k < atomStart[db.entryAtomOffset + a + 1]; k++)
                {
                    uint64_t idx = atomEntries[k] >> indexShift;
                    lists[a].push_back((atomEntries[k] & bondedFlag) ? bondList[idx] : pairList[idx]);
                }
            }
            std::vector<uint32_t> perm(db.natom);
            for (uint32_t a = 0; a < db.natom; a++)
            {
                perm[a] = a;
            }
            std::stable_sort(perm.begin(), perm.end(), [&lists](uint32_t i, uint32_t j)
            {
                return lists[i].size() != lists[j].size() ? lists[i].size() > lists[j].size() : lists[i] < lists[j];
            });
            std::copy(perm.begin(), perm.end(), order.begin() + db.entryAtomOffset);
        }
        sys->atomOrder_ = sys->allocate<uint32_t>(order.size());
        sys->upload(sys->atomOrder_, order.data(), order.size());
    }
    // The records of the interactions of each particle, see AtomRecord. Not
    // if the rows of the lists of a block are not all shifted by the same
    // amount against those of the block whose interactions it shares, and
    // for developers and tests not with ACT_NO_GPU_RECORDS: then the kernels
    // take all from the codes of the interactions.
    std::vector<AtomRecord> atomRecords, shellRecords;
    bool                    records = std::getenv("ACT_NO_GPU_RECORDS") == nullptr;
    for (size_t b = 0; b < nblock; b++)
    {
        size_t base  = blocks[b].topologyOf >= 0 ? static_cast<size_t>(blocks[b].topologyOf) : b;
        size_t fb    = sys->firstList_[base], fr = sys->firstList_[b];
        size_t nl    = (base + 1 < nblock ? sys->firstList_[base + 1] : sys->listsHost_.size()) - fb;
        size_t nlb   = (b + 1 < nblock ? sys->firstList_[b + 1] : sys->listsHost_.size()) - fr;
        bool   haveT = false, haveP = false;
        auto  &db    = sys->blocksHost_[b];
        db.tableShift = 0;
        db.paramShift = 0;
        records       = records && nl == nlb;
        for (size_t li = 0; li < nl && records; li++)
        {
            const auto &lb    = sys->listsHost_[fb + li];
            const auto &lr    = sys->listsHost_[fr + li];
            uint64_t   &shift = lb.ownParams ? db.paramShift : db.tableShift;
            bool       &have  = lb.ownParams ? haveP : haveT;
            uint64_t    mine  = lb.ownParams ? lr.paramOffset - lb.paramOffset : lr.tableOffset - lb.tableOffset;
            records           = records && lb.ownParams == lr.ownParams && (!have || mine == shift);
            shift             = mine;
            have              = true;
        }
    }
    const auto makeRecords = [&](const std::vector<uint64_t> &codes, std::vector<AtomRecord> *recs)
    {
        recs->reserve(codes.size());
        for (uint64_t code : codes)
        {
            uint64_t   idx  = code >> indexShift;
            uint32_t   role = code & roleMask;
            AtomRecord r    = { static_cast<uint32_t>(idx), role, 0, recordBonded };
            uint64_t   row  = 0;
            if (!(code & bondedFlag))
            {
                const auto &l = sys->listsHost_[pairList[idx]];
                r.partner     = role == 0 ? pairs[idx].j : pairs[idx].i;
                r.kernel      = l.kernel;
                row           = l.ownParams ? l.paramOffset + idx - l.entryOffset : l.tableOffset + pairIndex[idx];
                r.row         = static_cast<uint32_t>(row);
                r.flags       = (l.shells ? recordShells : 0) | (l.ownParams ? recordOwnParams : 0);
            }
            records = records && idx <= UINT32_MAX && row <= UINT32_MAX;
            recs->push_back(r);
        }
    };
    if (records)
    {
        makeRecords(atomEntries, &atomRecords);
        makeRecords(shellEntries, &shellRecords);
    }
    if (records)
    {
        // The codes are not used
        atomEntries.clear();
        shellEntries.clear();
        sys->atomRecords_  = sys->allocate<AtomRecord>(atomRecords.size());
        sys->shellRecords_ = sys->allocate<AtomRecord>(shellRecords.size());
        sys->upload(sys->atomRecords_, atomRecords.data(), atomRecords.size());
        sys->upload(sys->shellRecords_, shellRecords.data(), shellRecords.size());
    }
    sys->blocks_      = sys->allocate<DeviceSystemBlock>(nblock);
    sys->lists_       = sys->allocate<DeviceList>(sys->nlist_);
    sys->vsites_      = sys->allocate<DeviceVsite>(sys->nvsite_);
    sys->x_           = sys->allocate<int64_t>(sys->nx_);
    sys->f_           = sys->allocate<float>(sys->nx_);
    sys->fFixed_      = sys->allocate<float>(sys->nx_);
    // Those of the shells stay zero when the forces on all particles are not computed, see System::shellRowsComplete_
    queue->memset(sys->fFixed_, 0, std::max<uint64_t>(sys->nx_, 1)*sizeof(float));
    sys->wantAtomForces_ = sys->allocate<char>(std::max<uint64_t>(sys->nslotAll_, 1));
    sys->pairs_       = sys->allocate<DevicePair>(sys->npair_);
    sys->bonds_       = sys->allocate<DeviceBond>(sys->nbond_);
    sys->params_      = sys->allocate<float>(8*sys->nparam_);
    firstList.push_back(sys->listsHost_.size());
    sys->pairList_     = sys->allocate<uint32_t>(pairList.size());
    sys->pairIndex_    = sys->allocate<uint32_t>(pairIndex.size());
    sys->bondIndex_    = sys->allocate<uint32_t>(bondIndex.size());
    sys->tables_       = sys->allocate<float>(8*sys->ntable_);
    sys->ncharge_      = natomAll;
    sys->charges_      = sys->allocate<double>(4*sys->ncharge_);
    sys->vsitesHost_   = vsites;
    sys->bondList_     = sys->allocate<uint32_t>(bondList.size());
    sys->firstListDev_ = sys->allocate<uint32_t>(firstList.size());
    sys->energyWork_   = sys->allocate<uint64_t>(energyWork.size());
    sys->atomStart_   = sys->allocate<uint64_t>(atomStart.size());
    sys->atomEntries_ = sys->allocate<uint64_t>(atomEntries.size());
    sys->eChunk_      = sys->allocate<double>(pairEnergyTerms*sys->nwork_);
    sys->eList_       = sys->allocate<double>(pairEnergyTerms*sys->nlistSlot_);
    sys->energies_    = sys->allocate<double>(sys->nenergyAll_);
    sys->energyStart_ = sys->allocate<uint64_t>(nblock);
    sys->forceShells_  = sys->allocate<ForceShell>(forceShells.size());
    sys->movingShells_ = sys->allocate<MovingShell>(movingShells.size());
    sys->fragments_    = sys->allocate<ShellFragment>(fragments.size());
    sys->movingFrag_   = sys->allocate<uint32_t>(movingFrag.size());
    sys->shellRows_    = sys->allocate<uint32_t>(shellRows.size());
    sys->resets_       = sys->allocate<uint32_t>(resets.size());
    sys->shellStart_   = sys->allocate<uint64_t>(shellStart.size());
    sys->shellEntries_ = sys->allocate<uint64_t>(shellEntries.size());
    sys->isShell_      = sys->allocate<char>(isShell.size());
    sys->upload(sys->isShell_, isShell.data(), isShell.size());
    sys->done_         = sys->allocate<char>(sys->nslotAll_);
    sys->dx_           = sys->allocate<float>(sys->nx_);
    sys->partF2_       = sys->allocate<double>(sys->nforcePart_);
    sys->partAfter_    = sys->allocate<double>(sys->nmovingPart_);
    sys->partDxF_      = sys->allocate<double>(sys->nmovingPart_);
    sys->valid_        = sys->allocate<int>(1);
    sys->nfailed_      = sys->allocate<uint64_t>(1);
    sys->relaxStats_   = sys->allocate<uint64_t>(3);
    sys->queue_->memset(sys->relaxStats_, 0, 3*sizeof(uint64_t));
    sys->converged_    = sys->allocate<char>(std::max<uint64_t>(sys->nslotAll_, 1));
    sys->queue_->memset(sys->converged_, 0, std::max<uint64_t>(sys->nslotAll_, 1));
    sys->blockFailed_  = sys->allocate<uint32_t>(std::max<size_t>(nblock, 1));
    sys->queue_->memset(sys->blockFailed_, 0, std::max<size_t>(nblock, 1)*sizeof(uint32_t));
    sys->saved_.assign(nblock, nullptr);
    sys->upload(sys->forceShells_, forceShells.data(), forceShells.size());
    sys->upload(sys->movingShells_, movingShells.data(), movingShells.size());
    sys->upload(sys->fragments_, fragments.data(), fragments.size());
    sys->upload(sys->movingFrag_, movingFrag.data(), movingFrag.size());
    sys->upload(sys->shellRows_, shellRows.data(), shellRows.size());
    // The work items of the forces on the shells: the rows of each group of
    // blocks, of which the slots of all blocks together are padded such
    // that the work items that execute together have the same shell
    std::vector<DeviceShellGroup> shellGroups;
    std::vector<uint32_t>         shellMembers;
    for (const auto &members : shellGroupBlocks)
    {
        const auto      &first = sys->blocksHost_[members[0]];
        DeviceShellGroup g;
        g.workOffset  = sys->nshellRowWork_;
        g.firstMember = shellMembers.size();
        g.nmember     = members.size();
        g.nslot       = first.nslot;
        g.lanes       = (g.nmember*g.nslot + sys->shellGroup_ - 1)/sys->shellGroup_*sys->shellGroup_;
        shellMembers.insert(shellMembers.end(), members.begin(), members.end());
        shellGroups.push_back(g);
        sys->nshellRowWork_ += static_cast<uint64_t>(first.nshellRow)*g.lanes;
    }
    sys->nshellGroup_  = shellGroups.size();
    sys->shellGroups_  = sys->allocate<DeviceShellGroup>(shellGroups.size());
    sys->shellMembers_ = sys->allocate<uint32_t>(shellMembers.size());
    sys->upload(sys->shellGroups_, shellGroups.data(), shellGroups.size());
    sys->upload(sys->shellMembers_, shellMembers.data(), shellMembers.size());
    sys->upload(sys->resets_, resets.data(), resets.size());
    sys->upload(sys->shellStart_, shellStart.data(), shellStart.size());
    sys->upload(sys->shellEntries_, shellEntries.data(), shellEntries.size());
    sys->upload(sys->blocks_, sys->blocksHost_.data(), nblock);
    sys->upload(sys->lists_, sys->listsHost_.data(), sys->nlist_);
    sys->upload(sys->vsites_, vsites.data(), vsites.size());
    sys->nvsiteBlock_ = vsiteBlocks.size();
    sys->vsiteBlocks_ = sys->allocate<DeviceVsiteBlock>(vsiteBlocks.size());
    sys->upload(sys->vsiteBlocks_, vsiteBlocks.data(), vsiteBlocks.size());
    sys->upload(sys->x_, x.data(), x.size());
    if (sys->nvsite_ > 0 && !vsiteFromShell && std::getenv("ACT_NO_GPU_VSITE_SKIP") == nullptr)
    {
        sys->vsiteDirty_ = sys->allocate<char>(nblock);
        sys->queue_->memset(sys->vsiteDirty_, 1, nblock);
    }
    sys->upload(sys->pairs_, pairs.data(), pairs.size());
    sys->upload(sys->bonds_, bonds.data(), bonds.size());
    sys->upload(sys->params_, params.data(), params.size());
    sys->upload(sys->tables_, tables.data(), tables.size());
    sys->upload(sys->pairList_, pairList.data(), pairList.size());
    sys->upload(sys->pairIndex_, pairIndex.data(), pairIndex.size());
    sys->upload(sys->bondIndex_, bondIndex.data(), bondIndex.size());
    sys->upload(sys->bondList_, bondList.data(), bondList.size());
    sys->upload(sys->firstListDev_, firstList.data(), firstList.size());
    sys->upload(sys->energyWork_, energyWork.data(), energyWork.size());
    sys->upload(sys->atomStart_, atomStart.data(), atomStart.size());
    sys->upload(sys->atomEntries_, atomEntries.data(), atomEntries.size());
    sys->split_     = std::getenv("ACT_NO_GPU_SPLIT") == nullptr;
    sys->earlyPoll_    = std::getenv("ACT_NO_GPU_EARLY_POLL") == nullptr;
    sys->relaxActive_  = std::getenv("ACT_NO_GPU_RELAX_ACTIVE") == nullptr;
    sys->pollLists_    = std::getenv("ACT_NO_GPU_POLL_LISTS") == nullptr;
    sys->atomForcesOnce_ = std::getenv("ACT_NO_GPU_FORCES_ONCE") == nullptr;
    if (std::getenv("ACT_NO_GPU_LIST_REUSE") == nullptr && sys->nlist_ > 0)
    {
        sys->listDirty_ = sys->allocate<char>(sys->nlist_);
        sys->queue_->memset(sys->listDirty_, 1, sys->nlist_);
    }
    if (sys->split_)
    {
        sys->shellRowsHost_  = shellRows;
        sys->shellStartHost_ = shellStart;
        sys->atomStartHost_  = atomStart;
        sys->splitUnits_[0]  = sys->allocate<SplitUnit>(splitMaxUnits);
        sys->splitUnits_[1]  = sys->allocate<SplitUnit>(splitMaxUnits);
        sys->splitForce_     = sys->allocate<float>(3*splitMaxWork);
        sys->splitShells_    = sys->allocate<char>(splitMaxWork);
        // What a slot of each block adds to the units, see pollCount
        std::vector<uint64_t> slotWork(2*std::max<size_t>(nblock, 1), 0);
        for (size_t b = 0; b < nblock; b++)
        {
            const auto &db = sys->blocksHost_[b];
            for (uint32_t k = 0; k < db.nshellRow; k++)
            {
                uint32_t a = shellRows[db.firstShellRow + k];
                slotWork[2*b] += shellStart[db.entryAtomOffset + a + 1] - shellStart[db.entryAtomOffset + a];
            }
            if (db.natom > 0)
            {
                slotWork[2*b + 1] = atomStart[db.entryAtomOffset + db.natom] - atomStart[db.entryAtomOffset];
            }
        }
        sys->splitSlotWork_ = sys->allocate<uint64_t>(slotWork.size());
        sys->upload(sys->splitSlotWork_, slotWork.data(), slotWork.size());
        // Before the host memory is gone
        queue->wait_and_throw();
    }
    queue->wait_and_throw();
    sys->hintListWork_   = makeRangeHints(sys, sys->listsHost_, sys->nwork_, &DeviceList::workOffset);
    sys->hintListSlot_   = makeRangeHints(sys, sys->listsHost_, sys->nlistSlot_, &DeviceList::listSlotOffset);
    sys->hintAtomWork_   = makeRangeHints(sys, sys->blocksHost_, sys->natomWork_, &DeviceSystemBlock::atomWorkOffset);
    sys->hintSlot_       = makeRangeHints(sys, sys->blocksHost_, sys->nslotAll_, &DeviceSystemBlock::slotOffset);
    sys->hintShellWork_  = makeRangeHints(sys, sys->blocksHost_, sys->nshellWork_, &DeviceSystemBlock::shellWorkOffset);
    sys->hintMovingPart_ = makeRangeHints(sys, sys->blocksHost_, sys->nmovingPart_, &DeviceSystemBlock::movingShellPartOffset);
    sys->hintShellRow_   = makeRangeHints(sys, shellGroups, sys->nshellRowWork_, &DeviceShellGroup::workOffset);
    sys->hintParam_      = makeRangeHints(sys, sys->listsHost_, sys->nparam_, &DeviceList::paramOffset);
    sys->hintVsiteWork_  = makeRangeHints(sys, vsites, sys->nvsiteWork_, &DeviceVsite::workOffset);
    sys->hintVsiteBlockWork_ = makeRangeHints(sys, vsiteBlocks, sys->nvsiteBlockWork_, &DeviceVsiteBlock::workOffset);
    sys->compact_        = std::getenv("ACT_NO_GPU_COMPACT") == nullptr;
    if (sys->compact_)
    {
        sys->activeList_       = sys->allocate<uint32_t>(std::max<size_t>(sys->nlist_, 1));
        sys->activeListCount_  = sys->allocate<uint32_t>(compactSpaceSize(sys->nlist_));
        sys->activeBlockCount_ = sys->allocate<uint32_t>(compactSpaceSize(nblock));
        sys->paramList_        = sys->allocate<uint32_t>(std::max<size_t>(sys->nlist_, 1));
        sys->paramListCount_   = sys->allocate<uint32_t>(compactSpaceSize(sys->nlist_));
        sys->paramListStart_   = sys->allocate<uint64_t>(sys->nlist_ + 1);
        sys->paramListHint_    = sys->allocate<uint32_t>(sys->nparam_/wavefrontSize + 1);
        sys->activeListStart_  = sys->allocate<uint64_t>(sys->nlist_ + 1);
        sys->activeListHint_   = sys->allocate<uint32_t>(sys->nwork_/wavefrontSize + 1);
        sys->activeBlock_      = sys->allocate<uint32_t>(std::max<size_t>(nblock, 1));
        sys->activeBlockStart_ = sys->allocate<uint64_t>(nblock + 1);
        sys->activeBlockHint_  = sys->allocate<uint32_t>(sys->natomWork_/wavefrontSize + 1);
        // As many work items as fit on the compute units at a time, or for
        // developers and tests the number of ACT_GPU_PARAM_ITEMS
        const char *items = std::getenv("ACT_GPU_PARAM_ITEMS");
        if (std::getenv("ACT_NO_GPU_PARAM_STRIDE") == nullptr)
        {
            uint64_t units   = queue->get_device().get_info<sycl::info::device::max_compute_units>();
            sys->paramItems_ = items ? std::max<uint64_t>(std::strtoull(items, nullptr, 10), 1)
                                     : std::max<uint64_t>(units, 1)*2048;
        }
        // Each group is counted with 32 bits, see compactRanges
        bool small = true;
        for (const auto &g : shellGroups)
        {
            small = small && static_cast<uint64_t>(sys->blocksHost_[shellMembers[g.firstMember]].nshellRow)*g.lanes <=
                std::numeric_limits<uint32_t>::max();
        }
        if (std::getenv("ACT_NO_GPU_SHELL_PACK") == nullptr && sys->nshellGroup_ > 0 && small)
        {
            sys->shellPackMembers_ = sys->allocate<uint32_t>(shellMembers.size());
            sys->shellPackN_       = sys->allocate<uint32_t>(sys->nshellGroup_);
            sys->shellPackUsed_    = sys->allocate<uint32_t>(sys->nshellGroup_);
            sys->shellPackCount_   = sys->allocate<uint32_t>(compactSpaceSize(sys->nshellGroup_));
            sys->shellPackStart_   = sys->allocate<uint64_t>(sys->nshellGroup_ + 1);
            sys->shellPackHint_    = sys->allocate<uint32_t>(sys->nshellRowWork_/wavefrontSize + 1);
        }
    }
    // The slots are counted with 32 bits, see compactRanges
    sys->stalledSlots_ = sys->compact_ && std::getenv("ACT_NO_GPU_STALLED") == nullptr &&
        sys->nslotAll_ <= std::numeric_limits<uint32_t>::max();
    if (sys->stalledSlots_)
    {
        sys->stalledSlot_      = sys->allocate<uint32_t>(std::max<size_t>(sys->nslotAll_, 1));
        sys->stalledSlotCount_ = sys->allocate<uint32_t>(compactSpaceSize(sys->nslotAll_));
        sys->stalledSlotStart_ = sys->allocate<uint64_t>(sys->nslotAll_ + 1);
        sys->stalledSlotHint_  = sys->allocate<uint32_t>(sys->natomWork_/wavefrontSize + 1);
    }
    if (std::getenv("ACT_GPU_SYSTEM_INFO"))
    {
        sys->compactStats_ = sys->allocate<uint64_t>(10);
        queue->memset(sys->compactStats_, 0, 10*sizeof(uint64_t));
    }
    // The parameters of Coulomb of all blocks are made in the first update
    sys->chargesChanged_ = sys->allocate<char>(std::max<size_t>(nblock, 1));
    queue->memset(sys->chargesChanged_, 1, std::max<size_t>(nblock, 1));
    queue->wait_and_throw();
    if (std::getenv("ACT_GPU_SYSTEM_INFO"))
    {
        // For developers, the amount of work of the kernels
        uint64_t shellEntryWork = 0, shellEntryPadded = 0, rowSlots = 0, maxEntries = 0;
        std::vector<uint64_t> rowEntries;
        for (const auto &g : shellGroups)
        {
            const auto &b = sys->blocksHost_[shellMembers[g.firstMember]];
            for (uint32_t r = 0; r < b.nshellRow; r++)
            {
                uint32_t a  = shellRows[b.firstShellRow + r];
                uint64_t ne = shellStart[b.entryAtomOffset + a + 1] - shellStart[b.entryAtomOffset + a];
                shellEntryWork   += ne*g.nmember*g.nslot;
                shellEntryPadded += ne*g.lanes;
                maxEntries        = std::max(maxEntries, ne);
                rowEntries.insert(rowEntries.end(), g.nmember, ne);
            }
            rowSlots += static_cast<uint64_t>(b.nshellRow)*g.nmember*g.nslot;
        }
        fprintf(stderr, "GPU system: %.1f MB, %lu own parameters, %lu table rows, %zu + %zu interaction records\n",
                sys->allocatedBytes_/1e6, sys->nparam_, sys->ntable_, atomRecords.size(), shellRecords.size());
        fprintf(stderr, "GPU system: %u blocks, %u lists, %lu slots, %lu pairs, %lu bonded, "
                "%lu energy chunk-slots, %lu shell-row-slots (%lu padded, %u groups of blocks), "
                "%lu shell interaction-slots (%lu padded)\n",
                sys->nblock_, sys->nlist_, sys->nslotAll_, sys->npair_, sys->nbond_, sys->nwork_,
                rowSlots, sys->nshellRowWork_, sys->nshellGroup_, shellEntryWork, shellEntryPadded);
        if (!rowEntries.empty())
        {
            std::sort(rowEntries.begin(), rowEntries.end());
            auto q = [&rowEntries](double f) { return rowEntries[static_cast<size_t>(f*(rowEntries.size() - 1))]; };
            fprintf(stderr, "GPU system: %zu shell rows, interactions per row median %lu, 90%% %lu, 99%% %lu, max %lu\n",
                    rowEntries.size(), q(0.5), q(0.9), q(0.99), maxEntries);
        }
    }
    return holder.release();
}

size_t systemBytes(const System *system)
{
    return system ? system->allocatedBytes_ : 0;
}

/*! \brief After how many iterations relaxBlocks asks the GPU whether all slots are done
 * Asking waits for the GPU, not asking submits iterations that do nothing
 * but look at each slot once all are done. For developers,
 * ACT_GPU_RELAX_POLL sets the number of iterations.
 */
static int relaxPollInterval()
{
    static const int checkEvery = []()
    {
        const char *env = std::getenv("ACT_GPU_RELAX_POLL");
        return env ? std::max(1, std::atoi(env)) : 2;
    }();
    return checkEvery;
}

void reserveEvaluation(System *sys, const EvaluationBuffers &buffers)
{
    if (!sys)
    {
        return;
    }
    if (buffers.fixedEnergies)
    {
        sys->needFixedEnergies();
    }
    // As relaxBlocks counts the iterations
    if (buffers.relaxIterations > 0 &&
        sys->needRelaxState(std::max(buffers.relaxIterations, 1) + relaxPollInterval()))
    {
        sys->needActiveSlots();
        if (buffers.shellStart && sys->shellRowsComplete_)
        {
            sys->needStartShells();
        }
    }
    for (size_t b = 0; buffers.saved && b < sys->nblock_; b++)
    {
        if (buffers.saved[b])
        {
            sys->needSaved(b);
        }
    }
    if (buffers.keptShells)
    {
        sys->needKeptShells();
    }
}

void destroySystem(System *system)
{
    if (system && system->relaxShellStarts_ > 0 && std::getenv("ACT_GPU_SYSTEM_INFO"))
    {
        // For developers, see RelaxSettings::shellStart
        fprintf(stderr, "GPU system: forces on the atoms of %lu slots, %lu times of which %lu with a pass over all slots, "
                "in %lu relaxations that started from the forces on the shells, of %lu relaxations\n",
                system->relaxAtomForceSlotsAll_, system->relaxAtomForceRounds_, system->relaxAtomForcePassesAll_,
                system->relaxShellStarts_, system->relaxations_);
    }
    if (system && system->compactStats_)
    {
        // For developers, see compactRanges
        uint64_t s[10];
        system->queue_->memcpy(s, system->compactStats_, sizeof(s)).wait();
        fprintf(stderr, "GPU system: energy kernel %lu calls, %.0f of %lu work items in use per call; "
                "force kernel %lu calls, %.0f of %lu; row kernel %lu calls, %.0f of %lu rows; "
                "Coulomb parameter kernel %lu calls, %.0f of %lu own parameters; "
                "shell kernel %lu relaxations, %.0f of %lu work items\n",
                s[0], s[0] ? 1.0*s[1]/s[0] : 0.0, system->nwork_,
                s[2], s[2] ? 1.0*s[3]/s[2] : 0.0, system->natomWork_,
                s[4], s[4] ? 1.0*s[5]/s[4] : 0.0, system->nrowRecipe_,
                s[6], s[6] ? 1.0*s[7]/s[6] : 0.0, system->nparam_,
                s[8], s[8] ? 1.0*s[9]/s[8] : 0.0, system->nshellRowWork_);
    }
    delete system;
}

void updateShells(System *sys, size_t block, const MovingShell *shells, size_t n)
{
    const auto &b = sys->blocksHost_[block];
    if (n != b.nmovingShell)
    {
        throw std::runtime_error("updateShells: the number of moving shells changed");
    }
    sys->upload(sys->movingShells_ + b.firstMovingShell, shells, n);
}

//! The combined width of two charge distributions, as in forces_gpu.cpp
inline double combinedWidth(double zi, double zj)
{
    if (zi == 0 || zj == 0)
    {
        return zi + zj;
    }
    return zi*zj/sycl::sqrt(zi*zi + zj*zj);
}

/*! \brief Solve a x = b with Gaussian elimination and complete pivoting
 *
 * The unknowns of negligible pivots are zero if the matrix is singular,
 * as for the bonds of rings without bond hardness. MatrixWrapper::solve
 * gives the solution of smallest norm for those, another one of the
 * solutions that all give the same charges of the atoms. The matrix and
 * b are overwritten.
 */
inline void solveLinear(double *a, double *b, double *x, double *perm, uint32_t n)
{
    double amax = 0;
    for (uint32_t k = 0; k < n*n; k++)
    {
        amax = sycl::fmax(amax, sycl::fabs(a[k]));
    }
    for (uint32_t k = 0; k < n; k++)
    {
        perm[k] = k;
    }
    uint32_t rank = n;
    for (uint32_t k = 0; k < n; k++)
    {
        uint32_t p = k, q = k;
        double   best = 0;
        for (uint32_t i = k; i < n; i++)
        {
            for (uint32_t j = k; j < n; j++)
            {
                double v = sycl::fabs(a[i*n+j]);
                if (v > best)
                {
                    best = v;
                    p    = i;
                    q    = j;
                }
            }
        }
        if (best <= 1e-13*amax || best == 0)
        {
            rank = k;
            break;
        }
        if (p != k)
        {
            for (uint32_t j = 0; j < n; j++)
            {
                double t = a[k*n+j]; a[k*n+j] = a[p*n+j]; a[p*n+j] = t;
            }
            double t = b[k]; b[k] = b[p]; b[p] = t;
        }
        if (q != k)
        {
            for (uint32_t i = 0; i < n; i++)
            {
                double t = a[i*n+k]; a[i*n+k] = a[i*n+q]; a[i*n+q] = t;
            }
            double t = perm[k]; perm[k] = perm[q]; perm[q] = t;
        }
        for (uint32_t i = k+1; i < n; i++)
        {
            double f = a[i*n+k]/a[k*n+k];
            for (uint32_t j = k; j < n; j++)
            {
                a[i*n+j] -= f*a[k*n+j];
            }
            b[i] -= f*b[k];
        }
    }
    for (uint32_t k = rank; k < n; k++)
    {
        b[k] = 0;
    }
    for (uint32_t kk = rank; kk > 0; kk--)
    {
        uint32_t k = kk - 1;
        double   v = b[k];
        for (uint32_t j = k+1; j < rank; j++)
        {
            v -= a[k*n+j]*b[j];
        }
        b[k] = v/a[k*n+k];
    }
    for (uint32_t k = 0; k < n; k++)
    {
        x[static_cast<uint32_t>(perm[k])] = b[k];
    }
}

//! The Coulomb integral of two Gaussian charges without units, as Coulomb_GG
inline double coulombGG(double r, double zi, double zj)
{
    double zeff = 0;
    if (zi != 0 || zj != 0)
    {
        zeff = (zi == 0) ? zj : ((zj == 0) ? zi : zi*zj/sycl::sqrt(zi*zi + zj*zj));
    }
    if (zeff == 0)
    {
        return r == 0 ? 0.0 : 1.0/r;
    }
    if (r == 0)
    {
        // 1/sqrt(pi), as invsqrt_pi in Nuclear_GG
        return 2.0*zeff*0.56418958354775628695;
    }
    return sycl::erf(zeff*r)/r;
}

//! The largest work-group size of the charge generation of a fragment, see System::acmGroup_
constexpr uint32_t acmGroupSize = 64;

//! The most local memory of the elimination of the SQE of a fragment, see System::acmSqeMemory_
constexpr size_t acmSqeLocalBytes = 32768;

//! The energy sums of all lists must be made again, see System::listDirty_
static void allListsDirty(System *sys)
{
    if (sys->listDirty_)
    {
        sys->queue_->memset(sys->listDirty_, 1, sys->nlist_);
    }
}

//! The virtual sites of a block, or of all blocks with a negative block, are to be constructed again, see System::vsiteDirty_
static void vsitesDirty(System *sys, int64_t block)
{
    if (sys->vsiteDirty_)
    {
        if (block < 0)
        {
            sys->queue_->memset(sys->vsiteDirty_, 1, sys->nblock_);
        }
        else
        {
            sys->queue_->memset(sys->vsiteDirty_ + block, 1, 1);
        }
    }
}

//! The charges of all blocks changed, see System::chargesChanged_
static void allChargesChanged(System *sys)
{
    sys->chargesMaybe_ = true;
    sys->queue_->memset(sys->chargesChanged_, 1, std::max<size_t>(sys->nblock_, 1));
}

//! What the charges are generated from changed in another way than through the parameters of the chain, see System::acmKeys_
static void acmInputChanged(System *sys)
{
    sys->acmFromChain_ = false;
    sys->acmKeysValid_ = false;
}

/*! \brief Set up the keys of the charge generation, see System::acmKeys_
 * A molecule of the charge generation has a key if all its blocks are of
 * one molecule of the chain that may be skipped.
 * \param[in] sys The system
 * \return whether there are keys
 */
static bool prepareAcmKeys(System *sys)
{
    if (sys->acmKeysReady_)
    {
        return sys->acmKeys_ != nullptr;
    }
    sys->acmKeysReady_ = true;
    sys->acmKeysValid_ = false;
    sys->release(sys->acmKeys_);
    sys->release(sys->acmKeyStart_);
    sys->release(sys->acmChainMol_);
    sys->release(sys->acmKeyItems_);
    sys->nacmKeyItem_ = 0;
    if (sys->updateAll_ || sys->chainMolsHost_.empty() || sys->nchainParam_ == 0 ||
        sys->acmMoleculesHost_.empty())
    {
        return false;
    }
    std::vector<int32_t>  chainMol(sys->acmMoleculesHost_.size(), -1);
    std::vector<uint64_t> start(sys->acmMoleculesHost_.size(), 0);
    uint64_t              total = 0;
    for (size_t i = 0; i < sys->acmMoleculesHost_.size(); i++)
    {
        const auto &m     = sys->acmMoleculesHost_[i];
        bool        first = true, same = true;
        int32_t     cmi   = -1;
        const auto  take  = [&](uint32_t block)
        {
            int32_t c = block < sys->chainBlockMolHost_.size() ? sys->chainBlockMolHost_[block] : -1;
            same      = same && (first || c == cmi);
            cmi       = c;
            first     = false;
        };
        for (uint32_t fi = 0; fi < m.nfragment; fi++)
        {
            take(sys->acmFragmentsHost_[m.firstFragment + fi].block);
        }
        for (uint32_t block : { m.dimerBlock, m.multipoleBlock })
        {
            if (block != noBlock)
            {
                take(block);
            }
        }
        if (!first && same && cmi >= 0 && static_cast<size_t>(cmi) < sys->chainMolsHost_.size() &&
            sys->chainMolsHost_[cmi].skippable)
        {
            chainMol[i] = cmi;
            start[i]    = total;
            total      += sys->chainMolsHost_[cmi].ndep;
        }
    }
    sys->acmKeys_     = sys->allocate<double>(std::max<uint64_t>(total, 1));
    sys->acmKeyStart_ = sys->allocate<uint64_t>(start.size());
    sys->acmChainMol_ = sys->allocate<int32_t>(chainMol.size());
    sys->upload(sys->acmKeyStart_, start.data(), start.size());
    sys->upload(sys->acmChainMol_, chainMol.data(), chainMol.size());
    if (sys->acmSplit_)
    {
        // Each parameter of each key, see generateAcmCharges
        std::vector<AcmKeyItem> items;
        items.reserve(total);
        for (size_t i = 0; i < chainMol.size(); i++)
        {
            for (uint32_t d = 0; chainMol[i] >= 0 && d < sys->chainMolsHost_[chainMol[i]].ndep; d++)
            {
                items.push_back({ static_cast<uint32_t>(i), d });
            }
        }
        sys->nacmKeyItem_ = items.size();
        sys->acmKeyItems_ = sys->allocate<AcmKeyItem>(items.size());
        sys->upload(sys->acmKeyItems_, items.data(), items.size());
    }
    sys->queue_->wait_and_throw();
    return true;
}

/*! \brief Generate the charges of the ACM particles with SQE, see QgenAcm::solveSQE
 *
 * First the charges of each molecule are those uploaded, then a work-group
 * per fragment generates those of its ACM particles, with the elimination
 * of solveLinear in parallel, and finally a work item per molecule makes
 * them symmetric as FragmentHandler::generateCharges does and stores them
 * in the blocks of the fragments and the molecule. Only if the values
 * changed, see updateAcm, otherwise the uploaded charges are the generated.
 * If they changed through the parameters of a chain only, the charges are
 * generated for the molecules that depend on a parameter that changed
 * since their last generation, see System::acmKeys_.
 */
void generateAcmCharges(System *sys)
{
    if (sys->nacmMolecule_ == 0 || !sys->acmChanged_)
    {
        return;
    }
    sys->acmChanged_   = false;
    sys->chargesMaybe_ = true;
    auto      *queue  = sys->queue_;
    const bool keys   = sys->acmFromChain_ && prepareAcmKeys(sys);
    sys->acmFromChain_ = false;
    if (!sys->acmStale_)
    {
        sys->acmStale_         = sys->allocate<char>(std::max<size_t>(sys->nacmMolecule_, 1));
        sys->acmStaleFragment_ = sys->allocate<char>(std::max<size_t>(sys->nacmFragment_, 1));
    }
    auto dStale = sys->acmStale_, dStaleF = sys->acmStaleFragment_;
    if (keys)
    {
        // The molecules whose parameters are not those of their charges
        const bool valid = sys->acmKeysValid_;
        auto       dKey  = sys->acmKeys_;
        auto       dKS   = sys->acmKeyStart_;
        auto       dCMi  = sys->acmChainMol_;
        auto       kM    = sys->acmMolecules_;
        auto       cM    = sys->chainMols_;
        auto       cD    = sys->chainDeps_;
        auto       cP    = sys->chainParams_;
        size_t     np    = sys->nchainParam_;
        if (sys->acmSplit_)
        {
            // Stale if the keys are not valid or the molecule has none,
            // then if a parameter of its key changed, then its fragments
            queue->parallel_for(sycl::range<1>(sys->nacmMolecule_), [=](sycl::id<1> id)
            {
                dStale[id[0]] = (!valid || dCMi[id[0]] < 0) ? 1 : 0;
            });
            if (sys->nacmKeyItem_ > 0)
            {
                auto dKI = sys->acmKeyItems_;
                queue->parallel_for(sycl::range<1>(sys->nacmKeyItem_), [=](sycl::id<1> id)
                {
                    const AcmKeyItem    &it  = dKI[id[0]];
                    const ChainMolecule &cm  = cM[dCMi[it.molecule]];
                    double              *key = dKey + dKS[it.molecule] + it.dep;
                    double               pv  = cP[cm.replica*np + cD[cm.depOffset + it.dep]];
                    if (!(*key == pv))
                    {
                        // Each work item that writes, writes the same
                        dStale[it.molecule] = 1;
                    }
                    *key = pv;
                });
            }
            auto dFM = sys->acmFragmentMolecule_;
            queue->parallel_for(sycl::range<1>(sys->nacmFragment_), [=](sycl::id<1> id)
            {
                dStaleF[id[0]] = dStale[dFM[id[0]]];
            });
        }
        else
        {
            queue->parallel_for(sycl::range<1>(sys->nacmMolecule_), [=](sycl::id<1> id)
            {
                const AcmMolecule &m     = kM[id[0]];
                int32_t            cmi   = dCMi[id[0]];
                char               stale = 1;
                if (cmi >= 0)
                {
                    const ChainMolecule &cm   = cM[cmi];
                    double              *key  = dKey + dKS[id[0]];
                    const double        *p    = cP + cm.replica*np;
                    bool                 same = valid;
                    for (uint32_t i = 0; i < cm.ndep; i++)
                    {
                        double pv = p[cD[cm.depOffset + i]];
                        same      = same && key[i] == pv;
                        key[i]    = pv;
                    }
                    stale = same ? 0 : 1;
                }
                dStale[id[0]] = stale;
                for (uint32_t fi = 0; fi < m.nfragment; fi++)
                {
                    dStaleF[m.firstFragment + fi] = stale;
                }
            });
        }
        sys->acmKeysValid_ = true;
    }
    else
    {
        queue->memset(dStale, 1, std::max<size_t>(sys->nacmMolecule_, 1));
        queue->memset(dStaleF, 1, std::max<size_t>(sys->nacmFragment_, 1));
        sys->acmKeysValid_ = false;
    }
    auto     dCh  = sys->chargesChanged_;
    auto     dM   = sys->acmMolecules_;
    auto     dF   = sys->acmFragments_;
    auto     dA   = sys->acmParticles_;
    auto     dBd  = sys->acmBonds_;
    auto     dS   = sys->acmSymmetry_;
    auto     dV   = sys->acmValues_;
    auto     dX   = sys->acmX_;
    auto     dPV  = sys->acmParticleValues_;
    auto     dBV  = sys->acmBondValues_;
    auto     dBF  = sys->acmBondFactors_;
    auto     dFV  = sys->acmFixedValues_;
    auto     dAs  = sys->acmAssigned_;
    auto     dQm  = sys->acmCharges_;
    auto     dDn  = sys->acmDone_;
    auto     dW   = sys->acmWork_;
    auto     dWS  = sys->acmWorkStart_;
    auto     dOrd = sys->acmOrder_;
    auto     dB   = sys->blocks_;
    auto     dQ   = sys->charges_;
    bool     gauss = sys->acmGaussian_;
    bool     slater = sys->acmSlater_;
    double   coul  = sys->acmCoulomb_;
    double   ev    = sys->acmElectronVolt_;
    // The charges as uploaded
    auto dAI = sys->acmAtomItems_;
    if (sys->acmSplit_)
    {
        queue->parallel_for(sycl::range<1>(sys->nacmAtomItem_), [=](sycl::id<1> id)
        {
            const AcmAtomItem &it = dAI[id[0]];
            if (!dStale[it.molecule])
            {
                return;
            }
            const AcmFragment &f = dF[it.fragment];
            dQm[dM[it.molecule].firstAtom + f.atomStart + it.atom] = dQ[4*(dB[f.block].atomOffset + it.atom)];
        });
    }
    else
    {
        queue->parallel_for(sycl::range<1>(sys->nacmMolecule_), [=](sycl::id<1> id)
        {
            const AcmMolecule &m  = dM[id[0]];
            if (!dStale[id[0]])
            {
                return;
            }
            for (uint32_t fi = 0; fi < m.nfragment; fi++)
            {
                const AcmFragment &f   = dF[m.firstFragment + fi];
                uint64_t           off = dB[f.block].atomOffset;
                for (uint32_t a = 0; a < f.natom; a++)
                {
                    dQm[m.firstAtom + f.atomStart + a] = dQ[4*(off + a)];
                }
            }
        });
    }
    // Where the elimination is, see System::acmSqeMemory_
    const uint32_t maxNb  = sys->acmMaxBond_;
    const int      sqeMem = sys->acmSqeMemory_;
    const size_t   nlocal = static_cast<size_t>(maxNb)*maxNb + 3*maxNb;
    const auto     nfrag  = static_cast<uint32_t>(sys->nacmFragment_);
    const uint32_t group  = sys->acmGroup_;
    // The elimination of each stale fragment, with the matrix of the bonds
    // and the vectors in lmemP if not nullptr, otherwise in the work space,
    // and the reductions over the work-group in redV and redI if not
    // nullptr, otherwise after the work space of the fragment
    auto sqe = [=](sycl::nd_item<1> it, double *lmemP, double *redV, uint32_t *redI)
    {
        auto               g   = it.get_group();
        uint32_t           lid = it.get_local_id(0);
        const uint32_t     G   = group;
        uint32_t           fg  = dOrd[it.get_group(0)];
        const AcmFragment &f   = dF[fg];
        uint32_t           n   = f.nacm, nb = f.nbond;
        if (n == 0 || !dStaleF[fg])
        {
            return;
        }
        // The values of the parameters, zero if there are none
        auto value = [dV](uint32_t v) { return v == noValue ? 0.0 : dV[v]; };
        const double   *xa  = dX + 3*f.firstAcm;
        const uint32_t *pv  = dPV + 3*f.firstAcm;
        const uint32_t *bv  = dBV + 2*f.firstBond;
        const double   *bf  = dBF + f.firstBond;
        const uint32_t *bd  = dBd + 2*f.firstBond;
        double         *J   = dW + dWS[fg];
        double         *L   = J + n*n;
        double         *rhs = L + nb*nb;
        double         *sol = rhs + nb;
        double         *prm = sol + nb;
        double         *cc  = prm + nb;
        if (lmemP)
        {
            L   = lmemP;
            rhs = L + nb*nb;
            sol = rhs + nb;
            prm = sol + nb;
        }
        /* The largest of the values of the work items, and of the work
         * items with that value the lowest index, which is that of the
         * largest of the values of all if each work item gives its first
         * largest in the order of the indices. Equal values give the
         * lowest index, and none of the values is NaN, as fmax and the
         * comparisons that give them skip those.
         */
        // In local memory, or after the work space of the fragment
        double   *rv = redV ? redV : cc + n;
        uint32_t *ri = redI ? redI : reinterpret_cast<uint32_t *>(cc + n + G);
        // As a tree: the pick does not depend on the order of the pairs
        auto groupPick = [&](double v, uint32_t index, uint32_t *pick)
        {
            rv[lid] = v;
            ri[lid] = index;
            sycl::group_barrier(g);
            for (uint32_t s = 1; s < G; s *= 2)
            {
                if (lid % (2*s) == 0 && lid + s < G)
                {
                    double   vt = rv[lid + s];
                    uint32_t pt = ri[lid + s];
                    if (vt > rv[lid] || (vt == rv[lid] && pt < ri[lid]))
                    {
                        rv[lid] = vt;
                        ri[lid] = pt;
                    }
                }
                sycl::group_barrier(g);
            }
            double r = rv[0];
            *pick    = ri[0];
            // Before rv and ri are written again
            sycl::group_barrier(g);
            return r;
        };
        // As solveSQE
        double qfixed = f.qtotal;
        for (uint32_t k = 0; k < f.nfixed; k++)
        {
            qfixed -= value(dFV[f.firstFixed + k]);
        }
        // The part of a fixed charge that an ACM particle holds, see AcmAssigned
        const AcmAssigned *as = dAs + f.firstAssigned;
        auto assigned = [&value](const AcmAssigned &e)
        {
            double w = e.constant;
            for (int m = 0; m < 3; m++)
            {
                w += e.factor[m]*value(e.param[m]);
            }
            return w*value(e.charge);
        };
        // Only the fixed charges that no ACM particle holds are taken from all
        for (uint32_t k = 0; k < f.nassigned; k++)
        {
            qfixed += assigned(as[k]);
        }
        double qshift = qfixed/n;
        for (uint32_t idx = lid; idx < n*n; idx += G)
        {
            uint32_t i = idx/n, j = idx % n;
            if (i == j)
            {
                double j0 = value(pv[3*i+1]);
                J[idx]    = j0 > 0 ? j0 : 0;
                continue;
            }
            // The distance as the processor computes it, in single precision
            float dx[3], r2 = 0;
            for (int d = 0; d < 3; d++)
            {
                dx[d] = static_cast<float>(xa[3*i+d]) - static_cast<float>(xa[3*j+d]);
                r2   += dx[d]*dx[d];
            }
            double r    = sycl::sqrt(r2);
            double eTot = gauss ? coulombGG(r, value(pv[3*i+2]), value(pv[3*j+2])) :
                (slater ? slaterCoulomb<SyclMath>(r, value(pv[3*i+2]), value(pv[3*j+2])) : 1.0/r);
            J[idx]      = 0.5*((coul*eTot)/ev);
        }
        sycl::group_barrier(g);
        for (uint32_t idx = lid; idx < nb*nb; idx += G)
        {
            uint32_t b  = idx/nb, c = idx % nb;
            uint32_t ai = bd[2*b], aj = bd[2*b+1], ak = bd[2*c], al = bd[2*c+1];
            double   v  = J[ai*n+ak] - J[ai*n+al] - J[aj*n+ak] + J[aj*n+al];
            if (b == c)
            {
                v += value(bv[2*b+1]);
            }
            L[idx] = v;
        }
        double qcorr = (1.0*f.qtotal)/n;
        for (uint32_t i = lid; i < n; i += G)
        {
            double c = value(pv[3*i]);
            for (uint32_t b = 0; b < nb; b++)
            {
                double dchi = value(bv[2*b])*bf[b];
                if (i == bd[2*b])
                {
                    c += dchi;
                }
                else if (i == bd[2*b+1])
                {
                    c -= dchi;
                }
            }
            for (uint32_t l = 0; l < n; l++)
            {
                c += J[i*n+l]*qcorr;
            }
            cc[i] = c;
        }
        sycl::group_barrier(g);
        for (uint32_t b = lid; b < nb; b += G)
        {
            rhs[b] = cc[bd[2*b+1]] - cc[bd[2*b]];
            prm[b] = b;
        }
        // Gaussian elimination with complete pivoting, as solveLinear. The
        // largest element of the matrix left, the first in the order of the
        // rows if equal, is searched for while it is made, and that of the
        // whole matrix is the largest of all
        double   best = 0;
        uint32_t bi   = 0xffffffff;
        for (uint32_t idx = lid; idx < nb*nb; idx += G)
        {
            double v = sycl::fabs(L[idx]);
            if (v > best)
            {
                best = v;
                bi   = idx;
            }
        }
        double   amax = 0;
        uint32_t rank = nb;
        for (uint32_t k = 0; k < nb; k++)
        {
            uint32_t pick  = 0xffffffff;
            double   gbest = groupPick(best, bi, &pick);
            if (k == 0)
            {
                amax = gbest;
            }
            if (gbest <= 1e-13*amax || gbest == 0)
            {
                rank = k;
                break;
            }
            uint32_t p = pick/nb, q = pick % nb;
            if (p != k)
            {
                for (uint32_t j = lid; j < nb; j += G)
                {
                    double t = L[k*nb+j]; L[k*nb+j] = L[p*nb+j]; L[p*nb+j] = t;
                }
                if (lid == 0)
                {
                    double t = rhs[k]; rhs[k] = rhs[p]; rhs[p] = t;
                }
            }
            sycl::group_barrier(g);
            if (q != k)
            {
                for (uint32_t i = lid; i < nb; i += G)
                {
                    double t = L[i*nb+k]; L[i*nb+k] = L[i*nb+q]; L[i*nb+q] = t;
                }
                if (lid == 0)
                {
                    double t = prm[k]; prm[k] = prm[q]; prm[q] = t;
                }
            }
            sycl::group_barrier(g);
            // The rows below the pivot, without its column, which is not
            // used again, and the search of the next pivot; the factor of a
            // row as it would be stored
            const double   piv = L[k*nb+k];
            const uint32_t m   = nb - k - 1;
            best = 0;
            bi   = 0xffffffff;
            for (uint32_t idx = lid; idx < m*m; idx += G)
            {
                uint32_t i   = k + 1 + idx/m, j = k + 1 + idx % m;
                double   fac = L[i*nb+k]/piv;
                L[i*nb+j]   -= fac*L[k*nb+j];
                double   v   = sycl::fabs(L[i*nb+j]);
                if (v > best)
                {
                    best = v;
                    bi   = i*nb + j;
                }
            }
            for (uint32_t i = k+1+lid; i < nb; i += G)
            {
                double fac = L[i*nb+k]/piv;
                rhs[i]    -= fac*rhs[k];
            }
            // groupPick waits for all work items before the next step
        }
        sycl::group_barrier(g);
        if (lid == 0)
        {
            for (uint32_t k = rank; k < nb; k++)
            {
                rhs[k] = 0;
            }
            for (uint32_t kk = rank; kk > 0; kk--)
            {
                uint32_t k = kk - 1;
                double   v = rhs[k];
                for (uint32_t j = k+1; j < rank; j++)
                {
                    v -= L[k*nb+j]*rhs[j];
                }
                rhs[k] = v/L[k*nb+k];
            }
            for (uint32_t k = 0; k < nb; k++)
            {
                sol[static_cast<uint32_t>(prm[k])] = rhs[k];
            }
        }
        sycl::group_barrier(g);
        for (uint32_t i = lid; i < n; i += G)
        {
            double q = 0;
            for (uint32_t b = 0; b < nb; b++)
            {
                if (bd[2*b] == i)
                {
                    q += sol[b];
                }
                else if (bd[2*b+1] == i)
                {
                    q -= sol[b];
                }
            }
            // The SQE gives the net charge of the particle, that holds its fixed charges
            double qa = 0;
            for (uint32_t k = 0; k < f.nassigned; k++)
            {
                if (as[k].acm == i)
                {
                    qa += assigned(as[k]);
                }
            }
            dQm[f.moleculeAtom + f.atomStart + dA[f.firstAcm + i]] = q + qshift - qa;
        }
    };
    const sycl::nd_range<1> sqeRange(static_cast<size_t>(nfrag)*group, group);
    if (sqeMem == 0)
    {
        // No local memory, see System::acmSqeMemory_
        queue->parallel_for(sqeRange, [=](sycl::nd_item<1> it)
        {
            sqe(it, nullptr, nullptr, nullptr);
        });
    }
    else
    {
        queue->submit([&](sycl::handler &h)
        {
            sycl::local_accessor<double, 1>   lmem(sycl::range<1>(sqeMem == 2 ? nlocal : 1), h);
            sycl::local_accessor<double, 1>   lred(sycl::range<1>(group), h);
            sycl::local_accessor<uint32_t, 1> lpick(sycl::range<1>(group), h);
            const bool                        all = sqeMem == 2;
            h.parallel_for(sqeRange, [=](sycl::nd_item<1> it)
            {
                sqe(it, all ? &lmem[0] : nullptr, &lred[0], &lpick[0]);
            });
        });
    }
    if (sys->acmSplit_)
    {
        // As apply_symmetrized_charges: the average of each class, summed
        // in the order of its particles
        auto dSC = sys->acmSymClasses_;
        auto dSA = sys->acmSymAtoms_;
        if (sys->nacmSymClass_ > 0)
        {
            queue->parallel_for(sycl::range<1>(sys->nacmSymClass_), [=](sycl::id<1> id)
            {
                const AcmSymClass &c = dSC[id[0]];
                if (!dStale[c.molecule])
                {
                    return;
                }
                const uint32_t *atoms = dSA + c.first;
                double          qsum  = dQm[atoms[0]];
                for (uint32_t k = 1; k < c.n; k++)
                {
                    qsum += dQm[atoms[k]];
                }
                int    nrq   = c.n;
                double qaver = qsum/nrq;
                for (uint32_t k = 0; k < c.n; k++)
                {
                    dQm[atoms[k]] = qaver;
                }
            });
        }
        // The charges to the blocks whose charges are not those from
        // before, see System::chargesChanged_
        queue->parallel_for(sycl::range<1>(sys->nacmAtomItem_), [=](sycl::id<1> id)
        {
            const AcmAtomItem &it = dAI[id[0]];
            if (!dStale[it.molecule])
            {
                return;
            }
            const AcmMolecule &m     = dM[it.molecule];
            const AcmFragment &f     = dF[it.fragment];
            double             q     = dQm[m.firstAtom + f.atomStart + it.atom];
            const auto         store = [dQ, dB, dCh](uint32_t block, uint32_t atom, double q)
            {
                double &old = dQ[4*(dB[block].atomOffset + atom)];
                if (old != q)
                {
                    // Each work item that writes, writes the same
                    dCh[block] = 1;
                }
                old = q;
            };
            store(f.block, it.atom, q);
            if (m.dimerBlock != noBlock)
            {
                store(m.dimerBlock, f.atomStart + it.atom, q);
            }
            if (m.multipoleBlock != noBlock)
            {
                store(m.multipoleBlock, f.atomStart + it.atom, q);
            }
        });
    }
    else
    {
        queue->parallel_for(sycl::range<1>(sys->nacmMolecule_), [=](sycl::id<1> id)
        {
            const AcmMolecule &m  = dM[id[0]];
            double            *qm = dQm + m.firstAtom;
            if (!dStale[id[0]])
            {
                return;
            }
            // As apply_symmetrized_charges
            const int32_t *sym  = dS + m.firstAtom;
            char          *done = dDn + m.firstAtom;
            for (uint32_t i = 0; i < m.natom; i++)
            {
                done[i] = 0;
            }
            for (uint32_t i = 0; i < m.natom; i++)
            {
                if (done[i])
                {
                    continue;
                }
                double qsum = qm[i];
                int    nrq  = 1;
                for (uint32_t j = i+1; j < m.natom; j++)
                {
                    if (sym[j] == sym[i])
                    {
                        qsum += qm[j];
                        nrq++;
                    }
                }
                if (nrq > 1)
                {
                    double qaver = qsum/nrq;
                    for (uint32_t j = 0; j < m.natom; j++)
                    {
                        if (sym[j] == sym[i])
                        {
                            qm[j]   = qaver;
                            done[j] = 1;
                        }
                    }
                }
                done[i] = 1;
            }
            for (uint32_t fi = 0; fi < m.nfragment; fi++)
            {
                const AcmFragment &f   = dF[m.firstFragment + fi];
                // The blocks whose charges are not those from before, see System::chargesChanged_
                const auto store = [dQ, dB, dCh](uint32_t block, uint32_t atom, double q)
                {
                    double &old = dQ[4*(dB[block].atomOffset + atom)];
                    if (old != q)
                    {
                        dCh[block] = 1;
                    }
                    old = q;
                };
                for (uint32_t a = 0; a < f.natom; a++)
                {
                    double q = qm[f.atomStart + a];
                    store(f.block, a, q);
                    if (m.dimerBlock != noBlock)
                    {
                        store(m.dimerBlock, f.atomStart + a, q);
                    }
                    if (m.multipoleBlock != noBlock)
                    {
                        store(m.multipoleBlock, f.atomStart + a, q);
                    }
                }
            }
        });
    }
}

void createAcm(System *sys, const AcmSystem &acm)
{
    acmInputChanged(sys);
    sys->acmKeysReady_ = false;
    sys->release(sys->acmStale_);
    sys->release(sys->acmStaleFragment_);
    sys->acmMoleculesHost_.assign(acm.molecules, acm.molecules + acm.nmolecule);
    sys->acmFragmentsHost_.assign(acm.fragments, acm.fragments + acm.nfragment);
    sys->nacmMolecule_   = acm.nmolecule;
    sys->nacm_           = acm.nacm;
    sys->nacmBond_       = acm.nbond;
    sys->nacmFragment_   = acm.nfragment;
    sys->acmGaussian_    = acm.gaussian;
    sys->acmSlater_      = acm.slater && !acm.gaussian;
    sys->acmCoulomb_     = acm.coulomb;
    sys->acmElectronVolt_ = acm.electronVolt;
    uint32_t natom = 0;
    for (size_t m = 0; m < acm.nmolecule; m++)
    {
        natom = std::max(natom, acm.molecules[m].firstAtom + acm.molecules[m].natom);
    }
    sys->nacmAtom_ = natom;
    std::vector<uint64_t> workStart;
    uint64_t              nwork = 0;
    sys->acmMaxBond_ = 0;
    for (size_t f = 0; f < acm.nfragment; f++)
    {
        const auto &fr = acm.fragments[f];
        sys->acmMaxBond_ = std::max(sys->acmMaxBond_, fr.nbond);
        workStart.push_back(nwork);
        // The matrices and vectors, and the reductions over the work-group
        // if they are not in local memory, see System::acmSqeMemory_ and acmGroup_
        nwork += fr.nacm*fr.nacm + fr.nbond*fr.nbond + 3*fr.nbond + fr.nacm + 2*acmGroupSize;
    }
    sys->acmGroup_     = std::min(sys->shellGroup_, acmGroupSize);
    // The costliest fragments first, about the elimination and the matrix of
    // the particles, equal ones in their order, see System::acmOrder_
    std::vector<uint32_t> order(acm.nfragment);
    std::iota(order.begin(), order.end(), 0);
    if (std::getenv("ACT_NO_GPU_SQE_ORDER") == nullptr)
    {
        auto cost = [&acm](uint32_t f)
        {
            const auto &fr = acm.fragments[f];
            return static_cast<uint64_t>(fr.nbond)*fr.nbond*fr.nbond + 3*static_cast<uint64_t>(fr.nacm)*fr.nacm;
        };
        std::stable_sort(order.begin(), order.end(), [&cost](uint32_t a, uint32_t b) { return cost(a) > cost(b); });
    }
    sys->acmSqeMemory_ = 1;
    if (std::getenv("ACT_NO_GPU_SQE_LOCAL"))
    {
        sys->acmSqeMemory_ = 0;
    }
    if (std::getenv("ACT_GPU_SQE_LOCAL_ALL"))
    {
        bool fits = (static_cast<size_t>(sys->acmMaxBond_)*sys->acmMaxBond_ + 3*sys->acmMaxBond_)*sizeof(double) <=
            acmSqeLocalBytes;
        sys->acmSqeMemory_ = fits ? 2 : 1;
    }
    if (std::getenv("ACT_GPU_SYSTEM_INFO"))
    {
        uint32_t maxAcm = 0;
        for (size_t f = 0; f < acm.nfragment; f++)
        {
            maxAcm = std::max(maxAcm, acm.fragments[f].nacm);
        }
        fprintf(stderr, "GPU system: charge generation of %zu molecules, %zu fragments, at most %u particles and "
                "%u bonds, elimination in %s\n", acm.nmolecule, acm.nfragment, maxAcm, sys->acmMaxBond_,
                sys->acmSqeMemory_ == 2 ? "local memory" :
                (sys->acmSqeMemory_ == 1 ? "global memory, reductions in local memory" : "global memory"));
        if (acm.nfragment > 0)
        {
            std::vector<uint32_t> nbond;
            for (size_t f = 0; f < acm.nfragment; f++)
            {
                nbond.push_back(acm.fragments[f].nbond);
            }
            std::sort(nbond.begin(), nbond.end());
            fprintf(stderr, "GPU system: bonds per fragment median %u, 90%% %u, max %u, %s\n",
                    nbond[nbond.size()/2], nbond[(nbond.size()*9)/10], nbond.back(),
                    std::getenv("ACT_NO_GPU_SQE_ORDER") ? "in their order" : "the costliest first");
        }
    }
    sys->acmMolecules_ = sys->allocate<AcmMolecule>(acm.nmolecule);
    sys->acmFragments_ = sys->allocate<AcmFragment>(acm.nfragment);
    sys->acmParticles_ = sys->allocate<uint32_t>(acm.nacm);
    sys->acmBonds_     = sys->allocate<uint32_t>(2*acm.nbond);
    sys->acmSymmetry_  = sys->allocate<int32_t>(natom);
    sys->nacmValue_         = acm.nvalue;
    sys->acmValues_         = sys->allocate<double>(acm.nvalue);
    sys->acmX_              = sys->allocate<double>(3*acm.nacm);
    sys->acmParticleValues_ = sys->allocate<uint32_t>(3*acm.nacm);
    sys->acmBondValues_     = sys->allocate<uint32_t>(2*acm.nbond);
    sys->acmBondFactors_    = sys->allocate<double>(acm.nbond);
    sys->acmFixedValues_    = sys->allocate<uint32_t>(acm.nfixed);
    sys->acmAssigned_       = sys->allocate<AcmAssigned>(std::max<size_t>(acm.nassigned, 1));
    sys->upload(sys->acmX_, acm.x, 3*acm.nacm);
    sys->upload(sys->acmParticleValues_, acm.particleValues, 3*acm.nacm);
    sys->upload(sys->acmBondValues_, acm.bondValues, 2*acm.nbond);
    sys->upload(sys->acmBondFactors_, acm.bondFactors, acm.nbond);
    sys->upload(sys->acmFixedValues_, acm.fixedValues, acm.nfixed);
    if (acm.nassigned > 0)
    {
        sys->upload(sys->acmAssigned_, acm.assigned, acm.nassigned);
    }
    sys->acmCharges_   = sys->allocate<double>(natom);
    sys->acmDone_      = sys->allocate<char>(natom);
    sys->acmWork_      = sys->allocate<double>(nwork);
    sys->acmWorkStart_ = sys->allocate<uint64_t>(workStart.size());
    sys->upload(sys->acmMolecules_, acm.molecules, acm.nmolecule);
    sys->upload(sys->acmFragments_, acm.fragments, acm.nfragment);
    sys->upload(sys->acmParticles_, acm.acmParticles, acm.nacm);
    sys->upload(sys->acmBonds_, acm.bonds, 2*acm.nbond);
    sys->upload(sys->acmSymmetry_, acm.symmetry, natom);
    sys->upload(sys->acmWorkStart_, workStart.data(), workStart.size());
    sys->release(sys->acmOrder_);
    sys->acmOrder_ = sys->allocate<uint32_t>(acm.nfragment);
    if (acm.nfragment > 0)
    {
        sys->upload(sys->acmOrder_, order.data(), acm.nfragment);
    }
    // The work items outside the SQE, see System::acmSplit_
    sys->release(sys->acmFragmentMolecule_);
    sys->release(sys->acmAtomItems_);
    sys->release(sys->acmSymClasses_);
    sys->release(sys->acmSymAtoms_);
    sys->acmSplit_ = std::getenv("ACT_NO_GPU_CHARGE_SPLIT") == nullptr;
    if (sys->acmSplit_)
    {
        std::vector<uint32_t>    fragmentMolecule(acm.nfragment, 0);
        std::vector<AcmAtomItem> atomItems;
        std::vector<AcmSymClass> symClasses;
        std::vector<uint32_t>    symAtoms;
        for (uint32_t m = 0; m < acm.nmolecule; m++)
        {
            const auto &mol = acm.molecules[m];
            for (uint32_t fi = 0; fi < mol.nfragment; fi++)
            {
                uint32_t f = mol.firstFragment + fi;
                fragmentMolecule[f] = m;
                for (uint32_t a = 0; a < acm.fragments[f].natom; a++)
                {
                    atomItems.push_back({ m, f, a });
                }
            }
            // The classes in the order of their first particle, each with
            // its particles in order, as apply_symmetrized_charges sums them
            std::map<int32_t, std::vector<uint32_t>> classes;
            std::vector<int32_t>                     order;
            for (uint32_t i = 0; i < mol.natom; i++)
            {
                int32_t s = acm.symmetry[mol.firstAtom + i];
                if (classes.find(s) == classes.end())
                {
                    order.push_back(s);
                }
                classes[s].push_back(mol.firstAtom + i);
            }
            for (int32_t s : order)
            {
                const auto &members = classes[s];
                if (members.size() > 1)
                {
                    symClasses.push_back({ m, static_cast<uint32_t>(symAtoms.size()),
                                           static_cast<uint32_t>(members.size()) });
                    symAtoms.insert(symAtoms.end(), members.begin(), members.end());
                }
            }
        }
        sys->nacmAtomItem_        = atomItems.size();
        sys->nacmSymClass_        = symClasses.size();
        sys->acmFragmentMolecule_ = sys->allocate<uint32_t>(fragmentMolecule.size());
        sys->acmAtomItems_        = sys->allocate<AcmAtomItem>(atomItems.size());
        sys->acmSymClasses_       = sys->allocate<AcmSymClass>(symClasses.size());
        sys->acmSymAtoms_         = sys->allocate<uint32_t>(symAtoms.size());
        sys->upload(sys->acmFragmentMolecule_, fragmentMolecule.data(), fragmentMolecule.size());
        sys->upload(sys->acmAtomItems_, atomItems.data(), atomItems.size());
        sys->upload(sys->acmSymClasses_, symClasses.data(), symClasses.size());
        sys->upload(sys->acmSymAtoms_, symAtoms.data(), symAtoms.size());
    }
    sys->queue_->wait_and_throw();
}

void downloadAcmCharges(System *sys, double *charges)
{
    sys->queue_->memcpy(charges, sys->acmCharges_, sys->nacmAtom_*sizeof(double));
    sys->queue_->wait_and_throw();
}

void updateAcm(System *sys, const double *values)
{
    sys->upload(sys->acmValues_, values, sys->nacmValue_);
    sys->acmChanged_ = true;
    acmInputChanged(sys);
}

void createChargeRecipes(System *sys, const ChargeRecipe *charges, size_t n)
{
    sys->release(sys->chargeRecipes_);
    sys->nchargeRecipe_ = n;
    sys->chargeRecipes_ = sys->allocate<ChargeRecipe>(std::max<size_t>(n, 1));
    sys->upload(sys->chargeRecipes_, charges, n);
    // The block of each, see System::chargesChanged_
    std::vector<uint32_t> block(std::max<size_t>(n, 1), 0);
    for (size_t i = 0; i < n; i++)
    {
        block[i] = findRange(sys->blocksHost_.data(), static_cast<uint32_t>(sys->blocksHost_.size()),
                             charges[i].position/4, &DeviceSystemBlock::atomOffset);
    }
    sys->release(sys->chargeRecipeBlock_);
    sys->chargeRecipeBlock_ = sys->allocate<uint32_t>(block.size());
    sys->upload(sys->chargeRecipeBlock_, block.data(), block.size());
    sys->queue_->wait_and_throw();
    acmInputChanged(sys);
    sys->chargeRecipesDue_ = true;
    sys->chargeSlotUsedHost_.clear();
    for (size_t i = 0; i < n; i++)
    {
        if (charges[i].slot < 0)
        {
            continue;
        }
        size_t slot = static_cast<size_t>(charges[i].slot);
        if (slot >= sys->chargeSlotUsedHost_.size())
        {
            sys->chargeSlotUsedHost_.resize(slot + 1, 0);
        }
        sys->chargeSlotUsedHost_[slot] = 1;
    }
}

/*! \brief Write the fixed parts of the charges from the values, see createChargeRecipes
 * \param[in] sys The system
 */
static void computeChargeRecipes(System *sys)
{
    sys->chargesMaybe_     = true;
    sys->chargeRecipesDue_ = false;
    uint64_t nv  = sys->nrecipeValue_;
    auto     dC  = sys->chargeRecipes_;
    auto     dF  = sys->recipeFactors_;
    auto     dV  = sys->recipeValues_;
    auto     dQ  = sys->charges_;
    auto     dCh = sys->chargesChanged_;
    auto     dCB = sys->chargeRecipeBlock_;
    sys->queue_->parallel_for(sycl::range<1>(sys->nchargeRecipe_), [=](sycl::id<1> id)
    {
        const ChargeRecipe &cr = dC[id[0]];
        double              v  = dV[cr.replica*nv + cr.slot];
        // As ForceFieldParameter::internalValue, see ParameterRecipes::slot
        double              q  = cr.internal ? v*dF[cr.slot] : v;
        if (dQ[cr.position] != q)
        {
            dCh[dCB[id[0]]] = 1;
        }
        dQ[cr.position] = q;
    });
}

void createAcmVsites(System *sys, const int64_t *x, const uint32_t *vsiteStart,
                     const AcmVsite *vsites, size_t nvsite)
{
    sys->release(sys->acmRefX_);
    sys->release(sys->acmVsiteStart_);
    sys->release(sys->acmVsites_);
    sys->nacmVsite_     = nvsite;
    sys->acmRefX_       = sys->allocate<int64_t>(std::max<size_t>(3*sys->nacmAtom_, 1));
    sys->acmVsiteStart_ = sys->allocate<uint32_t>(sys->nacmMolecule_ + 1);
    sys->acmVsites_     = sys->allocate<AcmVsite>(std::max<size_t>(nvsite, 1));
    sys->upload(sys->acmRefX_, x, 3*sys->nacmAtom_);
    sys->upload(sys->acmVsiteStart_, vsiteStart, sys->nacmMolecule_ + 1);
    sys->upload(sys->acmVsites_, vsites, nvsite);
    sys->queue_->wait_and_throw();
    sys->acmVsitesChanged_ = true;
    acmInputChanged(sys);
}

void acmVsitesChanged(System *sys)
{
    sys->acmVsitesChanged_ = true;
    acmInputChanged(sys);
}

void acmChargesChanged(System *sys)
{
    sys->acmChanged_ = true;
    acmInputChanged(sys);
}

void updateAcmCoordinates(System *sys, const double *x)
{
    sys->upload(sys->acmX_, x, 3*sys->nacm_);
    sys->acmChanged_ = true;
    acmInputChanged(sys);
}

void downloadCharges(System *sys, double *charges)
{
    sys->queue_->memcpy(charges, sys->charges_, 4*sys->ncharge_*sizeof(double));
    sys->queue_->wait_and_throw();
}

void createRowRecipes(System *sys, const SetRecipe *recipes, size_t nset, const RowRecipe *rows, size_t nrow,
                      const double *factors, size_t nvalue, size_t nreplica)
{
    sys->release(sys->recipes_);
    sys->release(sys->rowRecipes_);
    sys->release(sys->recipeFactors_);
    sys->release(sys->recipeValues_);
    sys->release(sys->setValues_);
    sys->release(sys->setRowStart_);
    sys->release(sys->setChanged_);
    sys->release(sys->changedSets_);
    sys->release(sys->changedSetHint_);
    sys->release(sys->changedSetCount_);
    sys->release(sys->changedSetStart_);
    sys->nset_           = nset;
    sys->nrowRecipe_     = nrow;
    sys->nrecipeValue_   = nvalue;
    sys->nrecipeReplica_ = nreplica;
    sys->recipes_        = sys->allocate<SetRecipe>(std::max<size_t>(nset, 1));
    sys->rowRecipes_     = sys->allocate<RowRecipe>(std::max<size_t>(nrow, 1));
    sys->recipeFactors_  = sys->allocate<double>(std::max<size_t>(nvalue, 1));
    sys->recipeValues_   = sys->allocate<double>(std::max<size_t>(nvalue*nreplica, 1));
    sys->setValues_      = sys->allocate<double>(std::max<size_t>(maxSetParameters*nset*nreplica, 1));
    sys->upload(sys->recipes_, recipes, nset);
    sys->upload(sys->recipeFactors_, factors, nvalue);
    // The recipes by set, those of Polarization last, see System::setRowStart_;
    // the ranges are counted with 32 bits, see compactRanges
    const uint64_t nsr  = static_cast<uint64_t>(nset)*nreplica;
    const bool     skip = nrow > 0 && nsr + 1 < std::numeric_limits<uint32_t>::max() &&
        !std::getenv("ACT_NO_GPU_ROW_SKIP");
    if (skip)
    {
        const auto range = [nset, nsr](const RowRecipe &r) -> uint64_t
        {
            return r.charge >= 0 ? nsr : r.replica*static_cast<uint64_t>(nset) + r.set;
        };
        std::vector<uint64_t> start(nsr + 2, 0);
        for (size_t i = 0; i < nrow; i++)
        {
            start[range(rows[i]) + 1]++;
        }
        for (uint64_t k = 0; k < nsr + 1; k++)
        {
            start[k + 1] += start[k];
        }
        std::vector<uint64_t>  next(start.begin(), start.end() - 1);
        std::vector<RowRecipe> sorted(nrow);
        for (size_t i = 0; i < nrow; i++)
        {
            sorted[next[range(rows[i])]++] = rows[i];
        }
        sys->setRowStart_     = sys->allocate<uint64_t>(nsr + 2);
        sys->setChanged_      = sys->allocate<char>(std::max<uint64_t>(nsr, 1));
        sys->changedSets_     = sys->allocate<uint32_t>(nsr + 1);
        sys->changedSetHint_  = sys->allocate<uint32_t>(nrow/wavefrontSize + 1);
        sys->changedSetCount_ = sys->allocate<uint32_t>(compactSpaceSize(nsr + 1));
        sys->changedSetStart_ = sys->allocate<uint64_t>(nsr + 2);
        sys->upload(sys->rowRecipes_, sorted.data(), nrow);
        sys->upload(sys->setRowStart_, start.data(), nsr + 2);
        // The local vectors are gone after this function
        sys->queue_->wait_and_throw();
    }
    else
    {
        sys->upload(sys->rowRecipes_, rows, nrow);
    }
    sys->queue_->wait_and_throw();
    sys->recipeValuesChanged_ = false;
    sys->rowsAll_             = true;
}

void createShellVsiteRecipes(System *sys, const ShellRecipe *shells, size_t nshell,
                             const VsiteRecipe *vsites, size_t nvsite)
{
    sys->release(sys->shellRecipes_);
    sys->release(sys->vsiteRecipes_);
    sys->nshellRecipe_ = nshell;
    sys->nvsiteRecipe_ = nvsite;
    sys->shellRecipes_ = sys->allocate<ShellRecipe>(std::max<size_t>(nshell, 1));
    sys->vsiteRecipes_ = sys->allocate<VsiteRecipe>(std::max<size_t>(nvsite, 1));
    sys->upload(sys->shellRecipes_, shells, nshell);
    sys->upload(sys->vsiteRecipes_, vsites, nvsite);
    sys->queue_->wait_and_throw();
}

void updateRecipeValues(System *sys, const double *values)
{
    if (sys->nrowRecipe_ == 0)
    {
        return;
    }
    sys->upload(sys->recipeValues_, values, sys->nrecipeValue_*sys->nrecipeReplica_);
    sys->recipeValuesChanged_ = true;
    sys->chargeRecipesDue_    = true;
    acmInputChanged(sys);
}

/*! \brief Make the sets of parameters of all replicas from the values, see createRowRecipes
 * \param[in] sys The system
 */
static void computeRecipeSets(System *sys)
{
    uint64_t nset = sys->nset_;
    uint64_t nv   = sys->nrecipeValue_;
    auto     dR   = sys->recipes_;
    auto     dF   = sys->recipeFactors_;
    auto     dV   = sys->recipeValues_;
    auto     dS   = sys->setValues_;
    auto     dCh  = sys->setChanged_;
    if (nset > 0)
    {
        sys->queue_->parallel_for(sycl::range<1>(nset*sys->nrecipeReplica_), [=](sycl::id<1> id)
        {
            uint64_t w = id[0];
            uint64_t r = w / nset;
            double  *v = dS + maxSetParameters*w;
            double   old[maxSetParameters];
            for (uint32_t k = 0; k < maxSetParameters; k++)
            {
                old[k] = v[k];
            }
            (void) evaluateRecipe<SyclMath>(dR[w - r*nset], dV + r*nv, dF, v);
            if (dCh)
            {
                // Bit by bit, see System::setChanged_
                bool same = true;
                for (uint32_t k = 0; k < maxSetParameters; k++)
                {
                    same = same && sycl::bit_cast<uint64_t>(old[k]) == sycl::bit_cast<uint64_t>(v[k]);
                }
                dCh[w] = same ? 0 : 1;
            }
        });
    }
}

/*! \brief Construct the coordinates of the charge generation, see createAcmVsites
 * One work item per molecule, which constructs its virtual sites in the
 * order of the processor, see constructStrided in forces/vsitehandler.cpp,
 * such that sites built from others are right too.
 * \param[in] sys The system
 */
static void computeAcmCoordinates(System *sys)
{
    auto     dM    = sys->acmMolecules_;
    auto     dF    = sys->acmFragments_;
    auto     dA    = sys->acmParticles_;
    auto     dX    = sys->acmX_;
    auto     dRef  = sys->acmRefX_;
    auto     dVS   = sys->acmVsiteStart_;
    auto     dVs   = sys->acmVsites_;
    auto     dS    = sys->setValues_;
    uint64_t nset  = sys->nset_;
    sys->queue_->parallel_for(sycl::range<1>(sys->nacmMolecule_), [=](sycl::id<1> id)
    {
        const AcmMolecule &m   = dM[id[0]];
        int64_t           *ref = dRef + 3*static_cast<uint64_t>(m.firstAtom);
        for (uint32_t v = dVS[id[0]]; v < dVS[id[0] + 1]; v++)
        {
            const AcmVsite   &av = dVs[v];
            const VsiteEntry &e  = av.entry;
            const double     *p  = dS + maxSetParameters*(av.replica*nset + av.set);
            float             pv[3];
            for (int k = 0; k < 3; k++)
            {
                // As VsiteRecipe
                pv[k] = av.index[k] >= 0 ? static_cast<float>(av.factor[k]*p[av.index[k]]) : e.p[k];
            }
            // As constructVsites
            uint32_t p0      = e.parent[0];
            float    r[3][3] = { { 0, 0, 0 }, { 0, 0, 0 }, { 0, 0, 0 } };
            for (uint32_t k = 1; k < e.nparent; k++)
            {
                for (int d = 0; d < 3; d++)
                {
                    r[k-1][d] = differenceNm(ref[3*e.parent[k]+d], ref[3*p0+d]);
                }
            }
            float xs[3];
            vsitePosition(e.kind, pv, r, xs);
            for (int d = 0; d < 3; d++)
            {
                ref[3*e.site+d] = ref[3*p0+d] + static_cast<int64_t>(sycl::rint(static_cast<double>(xs[d])*coordinateScaleNm));
            }
        }
        // The ACM particles in nm, as Coordinates::toRVec in single precision
        for (uint32_t f = m.firstFragment; f < m.firstFragment + m.nfragment; f++)
        {
            const AcmFragment &fr = dF[f];
            for (uint32_t i = fr.firstAcm; i < fr.firstAcm + fr.nacm; i++)
            {
                const int64_t *c = ref + 3*(fr.atomStart + dA[i]);
                for (int d = 0; d < 3; d++)
                {
                    dX[3*i+d] = static_cast<double>(static_cast<float>(c[d])*static_cast<float>(coordinateUnitNm));
                }
            }
        }
    });
}

/*! \brief Make the rows of the recipes from the sets, see computeRecipeSets
 * The rows as gpuPairEntry and gpuBondedEntry do on the processor, with the
 * charges of the shells as they are on the device, then the moving shells
 * and the virtual sites.
 * \param[in] sys     The system
 * \param[in] coulomb The Coulomb constant
 */
static void computeRecipeRows(System *sys, double coulomb)
{
    auto    *queue = sys->queue_;
    uint64_t nset  = sys->nset_;
    auto     dR    = sys->recipes_;
    auto     dS    = sys->setValues_;
    auto dRR = sys->rowRecipes_;
    auto dT  = sys->tables_;
    auto dQ  = sys->charges_;
    // The lists whose rows change, see System::listDirty_
    auto     dDirty = sys->listDirty_;
    auto     dL     = sys->lists_;
    uint32_t nl     = sys->nlist_;
    if (sys->nrowRecipe_ > 0)
    {
        // Only the rows of the sets that changed and those of Polarization,
        // see System::setChanged_, after all rows once
        const bool     skip = sys->setChanged_ && !sys->rowsAll_;
        const auto     nsr  = static_cast<uint32_t>(nset*sys->nrecipeReplica_);
        auto           dRS  = sys->setRowStart_;
        auto           dCS  = skip ? sys->changedSets_ : nullptr;
        auto           dCSS = sys->changedSetStart_;
        auto           dCSH = sys->changedSetHint_;
        if (skip)
        {
            auto dCh = sys->setChanged_;
            compactRanges(queue, nsr + 1, [=](uint32_t k) -> uint64_t
            {
                return k == nsr || dCh[k] ? dRS[k + 1] - dRS[k] : 0;
            }, sys->changedSetCount_, dCS, dCSS, dCSH, sys->compactStats_ ? sys->compactStats_ + 4 : nullptr);
        }
        queue->parallel_for(sycl::range<1>(sys->nrowRecipe_), [=](sycl::id<1> id)
        {
            uint64_t w = id[0];
            if (dCS)
            {
                if (w >= dCSS[nsr + 1])
                {
                    return;
                }
                uint32_t k = compactRange(dCSS, dCSH, w);
                w += dRS[dCS[k]] - dCSS[k];
            }
            const RowRecipe &rr = dRR[w];
            const double    *p  = dS + maxSetParameters*(rr.replica*nset + rr.set);
            float           *t  = dT + 8*rr.row;
            float            old[8];
            for (int k = 0; k < 8; k++)
            {
                old[k] = t[k];
            }
            if (rr.bonded)
            {
                rows::bondedRow(static_cast<BondedKernel>(rr.kernel), p, dR[rr.set].n, t);
            }
            else
            {
                double q = rr.charge >= 0 ? dQ[rr.charge] : 0.0;
                if (!rows::pairRow(static_cast<PairKernel>(rr.kernel), p, q, coulomb, t))
                {
                    // As stageRows
                    t[7] = 1;
                }
            }
            if (dDirty)
            {
                // Bit by bit, such that a row that stays NaN is not a change
                bool same = true;
                for (int k = 0; k < 8; k++)
                {
                    same = same && sycl::bit_cast<uint32_t>(old[k]) == sycl::bit_cast<uint32_t>(t[k]);
                }
                if (!same)
                {
                    // The list whose table holds the row: the last that starts at or before it
                    dDirty[findRange(dL, nl, rr.row, &DeviceList::tableOffset)] = 1;
                }
            }
        });
        sys->rowsAll_ = false;
    }
    // The force constants of the moving shells, as addShellFragment in forces_simd.cpp
    auto dSR = sys->shellRecipes_;
    auto dMS = sys->movingShells_;
    if (sys->nshellRecipe_ > 0)
    {
        queue->parallel_for(sycl::range<1>(sys->nshellRecipe_), [=](sycl::id<1> id)
        {
            const ShellRecipe &sr    = dSR[id[0]];
            const double      *p     = dS + maxSetParameters*(sr.replica*nset + sr.set);
            double             alpha = p[polALPHA];
            double             q     = dQ[sr.charge];
            MovingShell       &ms    = dMS[sr.shell];
            ms.fcShell = (alpha > 0 && q != 0) ? q*q*coulomb/alpha : 0;
            ms.fcHyper = p[polFCHYPER];
            ms.rHyper  = p[polRHYPER];
        });
    }
    // The parameters of the virtual sites, as gpuVsiteEntry in forces_gpu.cpp
    auto dVR = sys->vsiteRecipes_;
    auto dVS = sys->vsites_;
    if (sys->nvsiteRecipe_ > 0)
    {
        auto dFL = sys->firstListDev_;
        auto dVD = sys->vsiteDirty_;
        queue->parallel_for(sycl::range<1>(sys->nvsiteRecipe_), [=](sycl::id<1> id)
        {
            const VsiteRecipe &vr      = dVR[id[0]];
            const double      *p       = dS + maxSetParameters*(vr.replica*nset + vr.set);
            VsiteEntry        &ve      = dVS[vr.vsite].entry;
            bool               changed = false;
            for (int k = 0; k < 3; k++)
            {
                if (vr.index[k] >= 0)
                {
                    float v = static_cast<float>(vr.factor[k]*p[vr.index[k]]);
                    changed = changed || sycl::bit_cast<uint32_t>(v) != sycl::bit_cast<uint32_t>(ve.p[k]);
                    ve.p[k] = v;
                }
            }
            if (changed && dVD)
            {
                // The site is constructed again, see constructVsites
                dVD[dVS[vr.vsite].block] = 1;
            }
            if (changed && dDirty)
            {
                // The site moves, and with it the energies of all lists of its block
                uint32_t b = dVS[vr.vsite].block;
                for (uint32_t li = dFL[b]; li < dFL[b+1]; li++)
                {
                    dDirty[li] = 1;
                }
            }
        });
    }
    sys->recipeValuesChanged_ = false;
}

void setChargeRows(System *sys, const unsigned char *rows)
{
    sys->release(sys->chargeRows_);
    sys->chargeRows_ = sys->allocate<unsigned char>(2*sys->ncharge_);
    sys->upload(sys->chargeRows_, rows, 2*sys->ncharge_);
    allChargesChanged(sys);
    allListsDirty(sys);
    sys->queue_->wait_and_throw();
}

void updateParameters(System *sys, const float *tables, const double *charges,
                      double coulomb, double epsilonr)
{
    auto *queue = sys->queue_;
    if (tables)
    {
        sys->upload(sys->tables_, tables, 8*sys->ntable_);
        allListsDirty(sys);
        // The rows of the recipes too, see System::rowsAll_
        sys->rowsAll_ = true;
    }
    if (charges)
    {
        sys->upload(sys->charges_, charges, 4*sys->ncharge_);
        allChargesChanged(sys);
        acmInputChanged(sys);
        allListsDirty(sys);
    }
    // The sets of the recipes, of which the coordinates of the charge
    // generation may follow, and the rows after the charges of the shells
    bool recipes = sys->recipeValuesChanged_;
    if (recipes)
    {
        computeRecipeSets(sys);
    }
    if (recipes && sys->nchargeRecipe_ > 0 && sys->chargeRecipesDue_)
    {
        // The charges are generated again if acmChargesChanged says so
        computeChargeRecipes(sys);
    }
    if (recipes && sys->acmVsitesChanged_ && sys->nacmMolecule_ > 0)
    {
        computeAcmCoordinates(sys);
        sys->acmVsitesChanged_ = false;
        sys->acmChanged_       = true;
    }
    generateAcmCharges(sys);
    if (recipes)
    {
        computeRecipeRows(sys, coulomb);
    }
    uint64_t nparam = sys->nparam_;
    if (nparam == 0)
    {
        return;
    }
    // The parameters of Coulomb, from the charges of the particles, of the
    // blocks whose charges changed, see System::chargesChanged_; the other
    // lists without parameter table keep those they were created with
    if (sys->updateAll_)
    {
        allChargesChanged(sys);
    }
    if (!sys->chargesMaybe_)
    {
        // No block has charges that changed, see System::chargesMaybe_
        return;
    }
    uint32_t nl  = sys->nlist_;
    auto     dL  = sys->lists_;
    auto     dB  = sys->blocks_;
    auto     dP  = sys->pairs_;
    auto     dPa = sys->params_;
    auto     dQ  = sys->charges_;
    auto     dR  = sys->chargeRows_;
    auto     dCh = sys->chargesChanged_;
    auto     dHP = sys->hintParam_;
    auto     dDirty = sys->listDirty_;
    // Only the lists of Coulomb of the blocks whose charges changed, see compactRanges
    auto     dPL  = sys->paramList_;
    auto     dPLS = sys->paramListStart_;
    auto     dPLH = sys->paramListHint_;
    if (sys->compact_)
    {
        compactRanges(queue, nl, [=](uint32_t i) -> uint64_t
        {
            const DeviceList &l = dL[i];
            if (!l.ownParams || l.bonded || !chargeKernel(static_cast<PairKernel>(l.kernel)) || !dCh[l.block])
            {
                return 0;
            }
            return l.n;
        }, sys->paramListCount_, dPL, dPLS, dPLH, sys->compactStats_ ? sys->compactStats_ + 6 : nullptr);
    }
    // Over the compacted lists a fixed number of work items, each over the
    // parameters that many apart, see System::paramItems_; each parameter
    // is made by one work item as before
    const uint64_t nitem = dPL ? std::min<uint64_t>(sys->paramItems_, nparam) : nparam;
    queue->parallel_for(sycl::range<1>(nitem), [=](sycl::id<1> id)
    {
        auto parameter = [&](uint64_t w, uint32_t li)
        {
            const DeviceList &l = dL[li];
            if (l.bonded || !chargeKernel(static_cast<PairKernel>(l.kernel)) || !dCh[l.block])
            {
                return;
            }
            if (dDirty && w == l.paramOffset)
            {
                // Its charges changed, see System::listDirty_: one store per list
                dDirty[li] = 1;
            }
            // As gpuPairEntry
            const DevicePair &pe  = dP[l.entryOffset + w - l.paramOffset];
            uint64_t          off = dB[l.block].atomOffset;
            const double     *qi  = dQ + 4*(off + pe.i);
            const double     *qj  = dQ + 4*(off + pe.j);
            float            *p   = dPa + 8*w;
            bool              slater = l.kernel == static_cast<uint32_t>(PairKernel::CoulombSlater);
            for (int a = 0; a < 2; a++)
            {
                for (int c = 0; c < 2; c++)
                {
                    int k     = 2*a + c;
                    p[k]      = static_cast<float>(coulomb*qi[a]*qj[c]/epsilonr);
                    if (!slater)
                    {
                        p[4+k] = static_cast<float>(combinedWidth(qi[2+a], qj[2+c]));
                    }
                }
                if (slater)
                {
                    // The widths of both particles, zero for the point charges of row 0
                    bool si = !dR || dR[2*(off + pe.i) + a] != 0;
                    bool sj = !dR || dR[2*(off + pe.j) + a] != 0;
                    p[4+a] = si ? static_cast<float>(qi[2+a]) : 0.0f;
                    p[6+a] = sj ? static_cast<float>(qj[2+a]) : 0.0f;
                }
            }
        };
        if (dPL)
        {
            uint64_t total = dPLS[nl];
            for (uint64_t v = id[0]; v < total; v += nitem)
            {
                uint32_t k  = compactRange(dPLS, dPLH, v);
                uint32_t li = dPL[k];
                parameter(v - dPLS[k] + dL[li].paramOffset, li);
            }
        }
        else
        {
            // The last list whose parameters start at or before w is that with
            // them, the lists without own parameters before it start there too
            uint64_t w = id[0];
            parameter(w, findRangeFrom(dL, nl, w, &DeviceList::paramOffset, dHP));
        }
    });
    queue->memset(dCh, 0, std::max<size_t>(sys->nblock_, 1));
    sys->chargesMaybe_ = false;
}

void updateMovingShells(System *sys, const MovingShell *shells, size_t n)
{
    size_t total = 0;
    for (const auto &b : sys->blocksHost_)
    {
        total += b.nmovingShell;
    }
    if (n != total)
    {
        throw std::runtime_error("updateMovingShells: the number of moving shells changed");
    }
    sys->upload(sys->movingShells_, shells, n);
}

void updateVsites(System *sys, const VsiteEntry *vsites, size_t n)
{
    if (n != sys->vsitesHost_.size())
    {
        throw std::runtime_error("updateVsites: the number of virtual sites changed");
    }
    bool changed = false;
    for (size_t v = 0; v < n; v++)
    {
        changed = changed || std::memcmp(&sys->vsitesHost_[v].entry, &vsites[v], sizeof(VsiteEntry)) != 0;
        sys->vsitesHost_[v].entry = vsites[v];
    }
    sys->upload(sys->vsites_, sys->vsitesHost_.data(), n);
    // Also if they did not change here, since the recipes may have changed
    // the sites on the GPU since, see computeRecipeRows
    vsitesDirty(sys, -1);
    if (changed)
    {
        // The virtual sites move, and with them the energies of their interactions
        allListsDirty(sys);
    }
}

void constructVsites(System *sys)
{
    if (sys->nvsiteWork_ == 0)
    {
        return;
    }
    auto     dV   = sys->vsites_;
    auto     dB   = sys->blocks_;
    auto     dX   = sys->x_;
    auto     dH   = sys->hintVsiteWork_;
    auto     dVD  = sys->vsiteDirty_;
    uint32_t nv   = sys->nvsite_;
    sys->queue_->parallel_for(sycl::range<1>(sys->nvsiteWork_), [=](sycl::id<1> id)
    {
        uint64_t                 w = id[0];
        const DeviceVsite       &v = dV[findRangeBetween(dV, nv, w, &DeviceVsite::workOffset, dH)];
        if (dVD && !dVD[v.block])
        {
            // Where the last construction put it, see System::vsiteDirty_
            return;
        }
        const DeviceSystemBlock &b = dB[v.block];
        uint64_t                 c = w - v.workOffset;
        uint64_t                 st = b.stride;
        const int64_t           *x  = dX + b.xOffset + c;
        uint32_t                 p0 = v.entry.parent[0];
        float r[3][3] = { { 0, 0, 0 }, { 0, 0, 0 }, { 0, 0, 0 } };
        for (uint32_t k = 1; k < v.entry.nparent; k++)
        {
            for (int d = 0; d < 3; d++)
            {
                r[k-1][d] = differenceNm(x[(3*v.entry.parent[k]+d)*st], x[(3*p0+d)*st]);
            }
        }
        float xs[3];
        vsitePosition(v.entry.kind, v.entry.p, r, xs);
        for (int d = 0; d < 3; d++)
        {
            dX[b.xOffset + (3*v.entry.site+d)*st + c] = x[(3*p0+d)*st] +
                static_cast<int64_t>(sycl::rint(static_cast<double>(xs[d])*coordinateScaleNm));
        }
    });
    if (dVD)
    {
        sys->queue_->memset(dVD, 0, sys->nblock_);
    }
}

void spreadVsiteForces(System *sys, const char *use)
{
    if (sys->nvsiteBlockWork_ == 0)
    {
        return;
    }
    auto     dU  = sys->deviceMask(use, sys->nblock_);
    auto     dVB = sys->vsiteBlocks_;
    auto     dV  = sys->vsites_;
    auto     dB  = sys->blocks_;
    auto     dX  = sys->x_;
    auto     dF  = sys->f_;
    auto     dH  = sys->hintVsiteBlockWork_;
    uint32_t nvb = sys->nvsiteBlock_;
    // Each slot of each block by itself, since sites share parents
    sys->queue_->parallel_for(sycl::range<1>(sys->nvsiteBlockWork_), [=](sycl::id<1> id)
    {
        uint64_t                 w  = id[0];
        const DeviceVsiteBlock  &vb = dVB[findRangeBetween(dVB, nvb, w, &DeviceVsiteBlock::workOffset, dH)];
        if (!dU[vb.block])
        {
            return;
        }
        const DeviceSystemBlock &b  = dB[vb.block];
        uint64_t                 c  = w - vb.workOffset;
        uint64_t                 st = b.stride;
        const int64_t           *x  = dX + b.xOffset + c;
        float                   *f  = dF + b.xOffset + c;
        // In the reverse order of the construction
        for (uint32_t n = vb.count; n > 0; n--)
        {
            const VsiteEntry &v  = dV[vb.first + n - 1].entry;
            uint32_t          p0 = v.parent[0];
            float r[3][3] = { { 0, 0, 0 }, { 0, 0, 0 }, { 0, 0, 0 } };
            for (uint32_t k = 1; k < v.nparent; k++)
            {
                for (int d = 0; d < 3; d++)
                {
                    r[k-1][d] = differenceNm(x[(3*v.parent[k]+d)*st], x[(3*p0+d)*st]);
                }
            }
            float fs[3], fr[3][3];
            for (int d = 0; d < 3; d++)
            {
                fs[d] = f[(3*v.site+d)*st];
            }
            vsiteSpread(v.kind, v.p, r, fs, fr);
            for (int d = 0; d < 3; d++)
            {
                float first = fs[d];
                for (uint32_t k = 1; k < v.nparent; k++)
                {
                    f[(3*v.parent[k]+d)*st] += fr[k-1][d];
                    first                   -= fr[k-1][d];
                }
                f[(3*p0+d)*st]     += first;
                f[(3*v.site+d)*st]  = 0;
            }
        }
    });
}

void computeAll(System *sys, double *const *energies)
{
    std::vector<char> use(sys->nblock_, 1);
    computeBlocks(sys, use.data(), energies);
}

void computeBlocks(System *sys, const char *use, double *const *energies, bool forces)
{
    if (energies == nullptr)
    {
        computeBlocksInPlace(sys, use, nullptr, forces);
        return;
    }
    std::vector<const double *> where(sys->nblock_, nullptr);
    computeBlocksInPlace(sys, use, where.data(), forces);
    for (size_t b = 0; b < sys->blocksHost_.size(); b++)
    {
        const auto &db = sys->blocksHost_[b];
        if (use[b] && energies[b] && where[b])
        {
            std::copy(where[b], where[b] + db.nenergy*pairEnergyTerms*db.stride, energies[b]);
        }
    }
}

static void computeBlocksLow(System *sys, const char *use, bool wantEnergies, const double **energies, bool forces,
                             double *keep = nullptr, bool shellsOnly = false, const char *slots = nullptr,
                             const CandidateView *narrow = nullptr, const uint64_t *narrowWork = nullptr);

void computeBlocksInPlace(System *sys, const char *use, const double **energies, bool forces)
{
    computeBlocksLow(sys, use, energies != nullptr, energies, forces);
}

void computeBlocksKeep(System *sys, const char *use, bool forces, bool before, bool shellsOnly)
{
    if (!sys->fixedStart_)
    {
        computeBlocksLow(sys, use, false, nullptr, forces);
        return;
    }
    // The energies go straight to where computeDeviations takes them
    computeBlocksLow(sys, use, true, nullptr, forces, before ? sys->energiesBefore_ : sys->energiesAfter_,
                     shellsOnly);
}

/*! \brief Compute the interactions of some blocks, as computeBlocksInPlace
 * \param[in]  sys          The system
 * \param[in]  use          Whether to compute each block
 * \param[in]  wantEnergies Whether to compute the energies
 * \param[out] energies     If not nullptr, where the energies of each block are on the host
 * \param[in]  forces       Whether to compute the forces too
 * \param[out] keep         If not nullptr, the energies are written here at fixedStart_
 *                          and stay on the GPU
 * \param[in]  shellsOnly   Whether the sums of the chunks of the lists without
 *                          shells are those of the last computation of the
 *                          energies of these blocks, see computeBlocksKeep
 * \param[in]  slots        If not nullptr, on the device, for each slot of all
 *                          blocks whether its forces are computed
 * \param[in]  narrow       If not nullptr, the candidates of a step of the chain:
 *                          the kernels run over their work only, the sums of the
 *                          lists without shells are made again for those whose
 *                          parameters changed, see System::listDirty_, the
 *                          energies are kept and the mask is that of the chain
 * \param[in]  narrowWork   The work items of each kind of the candidates, see CandidateKind
 */
static void computeBlocksLow(System *sys, const char *use, bool wantEnergies, const double **energies, bool forces,
                             double *keep, bool shellsOnly, const char *slots,
                             const CandidateView *narrow, const uint64_t *narrowWork)
{
    auto *queue = sys->queue_;
    auto  dU    = sys->deviceMask(use, sys->nblock_);
    auto  dB    = sys->blocks_;
    auto  dL    = sys->lists_;
    auto  dX    = sys->x_;
    auto  dF    = sys->f_;
    auto  dFF   = sys->fFixed_;
    auto  dEnt  = sys->entryData();
    auto  dAS   = sys->atomStart_;
    auto  dAE   = sys->atomEntries_;
    auto  dAR   = sys->atomRecords_;
    auto  dAO   = sys->atomOrder_;
    auto  dEC   = sys->eChunk_;
    auto  dELs  = sys->eList_;
    auto  dE    = keep ? keep : sys->energies_;
    auto  dHLW  = sys->hintListWork_;
    auto  dHLS  = sys->hintListSlot_;
    auto  dHAW  = sys->hintAtomWork_;
    uint32_t nb = sys->nblock_, nl = sys->nlist_;
    // Without energies only the forces, which the relaxation needs, without
    // waiting for the GPU
    auto      &eStart       = sys->energyStartHost_;
    uint64_t   nenergy      = 0;
    if (wantEnergies)
    {
        // The energies of the blocks computed are stored one after the other,
        // such that only those are copied to the host. The energies kept are
        // at fixed places, see fixedStart_, and then the mask may be on the
        // GPU, see chainMask.
        if (!keep)
        {
            eStart.resize(nb);
            for (uint32_t b = 0; b < nb; b++)
            {
                eStart[b] = nenergy;
                if (use[b])
                {
                    const auto &db = sys->blocksHost_[b];
                    nenergy += static_cast<uint64_t>(db.nenergy)*pairEnergyTerms*db.stride;
                }
            }
            sys->upload(sys->energyStart_, eStart.data(), nb);
        }
        auto dES = keep ? sys->fixedStart_ : sys->energyStart_;
        // The lists computed: before the relaxation in the chain, see
        // computeBlocksKeep, only those with shells whose energies before it
        // the deviations use, see System::listBefore_, and those without
        // shells whose sums must be made again, see System::listDirty_
        const bool before   = keep && keep == sys->energiesBefore_ && !shellsOnly;
        auto       dLB      = before ? sys->listBefore_ : nullptr;
        auto       dDirty   = sys->listDirty_;
        auto       dReuse   = (before || narrow) ? dDirty : nullptr;
        const auto computed = [=](const DeviceList &l, uint32_t li) -> bool
        {
            if (!dU[l.block] || (shellsOnly && !l.shells))
            {
                return false;
            }
            return l.shells ? (!dLB || dLB[li]) : (!dReuse || dReuse[li]);
        };
        uint64_t nwork = sys->nwork_, nlistSlot = sys->nlistSlot_;
        // The energy sums of chunk w of the interactions of a list in a slot, see DeviceList::workOffset
        const auto chunkEnergy = [=](uint32_t li, uint64_t w)
        {
            const DeviceList        &l  = dL[li];
            const DeviceSystemBlock &b  = dB[l.block];
            uint64_t                 local = w - l.workOffset;
            uint64_t                 first = local / b.nslot * energyChunk;
            uint64_t                 last  = sycl::min<uint64_t>(first + energyChunk, l.n);
            uint64_t                 c  = local % b.nslot;
            uint64_t                 st = b.stride;
            const int64_t           *x  = dX + b.xOffset + c;
            double sum[pairEnergyTerms] = { 0, 0, 0 };
            for (uint64_t e = first; e < last; e++)
            {
                float en[pairEnergyTerms] = { 0, 0, 0 };
                if (l.bonded)
                {
                    const DeviceBond &be = dEnt.bonds[l.entryOffset + e];
                    float r[3][3], f[4][3];
                    for (int k = 1; k < 4; k++)
                    {
                        for (int d = 0; d < 3; d++)
                        {
                            r[k-1][d] = differenceNm(x[(3*be.a[k]+d)*st], x[(3*be.a[0]+d)*st]);
                        }
                    }
                    en[0] = bondedInteraction(static_cast<BondedKernel>(l.kernel),
                                              entryParams(dEnt, l, l.entryOffset + e, dEnt.bondIndex), r, f);
                }
                else
                {
                    const DevicePair &pe = dEnt.pairs[l.entryOffset + e];
                    float rsq = 0;
                    for (int d = 0; d < 3; d++)
                    {
                        float dd = differenceNm(x[(3*pe.i+d)*st], x[(3*pe.j+d)*st]);
                        rsq += dd*dd;
                    }
                    (void) pairInteraction(static_cast<PairKernel>(l.kernel),
                                           entryParams(dEnt, l, l.entryOffset + e, dEnt.pairIndex), rsq, en);
                }
                for (uint32_t t = 0; t < pairEnergyTerms; t++)
                {
                    sum[t] += en[t];
                }
            }
            // Over all terms, such that sum stays in registers: with the
            // number of terms of the list as bound it was in local memory
            for (uint32_t t = 0; t < pairEnergyTerms; t++)
            {
                if (t < l.nterm)
                {
                    dEC[t*nwork + w] = sum[t];
                }
            }
        };
        // The lists of a block, for the sums of the candidates
        auto dFLn = sys->firstListDev_;
        if (narrow)
        {
            // Over the work of the candidates of the step only, see System::chainCandRow_
            const CandidateView cv = *narrow;
            if (narrowWork[candChunk] > 0)
            {
                queue->parallel_for(sycl::range<1>(narrowWork[candChunk]), [=](sycl::id<1> id)
                {
                    const CandidateItem it = cv.block(candChunk, id[0]);
                    uint64_t            w  = cv.blockWork[it.index] + it.local;
                    uint32_t            li = findRangeFrom(dL, nl, w, &DeviceList::workOffset, dHLW);
                    if (computed(dL[li], li))
                    {
                        chunkEnergy(li, w);
                    }
                });
            }
            if (narrowWork[candSlot] > 0)
            {
                // The sums of the lists and then the energy arrays of a slot
                // of a block, as the two kernels below, in their order
                queue->parallel_for(sycl::range<1>(narrowWork[candSlot]), [=](sycl::id<1> id)
                {
                    const CandidateItem it = cv.block(candSlot, id[0]);
                    const uint32_t      bi = static_cast<uint32_t>(it.index);
                    const uint32_t      c  = it.local;
                    if (!dU[bi])
                    {
                        return;
                    }
                    const DeviceSystemBlock &b = dB[bi];
                    for (uint32_t li = dFLn[bi]; li < dFLn[bi+1]; li++)
                    {
                        const DeviceList &l = dL[li];
                        if (c == 0 && dDirty && computed(l, li))
                        {
                            // Its sums are made now
                            dDirty[li] = 0;
                        }
                        uint64_t nchunk = (l.n + energyChunk - 1)/energyChunk;
                        for (uint32_t t = 0; t < pairEnergyTerms; t++)
                        {
                            double sum = 0;
                            for (uint64_t k = 0; t < l.nterm && k < nchunk; k++)
                            {
                                sum += dEC[t*nwork + l.workOffset + k*b.nslot + c];
                            }
                            dELs[t*nlistSlot + l.listSlotOffset + c] = sum;
                        }
                    }
                    for (uint32_t eidx = 0; eidx < b.nenergy; eidx++)
                    {
                        for (uint32_t t = 0; t < pairEnergyTerms; t++)
                        {
                            double sum = 0;
                            for (uint32_t li = dFLn[bi]; li < dFLn[bi+1]; li++)
                            {
                                if (dL[li].energyIndex == eidx)
                                {
                                    sum += dELs[t*nlistSlot + dL[li].listSlotOffset + c];
                                }
                            }
                            dE[dES[bi] + (eidx*pairEnergyTerms + t)*b.stride + c] = sum;
                        }
                    }
                });
            }
        }
        // The energy sums of each chunk of interactions in each slot
        if (nwork > 0 && !narrow)
        {
            // The sums of the lists without shells are still there if
            // nothing but shells moved, they are summed again below
            auto     dAL  = sys->activeList_;
            auto     dALS = sys->activeListStart_;
            auto     dALH = sys->activeListHint_;
            if (sys->compact_)
            {
                compactRanges(queue, nl, [=](uint32_t i) -> uint64_t
                {
                    const DeviceList &l = dL[i];
                    if (!computed(l, i))
                    {
                        return 0;
                    }
                    return (l.n + energyChunk - 1)/energyChunk*dB[l.block].nslot;
                }, sys->activeListCount_, dAL, dALS, dALH, sys->compactStats_);
            }
            queue->parallel_for(sycl::range<1>(nwork), [=](sycl::id<1> id)
            {
                uint64_t w = id[0];
                uint32_t li;
                if (dAL)
                {
                    // Only the lists in use, see compactRanges
                    if (w >= dALS[nl])
                    {
                        return;
                    }
                    uint32_t k = compactRange(dALS, dALH, w);
                    li = dAL[k];
                    w += dL[li].workOffset - dALS[k];
                }
                else
                {
                    li = findRangeFrom(dL, nl, w, &DeviceList::workOffset, dHLW);
                    if (!computed(dL[li], li))
                    {
                        return;
                    }
                }
                chunkEnergy(li, w);
            });
        }
        // The sums of each list in each slot, in the order of the interactions
        if (nlistSlot > 0 && !narrow)
        {
            queue->parallel_for(sycl::range<1>(nlistSlot), [=](sycl::id<1> id)
            {
                uint64_t                 s  = id[0];
                uint32_t                 li = findRangeFrom(dL, nl, s, &DeviceList::listSlotOffset, dHLS);
                const DeviceList        &l  = dL[li];
                const DeviceSystemBlock &b  = dB[l.block];
                uint64_t                 c  = s - l.listSlotOffset;
                if (!dU[l.block])
                {
                    return;
                }
                if (c == 0 && dDirty && computed(l, li))
                {
                    // Its sums are made now
                    dDirty[li] = 0;
                }
                for (uint32_t t = 0; t < pairEnergyTerms; t++)
                {
                    double sum = 0;
                    uint64_t nchunk = (l.n + energyChunk - 1)/energyChunk;
                    for (uint64_t k = 0; t < l.nterm && k < nchunk; k++)
                    {
                        sum += dEC[t*nwork + l.workOffset + k*b.nslot + c];
                    }
                    dELs[t*nlistSlot + s] = sum;
                }
            });
        }
        // The energy arrays of each block: the sums of its lists of the same
        // interaction type, in their order
        if (sys->nenergyWork_ > 0 && !narrow)
        {
            auto dEW = sys->energyWork_;
            auto dFL = sys->firstListDev_;
            queue->parallel_for(sycl::range<1>(sys->nenergyWork_), [=](sycl::id<1> id)
            {
                uint64_t w = id[0];
                uint32_t lo = 0, hi = nb;
                while (hi - lo > 1)
                {
                    uint32_t mid = (lo + hi)/2;
                    if (dEW[mid] <= w)
                    {
                        lo = mid;
                    }
                    else
                    {
                        hi = mid;
                    }
                }
                const DeviceSystemBlock &b = dB[lo];
                if (!dU[lo])
                {
                    return;
                }
                uint64_t local = w - dEW[lo];
                uint64_t c     = local % b.nslot;
                uint64_t et    = local / b.nslot;
                uint32_t eidx  = et / pairEnergyTerms;
                uint32_t t     = et % pairEnergyTerms;
                double   sum   = 0;
                for (uint32_t li = dFL[lo]; li < dFL[lo+1]; li++)
                {
                    if (dL[li].energyIndex == eidx)
                    {
                        sum += dELs[t*nlistSlot + dL[li].listSlotOffset + c];
                    }
                }
                dE[dES[lo] + (eidx*pairEnergyTerms + t)*b.stride + c] = sum;
            });
        }
    }
    // The forces on each particle in each slot, from all its interactions
    // in order, those of the interactions without shells also separately
    if (forces && sys->natomWork_ > 0)
    {
        // The forces on particle a in slot c of block b, from all its
        // interactions in order, those without shells also separately
        const auto atomForce = [=](const DeviceSystemBlock &b, uint64_t c, uint64_t a)
        {
            uint64_t       st      = b.stride;
            const int64_t *x       = dX + b.xOffset + c;
            float          fall[3] = { 0, 0, 0 }, ffix[3] = { 0, 0, 0 };
            const int64_t  own[3]  = { x[3*a*st], x[(3*a+1)*st], x[(3*a+2)*st] };
            for (uint64_t k = dAS[b.entryAtomOffset + a]; k < dAS[b.entryAtomOffset + a + 1]; k++)
            {
                float fa[3];
                bool  shells = dAR ? recordForce(dAR[k], own, x, st, dEnt, b, fa)
                                   : entryForceOn(dAE[k], own, x, st, dEnt, b.listShift, fa);
                for (int m = 0; m < 3; m++)
                {
                    fall[m] += fa[m];
                    if (!shells)
                    {
                        ffix[m] += fa[m];
                    }
                }
            }
            for (int m = 0; m < 3; m++)
            {
                dF[b.xOffset + (3*a+m)*st + c]  = fall[m];
                dFF[b.xOffset + (3*a+m)*st + c] = ffix[m];
            }
        };
        if (narrow)
        {
            // Only the particles of the candidates of the step, see System::chainCandRow_
            const CandidateView cv = *narrow;
            if (narrowWork[candAtom] > 0)
            {
                queue->parallel_for(sycl::range<1>(narrowWork[candAtom]), [=](sycl::id<1> id)
                {
                    const CandidateItem it = cv.block(candAtom, id[0]);
                    if (!dU[it.index])
                    {
                        return;
                    }
                    const DeviceSystemBlock &b = dB[it.index];
                    // The particle of this work item, see System::atomOrder_
                    atomForce(b, it.local % b.nslot, dAO[b.entryAtomOffset + it.local / b.nslot]);
                });
            }
        }
        else if (slots && sys->stalledSlots_)
        {
            // Only the particles of the slots asked for, one slot after the
            // other, see compactRanges: in the relaxation, those of the slots
            // that stalled are often a small part of the slots in use
            auto     dSL  = sys->stalledSlot_;
            auto     dSLS = sys->stalledSlotStart_;
            auto     dSLH = sys->stalledSlotHint_;
            auto     dHS  = sys->hintSlot_;
            uint32_t ns   = static_cast<uint32_t>(sys->nslotAll_);
            compactRanges(queue, ns, [=](uint32_t s) -> uint64_t
            {
                if (!slots[s])
                {
                    return 0;
                }
                uint32_t bi = findRangeFrom(dB, nb, s, &DeviceSystemBlock::slotOffset, dHS);
                return dU[bi] ? dB[bi].natom : 0;
            }, sys->stalledSlotCount_, dSL, dSLS, dSLH, nullptr);
            queue->parallel_for(sycl::range<1>(sys->natomWork_), [=](sycl::id<1> id)
            {
                uint64_t w = id[0];
                if (w >= dSLS[ns])
                {
                    return;
                }
                uint32_t                 k  = compactRange(dSLS, dSLH, w);
                uint32_t                 s  = dSL[k];
                w -= dSLS[k];
                const DeviceSystemBlock &b  = dB[findRangeFrom(dB, nb, s, &DeviceSystemBlock::slotOffset, dHS)];
                // The particle of this work item, see System::atomOrder_
                atomForce(b, s - b.slotOffset, dAO[b.entryAtomOffset + w]);
            });
        }
        else
        {
            auto dAB  = sys->activeBlock_;
            auto dABS = sys->activeBlockStart_;
            auto dABH = sys->activeBlockHint_;
            if (sys->compact_)
            {
                compactRanges(queue, nb, [=](uint32_t i) -> uint64_t
                {
                    return dU[i] ? static_cast<uint64_t>(dB[i].natom)*dB[i].nslot : 0;
                }, sys->activeBlockCount_, dAB, dABS, dABH, sys->compactStats_ ? sys->compactStats_ + 2 : nullptr);
            }
            queue->parallel_for(sycl::range<1>(sys->natomWork_), [=](sycl::id<1> id)
            {
                uint64_t w = id[0];
                uint32_t bi;
                if (dAB)
                {
                    // Only the blocks in use, see compactRanges
                    if (w >= dABS[nb])
                    {
                        return;
                    }
                    uint32_t k = compactRange(dABS, dABH, w);
                    bi = dAB[k];
                    w += dB[bi].atomWorkOffset - dABS[k];
                }
                else
                {
                    bi = findRangeFrom(dB, nb, w, &DeviceSystemBlock::atomWorkOffset, dHAW);
                }
                const DeviceSystemBlock &b     = dB[bi];
                uint64_t                 local = w - b.atomWorkOffset;
                uint64_t                 c     = local % b.nslot;
                if (!dU[bi] || (slots && !slots[b.slotOffset + c]))
                {
                    return;
                }
                // The particle of this work item, see System::atomOrder_
                atomForce(b, c, dAO[b.entryAtomOffset + local / b.nslot]);
            });
        }
    }
    if (!wantEnergies || !energies)
    {
        return;
    }
    // The energies to the host
    double *hE = sys->energiesHost_.reserve(*queue, std::max<uint64_t>(sys->nenergyAll_, 1));
    if (nenergy > 0)
    {
        sys->queue_->memcpy(hE, dE, nenergy*sizeof(double));
    }
    queue->wait_and_throw();
    for (size_t b = 0; b < sys->blocksHost_.size(); b++)
    {
        energies[b] = use[b] ? hE + eStart[b] : nullptr;
    }
}

void resetShells(System *sys, const char *use)
{
    if (sys->nresetWork_ == 0)
    {
        return;
    }
    auto     dB = sys->blocks_;
    auto     dU = sys->deviceMask(use, sys->nblock_);
    auto     dX = sys->x_;
    auto     dR = sys->resets_;
    uint32_t nb = sys->nblock_;
    sys->queue_->parallel_for(sycl::range<1>(sys->nresetWork_), [=](sycl::id<1> id)
    {
        uint64_t                 w  = id[0];
        uint32_t                 bi = findRange(dB, nb, w, &DeviceSystemBlock::resetWorkOffset);
        const DeviceSystemBlock &b  = dB[bi];
        if (!dU[bi])
        {
            return;
        }
        uint64_t local = w - b.resetWorkOffset;
        uint64_t k     = local / b.nslot;
        uint64_t c     = local % b.nslot;
        uint32_t shell  = dR[2*(b.firstReset + k)];
        uint32_t parent = dR[2*(b.firstReset + k) + 1];
        int64_t *x = dX + b.xOffset + c;
        for (int m = 0; m < 3; m++)
        {
            x[(3*shell+m)*b.stride] = x[(3*parent+m)*b.stride];
        }
    });
}

void keepShells(System *sys, const char *use, bool restore)
{
    if (sys->nresetWork_ == 0)
    {
        return;
    }
    sys->needKeptShells();
    auto     dB = sys->blocks_;
    auto     dU = sys->deviceMask(use, sys->nblock_);
    auto     dX = sys->x_;
    auto     dK = sys->keptShells_;
    auto     dR = sys->resets_;
    auto     dC = sys->converged_;
    uint32_t nb = sys->nblock_;
    sys->queue_->parallel_for(sycl::range<1>(sys->nresetWork_), [=](sycl::id<1> id)
    {
        uint64_t                 w  = id[0];
        uint32_t                 bi = findRange(dB, nb, w, &DeviceSystemBlock::resetWorkOffset);
        const DeviceSystemBlock &b  = dB[bi];
        if (!dU[bi])
        {
            return;
        }
        uint64_t local = w - b.resetWorkOffset;
        uint64_t k     = local / b.nslot;
        uint64_t c     = local % b.nslot;
        uint32_t shell = dR[2*(b.firstReset + k)];
        uint64_t i     = b.xOffset + c + 3*shell*b.stride;
        // The shells that did not converge start from their parent next time
        uint64_t from  = dC[b.slotOffset + c] ? i : b.xOffset + c + 3*dR[2*(b.firstReset + k) + 1]*b.stride;
        for (int m = 0; m < 3; m++)
        {
            if (restore)
            {
                dX[i + m*b.stride] = dK[i + m*b.stride];
            }
            else
            {
                dK[i + m*b.stride] = dX[from + m*b.stride];
            }
        }
    });
}

/*! \brief List the units of the slots picked, see SplitUnit, and upload them
 * \param[in]  sys    The system
 * \param[in]  pick   For each slot whether its particles are computed, on the host
 * \param[in]  shells The rows of the shells (shellStart_), or else all particles (atomStart_)
 * \param[out] nunit  The number of units
 * \return The number of work items, 0 if there are too many to compute them side by side
 */
template <typename Pick>
static uint64_t makeSplitUnits(System *sys, Pick pick, bool shells, uint32_t *nunit)
{
    *nunit = 0;
    if (!sys->split_)
    {
        return 0;
    }
    SplitUnit  *units = sys->splitUnitsHost_[shells ? 0 : 1].reserve(*sys->queue_, splitMaxUnits);
    uint64_t    nwork = 0;
    uint32_t    n     = 0;
    const auto &bh    = sys->blocksHost_;
    const auto &start = shells ? sys->shellStartHost_ : sys->atomStartHost_;
    for (uint32_t b = 0; b < bh.size(); b++)
    {
        const auto &db = bh[b];
        for (uint32_t c = 0; c < db.nslot; c++)
        {
            if (!pick(db.slotOffset + c))
            {
                continue;
            }
            uint32_t np = shells ? db.nshellRow : db.natom;
            for (uint32_t k = 0; k < np; k++)
            {
                uint32_t a  = shells ? sys->shellRowsHost_[db.firstShellRow + k] : k;
                uint64_t e0 = start[db.entryAtomOffset + a];
                uint64_t ne = start[db.entryAtomOffset + a + 1] - e0;
                if (n >= splitMaxUnits || nwork + ne > splitMaxWork)
                {
                    return 0;
                }
                units[n++] = { e0, nwork, b, c, a, static_cast<uint32_t>(ne) };
                nwork     += ne;
            }
        }
    }
    sys->upload(sys->splitUnits_[shells ? 0 : 1], units, n);
    *nunit = n;
    return nwork;
}

/*! \brief The forces on the particles of the units of makeSplitUnits
 * One work item for each interaction stores its force, then one for each
 * particle sums them in their order, as the kernels that compute them one
 * after the other do, such that the result is the same.
 * \param[in] sys    The system
 * \param[in] nunit  The units
 * \param[in] nwork  Their interactions
 * \param[in] shells The forces on the shells: from fFixed_, of the slots not
 *                   done only, else those on all particles and fFixed_
 */
static void splitForces(System *sys, uint32_t nunit, uint64_t nwork, bool shells)
{
    if (nunit == 0 || nwork == 0)
    {
        return;
    }
    auto *queue = sys->queue_;
    auto  dU    = sys->splitUnits_[shells ? 0 : 1];
    auto  dSF   = sys->splitForce_;
    auto  dSSh  = sys->splitShells_;
    auto  dB    = sys->blocks_;
    auto  dX    = sys->x_;
    auto  dF    = sys->f_;
    auto  dFF   = sys->fFixed_;
    auto  dDone = sys->done_;
    auto  dEnt  = sys->entryData();
    auto  dRec  = shells ? sys->shellRecords_ : sys->atomRecords_;
    auto  dEn   = shells ? sys->shellEntries_ : sys->atomEntries_;
    queue->parallel_for(sycl::range<1>(nwork), [=](sycl::id<1> id)
    {
        uint64_t w  = id[0];
        uint32_t lo = 0, hi = nunit;
        while (hi - lo > 1)
        {
            uint32_t mid = (lo + hi)/2;
            if (dU[mid].workStart <= w)
            {
                lo = mid;
            }
            else
            {
                hi = mid;
            }
        }
        const SplitUnit         &u = dU[lo];
        const DeviceSystemBlock &b = dB[u.block];
        if (shells && dDone[b.slotOffset + u.slot])
        {
            return;
        }
        uint64_t       st     = b.stride;
        const int64_t *x      = dX + b.xOffset + u.slot;
        const int64_t  own[3] = { x[3*u.atom*st], x[(3*u.atom+1)*st], x[(3*u.atom+2)*st] };
        uint64_t       e      = u.entryStart + (w - u.workStart);
        float          fe[3];
        bool           sh = dRec ? recordForce(dRec[e], own, x, st, dEnt, b, fe)
                                 : entryForceOn(dEn[e], own, x, st, dEnt, b.listShift, fe);
        for (int m = 0; m < 3; m++)
        {
            dSF[3*w + m] = fe[m];
        }
        dSSh[w] = sh ? 1 : 0;
    });
    queue->parallel_for(sycl::range<1>(nunit), [=](sycl::id<1> id)
    {
        const SplitUnit         &u = dU[id[0]];
        const DeviceSystemBlock &b = dB[u.block];
        if (shells && dDone[b.slotOffset + u.slot])
        {
            return;
        }
        uint64_t st   = b.stride;
        uint64_t base = b.xOffset + 3*u.atom*st + u.slot;
        float    fall[3], ffix[3] = { 0, 0, 0 };
        for (int m = 0; m < 3; m++)
        {
            fall[m] = shells ? dFF[base + m*st] : 0.0f;
        }
        for (uint64_t k = u.workStart; k < u.workStart + u.n; k++)
        {
            for (int m = 0; m < 3; m++)
            {
                fall[m] += dSF[3*k + m];
                if (!dSSh[k])
                {
                    ffix[m] += dSF[3*k + m];
                }
            }
        }
        for (int m = 0; m < 3; m++)
        {
            dF[base + m*st] = fall[m];
            if (!shells)
            {
                dFF[base + m*st] = ffix[m];
            }
        }
    });
}

/*! \brief List the slots that are not done and upload them, see ActiveSlot
 * \param[in]  sys        The system
 * \param[in]  done       Whether each slot is done, on the host
 * \param[out] shellWork  The work items of the squared forces and step products
 * \param[out] moveWork   The work items of the moves
 * \return the number of slots
 */
static uint32_t makeActiveSlots(System *sys, const char *done, uint64_t *shellWork, uint64_t *moveWork)
{
    const auto &bh    = sys->blocksHost_;
    ActiveSlot *slots = sys->activeSlotsHost_.reserve(*sys->queue_, sys->nslotAll_);
    uint32_t    n     = 0;
    *shellWork = 0;
    *moveWork  = 0;
    for (uint32_t b = 0; b < bh.size(); b++)
    {
        const auto &db = bh[b];
        for (uint32_t c = 0; c < db.nslot; c++)
        {
            if (done[db.slotOffset + c])
            {
                continue;
            }
            slots[n++]  = { b, c, *shellWork, *moveWork };
            *shellWork += db.nforceShell + db.nmovingShell;
            *moveWork  += db.nmovingShell;
        }
    }
    sys->upload(sys->activeSlots_, slots, n);
    return n;
}

/*! \brief Count on the GPU what is left of each part of the slots in a relaxation, see PollSum
 * \param[in] sys The system, of which pollSums_ has the sums of each part afterwards
 */
static void pollCount(System *sys)
{
    auto           dB    = sys->blocks_;
    auto           dDone = sys->done_;
    auto           dWant = sys->wantAtomForces_;
    auto           dHS   = sys->hintSlot_;
    auto           dSW   = sys->splitSlotWork_;
    auto           dSums = sys->pollSums_;
    const uint32_t nb    = sys->nblock_;
    const uint64_t n     = sys->nslotAll_;
    sys->queue_->parallel_for(sycl::range<1>(sys->npollPart_), [=](sycl::id<1> id)
    {
        uint64_t p   = id[0];
        uint64_t end = sycl::min((p + 1)*pollPartSlots, n);
        uint64_t sum[pollSumCount];
        for (int k = 0; k < pollSumCount; k++)
        {
            sum[k] = 0;
        }
        for (uint64_t s = p*pollPartSlots; s < end; s++)
        {
            const bool active = dDone[s] == 0;
            const bool want   = dWant[s] != 0;
            if (!active && !want)
            {
                continue;
            }
            uint32_t                 bi = findRangeFrom(dB, nb, s, &DeviceSystemBlock::slotOffset, dHS);
            const DeviceSystemBlock &b  = dB[bi];
            if (active)
            {
                sum[pollActive]    += 1;
                sum[pollShellWork] += b.nforceShell + b.nmovingShell;
                sum[pollMoveWork]  += b.nmovingShell;
                if (dSW)
                {
                    sum[pollShellUnits]   += b.nshellRow;
                    sum[pollShellEntries] += dSW[2*bi];
                }
            }
            if (want)
            {
                sum[pollWant] += 1;
                if (dSW)
                {
                    sum[pollAtomUnits]   += b.natom;
                    sum[pollAtomEntries] += dSW[2*bi + 1];
                }
            }
        }
        for (int k = 0; k < pollSumCount; k++)
        {
            dSums[pollSumCount*p + k] = sum[k];
        }
    });
}

/*! \brief List on the GPU what is left of the slots in a relaxation, as makeActiveSlots and makeSplitUnits
 * Each work item lists the slots of its part, see pollCount, from where
 * those of the part start in each list: in the order of the slots, such
 * that the lists are those that the host would make.
 * \param[in] sys        The system, of which pollStarts_ has the sums of the parts before each
 * \param[in] active     List the slots that are not done, see ActiveSlot
 * \param[in] shellUnits List the shell rows of the slots that are not done, see SplitUnit
 * \param[in] atomUnits  List the particles of the slots that wait for the forces on their atoms
 */
static void pollList(System *sys, bool active, bool shellUnits, bool atomUnits)
{
    auto           dB     = sys->blocks_;
    auto           dDone  = sys->done_;
    auto           dWant  = sys->wantAtomForces_;
    auto           dHS    = sys->hintSlot_;
    auto           dStart = sys->pollStarts_;
    auto           dAct   = sys->activeSlots_;
    auto           dUS    = sys->splitUnits_[0];
    auto           dUA    = sys->splitUnits_[1];
    auto           dSR    = sys->shellRows_;
    auto           dSS    = sys->shellStart_;
    auto           dAS    = sys->atomStart_;
    const uint32_t nb     = sys->nblock_;
    const uint64_t n      = sys->nslotAll_;
    sys->queue_->parallel_for(sycl::range<1>(sys->npollPart_), [=](sycl::id<1> id)
    {
        uint64_t p   = id[0];
        uint64_t end = sycl::min((p + 1)*pollPartSlots, n);
        uint64_t pos[pollSumCount];
        for (int k = 0; k < pollSumCount; k++)
        {
            pos[k] = dStart[pollSumCount*p + k];
        }
        for (uint64_t s = p*pollPartSlots; s < end; s++)
        {
            const bool notDone = dDone[s] == 0;
            const bool want    = dWant[s] != 0;
            if (!notDone && !want)
            {
                continue;
            }
            uint32_t                 bi = findRangeFrom(dB, nb, s, &DeviceSystemBlock::slotOffset, dHS);
            const DeviceSystemBlock &b  = dB[bi];
            uint32_t                 c  = static_cast<uint32_t>(s - b.slotOffset);
            if (notDone)
            {
                if (active)
                {
                    dAct[pos[pollActive]] = { bi, c, pos[pollShellWork], pos[pollMoveWork] };
                }
                pos[pollActive]    += 1;
                pos[pollShellWork] += b.nforceShell + b.nmovingShell;
                pos[pollMoveWork]  += b.nmovingShell;
                if (shellUnits)
                {
                    for (uint32_t k = 0; k < b.nshellRow; k++)
                    {
                        uint32_t a  = dSR[b.firstShellRow + k];
                        uint64_t e0 = dSS[b.entryAtomOffset + a];
                        uint64_t ne = dSS[b.entryAtomOffset + a + 1] - e0;
                        dUS[pos[pollShellUnits]] = { e0, pos[pollShellEntries], bi, c, a, static_cast<uint32_t>(ne) };
                        pos[pollShellUnits]   += 1;
                        pos[pollShellEntries] += ne;
                    }
                }
            }
            if (want && atomUnits)
            {
                for (uint32_t a = 0; a < b.natom; a++)
                {
                    uint64_t e0 = dAS[b.entryAtomOffset + a];
                    uint64_t ne = dAS[b.entryAtomOffset + a + 1] - e0;
                    dUA[pos[pollAtomUnits]] = { e0, pos[pollAtomEntries], bi, c, a, static_cast<uint32_t>(ne) };
                    pos[pollAtomUnits]   += 1;
                    pos[pollAtomEntries] += ne;
                }
            }
        }
    });
}

void relaxBlocks(System *sys, const char *use, const char *relax,
                 const RelaxSettings &settings, size_t *nComputed, bool *notFinite,
                 size_t *nFailed)
{
    *nComputed = 0;
    *notFinite = false;
    *nFailed   = 0;
    auto *queue = sys->queue_;
    uint64_t nslotAll = sys->nslotAll_;
    const int checkEvery = relaxPollInterval();
    // The iterations, and those that slots may wait, see below
    int maxIter = std::max(settings.maxIter, 1) + checkEvery;
    if (!sys->needRelaxState(maxIter))
    {
        return;
    }

    auto dB   = sys->blocks_;
    auto dU   = sys->deviceMask(use, sys->nblock_);
    auto dRel = sys->deviceMask(relax, 2*sys->nblock_);
    auto dX   = sys->x_;
    auto dF   = sys->f_;
    auto dFF  = sys->fFixed_;
    auto dDx  = sys->dx_;
    auto dSt  = static_cast<FragmentState *>(sys->state_);
    auto dDone = sys->done_;
    auto dHS   = sys->hintSlot_;
    auto dHSW  = sys->hintShellWork_;
    auto dHMP  = sys->hintMovingPart_;
    auto dHSR  = sys->hintShellRow_;
    auto dSG   = sys->shellGroups_;
    auto dSM   = sys->shellMembers_;
    const uint32_t nsg = sys->nshellGroup_;
    auto dHist = sys->doneHistory_;
    auto dFS  = sys->forceShells_;
    auto dMS  = sys->movingShells_;
    auto dFr  = sys->fragments_;
    auto dMF  = sys->movingFrag_;
    auto dSR  = sys->shellRows_;
    auto dIS  = sys->isShell_;
    auto dPF2 = sys->partF2_;
    auto dPA  = sys->partAfter_;
    auto dPD  = sys->partDxF_;
    auto dVal = sys->valid_;
    auto dSS  = sys->shellStart_;
    auto dSE  = sys->shellEntries_;
    auto dSRec = sys->shellRecords_;
    auto dEnt = sys->entryData();
    uint32_t nb = sys->nblock_;
    const double toler    = settings.msForceToler;
    const int    stallIterations = settings.stallIterations;
    const double maxDist2 = settings.maxShellDistance2;
    const double minStep  = settings.minStep;
    const double maxStep  = settings.maxStep;
    const double atWall   = 0.9999*maxDist2;
    const double wallAngle2 = settings.wallAngleToler*settings.wallAngleToler;
    // The forces on the shells are those of their interactions with shells.
    // Without the forces on all particles from before, see
    // RelaxSettings::shellStart, these are computed first. The forces on the
    // other particles are then only needed for their largest component at
    // the start, which sets the noise floor of the mean square force on the
    // shells for a relaxation that makes no progress. They are computed for
    // the slots whose relaxation stalls, when the GPU is asked whether the
    // slots are done, with their shells where they started, which are kept
    // for that. Until then such a slot waits: nothing of it changes, and it
    // has the iterations it waited after the others, such that it relaxes
    // as with the forces on all particles computed first.
    const bool shellStart = settings.shellStart;
    if (shellStart && !(settings.poll && sys->shellRowsComplete_))
    {
        throw std::logic_error("relaxBlocks: starting from the forces on the shells needs polling and shells "
                               "whose interactions are all in lists with shells");
    }
    auto dWant = sys->wantAtomForces_;
    if (shellStart)
    {
        sys->needStartShells();
    }
    auto dStart = sys->startShells_;
    queue->memset(dDx, 0, sys->nx_*sizeof(float));
    queue->memset(dVal, 0, sizeof(int));
    queue->memset(dWant, 0, nslotAll);
    // The slots of the blocks not relaxed are done, the state of the others
    // starts with full steps and the largest force on the particles that
    // are not shells, -1 when it is not known yet. That value is made here:
    // selected by shellStart in the kernel it arrived as +1 on NVIDIA
    // (AdaptiveCpp 25.10.0 with LLVM 19, CUDA), such that no slot waited.
    const double fmaxUnknown = shellStart ? -1.0 : 0.0;
    queue->parallel_for(sycl::range<1>(nslotAll), [=](sycl::id<1> id)
    {
        uint64_t                 s  = id[0];
        uint32_t                 bi = findRangeFrom(dB, nb, s, &DeviceSystemBlock::slotOffset, dHS);
        const DeviceSystemBlock &b  = dB[bi];
        uint64_t                 c  = s - b.slotOffset;
        dDone[s] = dU[bi] ? 0 : 1;
        for (uint32_t fi = 0; fi < 2; fi++)
        {
            double fmax = fmaxUnknown;
            if (!shellStart && dU[bi] && fi < b.nfragment)
            {
                const ShellFragment &fr = dFr[b.firstFragment + fi];
                const float         *f  = dF + b.xOffset + c;
                for (uint32_t a = fr.firstAtom; a < fr.firstAtom + fr.natom; a++)
                {
                    if (!dIS[b.atomOffset + a])
                    {
                        for (int m = 0; m < 3; m++)
                        {
                            fmax = sycl::fmax(fmax, static_cast<double>(sycl::fabs(f[(3*a+m)*b.stride])));
                        }
                    }
                }
            }
            dSt[2*s + fi] = { 1.0, DBL_MAX, 0.0, 0, fmax, DBL_MAX, 0, 0 };
        }
    });
    if (shellStart && sys->nmovingPart_ > 0)
    {
        // Where the shells start
        queue->parallel_for(sycl::range<1>(sys->nmovingPart_), [=](sycl::id<1> id)
        {
            uint64_t                 w  = id[0];
            uint32_t                 bi = findRangeFrom(dB, nb, w, &DeviceSystemBlock::movingShellPartOffset, dHMP);
            const DeviceSystemBlock &b  = dB[bi];
            if (!dU[bi])
            {
                return;
            }
            uint64_t       local = w - b.movingShellPartOffset;
            uint32_t       a     = dMS[b.firstMovingShell + local / b.nslot].shell;
            const int64_t *x     = dX + b.xOffset + local % b.nslot;
            for (int m = 0; m < 3; m++)
            {
                dStart[3*w + m] = x[(3*a+m)*b.stride];
            }
        });
    }
    // Exchange the shells of the slots that wait with those they started from
    const auto exchangeStartShells = [&]()
    {
        if (sys->nmovingPart_ == 0)
        {
            return;
        }
        queue->parallel_for(sycl::range<1>(sys->nmovingPart_), [=](sycl::id<1> id)
        {
            uint64_t                 w  = id[0];
            uint32_t                 bi = findRangeFrom(dB, nb, w, &DeviceSystemBlock::movingShellPartOffset, dHMP);
            const DeviceSystemBlock &b  = dB[bi];
            uint64_t                 local = w - b.movingShellPartOffset;
            uint64_t                 c     = local % b.nslot;
            if (!dU[bi] || !dWant[b.slotOffset + c])
            {
                return;
            }
            uint32_t a = dMS[b.firstMovingShell + local / b.nslot].shell;
            int64_t *x = dX + b.xOffset + c;
            for (int m = 0; m < 3; m++)
            {
                int64_t now         = x[(3*a+m)*b.stride];
                x[(3*a+m)*b.stride] = dStart[3*w + m];
                dStart[3*w + m]     = now;
            }
        });
    };
    // The groups of blocks with blocks in use, and those blocks, in the
    // same order, see System::shellPackMembers_: each work item computes
    // what it computed without, in other lanes
    auto     dPM  = sys->shellPackMembers_;
    auto     dPN  = sys->shellPackN_;
    auto     dPU  = sys->shellPackUsed_;
    auto     dPS  = sys->shellPackStart_;
    auto     dPH  = sys->shellPackHint_;
    const uint32_t sgw = sys->shellGroup_;
    if (dPM)
    {
        // The blocks in use of each group by a work item each, then the
        // groups with any, see compactRanges
        queue->parallel_for(sycl::range<1>(nsg), [=](sycl::id<1> id)
        {
            uint32_t                gi = id[0];
            const DeviceShellGroup &g  = dSG[gi];
            uint32_t                n  = 0;
            for (uint32_t k = 0; k < g.nmember; k++)
            {
                uint32_t bi = dSM[g.firstMember + k];
                if (dU[bi])
                {
                    dPM[g.firstMember + n] = bi;
                    n++;
                }
            }
            dPN[gi] = n;
        });
        compactRanges(queue, nsg, [=](uint32_t gi) -> uint64_t
        {
            const DeviceShellGroup &g     = dSG[gi];
            uint64_t                lanes = (static_cast<uint64_t>(dPN[gi])*g.nslot + sgw - 1)/sgw*sgw;
            return lanes*dB[dSM[g.firstMember]].nshellRow;
        }, sys->shellPackCount_, dPU, dPS, dPH, sys->compactStats_ ? sys->compactStats_ + 8 : nullptr);
    }
    // After a poll, the slots left, of which the interactions of each shell
    // are computed side by side, see SplitUnit, while there are few
    uint32_t nsplitShell    = 0;
    uint64_t splitShellWork = 0;
    const auto shellForces = [&]()
    {
        // The forces on the shells: those of the interactions without shells
        // and those of their interactions with shells
        if (nsplitShell > 0)
        {
            splitForces(sys, nsplitShell, splitShellWork, true);
        }
        else if (sys->nshellRowWork_ > 0)
        {
            // The work items of a shell row are the slots of all blocks of
            // a group, see DeviceShellGroup, one block after the other. The
            // work items that execute together, a warp or a wavefront, lie
            // in a single row, as the rows are padded to those: they have
            // the same shell and the same interactions, each in its own
            // block and slot.
            // With the blocks in use only, see System::shellPackMembers_,
            // the work items after those of the groups in use do nothing.
            queue->parallel_for(sycl::range<1>(sys->nshellRowWork_), [=](sycl::id<1> id)
            {
                uint64_t local = id[0];
                uint32_t gi, nmember;
                if (dPM)
                {
                    if (local >= dPS[nsg])
                    {
                        return;
                    }
                    uint32_t k = compactRange(dPS, dPH, local);
                    gi      = dPU[k];
                    local  -= dPS[k];
                    nmember = dPN[gi];
                }
                else
                {
                    gi       = findRangeFrom(dSG, nsg, local, &DeviceShellGroup::workOffset, dHSR);
                    local   -= dSG[gi].workOffset;
                    nmember  = dSG[gi].nmember;
                }
                const DeviceShellGroup &g     = dSG[gi];
                const uint32_t          lanes = dPM ? (nmember*g.nslot + sgw - 1)/sgw*sgw : g.lanes;
                uint64_t                row   = local / lanes;
                uint32_t                lane  = static_cast<uint32_t>(local % lanes);
                if (lane >= nmember*g.nslot)
                {
                    return;
                }
                uint32_t                 member = g.firstMember + lane/g.nslot;
                // A copy, such that its fields are loaded once instead of
                // in each interaction, see below
                const DeviceSystemBlock  b      = dB[dPM ? dPM[member] : dSM[member]];
                uint64_t                 c = lane % g.nslot;
                if (dDone[b.slotOffset + c])
                {
                    return;
                }
                uint64_t       a    = dSR[b.firstShellRow + row];
                uint64_t       st   = b.stride;
                uint64_t       base = b.xOffset + 3*a*st + c;
                const int64_t *x    = dX + b.xOffset + c;
                float          fa[3];
                int64_t        own[3];
                for (int m = 0; m < 3; m++)
                {
                    fa[m]  = dFF[base + m*st];
                    own[m] = x[(3*a+m)*st];
                }
                // The interactions of the shell, with their end loaded once
                const uint64_t eFirst = dSS[b.entryAtomOffset + a];
                const uint64_t eEnd   = dSS[b.entryAtomOffset + a + 1];
                for (uint64_t e = eFirst; e < eEnd; e++)
                {
                    float fe[3];
                    if (dSRec)
                    {
                        (void) recordForce(dSRec[e], own, x, st, dEnt, b, fe);
                    }
                    else
                    {
                        (void) entryForceOn(dSE[e], own, x, st, dEnt, b.listShift, fe);
                    }
                    for (int m = 0; m < 3; m++)
                    {
                        fa[m] += fe[m];
                    }
                }
                for (int m = 0; m < 3; m++)
                {
                    dF[base + m*st] = fa[m];
                }
            });
        }
    };
    sys->relaxations_++;
    if (shellStart)
    {
        sys->relaxShellStarts_++;
        shellForces();
    }
    // When slots wait for the forces on their atoms at a poll, the other
    // slots that are not done get theirs as well: more of them stall later,
    // each time for a few slots, and each time costs passes over all slots.
    // The forces are those with the shells where they started, whenever
    // they are computed, and a slot that has them does not wait, as with
    // the forces on all particles computed first: the result is the same.
    const bool atomForcesOnce = shellStart && sys->atomForcesOnce_;
    const auto wantAllLeft    = [&]()
    {
        queue->parallel_for(sycl::range<1>(nslotAll), [=](sycl::id<1> id)
        {
            uint64_t s = id[0];
            if (dDone[s] || dWant[s])
            {
                return;
            }
            uint32_t                 bi = findRangeFrom(dB, nb, s, &DeviceSystemBlock::slotOffset, dHS);
            const DeviceSystemBlock &b  = dB[bi];
            for (uint32_t fi = 0; fi < b.nfragment && fi < 2; fi++)
            {
                if (dSt[2*s + fi].fmaxRest < 0)
                {
                    dWant[s] = 1;
                }
            }
        });
    };
    // After a poll, the slots left, over which the kernels of an iteration
    // run until the next, see ActiveSlot
    sys->needActiveSlots();
    // With the slots counted and listed on the GPU, see PollSum, the host
    // has the sums of their parts only
    const bool pollLists = settings.poll && sys->pollLists_;
    char *hWant = (shellStart && !pollLists) ? sys->wantHost_.reserve(*queue, nslotAll) : nullptr;
    auto     dAct            = sys->relaxActive_ ? sys->activeSlots_ : nullptr;
    uint32_t nactive         = 0;
    uint64_t activeShellWork = 0, activeMoveWork = 0;
    int  iter       = 1;
    bool allDone    = false;
    int  nsubmitted = 0;
    // Whether slots waited, which then have iterations left after the last
    bool anyWaited  = false;
    // Without polling, all iterations, those after all slots are done do nothing
    char *hDone = (settings.poll && !pollLists) ? sys->doneHost_.reserve(*queue, maxIter*nslotAll) : nullptr;
    while (iter < settings.maxIter + (anyWaited ? checkEvery : 0) && !allDone)
    {
        // The squared forces of the shells and the step products, see relaxation.cpp
        // Of part k of slot c of block bi, see ActiveSlot
        const auto shellItem = [=](uint32_t bi, uint64_t c, uint64_t k)
        {
            const DeviceSystemBlock &b = dB[bi];
            if (dDone[b.slotOffset + c])
            {
                return;
            }
            uint64_t     st = b.stride;
            const float *f  = dF + b.xOffset + c;
            if (k < b.nforceShell)
            {
                const ForceShell &fs = dFS[b.firstForceShell + k];
                float  fv[3] = { f[(3*fs.shell)*st], f[(3*fs.shell+1)*st], f[(3*fs.shell+2)*st] };
                double f2    = fv[0]*fv[0] + fv[1]*fv[1] + fv[2]*fv[2];
                if (fs.wall)
                {
                    const int64_t *x = dX + b.xOffset + c;
                    float d[3];
                    for (int m = 0; m < 3; m++)
                    {
                        d[m] = toNm(difference(x[(3*fs.shell+m)*st], x[(3*fs.parent+m)*st]));
                    }
                    double dx2 = d[0]*d[0] + d[1]*d[1] + d[2]*d[2];
                    double fdx = fv[0]*d[0] + fv[1]*d[1] + fv[2]*d[2];
                    if (dx2 >= atWall && fdx > 0)
                    {
                        // Converged if small compared to the force, from
                        // the cross product, see shellForce2
                        double c0 = static_cast<double>(fv[1])*d[2] - static_cast<double>(fv[2])*d[1];
                        double c1 = static_cast<double>(fv[2])*d[0] - static_cast<double>(fv[0])*d[2];
                        double c2 = static_cast<double>(fv[0])*d[1] - static_cast<double>(fv[1])*d[0];
                        double fperp2 = (c0*c0 + c1*c1 + c2*c2)/dx2;
                        f2 = (fperp2 <= wallAngle2*f2) ? 0.0 : fperp2;
                    }
                }
                dPF2[b.forceShellPartOffset + k*b.nslot + c] = f2;
            }
            else
            {
                uint64_t     km = k - b.nforceShell;
                uint32_t     a  = dMS[b.firstMovingShell + km].shell;
                const float *dx = dDx + b.xOffset + c;
                float        p  = 0;
                for (int m = 0; m < 3; m++)
                {
                    p += dx[(3*a+m)*st]*f[(3*a+m)*st];
                }
                dPA[b.movingShellPartOffset + km*b.nslot + c] = p;
            }
        };
        if (nactive > 0)
        {
            if (activeShellWork > 0)
            {
                queue->parallel_for(sycl::range<1>(activeShellWork), [=](sycl::id<1> id)
                {
                    const ActiveSlot &as = dAct[findRange(dAct, nactive, id[0], &ActiveSlot::shellWork)];
                    shellItem(as.block, as.slot, id[0] - as.shellWork);
                });
            }
        }
        else if (sys->nshellWork_ > 0)
        {
            queue->parallel_for(sycl::range<1>(sys->nshellWork_), [=](sycl::id<1> id)
            {
                uint64_t                 w     = id[0];
                uint32_t                 bi    = findRangeFrom(dB, nb, w, &DeviceSystemBlock::shellWorkOffset, dHSW);
                const DeviceSystemBlock &b     = dB[bi];
                uint64_t                 local = w - b.shellWorkOffset;
                shellItem(bi, local % b.nslot, local / b.nslot);
            });
        }
        // The convergence and the step of each fragment in each slot, and
        // which slots are done after this iteration in the history, which
        // the host reads, without a copy per iteration
        char     *dH     = dHist + nsubmitted*nslotAll;
        // The iterations of a slot, without those it waited
        const int nsub   = nsubmitted;
        const int budget = settings.maxIter - 1;
        // Of slot s of block bi
        const auto slotItem = [=](uint64_t s, uint32_t bi)
        {
            if (dDone[s])
            {
                dH[s] = dDone[s];
                return;
            }
            const DeviceSystemBlock &b  = dB[bi];
            uint64_t                 c  = s - b.slotOffset;
            uint64_t                 st = b.stride;
            const float             *f  = dF + b.xOffset + c;
            // The mean square force on the shells of each fragment, and
            // whether one stalls without its largest force on the atoms
            double msAll[2]  = { 0, 0 };
            bool   needFloor = false;
            for (uint32_t fi = 0; fi < b.nfragment; fi++)
            {
                FragmentState &state = dSt[2*s + fi];
                if (!dRel[2*bi + fi])
                {
                    continue;
                }
                const ShellFragment &fr  = dFr[b.firstFragment + fi];
                uint64_t             fs0 = fr.firstForceShell - b.firstForceShell;
                uint64_t             ms0 = fr.firstMovingShell - b.firstMovingShell;
                if (state.moving)
                {
                    double dxForce = 0;
                    for (uint32_t k = 0; k < fr.nmovingShell; k++)
                    {
                        dxForce += dPD[b.movingShellPartOffset + (ms0 + k)*b.nslot + c];
                    }
                    state.dxfPrev = dxForce;
                    state.moving  = 0;
                }
                double msForce = 0;
                for (uint32_t k = 0; k < fr.nforceShell; k++)
                {
                    msForce += dPF2[b.forceShellPartOffset + (fs0 + k)*b.nslot + c];
                }
                if (fr.nShell > 0)
                {
                    msForce /= fr.nShell;
                }
                msAll[fi] = msForce;
                needFloor = needFloor || (msForce > toler && msForce >= 0.5*state.msPrev && state.fmaxRest < 0);
            }
            if (shellStart)
            {
                FragmentState &slot = dSt[2*s];
                if (nsub - slot.waited >= budget)
                {
                    // Its iterations are over, slots that waited have some left
                    dH[s] = 1;
                    return;
                }
                if (needFloor)
                {
                    // It waits for the forces on its atoms: nothing of it
                    // changes and the iteration does not count
                    slot.waited += 1;
                    dWant[s]     = 1;
                    dH[s]        = 1;
                    return;
                }
            }
            bool converged = true;
            for (uint32_t fi = 0; fi < b.nfragment; fi++)
            {
                FragmentState &state = dSt[2*s + fi];
                if (!dRel[2*bi + fi])
                {
                    continue;
                }
                const ShellFragment &fr      = dFr[b.firstFragment + fi];
                uint64_t             ms0     = fr.firstMovingShell - b.firstMovingShell;
                double               msForce = msAll[fi];
                bool stalled = msForce > toler && msForce >= 0.5*state.msPrev;
                bool atFloor = false;
                if (stalled)
                {
                    double fmax = state.fmaxRest;
                    for (uint32_t k = 0; k < fr.nforceShell + fr.nmovingShell; k++)
                    {
                        uint32_t a = (k < fr.nforceShell) ? dFS[fr.firstForceShell + k].shell :
                            dMS[fr.firstMovingShell + k - fr.nforceShell].shell;
                        for (int m = 0; m < 3; m++)
                        {
                            fmax = sycl::fmax(fmax, static_cast<double>(sycl::fabs(f[(3*a+m)*st])));
                        }
                    }
                    double floor = 32*FLT_EPSILON*fmax;
                    atFloor = msForce <= floor*floor;
                }
                if (msForce <= toler || atFloor)
                {
                    continue;
                }
                // Without halving the mean square force for stallIterations
                // steps, the shells stop without having converged, see updateShells
                if (msForce <= 0.5*state.reference)
                {
                    state.reference = msForce;
                    state.stall     = 0;
                }
                else
                {
                    state.stall += 1;
                }
                if (stallIterations > 0 && state.stall >= stallIterations)
                {
                    continue;
                }
                converged = false;
                double after = 0;
                for (uint32_t k = 0; k < fr.nmovingShell; k++)
                {
                    after += dPA[b.movingShellPartOffset + (ms0 + k)*b.nslot + c];
                }
                if (state.dxfPrev > 0)
                {
                    double before = state.dxfPrev;
                    double scale  = (before > after) ? before/(before - after) : 1.0;
                    state.step    = sycl::clamp(state.step*scale, minStep, maxStep);
                }
                if (msForce > state.msPrev)
                {
                    state.step = sycl::fmin(state.step, 0.5);
                }
                state.msPrev = msForce;
                state.moving = 1;
            }
            dDone[s] = converged ? 1 : 0;
            dH[s]    = dDone[s];
        };
        if (nactive > 0)
        {
            // The slots that are not listed are done
            queue->memset(dH, 1, nslotAll);
            queue->parallel_for(sycl::range<1>(nactive), [=](sycl::id<1> id)
            {
                const ActiveSlot &as = dAct[id[0]];
                slotItem(dB[as.block].slotOffset + as.slot, as.block);
            });
        }
        else
        {
            queue->parallel_for(sycl::range<1>(nslotAll), [=](sycl::id<1> id)
            {
                uint64_t s = id[0];
                slotItem(s, dDone[s] ? 0 : findRangeFrom(dB, nb, s, &DeviceSystemBlock::slotOffset, dHS));
            });
        }
        nsubmitted++;
        // Whether the GPU is asked after this iteration whether all slots are
        // done. It is asked before the shells move, see System::earlyPoll_:
        // the iteration then moves and computes only the slots left, and
        // nothing if none are, as the moves and forces of slots that are
        // done do nothing.
        const bool pollNow = settings.poll && (nsubmitted % checkEvery == 0 || iter + 1 >= settings.maxIter);
        uint64_t   nwant   = 0;
        // The particles of the slots that wait for the forces on their
        // atoms, and their interactions, if listed at the poll
        uint32_t   nwantUnits = 0;
        uint64_t   wantWork   = 0;
        const auto poll    = [&]()
        {
            if (pollLists)
            {
                const size_t nsum  = static_cast<size_t>(pollSumCount)*sys->npollPart_;
                uint64_t    *hSums = sys->pollSumsHost_.reserve(*queue, nsum);
                uint64_t     total[pollSumCount];
                const auto   count = [&]()
                {
                    pollCount(sys);
                    queue->memcpy(hSums, sys->pollSums_, nsum*sizeof(uint64_t));
                    queue->wait_and_throw();
                    // Where the slots of each part start, and all
                    std::fill(total, total + pollSumCount, 0);
                    for (size_t i = 0; i < nsum; i += pollSumCount)
                    {
                        for (int k = 0; k < pollSumCount; k++)
                        {
                            uint64_t part = hSums[i + k];
                            hSums[i + k]  = total[k];
                            total[k]     += part;
                        }
                    }
                };
                count();
                allDone = total[pollActive] == 0;
                nwant   = shellStart ? total[pollWant] : 0;
                if (atomForcesOnce && nwant > 0 && !allDone)
                {
                    wantAllLeft();
                    count();
                    nwant = total[pollWant];
                }
                if (!allDone)
                {
                    // As makeSplitUnits and makeActiveSlots below
                    const bool shellUnits = (sys->split_ && total[pollShellUnits] <= splitMaxUnits &&
                                             total[pollShellEntries] <= splitMaxWork);
                    const bool atomUnits  = (sys->split_ && nwant > 0 && total[pollAtomUnits] <= splitMaxUnits &&
                                             total[pollAtomEntries] <= splitMaxWork);
                    nsplitShell    = shellUnits ? static_cast<uint32_t>(total[pollShellUnits]) : 0;
                    splitShellWork = shellUnits ? total[pollShellEntries] : 0;
                    nwantUnits     = atomUnits ? static_cast<uint32_t>(total[pollAtomUnits]) : 0;
                    wantWork       = atomUnits ? total[pollAtomEntries] : 0;
                    if (dAct)
                    {
                        nactive         = static_cast<uint32_t>(total[pollActive]);
                        activeShellWork = total[pollShellWork];
                        activeMoveWork  = total[pollMoveWork];
                    }
                    if (dAct || nsplitShell > 0 || nwantUnits > 0)
                    {
                        queue->memcpy(sys->pollStarts_, hSums, nsum*sizeof(uint64_t));
                        pollList(sys, dAct != nullptr, nsplitShell > 0, nwantUnits > 0);
                    }
                }
                return;
            }
            queue->memcpy(hDone, dDone, nslotAll);
            if (shellStart)
            {
                queue->memcpy(hWant, dWant, nslotAll);
            }
            queue->wait_and_throw();
            allDone = std::count(hDone, hDone + nslotAll, 0) == 0;
            nwant   = shellStart ? nslotAll - std::count(hWant, hWant + nslotAll, 0) : 0;
            if (atomForcesOnce && nwant > 0 && !allDone)
            {
                wantAllLeft();
                queue->memcpy(hWant, dWant, nslotAll);
                queue->wait_and_throw();
                nwant = nslotAll - std::count(hWant, hWant + nslotAll, 0);
            }
            if (!allDone)
            {
                // Slots that are done stay done, such that the slots left now
                // are all that the forces on the shells are needed for
                // until the next poll
                splitShellWork = makeSplitUnits(sys, [hDone](uint64_t s) { return hDone[s] == 0; },
                                                true, &nsplitShell);
                // and all that the other kernels of an iteration need
                if (dAct)
                {
                    nactive = makeActiveSlots(sys, hDone, &activeShellWork, &activeMoveWork);
                }
            }
        };
        const bool early = pollNow && sys->earlyPoll_;
        if (early)
        {
            poll();
        }
        if (!(early && allDone))
        {
            // Move the shells of the fragments that did not converge
            // Of moving shell k of slot c of block bi
            const auto moveItem = [=](uint32_t bi, uint64_t c, uint64_t k)
            {
                const DeviceSystemBlock &b = dB[bi];
                uint64_t s     = b.slotOffset + c;
                const FragmentState &state = dSt[2*s + dMF[b.firstMovingShell + k]];
                if (dDone[s] || !state.moving)
                {
                    return;
                }
                uint64_t           st   = b.stride;
                int64_t           *x    = dX + b.xOffset + c;
                const float       *f    = dF + b.xOffset + c;
                float             *dx   = dDx + b.xOffset + c;
                const MovingShell &ms   = dMS[b.firstMovingShell + k];
                double             step = state.step;
                bool               valid = true;
                int64_t *xs = x + 3*ms.shell*st;
                float    fs[3];
                int64_t  xold[3];
                for (int m = 0; m < 3; m++)
                {
                    fs[m]   = f[(3*ms.shell+m)*st];
                    xold[m] = xs[m*st];
                }
                double disp[3];
                double rcs = 0;
                if (ms.fcHyper == 0)
                {
                    double scale = step*(1/ms.fcShell);
                    for (int m = 0; m < 3; m++)
                    {
                        disp[m] = scale*fs[m];
                    }
                }
                else
                {
                    float r[3];
                    for (int m = 0; m < 3; m++)
                    {
                        r[m] = toNm(difference(xs[m*st], x[(3*ms.core+m)*st]));
                    }
                    double d      = sycl::sqrt(r[0]*r[0] + r[1]*r[1] + r[2]*r[2]);
                    rcs           = d;
                    double invd   = 1/((d == 0) ? 1 : d);
                    double drh    = d - ms.rHyper;
                    bool   hyper  = d > ms.rHyper;
                    double kperp  = hyper ? ms.fcShell + 4*ms.fcHyper*drh*drh*drh*invd : ms.fcShell;
                    double kpar   = hyper ? ms.fcShell + 12*ms.fcHyper*drh*drh : ms.fcShell;
                    double ikperp = 1/kperp;
                    float  fr2    = fs[0]*r[0] + fs[1]*r[1] + fs[2]*r[2];
                    double fpar   = fr2*invd*invd*(1/kpar - ikperp);
                    for (int m = 0; m < 3; m++)
                    {
                        disp[m] = step*(fs[m]*ikperp + fpar*r[m]);
                    }
                }
                if (ms.fcHyper > 0 && rcs == 0)
                {
                    float  fnorm = sycl::sqrt(fs[0]*fs[0] + fs[1]*fs[1] + fs[2]*fs[2]);
                    double scale = step*fscale(ms.fcShell, ms.rHyper > 0 ? 0 : ms.fcHyper, fnorm);
                    for (int m = 0; m < 3; m++)
                    {
                        xs[m*st] = move(xs[m*st], -(fs[m]*scale), &valid);
                    }
                }
                else
                {
                    for (int m = 0; m < 3; m++)
                    {
                        xs[m*st] = move(xs[m*st], disp[m], &valid);
                    }
                }
                bool clipped = false;
                if (ms.wall)
                {
                    float d[3];
                    for (int m = 0; m < 3; m++)
                    {
                        d[m] = toNm(difference(xs[m*st], x[(3*ms.parent+m)*st]));
                    }
                    float dx2 = d[0]*d[0] + d[1]*d[1] + d[2]*d[2];
                    if (dx2 > maxDist2)
                    {
                        float scale = sycl::sqrt(static_cast<float>(maxDist2/dx2));
                        for (int m = 0; m < 3; m++)
                        {
                            double xp = static_cast<double>(x[(3*ms.parent+m)*st])*coordinateUnitNm;
                            xs[m*st] = toUnits(xp + scale*d[m]);
                        }
                        clipped = true;
                    }
                }
                float  dxj[3]  = { 0, 0, 0 };
                double dxForce = 0;
                if (!clipped)
                {
                    for (int m = 0; m < 3; m++)
                    {
                        dxj[m] = toNm(difference(xs[m*st], xold[m]));
                    }
                    dxForce = dxj[0]*fs[0] + dxj[1]*fs[1] + dxj[2]*fs[2];
                }
                for (int m = 0; m < 3; m++)
                {
                    dx[(3*ms.shell+m)*st] = dxj[m];
                }
                dPD[b.movingShellPartOffset + k*b.nslot + c] = dxForce;
                if (!valid)
                {
                    *dVal = 1;
                }
            };
            if (nactive > 0)
            {
                if (activeMoveWork > 0)
                {
                    queue->parallel_for(sycl::range<1>(activeMoveWork), [=](sycl::id<1> id)
                    {
                        const ActiveSlot &as = dAct[findRange(dAct, nactive, id[0], &ActiveSlot::moveWork)];
                        moveItem(as.block, as.slot, id[0] - as.moveWork);
                    });
                }
            }
            else if (sys->nmovingPart_ > 0)
            {
                queue->parallel_for(sycl::range<1>(sys->nmovingPart_), [=](sycl::id<1> id)
                {
                    uint64_t                 w     = id[0];
                    uint32_t                 bi    = findRangeFrom(dB, nb, w, &DeviceSystemBlock::movingShellPartOffset, dHMP);
                    const DeviceSystemBlock &b     = dB[bi];
                    uint64_t                 local = w - b.movingShellPartOffset;
                    moveItem(bi, local % b.nslot, local / b.nslot);
                });
            }
            shellForces();
        }
        iter++;
        if (pollNow && !early)
        {
            poll();
        }
        if (pollNow)
        {
            if (nwant > 0 && !allDone)
            {
                // The forces on all particles of the slots that wait for
                // them, with their shells where they started, and the
                // largest on the particles that are not shells for their
                // fragments. Then the forces on their shells where they
                // are, as before.
                anyWaited                     = true;
                sys->relaxAtomForceRounds_++;
                sys->relaxAtomForceSlots_    += nwant;
                sys->relaxAtomForceSlotsAll_ += nwant;
                exchangeStartShells();
                uint32_t nsplitAtom    = nwantUnits;
                uint64_t splitAtomWork = wantWork;
                if (!pollLists)
                {
                    splitAtomWork = makeSplitUnits(sys, [hWant](uint64_t s) { return hWant[s] != 0; },
                                                   false, &nsplitAtom);
                }
                if (nsplitAtom > 0)
                {
                    splitForces(sys, nsplitAtom, splitAtomWork, false);
                }
                else
                {
                    // Too many for a list of their particles: the kernels
                    // pass over all slots, as for the forces on all
                    // particles before the relaxation, which would have
                    // cost less, see relaxAtomForcePasses
                    sys->relaxAtomForcePasses_++;
                    sys->relaxAtomForcePassesAll_++;
                    computeBlocksLow(sys, use, false, nullptr, true, nullptr, false, dWant);
                }
                queue->parallel_for(sycl::range<1>(nslotAll), [=](sycl::id<1> id)
                {
                    uint64_t s = id[0];
                    if (!dWant[s])
                    {
                        return;
                    }
                    uint32_t                 bi = findRangeFrom(dB, nb, s, &DeviceSystemBlock::slotOffset, dHS);
                    const DeviceSystemBlock &b  = dB[bi];
                    uint64_t                 c  = s - b.slotOffset;
                    const float             *f  = dF + b.xOffset + c;
                    for (uint32_t fi = 0; fi < b.nfragment && fi < 2; fi++)
                    {
                        if (dSt[2*s + fi].fmaxRest >= 0)
                        {
                            continue;
                        }
                        const ShellFragment &fr   = dFr[b.firstFragment + fi];
                        double               fmax = 0;
                        for (uint32_t a = fr.firstAtom; a < fr.firstAtom + fr.natom; a++)
                        {
                            if (!dIS[b.atomOffset + a])
                            {
                                for (int m = 0; m < 3; m++)
                                {
                                    fmax = sycl::fmax(fmax, static_cast<double>(sycl::fabs(f[(3*a+m)*b.stride])));
                                }
                            }
                        }
                        dSt[2*s + fi].fmaxRest = fmax;
                    }
                });
                exchangeStartShells();
                shellForces();
                queue->memset(dWant, 0, nslotAll);
            }
        }
    }
    // The slots whose shells did not converge: those left after the last
    // iteration and those that stopped without progress
    auto dNF = sys->nfailed_;
    auto dCv = sys->converged_;
    queue->memset(dNF, 0, sizeof(uint64_t));
    queue->parallel_for(sycl::range<1>(nslotAll), [=](sycl::id<1> id)
    {
        uint64_t s      = id[0];
        bool     failed = !dDone[s];
        for (uint32_t fi = 0; fi < 2; fi++)
        {
            failed = failed || (stallIterations > 0 && dSt[2*s + fi].stall >= stallIterations);
        }
        uint32_t bi = findRangeFrom(dB, nb, s, &DeviceSystemBlock::slotOffset, dHS);
        if (dU[bi])
        {
            dCv[s] = failed ? 0 : 1;
        }
        if (failed)
        {
            sycl::atomic_ref<uint64_t, sycl::memory_order::relaxed, sycl::memory_scope::device,
                             sycl::access::address_space::global_space> count(*dNF);
            count.fetch_add(1);
        }
    });
    // The slots of each block relaxed whose shells did not converge, added
    // to those of the other relaxations since resetBlockShellFailures
    auto dBF = sys->blockFailed_;
    queue->parallel_for(sycl::range<1>(nb), [=](sycl::id<1> id)
    {
        uint32_t b = id[0];
        if (dU[b])
        {
            const DeviceSystemBlock &blk = dB[b];
            uint32_t                 n   = 0;
            for (uint32_t c = 0; c < blk.nslot; c++)
            {
                n += dCv[blk.slotOffset + c] ? 0 : 1;
            }
            dBF[b] += n;
        }
    });
    if (!settings.poll || pollLists)
    {
        // The statistics stay on the GPU, see relaxStatistics, or with
        // polls only those of this relaxation go to the host
        auto dRS = settings.poll ? sys->relaxCounts_ : sys->relaxStats_;
        int  nit = nsubmitted;
        if (settings.poll)
        {
            queue->memset(dRS, 0, 3*sizeof(uint64_t));
        }
        queue->parallel_for(sycl::range<1>(nslotAll), [=](sycl::id<1> id)
        {
            uint64_t s = id[0];
            uint64_t n = 0;
            for (int i = 0; i < nit; i++)
            {
                n += dHist[i*nslotAll + s] ? 0 : 1;
            }
            using Counter = sycl::atomic_ref<uint64_t, sycl::memory_order::relaxed, sycl::memory_scope::device,
                                             sycl::access::address_space::global_space>;
            if (n > 0)
            {
                Counter(dRS[0]).fetch_add(n);
            }
            if (s == 0)
            {
                Counter(dRS[1]).fetch_add(*dNF);
                if (*dVal)
                {
                    Counter(dRS[2]).fetch_or(1);
                }
            }
        });
        if (settings.poll)
        {
            uint64_t counts[3] = { 0, 0, 0 };
            queue->memcpy(counts, dRS, sizeof(counts));
            queue->wait_and_throw();
            *nComputed = counts[0];
            *nFailed   = counts[1];
            *notFinite = counts[2] != 0;
        }
        return;
    }
    // The slots computed in each iteration, those that did not converge
    int      validFlag = 0;
    uint64_t failed    = 0;
    queue->memcpy(hDone, dHist, nsubmitted*nslotAll);
    queue->memcpy(&validFlag, dVal, sizeof(int));
    queue->memcpy(&failed, dNF, sizeof(uint64_t));
    queue->wait_and_throw();
    *nFailed = failed;
    for (int i = 0; i < nsubmitted; i++)
    {
        *nComputed += std::count(hDone + i*nslotAll, hDone + (i+1)*nslotAll, 0);
    }
    *notFinite = validFlag != 0;
}

void resetBlockShellFailures(System *sys)
{
    if (sys->blockFailed_ && sys->nblock_ > 0)
    {
        sys->queue_->memset(sys->blockFailed_, 0, sys->nblock_*sizeof(uint32_t));
    }
}

void blockShellFailures(System *sys, std::vector<uint32_t> *failed)
{
    failed->assign(sys->nblock_, 0);
    if (sys->blockFailed_ && sys->nblock_ > 0)
    {
        sys->queue_->memcpy(failed->data(), sys->blockFailed_, sys->nblock_*sizeof(uint32_t));
        sys->queue_->wait_and_throw();
    }
}

void relaxStatistics(System *sys, RelaxStatistics *stats)
{
    uint64_t h[3] = { 0, 0, 0 };
    if (sys->relaxStats_)
    {
        sys->queue_->memcpy(h, sys->relaxStats_, sizeof(h));
        sys->queue_->wait_and_throw();
        sys->queue_->memset(sys->relaxStats_, 0, sizeof(h)).wait();
    }
    stats->computed  = h[0];
    stats->failed    = h[1];
    stats->notFinite = h[2] != 0;
}

const int *deviceNotFinite(System *sys)
{
    return sys->valid_;
}

void copyCoordinates(System *sys, size_t from, size_t to, const uint32_t *pairs, size_t n,
                     const uint32_t *slots)
{
    const auto &bf = sys->blocksHost_[from];
    const auto &bt = sys->blocksHost_[to];
    if (n == 0 || bt.nslot == 0)
    {
        return;
    }
    allListsDirty(sys);
    vsitesDirty(sys, to);
    // The pairs and the slots, freed at the end of the call
    auto dPairs = sycl::malloc_device<uint32_t>(2*n + bt.nslot, *sys->queue_);
    if (!dPairs)
    {
        auto device = sys->queue_->get_device();
        throw OutOfMemory(device.get_info<sycl::info::device::name>(),
                          device.get_info<sycl::info::device::global_mem_size>(),
                          sys->allocatedBytes_, (2*n + bt.nslot)*sizeof(uint32_t));
    }
    sys->queue_->memcpy(dPairs, pairs, 2*n*sizeof(uint32_t));
    sys->queue_->memcpy(dPairs + 2*n, slots, bt.nslot*sizeof(uint32_t));
    auto     dX    = sys->x_;
    uint64_t xf    = bf.xOffset, xt = bt.xOffset, sf = bf.stride, stt = bt.stride, nslot = bt.nslot;
    sys->queue_->parallel_for(sycl::range<1>(n*nslot), [=](sycl::id<1> id)
    {
        uint64_t k  = id[0] / nslot;
        uint64_t c  = id[0] % nslot;
        uint64_t cf = dPairs[2*n + c];
        for (int m = 0; m < 3; m++)
        {
            dX[xt + (3*dPairs[2*k+1]+m)*stt + c] = dX[xf + (3*dPairs[2*k]+m)*sf + cf];
        }
    });
    sys->queue_->wait_and_throw();
    sycl::free(dPairs, *sys->queue_);
}

void saveCoordinates(System *sys, size_t block)
{
    const auto &b = sys->blocksHost_[block];
    size_t      n = 3*b.natom*b.stride;
    sys->needSaved(block);
    sys->queue_->memcpy(sys->saved_[block], sys->x_ + b.xOffset, n*sizeof(int64_t));
}

void restoreCoordinates(System *sys, size_t block)
{
    const auto &b = sys->blocksHost_[block];
    if (sys->saved_[block])
    {
        sys->queue_->memcpy(sys->x_ + b.xOffset, sys->saved_[block], 3*b.natom*b.stride*sizeof(int64_t));
        allListsDirty(sys);
        vsitesDirty(sys, block);
    }
}

void downloadBlock(System *sys, size_t block, int64_t *x, float *f)
{
    const auto &b = sys->blocksHost_[block];
    size_t      n = 3*b.natom*b.stride;
    sys->queue_->memcpy(x, sys->x_ + b.xOffset, n*sizeof(int64_t));
    if (f)
    {
        sys->queue_->memcpy(f, sys->f_ + b.xOffset, n*sizeof(float));
    }
    sys->queue_->wait_and_throw();
}


void downloadForces(System *sys, float *const *f)
{
    bool any = false;
    for (size_t b = 0; b < sys->blocksHost_.size(); b++)
    {
        if (f[b])
        {
            const auto &db = sys->blocksHost_[b];
            sys->queue_->memcpy(f[b], sys->f_ + db.xOffset, 3*db.natom*db.stride*sizeof(float));
            any = true;
        }
    }
    if (any)
    {
        sys->queue_->wait_and_throw();
    }
}

//! The largest number of energy types of a block in computeDeviations
constexpr uint32_t maxDeviationTypes = 32;

//! The work items of a group that sums the conformations of a target of a dimer, and the pairs of a chunk, see computeDeviations
constexpr uint32_t deviationGroupSize = 64;

/*! \brief Add pairs of weight and loss in order, with a work-group that loads them into local memory
 * Each work item of the group loads a pair of the next chunk while the
 * first adds those of the chunk before, in order, such that the sums are
 * those of adding them one after the other.
 * \param[in]  it     The work item
 * \param[in]  lw     The weights of a chunk, in local memory of the size of the group
 * \param[in]  ll     The losses of a chunk, as lw
 * \param[in]  n      The number of pairs
 * \param[in]  pair   Returns the weight and the loss of pair k
 * \param[out] sw     The sum of the weights, in the first work item
 * \param[out] sl     The sum of the losses, in the first work item
 */
template <typename Pair>
static inline void sumPairsLocal(sycl::nd_item<1> it, double *lw, double *ll, uint64_t n, Pair pair,
                                 double *sw, double *sl)
{
#if defined(__clang__)
#pragma clang fp contract(off)
#endif
    const uint32_t lid = it.get_local_id(0);
    const uint32_t G   = it.get_local_range(0);
    double         w   = 0, l = 0;
    *sw = 0;
    *sl = 0;
    if (lid < n)
    {
        pair(lid, &w, &l);
    }
    for (uint64_t base = 0; base < n; base += G)
    {
        lw[lid] = w;
        ll[lid] = l;
        sycl::group_barrier(it.get_group());
        // The pair of the next chunk, loaded while the first work item adds
        const uint64_t next = base + G + lid;
        if (next < n)
        {
            pair(next, &w, &l);
        }
        if (lid == 0)
        {
            const uint64_t m = sycl::min<uint64_t>(G, n - base);
            for (uint64_t k = 0; k < m; k++)
            {
                *sw += lw[k];
                *sl += ll[k];
            }
        }
        sycl::group_barrier(it.get_group());
    }
}

/*! \brief The loss of a deviation, as loss in loss_function.h with a scaling factor of one
 * \param[in] lf     The loss function, see DeviationSystem::lossFunction
 * \param[in] deltaE The deviation
 * \return the loss
 */
static inline double deviationLoss(int lf, double deltaE)
{
#if defined(__clang__)
#pragma clang fp contract(off)
#endif
    switch (lf)
    {
    case 0:
        return deltaE*deltaE;
    case 1:
        return sycl::fabs(deltaE);
    case 2:
        return 1.0*(sycl::sqrt(deltaE*deltaE+1) - 1);
    default:
        {
            double sdea = sycl::sqrt(deltaE*deltaE+1);
            return 1.0*(1 - sdea + deltaE*sycl::log(deltaE + sdea));
        }
    }
}

/*! \brief The energy of a type of a block in a slot, as GpuTrainingSystem::typeEnergies makes it
 * \param[in] t     The type
 * \param[in] e     The energy arrays of the block
 * \param[in] st    The stride of the block
 * \param[in] s     The slot
 * \param[in] npot  The number of energy arrays of the block
 * \return the energy
 */
static inline double deviationTypeEnergy(const DeviationType &t, const double *e, uint64_t st,
                                         uint64_t s, uint32_t npot)
{
#if defined(__clang__)
#pragma clang fp contract(off)
#endif
    switch (t.kind)
    {
    case deviationTerm:
        return 0.0 + e[t.source*st + s];
    case deviationEpot:
        {
            double v = 0.0;
            for (uint32_t p = 0; p < npot; p++)
            {
                const double *ep = e + static_cast<uint64_t>(p)*pairEnergyTerms*st + s;
                v = v + (ep[0] + ep[st] + ep[2*st]);
            }
            return v;
        }
    case deviationExchange:
        {
            double x = t.source >= 0 ? 0.0 + e[t.source*st + s] : 0.0;
            return x + (0.0 + e[t.source2*st + s]);
        }
    default:
        return 0.0;
    }
}

void createDeviations(System *sys, const DeviationSystem &d)
{
    uint32_t nb    = sys->nblock_;
    uint64_t nconf = d.blockFirstConf[nb];
    // The energies at fixed places, as the blocks one after the other
    sys->needFixedEnergies();
    // The buffers of an earlier call
    sys->queue_->wait_and_throw();
    sys->release(sys->devTypes_);
    sys->release(sys->devBlockFirstType_);
    sys->release(sys->devSlotOfConf_);
    sys->release(sys->devBlockFirstConf_);
    sys->release(sys->devDimers_);
    sys->release(sys->devMatches_);
    sys->release(sys->devTargets_);
    sys->release(sys->devWeights_);
    sys->release(sys->devEqm_);
    sys->release(sys->devHave_);
    sys->release(sys->devMonomers_);
    sys->release(sys->devEpotWeights_);
    sys->release(sys->devEpotEqm_);
    sys->release(sys->devEpotHave_);
    sys->release(sys->devDimerSums_);
    sys->release(sys->devTerms_);
    sys->release(sys->devEpotTerms_);
    sys->release(sys->devForces_);
    sys->release(sys->devForceReference_);
    sys->release(sys->devForceHave_);
    sys->release(sys->devForceAtoms_);
    sys->release(sys->devForceTerms_);
    sys->release(sys->devForceSums_);
    sys->release(sys->devConfs_);
    sys->release(sys->devMonoOfConf_);
    sys->release(sys->devForceOfConf_);
    sys->dev_               = d;
    sys->dimerLocal_        = std::getenv("ACT_NO_GPU_DIMER_LOCAL") == nullptr;
    // The lists whose energies before the relaxation the deviations use:
    // those of the energy arrays of the electrostatic types of the dimers
    // and of the types of their monomers that match those, see computeDeviations
    sys->release(sys->listBefore_);
    if (std::getenv("ACT_NO_GPU_ELEC_BEFORE") == nullptr && sys->nlist_ > 0)
    {
        std::vector<std::vector<char>> need(nb);
        for (uint32_t b = 0; b < nb; b++)
        {
            need[b].assign(sys->blocksHost_[b].nenergy, 0);
        }
        auto mark = [&need](uint32_t b, const DeviationType &t)
        {
            auto &n = need[b];
            if (t.kind == deviationEpot)
            {
                std::fill(n.begin(), n.end(), 1);
                return;
            }
            for (int32_t src : { t.source, t.kind == deviationExchange ? t.source2 : -1 })
            {
                if (src >= 0 && static_cast<size_t>(src)/pairEnergyTerms < n.size())
                {
                    n[src/pairEnergyTerms] = 1;
                }
            }
        };
        for (size_t k = 0; k < d.ndimer; k++)
        {
            const auto &dm = d.dimers[k];
            uint32_t    t0 = d.blockFirstType[dm.dimer];
            uint32_t    nt = d.blockFirstType[dm.dimer + 1] - t0;
            for (uint32_t i = 0; i < nt; i++)
            {
                if (!(d.types[t0 + i].role & deviationElec))
                {
                    continue;
                }
                mark(dm.dimer, d.types[t0 + i]);
                for (int j = 0; j < 2; j++)
                {
                    uint32_t m  = dm.monomer[j];
                    int32_t  mi = d.matches[dm.matchOffset + 2*i + j];
                    if (m != noBlock && mi >= 0)
                    {
                        mark(m, d.types[d.blockFirstType[m] + mi]);
                    }
                }
            }
        }
        std::vector<char> before(sys->nlist_, 0);
        for (uint32_t li = 0; li < sys->nlist_; li++)
        {
            const auto &l = sys->listsHost_[li];
            const auto &n = need[l.block];
            before[li]    = l.energyIndex < n.size() ? n[l.energyIndex] : 1;
        }
        sys->listBefore_ = sys->allocate<char>(sys->nlist_);
        sys->upload(sys->listBefore_, before.data(), sys->nlist_);
        sys->queue_->wait_and_throw();
    }
    sys->devTypes_          = sys->allocate<DeviationType>(d.blockFirstType[nb]);
    sys->devBlockFirstType_ = sys->allocate<uint32_t>(nb + 1);
    sys->devSlotOfConf_     = sys->allocate<uint32_t>(nconf);
    sys->devBlockFirstConf_ = sys->allocate<uint64_t>(nb + 1);
    sys->devDimers_         = sys->allocate<DeviationDimer>(d.ndimer);
    sys->devMatches_        = sys->allocate<int32_t>(d.nmatch);
    sys->devTargets_        = sys->allocate<int32_t>(d.ntarget);
    sys->devWeights_        = sys->allocate<double>(d.nweight);
    sys->devEqm_            = sys->allocate<double>(d.nweight*d.ntarget);
    sys->devHave_           = sys->allocate<char>(d.nweight*d.ntarget);
    sys->devMonomers_       = sys->allocate<DeviationMonomer>(d.nmonomer);
    sys->devEpotWeights_    = sys->allocate<double>(d.nepot);
    sys->devEpotEqm_        = sys->allocate<double>(d.nepot);
    sys->devEpotHave_       = sys->allocate<char>(d.nepot);
    sys->devDimerSums_      = sys->allocate<double>(2*d.ndimer*d.ntarget);
    sys->devNDimerConf_     = d.ndimer > 0 ? d.dimers[d.ndimer-1].confOffset + d.dimers[d.ndimer-1].nconf : 0;
    sys->devNMonoConf_      = d.nmonomer > 0 ? d.monomers[d.nmonomer-1].confOffset + d.monomers[d.nmonomer-1].nconf : 0;
    sys->devTerms_          = sys->allocate<double>(2*sys->devNDimerConf_*d.ntarget);
    sys->devEpotTerms_      = sys->allocate<double>(2*sys->devNMonoConf_);
    sys->devNForceConf_     = d.nforce > 0 ? d.forces[d.nforce-1].confOffset + d.forces[d.nforce-1].nconf : 0;
    sys->devForces_         = sys->allocate<DeviationForce>(d.nforce);
    sys->devForceReference_ = sys->allocate<float>(d.nforceReference);
    sys->devForceHave_      = sys->allocate<char>(d.nforceHave);
    sys->devForceAtoms_     = sys->allocate<uint32_t>(d.nforceAtom);
    sys->devForceTerms_     = sys->allocate<double>(2*sys->devNForceConf_);
    sys->devForceSums_      = sys->allocate<double>(2*d.nforce);
    sys->upload(sys->devForces_, d.forces, d.nforce);
    sys->devForceConfHost_.resize(d.nforce);
    for (size_t k = 0; k < d.nforce; k++)
    {
        sys->devForceConfHost_[k] = d.forces[k].nconf;
    }
    sys->upload(sys->devForceReference_, d.forceReference, d.nforceReference);
    sys->upload(sys->devForceHave_, d.forceHave, d.nforceHave);
    sys->upload(sys->devForceAtoms_, d.forceAtoms, d.nforceAtom);
    sys->upload(sys->devTypes_, d.types, d.blockFirstType[nb]);
    sys->upload(sys->devBlockFirstType_, d.blockFirstType, nb + 1);
    sys->upload(sys->devSlotOfConf_, d.slotOfConf, nconf);
    sys->upload(sys->devBlockFirstConf_, d.blockFirstConf, nb + 1);
    sys->upload(sys->devDimers_, d.dimers, d.ndimer);
    sys->upload(sys->devMatches_, d.matches, d.nmatch);
    sys->upload(sys->devTargets_, d.targets, d.ntarget);
    sys->upload(sys->devWeights_, d.weights, d.nweight);
    sys->upload(sys->devEqm_, d.eqm, d.nweight*d.ntarget);
    sys->upload(sys->devHave_, d.have, d.nweight*d.ntarget);
    sys->upload(sys->devMonomers_, d.monomers, d.nmonomer);
    sys->upload(sys->devEpotWeights_, d.epotWeights, d.nepot);
    sys->upload(sys->devEpotEqm_, d.epotEqm, d.nepot);
    sys->upload(sys->devEpotHave_, d.epotHave, d.nepot);
    // Where each conformation belongs, see DeviationConf
    std::vector<DeviationConf> confs(sys->devNDimerConf_);
    for (size_t k = 0; k < d.ndimer; k++)
    {
        const auto &dm = d.dimers[k];
        for (uint32_t c = 0; c < dm.nconf; c++)
        {
            auto &dc   = confs[dm.confOffset + c];
            dc.dimer   = static_cast<uint32_t>(k);
            dc.conf    = c;
            dc.slot[0] = d.slotOfConf[d.blockFirstConf[dm.dimer] + c];
            for (int j = 0; j < 2; j++)
            {
                uint32_t m    = dm.monomer[j];
                dc.slot[1+j] = (m != noBlock && c < d.blockFirstConf[m + 1] - d.blockFirstConf[m])
                    ? d.slotOfConf[d.blockFirstConf[m] + c] : noSlot;
            }
        }
    }
    std::vector<uint32_t> monoOf(sys->devNMonoConf_), forceOf(sys->devNForceConf_);
    for (size_t k = 0; k < d.nmonomer; k++)
    {
        std::fill(monoOf.begin() + d.monomers[k].confOffset,
                  monoOf.begin() + d.monomers[k].confOffset + d.monomers[k].nconf, static_cast<uint32_t>(k));
    }
    for (size_t k = 0; k < d.nforce; k++)
    {
        std::fill(forceOf.begin() + d.forces[k].confOffset,
                  forceOf.begin() + d.forces[k].confOffset + d.forces[k].nconf, static_cast<uint32_t>(k));
    }
    sys->devConfs_       = sys->allocate<DeviationConf>(std::max<size_t>(confs.size(), 1));
    sys->devMonoOfConf_  = sys->allocate<uint32_t>(std::max<size_t>(monoOf.size(), 1));
    sys->devForceOfConf_ = sys->allocate<uint32_t>(std::max<size_t>(forceOf.size(), 1));
    sys->upload(sys->devConfs_, confs.data(), confs.size());
    sys->upload(sys->devMonoOfConf_, monoOf.data(), monoOf.size());
    sys->upload(sys->devForceOfConf_, forceOf.data(), forceOf.size());
    // The local vectors are gone after this function
    sys->queue_->wait_and_throw();
}

void keepEnergies(System *sys, const char *use, bool before)
{
    if (!sys->fixedStart_ || sys->nenergyAll_ == 0)
    {
        return;
    }
    // The energies of the blocks computed last are one after the other, at
    // energyStart_, see computeBlocksInPlace
    auto     dU  = sys->deviceMask(use, sys->nblock_);
    auto     dE  = sys->energies_;
    auto     dES = sys->energyStart_;
    auto     dFS = sys->fixedStart_;
    auto     dK  = before ? sys->energiesBefore_ : sys->energiesAfter_;
    uint32_t nb  = sys->nblock_;
    sys->queue_->parallel_for(sycl::range<1>(sys->nenergyAll_), [=](sycl::id<1> id)
    {
        uint64_t w  = id[0];
        uint32_t lo = 0, hi = nb;
        while (hi - lo > 1)
        {
            uint32_t mid = (lo + hi)/2;
            if (dFS[mid] <= w)
            {
                lo = mid;
            }
            else
            {
                hi = mid;
            }
        }
        if (dU[lo])
        {
            dK[w] = dE[dES[lo] + (w - dFS[lo])];
        }
    });
}

/*! \brief As computeDeviations, or for the candidates of a step of the chain only
 * \param[in]  sys        The system
 * \param[in]  use        Whether to use each block
 * \param[out] dimerSums  As computeDeviations
 * \param[out] epotTerms  As computeDeviations
 * \param[out] forceSums  As computeDeviations
 * \param[in]  narrow     If not nullptr, the candidates of a step of the chain,
 *                        see System::chainCandRow_: the terms of the
 *                        conformations of these only, without dimers, and
 *                        the sums of the forces are left to chainNarrowAfter
 * \param[in]  narrowWork The work items of each kind of the candidates
 */
static void computeDeviationsLow(System *sys, const char *use, double *dimerSums, double *epotTerms,
                                 double *forceSums, const CandidateView *narrow, const uint64_t *narrowWork)
{
    const auto &d       = sys->dev_;
    auto        dU      = sys->deviceMask(use, sys->nblock_);
    auto       *queue   = sys->queue_;
    auto        dB      = sys->blocks_;
    auto        dT      = sys->devTypes_;
    auto        dBFT    = sys->devBlockFirstType_;
    auto        dSOC    = sys->devSlotOfConf_;
    auto        dBFC    = sys->devBlockFirstConf_;
    auto        dD      = sys->devDimers_;
    auto        dM      = sys->devMatches_;
    auto        dTg     = sys->devTargets_;
    auto        dW      = sys->devWeights_;
    auto        dQ      = sys->devEqm_;
    auto        dH      = sys->devHave_;
    auto        dMo     = sys->devMonomers_;
    auto        dEW     = sys->devEpotWeights_;
    auto        dEQ     = sys->devEpotEqm_;
    auto        dEH     = sys->devEpotHave_;
    auto        dTe     = sys->devTerms_;
    auto        dETe    = sys->devEpotTerms_;
    auto        dDS     = sys->devDimerSums_;
    auto        dFS     = sys->fixedStart_;
    auto        dA      = sys->energiesAfter_;
    auto        dBe     = sys->energiesBefore_;
    uint32_t    ntarget = d.ntarget;
    uint32_t    ndimer  = d.ndimer;
    uint64_t    ndc     = sys->devNDimerConf_, nmc = sys->devNMonoConf_;
    int         lf      = d.lossFunction;
    int32_t     allElecType = d.allElecType, exchIndType = d.exchIndType, inductionType = d.inductionType;
    int32_t     exchDispType = d.exchDispType;
    auto        dDC     = sys->devConfs_;
    auto        dMOC    = sys->devMonoOfConf_;
    auto        dFOC    = sys->devForceOfConf_;
    // The weight and loss of each target of each conformation of each dimer,
    // with the energies made as compactInteraction makes them
    if (ndc > 0 && ntarget > 0)
    {
        queue->parallel_for(sycl::range<1>(ndc), [=](sycl::id<1> id)
        {
#if defined(__clang__)
#pragma clang fp contract(off)
#endif
            uint64_t                 gc  = id[0];
            const DeviationConf      dc  = dDC[gc];
            const DeviationDimer    &dm  = dD[dc.dimer];
            if (!dU[dm.dimer])
            {
                return;
            }
            uint64_t                 c   = dc.conf;
            const DeviceSystemBlock &bd  = dB[dm.dimer];
            uint32_t                 t0  = dBFT[dm.dimer];
            uint32_t                 nt  = dBFT[dm.dimer + 1] - t0;
            uint32_t                 sD  = dc.slot[0];
            const double            *aD  = dA + dFS[dm.dimer];
            const double            *eD  = dBe + dFS[dm.dimer];
            int indEntry = -1, corrEntry = -1;
            for (uint32_t i = 0; i < nt; i++)
            {
                indEntry  = (dT[t0 + i].role & deviationInduction) ? static_cast<int>(i) : indEntry;
                corrEntry = (dT[t0 + i].role & deviationInductionCorrection) ? static_cast<int>(i) : corrEntry;
            }
            double act[maxDeviationTypes], bef[maxDeviationTypes];
            // subtractMonomers, before the relaxation only for the
            // electrostatic types, of which calcInduction uses those
            for (uint32_t i = 0; i < nt; i++)
            {
                const DeviationType &ty   = dT[t0 + i];
                const bool           elec = (ty.role & deviationElec) != 0;
                double edim = deviationTypeEnergy(ty, aD, bd.stride, sD, bd.nenergy);
                double edb4 = elec ? deviationTypeEnergy(ty, eD, bd.stride, sD, bd.nenergy) : 0.0;
                for (int j = 0; j < 2; j++)
                {
                    uint32_t m  = dm.monomer[j];
                    int32_t  mi = dM[dm.matchOffset + 2*i + j];
                    if (dc.slot[1+j] != noSlot && mi >= 0)
                    {
                        edim -= deviationTypeEnergy(dT[dBFT[m] + mi], dA + dFS[m], dB[m].stride,
                                                    dc.slot[1+j], dB[m].nenergy);
                    }
                }
                for (int j = 0; elec && j < 2; j++)
                {
                    uint32_t m  = dm.monomer[j];
                    int32_t  mi = dM[dm.matchOffset + 2*i + j];
                    if (dc.slot[1+j] != noSlot && mi >= 0)
                    {
                        edb4 -= deviationTypeEnergy(dT[dBFT[m] + mi], dBe + dFS[m], dB[m].stride,
                                                    dc.slot[1+j], dB[m].nenergy);
                    }
                }
                act[i] = edim;
                bef[i] = edb4;
            }
            // calcInduction
            bool   haveInduction = false;
            double eInduction    = 0, eAllElec = 0, eExchInd = 0, eExchDisp = 0;
            for (uint32_t i = 0; i < nt; i++)
            {
                uint32_t role = dT[t0 + i].role;
                if (role & deviationElec)
                {
                    if (bef[i] != act[i])
                    {
                        eInduction   += act[i] - bef[i];
                        act[i]        = bef[i];
                        haveInduction = true;
                    }
                    eAllElec += act[i];
                }
                else
                {
                    if (role & deviationExchangeRole)
                    {
                        eExchInd += act[i];
                    }
                    // The van der Waals energy, in the order of the types
                    if (role & (deviationExchangeRole | deviationDispersionRole))
                    {
                        eExchDisp += act[i];
                    }
                }
            }
            // The induction of a potential, such as the 1/r^4 term of
            // LJ12_6_4, is part of the induction, as calcInduction in
            // forcecomputer.cpp (issue 1032)
            double induction      = indEntry >= 0 ? act[indEntry] : 0.0;
            bool   haveInductionC = indEntry >= 0;
            if (haveInduction)
            {
                eInduction    += induction;
                induction      = eInduction;
                haveInductionC = true;
                eAllElec      += eInduction;
                eExchInd      += eInduction;
            }
            else if (indEntry >= 0)
            {
                eAllElec += induction;
                eExchInd += induction;
            }
            // potentialCorrection and addCorrection, to the induction
            if (corrEntry >= 0)
            {
                double correction = act[corrEntry];
                eAllElec      += correction;
                eExchInd      += correction;
                induction      = (haveInductionC ? induction : 0.0) + correction;
                haveInductionC = true;
            }
            double w = dW[dm.refOffset + c];
            for (uint32_t j = 0; j < ntarget; j++)
            {
                int32_t tt   = dTg[j];
                double  v    = 0;
                bool    have = false;
                if (tt == allElecType)
                {
                    v    = eAllElec;
                    have = true;
                }
                else if (tt == exchIndType)
                {
                    v    = eExchInd;
                    have = true;
                }
                else if (tt == exchDispType)
                {
                    v    = eExchDisp;
                    have = true;
                }
                else if (tt == inductionType)
                {
                    v    = induction;
                    have = haveInductionC;
                }
                else
                {
                    for (uint32_t i = 0; i < nt; i++)
                    {
                        if (dT[t0 + i].type == tt)
                        {
                            v    = act[i];
                            have = static_cast<int>(i) != corrEntry;
                        }
                    }
                }
                uint64_t r   = dm.refOffset*ntarget + static_cast<uint64_t>(j)*dm.nconf + c;
                bool     use = have && dH[r] && sycl::isfinite(v);
                double   de  = use ? dQ[r] - v : 0.0;
                double   wi  = use ? w : 0.0;
                dTe[2*(gc*ntarget + j)]     = wi;
                dTe[2*(gc*ntarget + j) + 1] = wi*deviationLoss(lf, de);
            }
        });
    }
    // The weight and loss of the potential energy of each conformation of each topology
    if (nmc > 0)
    {
        const auto epotTerm = [=](uint64_t gc)
        {
#if defined(__clang__)
#pragma clang fp contract(off)
#endif
            const DeviationMonomer  &mo = dMo[dMOC[gc]];
            if (!dU[mo.block])
            {
                return;
            }
            uint64_t                 c  = gc - mo.confOffset;
            const DeviceSystemBlock &bm = dB[mo.block];
            int                      ep = -1;
            for (uint32_t i = dBFT[mo.block]; i < dBFT[mo.block + 1]; i++)
            {
                ep = dT[i].kind == deviationEpot ? static_cast<int>(i) : ep;
            }
            double   wq = 0, lq = 0;
            uint64_t q  = mo.refOffset + c;
            if (ep >= 0)
            {
                double e = deviationTypeEnergy(dT[ep], dA + dFS[mo.block], bm.stride,
                                               dSOC[dBFC[mo.block] + c], bm.nenergy);
                if (dEH[q] && sycl::isfinite(e))
                {
                    wq = dEW[q];
                    lq = dEW[q] * deviationLoss(lf, dEQ[q] - e);
                }
            }
            dETe[2*gc]     = wq;
            dETe[2*gc + 1] = lq;
        };
        if (narrow)
        {
            // The conformations of the candidates of the step
            const CandidateView cv  = *narrow;
            auto                dCM = sys->chainMols_;
            if (narrowWork[candEpot] > 0)
            {
                queue->parallel_for(sycl::range<1>(narrowWork[candEpot]), [=](sycl::id<1> id)
                {
                    const CandidateItem it = cv.find(candEpot, id[0]);
                    epotTerm(dMo[dCM[it.index].monomer].confOffset + it.local);
                });
            }
        }
        else
        {
            queue->parallel_for(sycl::range<1>(nmc), [=](sycl::id<1> id)
            {
                epotTerm(id[0]);
            });
        }
    }
    // The sum over the conformations of each dimer in order, as addLosses
    if (ndimer > 0 && ntarget > 0 && sys->dimerLocal_)
    {
        // A work-group for each target of each dimer, see System::dimerLocal_
        const uint32_t G = deviationGroupSize;
        queue->submit([&](sycl::handler &h)
        {
            sycl::local_accessor<double, 1> lw(sycl::range<1>(G), h);
            sycl::local_accessor<double, 1> ll(sycl::range<1>(G), h);
            h.parallel_for(sycl::nd_range<1>(static_cast<size_t>(ndimer)*ntarget*G, G), [=](sycl::nd_item<1> it)
            {
                uint32_t              kj = it.get_group(0);
                uint32_t              k  = kj/ntarget;
                uint32_t              j  = kj%ntarget;
                const DeviationDimer &dm = dD[k];
                if (!dU[dm.dimer])
                {
                    // The same for all work items of the group
                    return;
                }
                const double *te = dTe + 2*(dm.confOffset*ntarget + j);
                double        sw, sl;
                sumPairsLocal(it, &lw[0], &ll[0], dm.nconf, [=](uint64_t c, double *w, double *l)
                {
                    *w = te[2*c*ntarget];
                    *l = te[2*c*ntarget + 1];
                }, &sw, &sl);
                if (it.get_local_id(0) == 0)
                {
                    dDS[2*(k*ntarget + j)]     = sw;
                    dDS[2*(k*ntarget + j) + 1] = sl;
                }
            });
        });
    }
    else if (ndimer > 0 && ntarget > 0)
    {
        queue->parallel_for(sycl::range<1>(ndimer*ntarget), [=](sycl::id<1> id)
        {
#if defined(__clang__)
#pragma clang fp contract(off)
#endif
            uint32_t              k  = id[0]/ntarget;
            uint32_t              j  = id[0]%ntarget;
            const DeviationDimer &dm = dD[k];
            if (!dU[dm.dimer])
            {
                return;
            }
            double                sw = 0, sl = 0;
            for (uint64_t c = 0; c < dm.nconf; c++)
            {
                sw += dTe[2*((dm.confOffset + c)*ntarget + j)];
                sl += dTe[2*((dm.confOffset + c)*ntarget + j) + 1];
            }
            dDS[2*(k*ntarget + j)]     = sw;
            dDS[2*(k*ntarget + j) + 1] = sl;
        });
    }
    // The number of force components and their loss of each conformation
    // of each molecule with reference forces, as calc_force_loss in
    // devcomputer.cpp: the difference in single precision, as the forces
    auto     dFo  = sys->devForces_;
    auto     dFR  = sys->devForceReference_;
    auto     dFH  = sys->devForceHave_;
    auto     dFA  = sys->devForceAtoms_;
    auto     dFTe = sys->devForceTerms_;
    auto     dFSu = sys->devForceSums_;
    auto     dF   = sys->f_;
    uint32_t nfo  = d.nforce;
    uint64_t nfc  = sys->devNForceConf_;
    if (nfc > 0)
    {
        const auto forceTerm = [=](uint64_t gc)
        {
#if defined(__clang__)
#pragma clang fp contract(off)
#endif
            const DeviationForce    &fo = dFo[dFOC[gc]];
            if (!dU[fo.block])
            {
                return;
            }
            uint64_t                 c  = gc - fo.confOffset;
            const DeviceSystemBlock &b  = dB[fo.block];
            uint64_t                 st = b.stride;
            const float             *f  = dF + b.xOffset + dSOC[dBFC[fo.block] + c];
            double www = 0, lss = 0;
            if (dFH[fo.haveOffset + c])
            {
                const float *ref = dFR + fo.refOffset + c*fo.natom*3;
                for (uint32_t i = 0; i < fo.natom; i++)
                {
                    uint32_t a = dFA[fo.atomOffset + i];
                    for (int m = 0; m < 3; m++)
                    {
                        float fc = f[(3*a + m)*st];
                        if (sycl::isfinite(fc))
                        {
                            float df = fc - ref[3*i + m];
                            lss += deviationLoss(lf, static_cast<double>(df));
                            www += 1;
                        }
                    }
                }
            }
            dFTe[2*gc]     = www;
            dFTe[2*gc + 1] = lss;
        };
        if (narrow)
        {
            // The conformations of the candidates of the step, their sums
            // are made by chainNarrowAfter
            const CandidateView cv  = *narrow;
            auto                dCM = sys->chainMols_;
            if (narrowWork[candForce] > 0)
            {
                queue->parallel_for(sycl::range<1>(narrowWork[candForce]), [=](sycl::id<1> id)
                {
                    const CandidateItem it = cv.find(candForce, id[0]);
                    forceTerm(dFo[dCM[it.index].force].confOffset + it.local);
                });
            }
            return;
        }
        queue->parallel_for(sycl::range<1>(nfc), [=](sycl::id<1> id)
        {
            forceTerm(id[0]);
        });
        // The sum over the conformations of each molecule in order
        queue->parallel_for(sycl::range<1>(nfo), [=](sycl::id<1> id)
        {
#if defined(__clang__)
#pragma clang fp contract(off)
#endif
            const DeviationForce &fo = dFo[id[0]];
            if (!dU[fo.block])
            {
                return;
            }
            double sw = 0, sl = 0;
            for (uint64_t c = 0; c < fo.nconf; c++)
            {
                sw += dFTe[2*(fo.confOffset + c)];
                sl += dFTe[2*(fo.confOffset + c) + 1];
            }
            dFSu[2*id[0]]     = sw;
            dFSu[2*id[0] + 1] = sl;
        });
    }
    // Only the chain passes none, the vector of the sums of the dimers
    // is empty, so that its data may be a null pointer, without dimers
    if (!dimerSums && !epotTerms && !forceSums)
    {
        // They stay on the GPU, see chainComputeChi2
        return;
    }
    // The sums of the dimers and the terms of the potential energy to the host
    size_t  nd = 2*static_cast<size_t>(ndimer)*ntarget;
    size_t  ne = 2*nmc;
    size_t  nf = 2*static_cast<size_t>(nfo);
    double *hS = sys->devSumsHost_.reserve(*queue, std::max<size_t>(nd + ne + nf, 1));
    if (nd > 0)
    {
        queue->memcpy(hS, dDS, nd*sizeof(double));
    }
    if (ne > 0)
    {
        queue->memcpy(hS + nd, dETe, ne*sizeof(double));
    }
    if (nf > 0)
    {
        queue->memcpy(hS + nd + ne, dFSu, nf*sizeof(double));
    }
    queue->wait_and_throw();
    std::copy(hS, hS + nd, dimerSums);
    std::copy(hS + nd, hS + nd + ne, epotTerms);
    std::copy(hS + nd + ne, hS + nd + ne + nf, forceSums);
}

void computeDeviations(System *sys, const char *use, double *dimerSums, double *epotTerms,
                       double *forceSums)
{
    computeDeviationsLow(sys, use, dimerSums, epotTerms, forceSums, nullptr, nullptr);
}

void createMultipoles(System *sys, const MultipoleSystem &mp)
{
    sys->release(sys->mpStructures_);
    sys->release(sys->mpAtomNumbers_);
    sys->release(sys->mpReferences_);
    sys->release(sys->mpSums_);
    sys->nmpStructure_  = mp.nstructure;
    sys->nmpMol_        = mp.nmol;
    sys->mpLoss_        = mp.lossFunction;
    sys->mpStructures_  = sys->allocate<MultipoleStructure>(mp.nstructure);
    sys->mpAtomNumbers_ = sys->allocate<int32_t>(mp.natomNumber);
    sys->mpReferences_  = sys->allocate<double>(mp.nreference);
    sys->mpSums_        = sys->allocate<double>(4*mp.nmol);
    sys->upload(sys->mpStructures_, mp.structures, mp.nstructure);
    sys->upload(sys->mpAtomNumbers_, mp.atomNumbers, mp.natomNumber);
    sys->upload(sys->mpReferences_, mp.references, mp.nreference);
    sys->queue_->memset(sys->mpSums_, 0, std::max<size_t>(4*mp.nmol, 1)*sizeof(double));
    sys->queue_->wait_and_throw();
}

void computeMultipoles(System *sys, const char *use, double *sums)
{
    size_t ns = sys->nmpStructure_;
    if (ns == 0)
    {
        return;
    }
    auto dU   = sys->deviceMask(use, sys->nblock_);
    auto dB   = sys->blocks_;
    auto dX   = sys->x_;
    auto dQ   = sys->charges_;
    auto dMS  = sys->mpStructures_;
    auto dAN  = sys->mpAtomNumbers_;
    auto dRef = sys->mpReferences_;
    auto dSum = sys->mpSums_;
    int  lf   = sys->mpLoss_;
    // One work item per molecule, its structures in their order, as
    // MultiPoleDevComputer::calcDeviation
    sys->queue_->parallel_for(sycl::range<1>(ns), [=](sycl::id<1> id)
    {
#if defined(__clang__)
#pragma clang fp contract(off)
#endif
        size_t first = id[0];
        uint32_t mol = dMS[first].mol;
        if (first > 0 && dMS[first - 1].mol == mol)
        {
            // Not the first structure of its molecule
            return;
        }
        if (!dU[dMS[first].block])
        {
            return;
        }
        double ndip = 0, ldip = 0, nquad = 0, lquad = 0;
        for (size_t k = first; k < ns && dMS[k].mol == mol; k++)
        {
            const MultipoleStructure &st = dMS[k];
            const DeviceSystemBlock  &b  = dB[st.block];
            const int64_t            *x  = dX + b.xOffset + st.slot;
            uint64_t                  sd = b.stride;
            // The center of the atomic numbers, in single precision as QtypeProps::computeCoC
            float coc[3] = { 0, 0, 0 };
            int   atntot = 0;
            for (uint32_t a = 0; a < st.natom; a++)
            {
                int atn = dAN[st.atomNumbers + a];
                atntot += atn;
                for (int m = 0; m < 3; m++)
                {
                    coc[m] += toNm(x[(3*a+m)*sd])*atn;
                }
            }
            if (atntot > 0)
            {
                float inv = 1.0/atntot;
                for (int m = 0; m < 3; m++)
                {
                    coc[m] = inv*coc[m];
                }
            }
            // As QtypeProps::calcMoments
            double dip[3]  = { 0, 0, 0 };
            double quad[6] = { 0, 0, 0, 0, 0, 0 };
            for (uint32_t a = 0; a < st.natom; a++)
            {
                const double *q4 = dQ + 4*(b.atomOffset + a);
                double        q  = q4[0] + q4[1];
                float         r[3];
                for (int m = 0; m < 3; m++)
                {
                    r[m] = toNm(x[(3*a+m)*sd]) - coc[m];
                }
                int qi = 0;
                for (int m = 0; m < 3; m++)
                {
                    dip[m] += r[m]*q;
                    for (int n = m; n < 3; n++)
                    {
                        quad[qi++] += 1.5*q*(r[m]*r[n]);
                    }
                }
            }
            // Traceless, the diagonal at 0, 3 and 5
            double tr = 0;
            for (int d : { 0, 3, 5 })
            {
                tr += quad[d]/3.0;
            }
            for (int d : { 0, 3, 5 })
            {
                quad[d] -= tr;
            }
            if (st.dipole >= 0)
            {
                for (int m = 0; m < 3; m++)
                {
                    ldip += deviationLoss(lf, dip[m] - dRef[st.dipole + m]);
                }
                ndip += 1;
            }
            if (st.quadrupole >= 0)
            {
                for (int m = 0; m < 6; m++)
                {
                    lquad += deviationLoss(lf, quad[m] - dRef[st.quadrupole + m]);
                }
                nquad += 1;
            }
        }
        double *out = dSum + 4*mol;
        out[0] = ndip;
        out[1] = ldip;
        out[2] = nquad;
        out[3] = lquad;
    });
    if (sums)
    {
        sys->queue_->memcpy(sums, dSum, 4*sys->nmpMol_*sizeof(double));
        sys->queue_->wait_and_throw();
    }
}

uint64_t blockAtomOffset(const System *sys, size_t block)
{
    return sys->blocksHost_[block].atomOffset;
}

/*! \brief Make the candidates of the steps of the chain, see System::chainCandRow_
 * Without them, if the molecules of the replicas are not the same one
 * after the other, with moving shells or with dimers, the kernels of the
 * steps run over all molecules.
 * \param[in] sys The system, with the chain
 * \param[in] c   The chain
 */
static void createCandidates(System *sys, const ChainSystem &c)
{
    sys->release(sys->chainCandRow_);
    sys->release(sys->chainCandMol_);
    sys->release(sys->chainCandCum_);
    sys->release(sys->chainCandStart_);
    sys->release(sys->chainMolBlocks_);
    sys->release(sys->chainBlockWork_);
    sys->chainNarrow_ = false;
    sys->chainPrimed_ = false;
    sys->chainCandTotalHost_.clear();
    const size_t nrep  = std::max<size_t>(c.nreplica, 1);
    const size_t nb    = sys->nblock_;
    const size_t np    = c.nparam;
    const size_t nmol0 = c.nmol/nrep;
    if (c.nmol == 0 || c.nmol % nrep != 0 || np == 0 || nb == 0 || sys->nmovingPart_ > 0 || sys->dev_.ndimer > 0 ||
        std::getenv("ACT_NO_GPU_CHAIN_NARROW"))
    {
        return;
    }
    // The blocks of each molecule
    std::vector<int32_t> molBlocks(4*c.nmol, -1);
    for (size_t b = 0; b < nb; b++)
    {
        int32_t m = c.blockMol[b], what = c.blockWhat[b];
        if (m < 0)
        {
            continue;
        }
        if (static_cast<size_t>(m) >= c.nmol || what < 0 || what > 3 || molBlocks[4*m + what] >= 0)
        {
            return;
        }
        molBlocks[4*m + what] = static_cast<int32_t>(b);
    }
    // Where the chunks of each block start, those of a block without lists where those of the next
    std::vector<uint64_t> blockWork(nb + 1, sys->nwork_);
    for (size_t b = 0; b < nb; b++)
    {
        if (sys->firstList_[b] < sys->listsHost_.size())
        {
            blockWork[b] = sys->listsHost_[sys->firstList_[b]].workOffset;
        }
    }
    // The work of each kind of each molecule
    std::vector<uint64_t> work(candKinds*c.nmol, 0);
    for (size_t m = 0; m < c.nmol; m++)
    {
        const auto &cm = c.mols[m];
        uint64_t   *w  = work.data() + candKinds*m;
        w[candMol]     = 1;
        for (int what = 0; what < 4; what++)
        {
            int32_t b = molBlocks[4*m + what];
            if (b >= 0)
            {
                const auto &db = sys->blocksHost_[b];
                w[candChunk]  += blockWork[b + 1] - blockWork[b];
                w[candSlot]   += db.nslot;
                w[candAtom]   += static_cast<uint64_t>(db.natom)*db.nslot;
            }
        }
        w[candEpot]  = cm.monomer >= 0 ? cm.nepot : 0;
        w[candForce] = (cm.force >= 0 && static_cast<size_t>(cm.force) < sys->devForceConfHost_.size())
            ? sys->devForceConfHost_[cm.force] : 0;
        w[candKeep]  = sys->chainSizeHost_[m];
    }
    // The molecules of each replica as those of replica 0
    for (size_t m = nmol0; m < c.nmol; m++)
    {
        const auto &cm = c.mols[m], &c0 = c.mols[m % nmol0];
        if (cm.replica != m/nmol0 || cm.depOffset != c0.depOffset || cm.ndep != c0.ndep || cm.skippable != c0.skippable ||
            !std::equal(work.begin() + candKinds*m, work.begin() + candKinds*(m + 1), work.begin() + candKinds*(m % nmol0)))
        {
            return;
        }
    }
    // The molecules of replica 0 that depend on each parameter, in their
    // order, and those that are always computed, see ChainMolecule::skippable
    std::vector<std::vector<uint32_t>> rows(np);
    for (size_t m = 0; m < nmol0; m++)
    {
        const auto &cm = c.mols[m];
        if (cm.replica != 0)
        {
            return;
        }
        for (size_t j = 0; j < np && !cm.skippable; j++)
        {
            rows[j].push_back(static_cast<uint32_t>(m));
        }
        for (uint32_t i = 0; i < cm.ndep && cm.skippable; i++)
        {
            uint32_t d = c.deps[cm.depOffset + i];
            if (d < np && (rows[d].empty() || rows[d].back() != m))
            {
                rows[d].push_back(static_cast<uint32_t>(m));
            }
        }
    }
    size_t nentry = 0;
    for (auto &row : rows)
    {
        // A parameter listed twice by a molecule
        std::sort(row.begin(), row.end());
        row.erase(std::unique(row.begin(), row.end()), row.end());
        nentry += row.size() + 1;
    }
    std::vector<uint32_t> rowStart(np + 1, 0), mol(nentry, 0), cum(candKinds*nentry, 0);
    sys->chainCandTotalHost_.assign(candKinds*np, 0);
    size_t e = 0;
    for (size_t j = 0; j < np; j++)
    {
        rowStart[j] = static_cast<uint32_t>(e);
        uint64_t total[candKinds] = { 0 };
        for (size_t i = 0; i <= rows[j].size(); i++, e++)
        {
            for (int k = 0; k < candKinds; k++)
            {
                if (total[k] > std::numeric_limits<uint32_t>::max())
                {
                    sys->chainCandTotalHost_.clear();
                    return;
                }
                cum[k*nentry + e] = static_cast<uint32_t>(total[k]);
            }
            if (i < rows[j].size())
            {
                mol[e] = rows[j][i];
                for (int k = 0; k < candKinds; k++)
                {
                    total[k] += work[candKinds*rows[j][i] + k];
                }
            }
        }
        for (int k = 0; k < candKinds; k++)
        {
            sys->chainCandTotalHost_[k*np + j] = total[k];
        }
    }
    rowStart[np] = static_cast<uint32_t>(e);
    sys->nchainCandEntry_  = nentry;
    sys->nchainMolReplica_ = nmol0;
    sys->chainCandRow_     = sys->allocate<uint32_t>(np + 1);
    sys->chainCandMol_     = sys->allocate<uint32_t>(nentry);
    sys->chainCandCum_     = sys->allocate<uint32_t>(candKinds*nentry);
    sys->chainCandStart_   = sys->allocate<uint64_t>(2*candKinds*(nrep + 1));
    sys->chainMolBlocks_   = sys->allocate<int32_t>(4*c.nmol);
    sys->chainBlockWork_   = sys->allocate<uint64_t>(nb + 1);
    sys->upload(sys->chainCandRow_, rowStart.data(), np + 1);
    sys->upload(sys->chainCandMol_, mol.data(), nentry);
    sys->upload(sys->chainCandCum_, cum.data(), candKinds*nentry);
    sys->upload(sys->chainMolBlocks_, molBlocks.data(), 4*c.nmol);
    sys->upload(sys->chainBlockWork_, blockWork.data(), nb + 1);
    sys->queue_->memset(sys->chainCandStart_, 0, 2*candKinds*(nrep + 1)*sizeof(uint64_t));
    sys->queue_->wait_and_throw();
    sys->chainNarrow_ = true;
    if (std::getenv("ACT_GPU_SYSTEM_INFO"))
    {
        // For developers: the part of the system that a step computes on average
        double mean[candKinds] = { 0 };
        for (int k = 0; k < candKinds; k++)
        {
            for (size_t j = 0; j < np; j++)
            {
                mean[k] += static_cast<double>(sys->chainCandTotalHost_[k*np + j])/np;
            }
        }
        fprintf(stderr, "GPU chain: candidates of a parameter on average %.1f of %zu molecules, %.0f of %lu chunks, "
                "%.0f of %lu particles times slots\n", mean[candMol], nmol0, mean[candChunk],
                static_cast<unsigned long>(sys->nwork_/nrep), mean[candAtom],
                static_cast<unsigned long>(sys->natomWork_/nrep));
    }
}

//! The candidates of a step of the chain, see System::chainCandRow_
static CandidateView candidateView(const System *sys, size_t step)
{
    CandidateView v;
    v.steps     = sys->chainSteps_;
    v.row       = sys->chainCandRow_;
    v.mol       = sys->chainCandMol_;
    v.cum       = sys->chainCandCum_;
    v.start     = sys->chainCandStart_ ? sys->chainCandStart_ + (step & 1)*candKinds*(sys->nchainReplica_ + 1) : nullptr;
    v.molBlocks = sys->chainMolBlocks_;
    v.blockWork = sys->chainBlockWork_;
    v.blocks    = sys->blocks_;
    v.nstep     = sys->nchainStep_;
    v.nentry    = sys->nchainCandEntry_;
    v.nrep      = sys->nchainReplica_;
    v.nmol0     = sys->nchainMolReplica_;
    v.step      = step;
    return v;
}

void createChain(System *sys, const ChainSystem &c)
{
    acmInputChanged(sys);
    sys->acmKeysReady_ = false;
    sys->chainMolsHost_.assign(c.mols, c.mols + c.nmol);
    sys->chainBlockMolHost_.assign(c.blockMol, c.blockMol + sys->nblock_);
    for (auto p : { &sys->chainDeps_ })
    {
        sys->release(*p);
    }
    sys->release(sys->chainMols_);
    sys->release(sys->chainBounds_);
    sys->release(sys->chainExtras_);
    sys->release(sys->chainTerms_);
    sys->release(sys->chainEntry_);
    sys->release(sys->chainCache_);
    sys->release(sys->chainValid_);
    sys->release(sys->chainParams_);
    sys->release(sys->chainHit_);
    sys->release(sys->chainActive_);
    sys->release(sys->chainBoundNow_);
    sys->release(sys->chainMasks_);
    sys->release(sys->chainBlockCount_);
    sys->release(sys->chainBlockMol_);
    sys->release(sys->chainBlockWhat_);
    sys->release(sys->chainChi2_);
    sys->release(sys->chainRecipeSlot_);
    sys->release(sys->chainAcmIndex_);
    sys->release(sys->chainPos_);
    sys->release(sys->chainTermStart_);
    sys->release(sys->chainGather_);
    sys->release(sys->chainTermChi2_);
    uint32_t ntarget = sys->dev_.ntarget;
    size_t nrep       = std::max<size_t>(c.nreplica, 1);
    sys->nchainMol_   = c.nmol;
    sys->nchainTerm_  = c.nterm;
    sys->nchainParam_ = c.nparam;
    sys->nchainReplica_     = nrep;
    sys->nchainRecipeValue_ = c.nrecipeValue;
    sys->nchainAcmValue_    = c.nacmValue;
    sys->chainLoss_   = c.lossFunction;
    sys->chainShellPenalty_ = c.shellFailurePenalty;
    // The sets kept of each molecule, see chainEntrySize
    sys->chainEntryHost_.assign(c.nmol, 0);
    sys->chainSizeHost_.assign(c.nmol, 0);
    uint64_t total = 0;
    for (size_t m = 0; m < c.nmol; m++)
    {
        const auto &cm = c.mols[m];
        uint64_t size  = cm.ndep + (cm.dimer >= 0 ? 2*ntarget : 0) + (cm.monomer >= 0 ? 2*cm.nepot : 0) + (cm.multipole ? 4 : 0) +
            (cm.force >= 0 ? 2 : 0) + 1;
        sys->chainEntryHost_[m] = total;
        sys->chainSizeHost_[m]  = size;
        total += 2*size;
    }
    sys->chainCacheSize_ = total;
    sys->release(sys->chainKeepItems_);
    sys->nchainKeepItem_ = 0;
    sys->release(sys->chainDepItems_);
    sys->release(sys->chainDiffer_);
    sys->nchainDepItem_ = 0;
    sys->release(sys->chainGatherItems_);
    sys->release(sys->chainBoundMol_);
    sys->release(sys->chainBoundLoss_);
    sys->nchainGatherItem_ = 0;
    sys->nchainBound_      = 0;
    const bool gatherSplit = std::getenv("ACT_NO_GPU_GATHER_SPLIT") == nullptr && c.nmol > 0;
    sys->termLocal_        = std::getenv("ACT_NO_GPU_TERM_LOCAL") == nullptr;
    if (gatherSplit && c.nbound > 0)
    {
        // The molecule of each bound, none for one that no molecule has
        std::vector<uint32_t> boundMol(c.nbound, chainNoMolecule);
        for (size_t m = 0; m < c.nmol; m++)
        {
            for (uint32_t k = 0; k < c.mols[m].nbound; k++)
            {
                boundMol[c.mols[m].boundOffset + k] = static_cast<uint32_t>(m);
            }
        }
        sys->nchainBound_    = c.nbound;
        sys->chainBoundMol_  = sys->allocate<uint32_t>(c.nbound);
        sys->chainBoundLoss_ = sys->allocate<double>(c.nbound);
        sys->upload(sys->chainBoundMol_, boundMol.data(), c.nbound);
    }
    {
        std::vector<ChainKeepItem> items;
        for (size_t m = 0; m < c.nmol; m++)
        {
            for (uint32_t i = 0; i < c.mols[m].ndep; i++)
            {
                items.push_back({ static_cast<uint32_t>(m), i });
            }
        }
        sys->nchainDepItem_ = items.size();
        if (!items.empty())
        {
            sys->chainDepItems_ = sys->allocate<ChainKeepItem>(items.size());
            sys->upload(sys->chainDepItems_, items.data(), items.size());
        }
        sys->chainDiffer_ = sys->allocate<char>(std::max<size_t>(2*c.nmol, 1));
    }
    if (std::getenv("ACT_NO_GPU_KEEP_SPLIT") == nullptr && c.nmol > 0)
    {
        std::vector<ChainKeepItem> items;
        for (size_t m = 0; m < c.nmol; m++)
        {
            for (uint64_t i = 0; i < sys->chainSizeHost_[m]; i++)
            {
                items.push_back({ static_cast<uint32_t>(m), static_cast<uint32_t>(i) });
            }
        }
        sys->nchainKeepItem_ = items.size();
        sys->chainKeepItems_ = sys->allocate<ChainKeepItem>(items.size());
        sys->upload(sys->chainKeepItems_, items.data(), items.size());
    }
    sys->chainMols_      = sys->allocate<ChainMolecule>(c.nmol);
    sys->chainDeps_      = sys->allocate<uint32_t>(c.ndep);
    sys->chainBounds_    = sys->allocate<ChainBound>(c.nbound);
    sys->chainExtras_    = sys->allocate<uint64_t>(c.nextra);
    sys->chainTerms_     = sys->allocate<ChainTerm>(c.nterm);
    sys->chainEntry_     = sys->allocate<uint64_t>(c.nmol);
    sys->chainCache_     = sys->allocate<double>(total);
    sys->chainValid_     = sys->allocate<char>(2*c.nmol);
    sys->chainParams_    = sys->allocate<double>(nrep*c.nparam);
    sys->chainHit_       = sys->allocate<int32_t>(c.nmol);
    sys->chainActive_    = sys->allocate<char>(c.nmol);
    sys->chainBoundNow_  = sys->allocate<double>(c.nmol);
    sys->chainMasks_     = sys->allocate<char>(3*sys->nblock_);
    sys->chainBlockMol_  = sys->allocate<int32_t>(sys->nblock_);
    sys->chainBlockWhat_ = sys->allocate<int32_t>(sys->nblock_);
    sys->chainChi2_      = sys->allocate<double>(nrep);
    {
        // The pairs of each term one after the other, in the order of the
        // molecules, such that each term is summed in that order, see chainSums
        // For each replica each term, of its molecules only
        std::vector<uint64_t> pos(c.nterm*c.nmol, 0), start(nrep*c.nterm + 1, 0);
        uint64_t              cursor = 0;
        std::vector<ChainGatherItem> items;
        for (size_t rt = 0; rt < nrep*c.nterm; rt++)
        {
            size_t r = rt / c.nterm, t = rt % c.nterm;
            start[rt] = cursor;
            for (size_t m = 0; m < c.nmol; m++)
            {
                const auto &cm = c.mols[m];
                if (cm.replica != r)
                {
                    continue;
                }
                uint64_t    n  = 0;
                switch (c.terms[t].kind)
                {
                case chainTermDimer:  n = cm.dimer >= 0 ? 1 : 0; break;
                // The sums over its conformations, see ChainView::gatherPair
                case chainTermEpot:   n = cm.monomer >= 0 ? 1 : 0; break;
                case chainTermBounds: n = 1; break;
                case chainTermMultipole: n = cm.multipole ? 1 : 0; break;
                case chainTermForce:  n = cm.force >= 0 ? 1 : 0; break;
                }
                pos[t*c.nmol + m] = cursor;
                cursor           += n;
                for (uint64_t k = 0; k < n && gatherSplit; k++)
                {
                    items.push_back({ static_cast<uint32_t>(m), static_cast<uint32_t>(t), static_cast<uint32_t>(k) });
                }
            }
        }
        start[nrep*c.nterm] = cursor;
        sys->chainPos_       = sys->allocate<uint64_t>(pos.size());
        sys->chainTermStart_ = sys->allocate<uint64_t>(start.size());
        sys->chainGather_    = sys->allocate<double>(2*cursor);
        sys->chainTermChi2_  = sys->allocate<double>(nrep*c.nterm);
        sys->upload(sys->chainPos_, pos.data(), pos.size());
        sys->upload(sys->chainTermStart_, start.data(), start.size());
        if (gatherSplit && !items.empty())
        {
            sys->nchainGatherItem_ = items.size();
            sys->chainGatherItems_ = sys->allocate<ChainGatherItem>(items.size());
            sys->upload(sys->chainGatherItems_, items.data(), items.size());
        }
        sys->queue_->wait_and_throw();
    }
    sys->chainRecipeSlot_ = sys->allocate<int32_t>(c.nparam);
    sys->chainAcmIndex_   = sys->allocate<int32_t>(c.nparam);
    {
        std::vector<int32_t> none(c.nparam, -1);
        sys->upload(sys->chainRecipeSlot_, c.recipeSlot ? c.recipeSlot : none.data(), c.nparam);
        sys->chainRecipeSlotHost_.assign(c.recipeSlot ? c.recipeSlot : none.data(),
                                         (c.recipeSlot ? c.recipeSlot : none.data()) + c.nparam);
        sys->upload(sys->chainAcmIndex_, c.acmIndex ? c.acmIndex : none.data(), c.nparam);
        sys->queue_->wait_and_throw();
    }
    sys->upload(sys->chainMols_, c.mols, c.nmol);
    sys->upload(sys->chainDeps_, c.deps, c.ndep);
    sys->upload(sys->chainBounds_, c.bounds, c.nbound);
    sys->upload(sys->chainExtras_, c.extras, c.nextra);
    sys->upload(sys->chainTerms_, c.terms, c.nterm);
    sys->upload(sys->chainEntry_, sys->chainEntryHost_.data(), c.nmol);
    sys->upload(sys->chainBlockMol_, c.blockMol, sys->nblock_);
    sys->upload(sys->chainBlockWhat_, c.blockWhat, sys->nblock_);
    sys->queue_->memset(sys->chainValid_, 0, std::max<size_t>(2*c.nmol, 1));
    sys->queue_->memset(sys->chainCache_, 0, std::max<uint64_t>(total, 1)*sizeof(double));
    sys->queue_->memset(sys->chainActive_, 1, std::max<size_t>(c.nmol, 1));
    sys->queue_->memset(sys->chainHit_, 0xff, std::max<size_t>(c.nmol, 1)*sizeof(int32_t));
    sys->queue_->wait_and_throw();
    createCandidates(sys, c);
}

size_t chainEntrySize(const System *sys, size_t mol)
{
    return sys->chainSizeHost_[mol];
}

void chainSetCache(System *sys, const double *values, const char *valid)
{
    sys->chainPrimed_ = false;
    if (sys->chainCacheSize_ > 0)
    {
        sys->queue_->memcpy(sys->chainCache_, values, sys->chainCacheSize_*sizeof(double));
    }
    if (sys->nchainMol_ > 0)
    {
        sys->queue_->memcpy(sys->chainValid_, valid, 2*sys->nchainMol_);
    }
    sys->queue_->wait_and_throw();
}

void chainGetCache(System *sys, double *values, char *valid)
{
    if (sys->chainCacheSize_ > 0)
    {
        sys->queue_->memcpy(values, sys->chainCache_, sys->chainCacheSize_*sizeof(double));
    }
    if (sys->nchainMol_ > 0)
    {
        sys->queue_->memcpy(valid, sys->chainValid_, 2*sys->nchainMol_);
    }
    sys->queue_->wait_and_throw();
}

void chainSetParameters(System *sys, const double *params)
{
    if (sys->nchainParam_ > 0)
    {
        sys->queue_->memcpy(sys->chainParams_, params, sys->nchainReplica_*sys->nchainParam_*sizeof(double));
        sys->queue_->wait_and_throw();
        // Those at the start of the steps, see chainResults
        sys->chainStartHost_.assign(params, params + sys->nchainReplica_*sys->nchainParam_);
    }
    // The parameters are no longer those of the keys of the charges
    acmInputChanged(sys);
    sys->chainPrimed_ = false;
}

void chainApply(System *sys, int param, bool charges, bool vsites)
{
    size_t np = sys->nchainParam_;
    if (np == 0)
    {
        return;
    }
    auto   dP  = sys->chainParams_;
    auto   dRS = sys->chainRecipeSlot_;
    auto   dAI = sys->chainAcmIndex_;
    auto   dRV = sys->recipeValues_;
    auto   dAV = sys->acmValues_;
    size_t nrv = sys->nchainRecipeValue_, nav = sys->nchainAcmValue_;
    size_t first = param < 0 ? 0 : param;
    size_t n     = param < 0 ? np : 1;
    // The parameter of each replica, at the values of that replica
    sys->queue_->parallel_for(sycl::range<1>(sys->nchainReplica_*n), [=](sycl::id<1> id)
    {
        size_t r = id[0] / n;
        size_t k = first + id[0] % n;
        double x = dP[r*np + k];
        if (dRS[k] >= 0 && dRV)
        {
            dRV[r*nrv + dRS[k]] = x;
        }
        if (dAI[k] >= 0 && dAV)
        {
            dAV[r*nav + dAI[k]] = x;
        }
    });
    // Everything that follows from the values is made again, see
    // updateParameters, the charges of all molecules, since the values on
    // the GPU may change here without a change of a parameter of the chain
    acmInputChanged(sys);
    chainMarkChanged(sys, charges, vsites);
    sys->chargeRecipesDue_ = true;
}

void chainMarkChanged(System *sys, bool charges, bool vsites)
{
    sys->recipeValuesChanged_ = sys->nrowRecipe_ > 0;
    // The charges of the recipes only from a parameter of the charges
    sys->chargeRecipesDue_    = sys->chargeRecipesDue_ || charges;
    // Until updateParameters made them; only if the GPU constructs the
    // virtual sites, see createAcmVsites
    if (vsites && sys->acmVsites_ != nullptr)
    {
        sys->acmVsitesChanged_ = true;
        sys->acmFromChain_     = true;
    }
    if (charges && sys->nacmMolecule_ > 0)
    {
        sys->acmChanged_   = true;
        sys->acmFromChain_ = true;
    }
    // The charges are then generated for the molecules whose parameters of
    // the chain changed. If something else changed as well, the keys are
    // not valid and all are generated, see System::acmKeys_.
}

void downloadValues(System *sys, std::vector<double> *recipe, std::vector<double> *acm)
{
    recipe->assign(sys->nrecipeValue_, 0.0);
    acm->assign(sys->nacmValue_, 0.0);
    if (sys->recipeValues_ && sys->nrecipeValue_ > 0)
    {
        sys->queue_->memcpy(recipe->data(), sys->recipeValues_, sys->nrecipeValue_*sizeof(double));
    }
    if (sys->acmValues_ && sys->nacmValue_ > 0)
    {
        sys->queue_->memcpy(acm->data(), sys->acmValues_, sys->nacmValue_*sizeof(double));
    }
    sys->queue_->wait_and_throw();
}

void chainSetSteps(System *sys, const ChainStep *steps, size_t nstep,
                   const double *stepSize, const double *lower, const double *upper,
                   const char *bounded, const double *temperature,
                   const double *chi2, const char *haveBest, const double *bestChi2)
{
    size_t np   = sys->nchainParam_;
    size_t nrep = sys->nchainReplica_;
    for (auto p : { &sys->chainStepSize_, &sys->chainLower_, &sys->chainUpper_, &sys->chainTemp_,
                    &sys->chainState_, &sys->chainStepChi2_, &sys->chainTrial_, &sys->chainBest_ })
    {
        sys->release(*p);
    }
    sys->release(sys->chainSteps_);
    sys->release(sys->chainBounded_);
    sys->release(sys->chainAccepted_);
    sys->release(sys->chainNewBest_);
    // The steps, their results and the parameters of each replica one after the other
    sys->nchainStep_    = nstep;
    sys->chainSteps_    = sys->allocate<ChainStep>(nrep*nstep);
    sys->chainStepSize_ = sys->allocate<double>(np);
    sys->chainLower_    = sys->allocate<double>(np);
    sys->chainUpper_    = sys->allocate<double>(np);
    sys->chainTemp_     = sys->allocate<double>(np);
    sys->chainBounded_  = sys->allocate<char>(np);
    sys->chainState_    = sys->allocate<double>(4*nrep);
    sys->chainAccepted_ = sys->allocate<char>(nrep*nstep);
    sys->chainNewBest_  = sys->allocate<char>(nrep*nstep);
    sys->chainStepChi2_ = sys->allocate<double>(nrep*nstep);
    sys->chainTrial_    = sys->allocate<double>(nrep*nstep);
    sys->chainBest_     = sys->allocate<double>(nrep*np);
    std::vector<double> state;
    for (size_t r = 0; r < nrep; r++)
    {
        state.insert(state.end(), { chi2[r], bestChi2[r], haveBest[r] ? 1.0 : 0.0, 0.0 });
    }
    sys->upload(sys->chainSteps_, steps, nrep*nstep);
    sys->chainStepParamHost_.resize(nrep*nstep);
    for (size_t i = 0; i < nrep*nstep; i++)
    {
        sys->chainStepParamHost_[i] = steps[i].param;
    }
    sys->chainCandWork_.assign(candKinds, 0);
    sys->chainCandMolBefore_ = 0;
    sys->upload(sys->chainStepSize_, stepSize, np);
    sys->upload(sys->chainLower_, lower, np);
    sys->upload(sys->chainUpper_, upper, np);
    sys->upload(sys->chainTemp_, temperature, np);
    sys->upload(sys->chainBounded_, bounded, np);
    sys->upload(sys->chainState_, state.data(), state.size());
    sys->queue_->memset(sys->chainNewBest_, 0, std::max<size_t>(nrep*nstep, 1));
    sys->queue_->memset(sys->chainAccepted_, 0, std::max<size_t>(nrep*nstep, 1));
    if (np > 0)
    {
        sys->queue_->memcpy(sys->chainBest_, sys->chainParams_, nrep*np*sizeof(double));
    }
    sys->queue_->wait_and_throw();
}

void chainResults(System *sys, size_t replica, ChainResults *r)
{
    size_t n  = sys->nchainStep_;
    size_t np = sys->nchainParam_;
    r->accepted.assign(n, 0);
    r->newBest.assign(n, 0);
    r->chi2.assign(n, 0.0);
    r->trial.assign(n, 0.0);
    r->params.assign(np, 0.0);
    r->best.assign(np, 0.0);
    double state[4] = { 0, 0, 0, 0 };
    auto  *q = sys->queue_;
    size_t s0 = replica*n, p0 = replica*np;
    if (n > 0)
    {
        q->memcpy(r->accepted.data(), sys->chainAccepted_ + s0, n);
        q->memcpy(r->newBest.data(), sys->chainNewBest_ + s0, n);
        q->memcpy(r->chi2.data(), sys->chainStepChi2_ + s0, n*sizeof(double));
        q->memcpy(r->trial.data(), sys->chainTrial_ + s0, n*sizeof(double));
    }
    if (np > 0)
    {
        q->memcpy(r->params.data(), sys->chainParams_ + p0, np*sizeof(double));
        q->memcpy(r->best.data(), sys->chainBest_ + p0, np*sizeof(double));
    }
    if (sys->chainState_)
    {
        q->memcpy(state, sys->chainState_ + 4*replica, sizeof(state));
    }
    q->wait_and_throw();
    r->finalChi2 = state[0];
    r->bestChi2  = state[1];
    r->haveBest  = state[2] != 0;
    if (chainNarrowSteps(sys) && sys->chainStartHost_.size() >= p0 + np && sys->chainStepParamHost_.size() >= s0 + n)
    {
        // The parameters with the lowest chi squared are not copied in each
        // step then: those after the last step that gave one
        std::vector<double> current(sys->chainStartHost_.begin() + p0, sys->chainStartHost_.begin() + p0 + np);
        r->best     = current;
        size_t last = n;
        for (size_t s = 0; s < n; s++)
        {
            last = r->newBest[s] ? s : last;
        }
        for (size_t s = 0; last < n && s <= last; s++)
        {
            if (r->accepted[s])
            {
                current[sys->chainStepParamHost_[s0 + s]] = r->trial[s];
            }
        }
        if (last < n)
        {
            r->best = current;
        }
    }
}

//! The device data of the chain, for its kernels, see createChain
struct ChainView
{
    const ChainMolecule *mols;
    const uint32_t      *deps;
    const ChainBound    *bounds;
    const uint64_t      *extras;
    const ChainTerm     *terms;
    const uint64_t      *entry;
    double              *cache;
    char                *valid;
    double              *params;
    int32_t             *hit;
    char                *active;
    double              *boundNow;
    //! The loss of each bound of the charges, see boundLossOf, nullptr without the split gather
    double              *boundLoss;
    const double        *acmCharges;
    const double        *charges;
    const double        *dimerSums;
    const double        *epotTerms;
    const double        *multipoles;
    const double        *forceSums;
    //! Whether each set kept differs from the parameters of its molecule, see compareDep
    char                *differ;
    double              *chi2;
    const uint64_t      *pos;
    const uint64_t      *termStart;
    double              *gather;
    double              *termChi2;
    char                *masks;
    const int32_t       *blockMol;
    const int32_t       *blockWhat;
    size_t               nmol;
    uint32_t             nterm;
    uint32_t             ntarget;
    uint32_t             nblock;
    int                  lossFunction;
    //! The conformations of each block that did not converge, and their penalty, see boundOf
    const uint32_t      *blockFailed;
    double               shellPenalty;
    //! The parameters of a replica, and the replicas
    size_t               nparam;
    size_t               nreplica;

    //! The number of values of a set kept of a molecule
    uint64_t size(size_t m) const
    {
        const ChainMolecule &cm = mols[m];
        return cm.ndep + (cm.dimer >= 0 ? 2*ntarget : 0) + (cm.monomer >= 0 ? 2*cm.nepot : 0) + (cm.multipole ? 4 : 0) +
            (cm.force >= 0 ? 2 : 0) + 1;
    }

    //! Where the sums of the forces of a molecule are in a set kept, after those of the multipoles
    uint64_t forceAt(size_t m) const
    {
        const ChainMolecule &cm = mols[m];
        return cm.ndep + (cm.dimer >= 0 ? 2*ntarget : 0) + (cm.monomer >= 0 ? 2*cm.nepot : 0) + (cm.multipole ? 4 : 0);
    }

    //! Mark the sets kept of molecule m whose value i differs from that of its parameter, see System::chainDepItems_
    void compareDep(size_t m, uint32_t i) const
    {
        const ChainMolecule &cm  = mols[m];
        uint64_t             sz  = size(m);
        const double        *key = cache + entry[m];
        double               p   = params[cm.replica*nparam + deps[cm.depOffset + i]];
        for (int e = 0; e < 2; e++)
        {
            if (!(key[e*sz + i] == p))
            {
                differ[2*m + e] = 1;
            }
        }
    }

    //! The last set kept with the values of the parameters of a molecule, -1 if none, as prepareDeviation, after compareDep
    int hitOf(size_t m) const
    {
        int h = -1;
        for (int e = 0; e < 2; e++)
        {
            h = (valid[2*m + e] != 0 && differ[2*m + e] == 0) ? e : h;
        }
        return h;
    }

    //! Whether a molecule is computed
    bool activeOf(size_t m, int h, bool canSkip) const
    {
        return !(canSkip && h >= 0 && mols[m].skippable);
    }

    //! The bound of the charges of a molecule, as BoundsDevComputer::moleculeBound
    double boundOf(size_t m) const
    {
#if defined(__clang__)
#pragma clang fp contract(off)
#endif
        const ChainMolecule &cm    = mols[m];
        double               bound = 0;
        for (uint32_t k = 0; k < cm.nbound && acmCharges; k++)
        {
            const ChainBound &cb = bounds[cm.boundOffset + k];
            double q = acmCharges[cb.charge] + (cb.secondCharge >= 0 ? charges[cb.secondCharge] : 0.0);
            for (uint32_t e = 0; e < cb.nextra; e++)
            {
                q += acmCharges[extras[cb.extraOffset + e]];
            }
            if (q < cb.minimum)
            {
                bound += deviationLoss(lossFunction, cb.minimum - q);
            }
            else if (q > cb.maximum)
            {
                bound += deviationLoss(lossFunction, q - cb.maximum);
            }
        }
        // The conformations whose shells did not converge, as
        // ACMFitnessComputer::finishDeviation adds them
        uint32_t failed = 0;
        for (int w = 0; w < 3; w++)
        {
            failed += (cm.shellBlocks[w] >= 0 && blockFailed) ? blockFailed[cm.shellBlocks[w]] : 0;
        }
        return bound + shellPenalty*failed;
    }

    /*! \brief The pairs of weight and loss of a molecule for each term, as finishDeviation
     * The bound of a molecule computed is made first. The values are those
     * computed now or those kept, see chainSums.
     */
    void gatherOf(size_t m) const
    {
        const ChainMolecule &cm = mols[m];
        boundNow[m] = active[m] != 0 ? boundOf(m) : 0.0;
        for (uint32_t t = 0; t < nterm; t++)
        {
            const int32_t  kind = terms[t].kind;
            uint32_t       n    = 0;
            if (kind == chainTermDimer)
            {
                n = cm.dimer >= 0 ? 1 : 0;
            }
            else if (kind == chainTermEpot)
            {
                n = cm.monomer >= 0 ? 1 : 0;
            }
            else if (kind == chainTermBounds)
            {
                n = 1;
            }
            else if (kind == chainTermMultipole)
            {
                n = cm.multipole ? 1 : 0;
            }
            else if (kind == chainTermForce)
            {
                n = cm.force >= 0 ? 1 : 0;
            }
            for (uint32_t c = 0; c < n; c++)
            {
                gatherPair(m, t, c);
            }
        }
    }

    /*! \brief Pair c of weight and loss of a molecule for a term, as finishDeviation
     * The values are those computed now or those kept, the bound that of
     * boundNow, see chainSums.
     */
    void gatherPair(size_t m, uint32_t t, uint32_t c) const
    {
        const ChainMolecule &cm    = mols[m];
        const ChainTerm     &term  = terms[t];
        uint64_t             sz    = size(m);
        const double        *kept  = cache + entry[m] + (hit[m] > 0 ? sz : 0);
        bool                 fresh = active[m] != 0;
        double              *g     = gather + 2*(pos[t*nmol + m] + c);
        // Each pair times the weight of the molecule, see ChainMolecule::weight
        const double         mw    = cm.weight;
        if (term.kind == chainTermDimer)
        {
            const double *v = fresh ? dimerSums + 2*(static_cast<uint64_t>(cm.dimer)*ntarget + term.index)
                                    : kept + cm.ndep + 2*term.index;
            g[0] = mw*v[0];
            g[1] = mw*v[1];
        }
        else if (term.kind == chainTermEpot)
        {
            // The terms of the conformations of the molecule summed in
            // their order, as ForceEnergyDevComputer::addGpuDeviations: the
            // sum of a term over the molecules then takes a pair for each
            // molecule instead of one for each conformation
            const double *v  = fresh ? epotTerms + 2*cm.epotOffset
                                     : kept + cm.ndep + (cm.dimer >= 0 ? 2*ntarget : 0);
            double        sw = 0, sl = 0;
            for (uint32_t k = 0; k < cm.nepot; k++)
            {
                sw += v[2*k];
                sl += v[2*k + 1];
            }
            g[0] = mw*sw;
            g[1] = mw*sl;
        }
        else if (term.kind == chainTermBounds)
        {
            g[0] = mw;
            g[1] = mw*(fresh ? boundNow[m] : kept[sz - 1]);
        }
        else if (term.kind == chainTermMultipole)
        {
            const double *v = fresh ? multipoles + 4*m
                                    : kept + cm.ndep + (cm.dimer >= 0 ? 2*ntarget : 0) + (cm.monomer >= 0 ? 2*cm.nepot : 0);
            g[0] = mw*v[2*term.index];
            g[1] = mw*v[2*term.index + 1];
        }
        else if (term.kind == chainTermForce)
        {
            const double *v = fresh ? forceSums + 2*static_cast<uint64_t>(cm.force) : kept + forceAt(m);
            g[0] = mw*v[0];
            g[1] = mw*v[1];
        }
    }

    //! The loss of bound b of the charges of a molecule, zero within the bound, as boundOf adds it
    double boundLossOf(uint64_t b) const
    {
#if defined(__clang__)
#pragma clang fp contract(off)
#endif
        if (!acmCharges)
        {
            return 0.0;
        }
        const ChainBound &cb = bounds[b];
        double q = acmCharges[cb.charge] + (cb.secondCharge >= 0 ? charges[cb.secondCharge] : 0.0);
        for (uint32_t e = 0; e < cb.nextra; e++)
        {
            q += acmCharges[extras[cb.extraOffset + e]];
        }
        if (q < cb.minimum)
        {
            return deviationLoss(lossFunction, cb.minimum - q);
        }
        else if (q > cb.maximum)
        {
            return deviationLoss(lossFunction, q - cb.maximum);
        }
        return 0.0;
    }

    /*! \brief The bound of a molecule from the losses of boundLossOf, as boundOf
     * The losses are added in the order of boundOf: one within its bound
     * adds zero, which does not change the sum.
     */
    double boundFromLosses(size_t m) const
    {
#if defined(__clang__)
#pragma clang fp contract(off)
#endif
        const ChainMolecule &cm    = mols[m];
        double               bound = 0;
        for (uint32_t k = 0; k < cm.nbound; k++)
        {
            bound += boundLoss[cm.boundOffset + k];
        }
        uint32_t failed = 0;
        for (int w = 0; w < 3; w++)
        {
            failed += (cm.shellBlocks[w] >= 0 && blockFailed) ? blockFailed[cm.shellBlocks[w]] : 0;
        }
        return bound + shellPenalty*failed;
    }

    //! The weighted chi squared of a term of a replica, rt = replica*nterm + term, the pairs summed in order, as FittingTarget
    void termSum(size_t rt) const
    {
#if defined(__clang__)
#pragma clang fp contract(off)
#endif
        double sw = 0, sl = 0;
        for (uint64_t k = termStart[rt]; k < termStart[rt + 1]; k++)
        {
            sw += gather[2*k];
            sl += gather[2*k + 1];
        }
        storeTerm(rt, sw, sl);
    }

    /*! \brief As termSum, with the pairs loaded into local memory by the work-group rt
     * Each work item of the group loads a pair of the next chunk of pairs
     * while the first adds those of the chunk before, in order, such that
     * the sum is that of termSum, which waits for a few loads at a time.
     * \param[in] it The work item, of a group of the size of lw and ll
     * \param[in] lw The weights of a chunk, in local memory
     * \param[in] ll The losses of a chunk, in local memory
     */
    void termSumLocal(sycl::nd_item<1> it, double *lw, double *ll) const
    {
#if defined(__clang__)
#pragma clang fp contract(off)
#endif
        const size_t   rt  = it.get_group(0);
        const uint32_t lid = it.get_local_id(0);
        const uint32_t G   = it.get_local_range(0);
        const uint64_t lo  = termStart[rt], hi = termStart[rt + 1];
        double         sw  = 0, sl = 0;
        double         w   = 0, l = 0;
        if (lo + lid < hi)
        {
            w = gather[2*(lo + lid)];
            l = gather[2*(lo + lid) + 1];
        }
        for (uint64_t base = lo; base < hi; base += G)
        {
            lw[lid] = w;
            ll[lid] = l;
            sycl::group_barrier(it.get_group());
            // The pair of the next chunk, loaded while the first work item adds
            const uint64_t next = base + G + lid;
            if (next < hi)
            {
                w = gather[2*next];
                l = gather[2*next + 1];
            }
            if (lid == 0)
            {
                const uint64_t n = sycl::min<uint64_t>(G, hi - base);
                for (uint64_t k = 0; k < n; k++)
                {
                    sw += lw[k];
                    sl += ll[k];
                }
            }
            sycl::group_barrier(it.get_group());
        }
        if (lid == 0)
        {
            storeTerm(rt, sw, sl);
        }
    }

    //! The weighted chi squared of a term of a replica from the sums of its weights and losses
    void storeTerm(size_t rt, double sw, double sl) const
    {
        // As FittingTarget::chiSquaredWeighted: the comparisons are false for
        // something that is not a number, which is passed on to the total
        const double tw = terms[rt % nterm].weight;
        termChi2[rt]    = (tw == 0 || sw <= 0 || sl <= 0) ? 0.0 : sl*tw/sw;
    }

    //! The total chi squared of a replica, the terms in their order, as sumChiSquared
    double total(size_t r) const
    {
#if defined(__clang__)
#pragma clang fp contract(off)
#endif
        double sum = 0;
        for (uint32_t t = 0; t < nterm; t++)
        {
            sum += termChi2[r*nterm + t];
        }
        return sum;
    }

    /*! \brief Keep the deviations of a molecule, as finishDeviation
     * \param[in] m     The molecule
     * \param[in] param A parameter whose value in the key is value instead of that of params, -1 for none
     * \param[in] value That value
     */
    void keep(size_t m, int64_t param, double value) const
    {
        const ChainMolecule &cm = mols[m];
        uint64_t             sz = size(m);
        double              *e0 = cache + entry[m];
        double              *e1 = e0 + sz;
        if (!active[m])
        {
            if (hit[m] == 1)
            {
                for (uint64_t i = 0; i < sz; i++)
                {
                    double t = e0[i];
                    e0[i]    = e1[i];
                    e1[i]    = t;
                }
                char v          = valid[2*m];
                valid[2*m]      = valid[2*m + 1];
                valid[2*m + 1]  = v;
            }
            return;
        }
        for (uint64_t i = 0; i < sz; i++)
        {
            e1[i] = e0[i];
        }
        valid[2*m + 1] = valid[2*m];
        uint64_t      k = 0;
        const double *p = params + cm.replica*nparam;
        for (uint32_t i = 0; i < cm.ndep; i++)
        {
            uint32_t d = deps[cm.depOffset + i];
            e0[k++] = (static_cast<int64_t>(d) == param) ? value : p[d];
        }
        if (cm.dimer >= 0)
        {
            for (uint32_t i = 0; i < 2*ntarget; i++)
            {
                e0[k++] = dimerSums[2*static_cast<uint64_t>(cm.dimer)*ntarget + i];
            }
        }
        if (cm.monomer >= 0)
        {
            for (uint32_t i = 0; i < 2*cm.nepot; i++)
            {
                e0[k++] = epotTerms[2*cm.epotOffset + i];
            }
        }
        if (cm.multipole)
        {
            for (uint32_t i = 0; i < 4; i++)
            {
                e0[k++] = multipoles[4*m + i];
            }
        }
        if (cm.force >= 0)
        {
            e0[k++] = forceSums[2*static_cast<uint64_t>(cm.force)];
            e0[k++] = forceSums[2*static_cast<uint64_t>(cm.force) + 1];
        }
        e0[k]      = boundNow[m];
        valid[2*m] = 1;
    }

    /*! \brief Keep one value of the deviations of a molecule, as keep does for all
     * The values of a molecule are independent, so a work item each gives
     * what keep gives.
     * \param[in] m     The molecule
     * \param[in] i     The value in the set kept, below size(m)
     * \param[in] param As keep
     * \param[in] value As keep
     */
    void keepEntry(size_t m, uint64_t i, int64_t param, double value) const
    {
        const ChainMolecule &cm = mols[m];
        uint64_t             sz = size(m);
        double              *e0 = cache + entry[m];
        double              *e1 = e0 + sz;
        if (!active[m])
        {
            if (hit[m] == 1)
            {
                double t = e0[i];
                e0[i]    = e1[i];
                e1[i]    = t;
                if (i == 0)
                {
                    char v          = valid[2*m];
                    valid[2*m]      = valid[2*m + 1];
                    valid[2*m + 1]  = v;
                }
            }
            return;
        }
        e1[i] = e0[i];
        if (i == 0)
        {
            valid[2*m + 1] = valid[2*m];
            valid[2*m]     = 1;
        }
        // The value at i of the set that keep makes
        uint64_t k = i;
        if (k < cm.ndep)
        {
            uint32_t d = deps[cm.depOffset + k];
            e0[i] = (static_cast<int64_t>(d) == param) ? value : params[cm.replica*nparam + d];
            return;
        }
        k -= cm.ndep;
        if (cm.dimer >= 0)
        {
            if (k < 2*ntarget)
            {
                e0[i] = dimerSums[2*static_cast<uint64_t>(cm.dimer)*ntarget + k];
                return;
            }
            k -= 2*ntarget;
        }
        if (cm.monomer >= 0)
        {
            if (k < 2*cm.nepot)
            {
                e0[i] = epotTerms[2*cm.epotOffset + k];
                return;
            }
            k -= 2*cm.nepot;
        }
        if (cm.multipole)
        {
            if (k < 4)
            {
                e0[i] = multipoles[4*m + k];
                return;
            }
            k -= 4;
        }
        if (cm.force >= 0)
        {
            if (k < 2)
            {
                e0[i] = forceSums[2*static_cast<uint64_t>(cm.force) + k];
                return;
            }
        }
        e0[i] = boundNow[m];
    }

    //! The pairs of weight and loss of a molecule for each term from a set kept, as gatherPair for a molecule that is not computed
    void gatherKept(size_t m, const double *kept) const
    {
        const ChainMolecule &cm = mols[m];
        uint64_t             sz = size(m);
        // Each pair times the weight of the molecule, as gatherPair
        const double         mw = cm.weight;
        for (uint32_t t = 0; t < nterm; t++)
        {
            const ChainTerm &term = terms[t];
            double          *g    = gather + 2*pos[t*nmol + m];
            if (term.kind == chainTermDimer && cm.dimer >= 0)
            {
                const double *v = kept + cm.ndep + 2*term.index;
                g[0] = mw*v[0];
                g[1] = mw*v[1];
            }
            else if (term.kind == chainTermEpot && cm.monomer >= 0)
            {
                // As gatherPair
                const double *v  = kept + cm.ndep + (cm.dimer >= 0 ? 2*ntarget : 0);
                double        sw = 0, sl = 0;
                for (uint32_t k = 0; k < cm.nepot; k++)
                {
                    sw += v[2*k];
                    sl += v[2*k + 1];
                }
                g[0] = mw*sw;
                g[1] = mw*sl;
            }
            else if (term.kind == chainTermBounds)
            {
                g[0] = mw;
                g[1] = mw*kept[sz - 1];
            }
            else if (term.kind == chainTermMultipole && cm.multipole)
            {
                const double *v = kept + cm.ndep + (cm.dimer >= 0 ? 2*ntarget : 0) + (cm.monomer >= 0 ? 2*cm.nepot : 0);
                g[0] = mw*v[2*term.index];
                g[1] = mw*v[2*term.index + 1];
            }
            else if (term.kind == chainTermForce && cm.force >= 0)
            {
                const double *v = kept + forceAt(m);
                g[0] = mw*v[0];
                g[1] = mw*v[1];
            }
        }
    }

    //! Value i of the set of the deviations of a molecule computed now, as keepEntry keeps it
    double freshValue(size_t m, uint64_t i, int64_t param, double value) const
    {
        const ChainMolecule &cm = mols[m];
        uint64_t             k  = i;
        if (k < cm.ndep)
        {
            uint32_t d = deps[cm.depOffset + k];
            return (static_cast<int64_t>(d) == param) ? value : params[cm.replica*nparam + d];
        }
        k -= cm.ndep;
        if (cm.dimer >= 0)
        {
            if (k < 2*ntarget)
            {
                return dimerSums[2*static_cast<uint64_t>(cm.dimer)*ntarget + k];
            }
            k -= 2*ntarget;
        }
        if (cm.monomer >= 0)
        {
            if (k < 2*cm.nepot)
            {
                return epotTerms[2*cm.epotOffset + k];
            }
            k -= 2*cm.nepot;
        }
        if (cm.multipole)
        {
            if (k < 4)
            {
                return multipoles[4*m + k];
            }
            k -= 4;
        }
        if (cm.force >= 0 && k < 2)
        {
            return forceSums[2*static_cast<uint64_t>(cm.force) + k];
        }
        return boundNow[m];
    }

    /*! \brief Keep value i of the deviations of a candidate of a step, once the step is accepted or rejected
     * The first set kept of each molecule is that of the parameters of its
     * replica, before and after each step, such that a molecule that does
     * not depend on the parameter of a step needs nothing, see
     * System::chainCandRow_, and a candidate is computed unless the value
     * of the parameter did not change, see chainNarrowSkip. Of a molecule
     * computed, an accepted step moves the first set to the second and
     * keeps the deviations as the first, a rejected one keeps nothing: its
     * values are not tried again. The pairs of weight and loss of a
     * rejected step are made those of the first set again, by the work
     * item of the first value.
     * \param[in] m        The molecule
     * \param[in] i        The value in the set kept, below size(m)
     * \param[in] param    The parameter of the step
     * \param[in] value    Its value tried
     * \param[in] accepted Whether the step was accepted
     */
    void keepStep(size_t m, uint64_t i, int64_t param, double value, bool accepted) const
    {
        double *e0 = cache + entry[m];
        if (!accepted)
        {
            if (i == 0)
            {
                gatherKept(m, e0);
            }
            return;
        }
        if (active[m])
        {
            double *e1 = e0 + size(m);
            e1[i]      = e0[i];
            e0[i]      = freshValue(m, i, param, value);
            if (i == 0)
            {
                valid[2*m + 1] = valid[2*m];
                valid[2*m]     = 1;
            }
        }
    }
};

//! The view of the chain of a system
static ChainView chainView(System *sys)
{
    ChainView v;
    v.mols         = sys->chainMols_;
    v.deps         = sys->chainDeps_;
    v.bounds       = sys->chainBounds_;
    v.extras       = sys->chainExtras_;
    v.terms        = sys->chainTerms_;
    v.entry        = sys->chainEntry_;
    v.cache        = sys->chainCache_;
    v.valid        = sys->chainValid_;
    v.params       = sys->chainParams_;
    v.hit          = sys->chainHit_;
    v.active       = sys->chainActive_;
    v.boundNow     = sys->chainBoundNow_;
    v.acmCharges   = sys->acmCharges_;
    v.charges      = sys->charges_;
    v.dimerSums    = sys->devDimerSums_;
    v.epotTerms    = sys->devEpotTerms_;
    v.multipoles   = sys->mpSums_;
    v.forceSums    = sys->devForceSums_;
    v.differ       = sys->chainDiffer_;
    v.boundLoss    = sys->chainBoundLoss_;
    v.chi2         = sys->chainChi2_;
    v.pos          = sys->chainPos_;
    v.termStart    = sys->chainTermStart_;
    v.gather       = sys->chainGather_;
    v.termChi2     = sys->chainTermChi2_;
    v.masks        = sys->chainMasks_;
    v.blockMol     = sys->chainBlockMol_;
    v.blockWhat    = sys->chainBlockWhat_;
    v.nmol         = sys->nchainMol_;
    v.nterm        = sys->nchainTerm_;
    v.ntarget      = sys->dev_.ntarget;
    v.nblock       = sys->nblock_;
    v.lossFunction = sys->chainLoss_;
    v.blockFailed  = sys->blockFailed_;
    v.shellPenalty = sys->chainShellPenalty_;
    v.nparam       = sys->nchainParam_;
    v.nreplica     = sys->nchainReplica_;
    return v;
}

//! The work items of a group of the sums of the terms of the chain, and the pairs of a chunk, see ChainView::termSumLocal
static constexpr uint32_t termGroupSize = 64;

static void chainTermSums(System *sys);

/*! \brief The bounds of the molecules and the weighted chi squared of each term, on the GPU
 * The values of the molecules are gathered in parallel, each term is
 * summed in the order of the molecules by a thread of its own, such that
 * the sums are those of finishDeviation.
 * \param[in] sys The system
 */
static void chainSums(System *sys)
{
    auto v = chainView(sys);
    if (v.nmol > 0 && sys->chainGatherItems_)
    {
        // The losses of the bounds of the molecules computed, their sums, and
        // each pair, see System::chainGatherItems_
        if (sys->nchainBound_ > 0)
        {
            auto dBM = sys->chainBoundMol_;
            sys->queue_->parallel_for(sycl::range<1>(sys->nchainBound_), [=](sycl::id<1> id)
            {
                uint32_t m = dBM[id[0]];
                if (m != chainNoMolecule && v.active[m])
                {
                    v.boundLoss[id[0]] = v.boundLossOf(id[0]);
                }
            });
        }
        const bool losses = sys->nchainBound_ > 0;
        sys->queue_->parallel_for(sycl::range<1>(v.nmol), [=](sycl::id<1> id)
        {
            size_t m      = id[0];
            v.boundNow[m] = v.active[m] == 0 ? 0.0 : (losses ? v.boundFromLosses(m) : v.boundOf(m));
        });
        auto dGI = sys->chainGatherItems_;
        sys->queue_->parallel_for(sycl::range<1>(sys->nchainGatherItem_), [=](sycl::id<1> id)
        {
            const ChainGatherItem &it = dGI[id[0]];
            v.gatherPair(it.molecule, it.term, it.index);
        });
    }
    else if (v.nmol > 0)
    {
        sys->queue_->parallel_for(sycl::range<1>(v.nmol), [=](sycl::id<1> id)
        {
            v.gatherOf(id[0]);
        });
    }
    chainTermSums(sys);
}

//! The weighted chi squared of each term of each replica from the pairs gathered, see chainSums
static void chainTermSums(System *sys)
{
    auto v = chainView(sys);
    if (v.nterm > 0 && sys->termLocal_)
    {
        // A work-group for each term of each replica, see ChainView::termSumLocal
        const uint32_t G = termGroupSize;
        sys->queue_->submit([&](sycl::handler &h)
        {
            sycl::local_accessor<double, 1> lw(sycl::range<1>(G), h);
            sycl::local_accessor<double, 1> ll(sycl::range<1>(G), h);
            h.parallel_for(sycl::nd_range<1>(v.nreplica*v.nterm*G, G), [=](sycl::nd_item<1> it)
            {
                v.termSumLocal(it, &lw[0], &ll[0]);
            });
        });
    }
    else if (v.nterm > 0)
    {
        sys->queue_->parallel_for(sycl::range<1>(v.nreplica*v.nterm), [=](sycl::id<1> id)
        {
            v.termSum(id[0]);
        });
    }
}

void chainSkip(System *sys, bool canSkip)
{
    auto   v     = chainView(sys);
    size_t total = v.nmol + v.nblock;
    if (total == 0)
    {
        return;
    }
    // The sets kept that differ from the parameters, see System::chainDepItems_
    if (v.differ)
    {
        sys->queue_->memset(v.differ, 0, std::max<size_t>(2*v.nmol, 1));
    }
    if (sys->nchainDepItem_ > 0)
    {
        auto dDI = sys->chainDepItems_;
        sys->queue_->parallel_for(sycl::range<1>(sys->nchainDepItem_), [=](sycl::id<1> id)
        {
            v.compareDep(dDI[id[0]].molecule, dDI[id[0]].entry);
        });
    }
    // One kernel for the molecules and the masks of the blocks, each block
    // decides for its molecule again
    sys->queue_->parallel_for(sycl::range<1>(total), [=](sycl::id<1> id)
    {
        size_t w = id[0];
        if (w < v.nmol)
        {
            int h       = v.hitOf(w);
            v.hit[w]    = h;
            v.active[w] = v.activeOf(w, h, canSkip) ? 1 : 0;
            return;
        }
        uint32_t b   = w - v.nmol;
        int32_t  mol = v.blockMol[b];
        char     act = 0;
        if (mol >= 0)
        {
            act = v.activeOf(mol, v.hitOf(mol), canSkip) ? 1 : 0;
        }
        v.masks[b]              = act;
        // The monomers and the structures of the multipoles, see GpuTrainingSystem::Impl::use
        v.masks[v.nblock + b]   = (act && v.blockWhat[b] != 2) ? 1 : 0;
        v.masks[2*v.nblock + b] = (act && v.blockWhat[b] == 2) ? 1 : 0;
    });
}

const char *chainMask(System *sys, int what)
{
    int k = (what == -1) ? 0 : (what == -2 ? 1 : 2);
    return sys->chainMasks_ + k*sys->nblock_;
}

bool shellForcesComplete(const System *sys)
{
    return sys->shellRowsComplete_;
}

uint64_t relaxAtomForceSlots(System *sys)
{
    uint64_t n                = sys->relaxAtomForceSlots_;
    sys->relaxAtomForceSlots_ = 0;
    return n;
}

uint64_t relaxAtomForcePasses(System *sys)
{
    uint64_t n                 = sys->relaxAtomForcePasses_;
    sys->relaxAtomForcePasses_ = 0;
    return n;
}

void chainCountBlocks(System *sys, int what, int kind)
{
    size_t nblock = sys->nblock_;
    if (nblock == 0 || !sys->chainMasks_)
    {
        return;
    }
    if (!sys->chainBlockCount_)
    {
        sys->chainBlockCount_ = sys->allocate<uint64_t>(4*nblock);
        sys->queue_->memset(sys->chainBlockCount_, 0, 4*nblock*sizeof(uint64_t));
    }
    const char *mask  = chainMask(sys, what);
    uint64_t   *count = sys->chainBlockCount_ + std::clamp(kind, 0, 3)*nblock;
    // Each work item its own block, after the mask in the same queue
    sys->queue_->parallel_for(sycl::range<1>(nblock), [=](sycl::id<1> id)
    {
        count[id[0]] += mask[id[0]] ? 1 : 0;
    });
}

void chainBlockCounts(System *sys, std::vector<uint64_t> *counts)
{
    size_t nblock = sys->nblock_;
    counts->assign(4*nblock, 0);
    if (!sys->chainBlockCount_)
    {
        return;
    }
    sys->queue_->memcpy(counts->data(), sys->chainBlockCount_, 4*nblock*sizeof(uint64_t));
    sys->queue_->memset(sys->chainBlockCount_, 0, 4*nblock*sizeof(uint64_t));
    sys->queue_->wait_and_throw();
}

void chainActive(System *sys, char *active, int *hit)
{
    size_t nmol = sys->nchainMol_;
    if (nmol > 0)
    {
        std::vector<int32_t> h(nmol);
        sys->queue_->memcpy(active, sys->chainActive_, nmol);
        sys->queue_->memcpy(h.data(), sys->chainHit_, nmol*sizeof(int32_t));
        sys->queue_->wait_and_throw();
        std::copy(h.begin(), h.end(), hit);
    }
}

void chainComputeChi2(System *sys, bool keep)
{
    auto v = chainView(sys);
    if (v.nmol == 0)
    {
        sys->queue_->memset(v.chi2, 0, v.nreplica*sizeof(double));
        return;
    }
    chainSums(sys);
    sys->queue_->parallel_for(sycl::range<1>(v.nreplica), [=](sycl::id<1> id)
    {
        v.chi2[id[0]] = v.total(id[0]);
    });
    if (keep)
    {
        sys->queue_->parallel_for(sycl::range<1>(v.nmol), [=](sycl::id<1> id)
        {
            v.keep(id[0], -1, 0.0);
        });
    }
}

/*! \brief Have the charges of the recipes made again if the parameter of a step is a value of them, see System::chargeRecipesDue_
 * Before the evaluation of the step, and after it for the value of a rejected change.
 * \param[in] sys  The system
 * \param[in] step The step
 */
static void chainChargeRecipes(System *sys, size_t step)
{
    size_t nstep = sys->nchainStep_;
    for (size_t r = 0; r < sys->nchainReplica_ && !sys->chargeRecipesDue_ && sys->nchargeRecipe_ > 0; r++)
    {
        uint32_t j    = sys->chainStepParamHost_[r*nstep + step];
        int32_t  slot = j < sys->chainRecipeSlotHost_.size() ? sys->chainRecipeSlotHost_[j] : -1;
        if (slot >= 0 && static_cast<size_t>(slot) < sys->chargeSlotUsedHost_.size() && sys->chargeSlotUsedHost_[static_cast<size_t>(slot)])
        {
            sys->chargeRecipesDue_ = true;
        }
    }
}

void chainStepBefore(System *sys, size_t step)
{
    chainChargeRecipes(sys, step);
    // The change of the parameter of each replica, as MCMCMutator::changeParam,
    // and its values, as chainApply
    auto   dS   = sys->chainSteps_;
    auto   dP   = sys->chainParams_;
    auto   dSz  = sys->chainStepSize_;
    auto   dLo  = sys->chainLower_;
    auto   dUp  = sys->chainUpper_;
    auto   dBd  = sys->chainBounded_;
    auto   dSt  = sys->chainState_;
    auto   dTr  = sys->chainTrial_;
    auto   dRS  = sys->chainRecipeSlot_;
    auto   dAI  = sys->chainAcmIndex_;
    auto   dRV  = sys->recipeValues_;
    auto   dAV  = sys->acmValues_;
    size_t np   = sys->nchainParam_, nstep = sys->nchainStep_;
    size_t nrv  = sys->nchainRecipeValue_, nav = sys->nchainAcmValue_;
    size_t nrep = sys->nchainReplica_;
    // With the candidates of the steps, one more work item for each kind of
    // work: where that of each replica starts in this step, see
    // System::chainCandStart_, and their numbers for the kernels
    const bool          narrow = chainNarrowSteps(sys);
    const CandidateView cv     = candidateView(sys, step);
    auto                dCS    = narrow ? sys->chainCandStart_ + (step & 1)*candKinds*(nrep + 1) : nullptr;
    if (narrow)
    {
        sys->chainCandMolBefore_ = step > 0 ? sys->chainCandWork_[candMol] : 0;
        for (int k = 0; k < candKinds; k++)
        {
            uint64_t total = 0;
            for (size_t r = 0; r < nrep; r++)
            {
                total += sys->chainCandTotalHost_[k*np + sys->chainStepParamHost_[r*nstep + step]];
            }
            sys->chainCandWork_[k] = total;
        }
    }
    sys->queue_->parallel_for(sycl::range<1>(nrep + (narrow ? candKinds : 0)), [=](sycl::id<1> id)
    {
#if defined(__clang__)
#pragma clang fp contract(off)
#endif
        if (id[0] >= nrep)
        {
            const size_t    k   = id[0] - nrep;
            uint64_t       *p   = dCS + k*(nrep + 1);
            const uint32_t *c   = cv.cum + k*cv.nentry;
            uint64_t        sum = 0;
            p[0] = 0;
            for (size_t r = 0; r < nrep; r++)
            {
                sum     += c[cv.row[cv.parameter(r) + 1] - 1];
                p[r + 1] = sum;
            }
            return;
        }
        size_t           r   = id[0];
        size_t           rs  = r*nstep + step;
        const ChainStep &st  = dS[rs];
        uint32_t         j   = st.param;
        double           rnd = st.change;
        if (rnd == 0.5)
        {
            // Make sure the parameter changes, as changeParam
            rnd = 1;
        }
        double *p   = dP + r*np;
        double  old = p[j];
        // The value itself of a step that only computes, see ChainStep::beta
        double  x   = st.change;
        if (!(st.beta < 0))
        {
            x = old + (2*rnd-1)*dSz[j];
            if (dBd[j])
            {
                x = reflectIntoBounds(x, dLo[j], dUp[j]);
            }
        }
        p[j]        = x;
        dSt[4*r+3]  = old;
        dTr[rs]     = x;
        if (dRS[j] >= 0 && dRV)
        {
            dRV[r*nrv + dRS[j]] = x;
        }
        if (dAI[j] >= 0 && dAV)
        {
            dAV[r*nav + dAI[j]] = x;
        }
    });
}

/*! \brief Accept or reject the step of each replica, from the weighted chi squared of its terms, see chainStepAfter
 * \param[in] sys    The system
 * \param[in] step   The step
 * \param[in] failed Whether the evaluation failed
 */
static void chainAccept(System *sys, size_t step, bool failed)
{
    // The value of a rejected change is that from before again
    chainChargeRecipes(sys, step);
    auto   v    = chainView(sys);
    auto   dS   = sys->chainSteps_;
    auto   dT   = sys->chainTemp_;
    auto   dSt  = sys->chainState_;
    auto   dAcc = sys->chainAccepted_;
    auto   dNB  = sys->chainNewBest_;
    auto   dSC  = sys->chainStepChi2_;
    auto   dRS  = sys->chainRecipeSlot_;
    auto   dAI  = sys->chainAcmIndex_;
    auto   dRV  = sys->recipeValues_;
    auto   dAV  = sys->acmValues_;
    size_t np   = sys->nchainParam_, nstep = sys->nchainStep_;
    size_t nrv  = sys->nchainRecipeValue_, nav = sys->nchainAcmValue_;
    // For each replica the chi squared, the Metropolis criterion and the value
    // of a rejected change, as chainComputeChi2, MCMCMutator::finishStep and chainApply
    sys->queue_->parallel_for(sycl::range<1>(v.nreplica), [=](sycl::id<1> id)
    {
#if defined(__clang__)
#pragma clang fp contract(off)
#endif
        size_t           r     = id[0];
        size_t           rs    = r*nstep + step;
        double          *state = dSt + 4*r;
        double          *p     = v.params + r*np;
        // A failed evaluation, or one that is not a number, is infinite and
        // rejected, as in StaticIndividualInfo::sumChiSquared
        double           curr  = failed ? std::numeric_limits<double>::infinity() : v.total(r);
        if (sycl::isnan(curr))
        {
            curr = std::numeric_limits<double>::infinity();
        }
        v.chi2[r]              = curr;
        const ChainStep &st    = dS[rs];
        uint32_t         j     = st.param;
        double           delta = curr - state[0];
        // A step that only computes is rejected, see ChainStep::beta
        const bool       never = st.beta < 0;
        bool accept = !never && delta < 0;
        if (!never && !accept)
        {
            double probability = sycl::exp(-(st.beta/dT[j])*delta);
            accept = probability > st.accept;
        }
        dSC[rs]  = curr;
        dAcc[rs] = accept ? 1 : 0;
        if (accept)
        {
            state[0] = curr;
            if (state[2] == 0 || curr < state[1])
            {
                // The parameters are copied by chainStepAfter, or made by chainResults
                state[1] = curr;
                state[2] = 1;
                dNB[rs]  = 1;
            }
        }
        else
        {
            double old = state[3];
            p[j]       = old;
            if (dRS[j] >= 0 && dRV)
            {
                dRV[r*nrv + dRS[j]] = old;
            }
            if (dAI[j] >= 0 && dAV)
            {
                dAV[r*nav + dAI[j]] = old;
            }
        }
    });
}

void chainStepAfter(System *sys, size_t step, bool failed)
{
    auto   v    = chainView(sys);
    auto   dS   = sys->chainSteps_;
    auto   dNB  = sys->chainNewBest_;
    auto   dB   = sys->chainBest_;
    auto   dTr  = sys->chainTrial_;
    size_t np   = sys->nchainParam_, nstep = sys->nchainStep_;
    // The bounds and the sums of the terms in parallel: one thread for all
    // is slow, in particular on the MI250X (BFdb 6P on dardel 295 s against
    // 244 s with the bounds alone)
    chainSums(sys);
    chainAccept(sys, step, failed);
    // The parameters of each replica with a new best, a work item each:
    // those of an accepted step, which keeps them
    if (np > 0)
    {
        auto dP = v.params;
        sys->queue_->parallel_for(sycl::range<1>(v.nreplica*np), [=](sycl::id<1> id)
        {
            size_t r = id[0]/np;
            if (dNB[r*nstep + step])
            {
                dB[id[0]] = dP[id[0]];
            }
        });
    }
    // The deviations of a failed evaluation are not those of its values
    if (v.nmol > 0 && !failed)
    {
        // The keys are those of the values tried, also if the step was rejected
        if (sys->chainKeepItems_)
        {
            // A work item for each value of each molecule, see System::chainKeepItems_
            auto dKI = sys->chainKeepItems_;
            sys->queue_->parallel_for(sycl::range<1>(sys->nchainKeepItem_), [=](sycl::id<1> id)
            {
                const ChainKeepItem &it = dKI[id[0]];
                size_t               rs = v.mols[it.molecule].replica*nstep + step;
                v.keepEntry(it.molecule, it.entry, dS[rs].param, dTr[rs]);
            });
        }
        else
        {
            sys->queue_->parallel_for(sycl::range<1>(v.nmol), [=](sycl::id<1> id)
            {
                size_t   m  = id[0];
                size_t   rs = v.mols[m].replica*nstep + step;
                uint32_t j  = dS[rs].param;
                v.keep(m, j, dTr[rs]);
            });
        }
    }
}

bool chainNarrow(const System *sys)
{
    return sys->chainNarrow_;
}

bool chainNarrowSteps(const System *sys)
{
    return sys->chainNarrow_ && sys->chainPrimed_;
}

void chainPrime(System *sys)
{
    if (!sys->chainNarrow_)
    {
        return;
    }
    // The deviations of the molecules computed and the pairs of weight and
    // loss of all, the first set kept of each molecule that of its parameters
    chainComputeChi2(sys, true);
    // No molecule is computed until a step says so, see chainNarrowSkip
    sys->queue_->memset(sys->chainMasks_, 0, std::max<size_t>(3*sys->nblock_, 1));
    sys->queue_->memset(sys->chainActive_, 0, std::max<size_t>(sys->nchainMol_, 1));
    sys->queue_->memset(sys->chainHit_, 0, std::max<size_t>(sys->nchainMol_, 1)*sizeof(int32_t));
    sys->chainPrimed_ = true;
}

void chainNarrowSkip(System *sys, size_t step)
{
    auto                v    = chainView(sys);
    const CandidateView cv   = candidateView(sys, step);
    const CandidateView cp   = candidateView(sys, step > 0 ? step - 1 : 0);
    const uint64_t      ncur = sys->chainCandWork_[candMol], nprev = sys->chainCandMolBefore_;
    auto                dMB  = sys->chainMolBlocks_;
    auto                dSt  = sys->chainState_;
    size_t              np   = sys->nchainParam_;
    if (ncur + nprev == 0)
    {
        return;
    }
    // The candidates of this step, which are computed unless the value of
    // the parameter of the step is that from before: the first set kept has
    // the parameters before the step, see ChainView::keepStep, and of those
    // only that of the step changed. Then those of the step before, which
    // are computed no longer, unless they are candidates of this step too.
    sys->queue_->parallel_for(sycl::range<1>(ncur + nprev), [=](sycl::id<1> id)
    {
        const uint64_t w   = id[0];
        const bool     cur = w < ncur;
        const size_t   m   = cur ? cv.find(candMol, w).index : cp.find(candMol, w - ncur).index;
        if (!cur && cv.has(m))
        {
            return;
        }
        int  h   = 0;
        char act = 0;
        if (cur)
        {
            const size_t r = v.mols[m].replica;
            h   = v.params[r*np + cv.parameter(r)] == dSt[4*r + 3] ? 0 : -1;
            act = v.activeOf(m, h, true) ? 1 : 0;
        }
        v.hit[m]    = h;
        v.active[m] = act;
        for (int what = 0; what < 4; what++)
        {
            int32_t b = dMB[4*m + what];
            if (b >= 0)
            {
                // As chainSkip
                v.masks[b]              = act;
                v.masks[v.nblock + b]   = (act && what != 2) ? 1 : 0;
                v.masks[2*v.nblock + b] = (act && what == 2) ? 1 : 0;
            }
        }
    });
}

void chainNarrowCompute(System *sys, size_t step, bool forces)
{
    const CandidateView cv = candidateView(sys, step);
    computeBlocksLow(sys, chainMask(sys, -1), true, nullptr, forces, sys->energiesAfter_, false, nullptr,
                     &cv, sys->chainCandWork_.data());
}

void chainNarrowDeviations(System *sys, size_t step)
{
    const CandidateView cv = candidateView(sys, step);
    computeDeviationsLow(sys, chainMask(sys, -1), nullptr, nullptr, nullptr, &cv, sys->chainCandWork_.data());
}

void chainNarrowAfter(System *sys, size_t step, bool failed)
{
    auto                v     = chainView(sys);
    const CandidateView cv    = candidateView(sys, step);
    const uint64_t      nmol  = sys->chainCandWork_[candMol], nkeep = sys->chainCandWork_[candKeep];
    size_t              nstep = sys->nchainStep_;
    if (!failed && nmol > 0)
    {
        // Of each candidate the sums of its forces over its conformations
        // in order, as computeDeviations, its bound and its pairs of weight
        // and loss, as chainSums
        auto dFo  = sys->devForces_;
        auto dFTe = sys->devForceTerms_;
        auto dFSu = sys->devForceSums_;
        sys->queue_->parallel_for(sycl::range<1>(nmol), [=](sycl::id<1> id)
        {
#if defined(__clang__)
#pragma clang fp contract(off)
#endif
            const size_t         m  = cv.find(candMol, id[0]).index;
            const ChainMolecule &cm = v.mols[m];
            if (v.active[m] && cm.force >= 0)
            {
                const DeviationForce &fo = dFo[cm.force];
                double                sw = 0, sl = 0;
                for (uint64_t c = 0; c < fo.nconf; c++)
                {
                    sw += dFTe[2*(fo.confOffset + c)];
                    sl += dFTe[2*(fo.confOffset + c) + 1];
                }
                dFSu[2*static_cast<uint64_t>(cm.force)]     = sw;
                dFSu[2*static_cast<uint64_t>(cm.force) + 1] = sl;
            }
            v.gatherOf(m);
        });
    }
    if (!failed)
    {
        chainTermSums(sys);
    }
    chainAccept(sys, step, failed);
    // The deviations of a failed evaluation are not those of its values,
    // and its pairs of weight and loss were not gathered
    if (!failed && nkeep > 0)
    {
        auto dS   = sys->chainSteps_;
        auto dTr  = sys->chainTrial_;
        auto dAcc = sys->chainAccepted_;
        sys->queue_->parallel_for(sycl::range<1>(nkeep), [=](sycl::id<1> id)
        {
            const CandidateItem it = cv.find(candKeep, id[0]);
            size_t              rs = v.mols[it.index].replica*nstep + step;
            v.keepStep(it.index, it.local, dS[rs].param, dTr[rs], dAcc[rs] != 0);
        });
    }
}

double chainChi2(System *sys)
{
    double chi2 = 0;
    sys->queue_->memcpy(&chi2, sys->chainChi2_, sizeof(double));
    sys->queue_->wait_and_throw();
    return chi2;
}
} // namespace gpu

} // namespace alexandria
