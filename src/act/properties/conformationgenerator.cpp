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
 * Makes conformations of a compound by rotation around its bonds.
 * \author David van der Spoel <david.vanderspoel@icm.uu.se>
 */
#include "actpre.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <numeric>
#include <random>
#include <utility>
#include <vector>

#include "act/basics/act_particle.h"
#include "act/topology/topology.h"
#include "conformationgenerator.h"
#include "gromacs/math/vectypes.h"

namespace alexandria
{

namespace
{

//! A vector in double precision
typedef std::array<double, 3> Vec3;

//! \return the vector from particle i to particle j
Vec3 difference(const std::vector<gmx::RVec> &x, int i, int j)
{
    return { static_cast<double>(x[j][0]) - x[i][0],
             static_cast<double>(x[j][1]) - x[i][1],
             static_cast<double>(x[j][2]) - x[i][2] };
}

//! \return the inner product
double dot(const Vec3 &a, const Vec3 &b)
{
    return a[0]*b[0] + a[1]*b[1] + a[2]*b[2];
}

//! \return the outer product
Vec3 cross(const Vec3 &a, const Vec3 &b)
{
    return { a[1]*b[2] - a[2]*b[1], a[2]*b[0] - a[0]*b[2], a[0]*b[1] - a[1]*b[0] };
}

/*! \brief The volume that the neighbors of an atom span
 * \param[in] x The coordinates
 * \param[in] a The four neighbors
 * \return the signed volume in nm^3, which changes sign if the atom is inverted
 */
double signedVolume(const std::vector<gmx::RVec> &x, const int a[4])
{
    return dot(difference(x, a[0], a[1]), cross(difference(x, a[0], a[2]), difference(x, a[0], a[3])));
}

/*! \brief The cosine of the angle of a torsion
 * \param[in]  x      The coordinates
 * \param[in]  a      The four particles
 * \param[out] cosine The cosine
 * \return false if three of the particles are on a line
 */
bool torsionCosine(const std::vector<gmx::RVec> &x, const int a[4], double *cosine)
{
    const auto n1 = cross(difference(x, a[0], a[1]), difference(x, a[1], a[2]));
    const auto n2 = cross(difference(x, a[1], a[2]), difference(x, a[2], a[3]));
    const double norm = std::sqrt(dot(n1, n1)*dot(n2, n2));
    // The outer product of two bonds at an angle of a few degrees
    if (norm < 1e-6)
    {
        return false;
    }
    *cosine = dot(n1, n2)/norm;
    return true;
}

} // namespace

ConformationGenerator::ConformationGenerator(const std::vector<int>          &atomicNumbers,
                                             const std::vector<ChemicalBond> &bonds,
                                             const std::vector<int>          &frozen)
{
    particles_.resize(atomicNumbers.size());
    std::iota(particles_.begin(), particles_.end(), 0);
    init(atomicNumbers, bonds, std::vector<std::vector<int>>(atomicNumbers.size()), frozen);
}

ConformationGenerator::ConformationGenerator(const Topology         *topology,
                                             const std::vector<int> &frozen)
{
    std::vector<int> atomicNumbers;
    const auto       bonds = chemicalBonds(topology, &atomicNumbers, &particles_);
    // A shell or a virtual site moves with the atom that it belongs to
    std::vector<std::vector<int>> follow(atomicNumbers.size());
    if (topology)
    {
        const auto      &atoms = topology->atoms();
        std::vector<int> atomOfParticle(atoms.size(), -1);
        for(size_t i = 0; i < particles_.size(); i++)
        {
            atomOfParticle[particles_[i]] = static_cast<int>(i);
        }
        for(size_t p = 0; p < atoms.size(); p++)
        {
            if (atoms[p].pType() == ActParticle::Atom)
            {
                continue;
            }
            // A shell on a virtual site has that as its parent
            size_t root = p;
            for(int depth = 0; depth < 4 && atoms[root].pType() != ActParticle::Atom; depth++)
            {
                const auto &parents = atoms[root].parents();
                if (parents.empty() || parents[0] < 0 || parents[0] >= static_cast<int>(atoms.size()))
                {
                    break;
                }
                root = parents[0];
            }
            if (atomOfParticle[root] >= 0)
            {
                follow[atomOfParticle[root]].push_back(static_cast<int>(p));
            }
        }
    }
    init(atomicNumbers, bonds, follow, frozen);
}

void ConformationGenerator::init(const std::vector<int>              &atomicNumbers,
                                 const std::vector<ChemicalBond>     &bonds,
                                 const std::vector<std::vector<int>> &follow,
                                 const std::vector<int>              &frozen)
{
    const int natom = static_cast<int>(atomicNumbers.size());
    atomicNumbers_  = atomicNumbers;
    // The atoms that stay where they are
    std::vector<bool> fixed(natom, false);
    for(const int f : frozen)
    {
        if (f >= 0 && f < natom)
        {
            fixed[f] = true;
        }
    }
    neighbors_.assign(natom, {});
    for(const auto &b : bonds)
    {
        if (b.ai >= 0 && b.ai < natom && b.aj >= 0 && b.aj < natom && b.ai != b.aj)
        {
            neighbors_[b.ai].push_back(b.aj);
            neighbors_[b.aj].push_back(b.ai);
            bonds_.emplace_back(particles_[b.ai], particles_[b.aj]);
        }
    }
    // Atoms that share a bond or an angle are close in every structure
    excluded_.assign(natom, std::vector<bool>(natom, false));
    for(int i = 0; i < natom; i++)
    {
        excluded_[i][i] = true;
        for(const int j : neighbors_[i])
        {
            excluded_[i][j] = true;
            for(const int k : neighbors_[j])
            {
                excluded_[i][k] = true;
            }
        }
    }
    for(const auto &b : conformationBonds(atomicNumbers, bonds))
    {
        // The atoms at the side of aj: the bond is not part of a ring
        std::vector<bool> side(natom, false);
        std::vector<int>  todo = { b.aj };
        side[b.aj] = true;
        int nside  = 1;
        while (!todo.empty())
        {
            const int atom = todo.back();
            todo.pop_back();
            for(const int nb : neighbors_[atom])
            {
                if (!side[nb] && !(atom == b.aj && nb == b.ai))
                {
                    side[nb] = true;
                    nside   += 1;
                    todo.push_back(nb);
                }
            }
        }
        if (side[b.ai])
        {
            continue;
        }
        // The atoms at the side of ai: in a complex there are other compounds
        std::vector<bool> other(natom, false);
        todo           = { b.ai };
        other[b.ai]    = true;
        int nother     = 1;
        while (!todo.empty())
        {
            const int atom = todo.back();
            todo.pop_back();
            for(const int nb : neighbors_[atom])
            {
                if (!other[nb] && !side[nb])
                {
                    other[nb] = true;
                    nother   += 1;
                    todo.push_back(nb);
                }
            }
        }
        // The smaller side turns, unless an atom of it is frozen: the two
        // atoms of the bond are on the axis and may be
        bool sideFrozen = false, otherFrozen = false;
        for(int i = 0; i < natom; i++)
        {
            if (fixed[i] && i != b.ai && i != b.aj)
            {
                sideFrozen  = sideFrozen || side[i];
                otherFrozen = otherFrozen || other[i];
            }
        }
        if (sideFrozen && otherFrozen)
        {
            continue;
        }
        const bool  turnSide = otherFrozen || (!sideFrozen && nside <= nother);
        const auto &turns    = turnSide ? side : other;
        Rotation    rotation;
        rotation.ai = particles_[b.ai];
        rotation.aj = particles_[b.aj];
        for(int i = 0; i < natom; i++)
        {
            // The two atoms of the bond are on the axis
            if (turns[i])
            {
                if (i != b.ai && i != b.aj)
                {
                    rotation.moving.push_back(particles_[i]);
                }
                rotation.moving.insert(rotation.moving.end(), follow[i].begin(), follow[i].end());
            }
        }
        rotations_.push_back(std::move(rotation));
    }
    for(int i = 0; i < natom; i++)
    {
        // An amine: with one other atom than hydrogens a rotation does the same
        if (atomicNumbers[i] != 7 || neighbors_[i].size() != 3 || fixed[i])
        {
            continue;
        }
        int nheavy = 0;
        for(const int nb : neighbors_[i])
        {
            nheavy += atomicNumbers[nb] != 1 ? 1 : 0;
        }
        if (nheavy < 2)
        {
            continue;
        }
        Inversion inversion;
        for(int m = 0; m < 3; m++)
        {
            inversion.a[m] = particles_[neighbors_[i][m]];
        }
        inversion.moving.push_back(particles_[i]);
        inversion.moving.insert(inversion.moving.end(), follow[i].begin(), follow[i].end());
        inversions_.push_back(std::move(inversion));
    }
    for(const auto &b : bonds)
    {
        if (b.ai < 0 || b.ai >= natom || b.aj < 0 || b.aj >= natom || b.ai == b.aj ||
            b.order <= 1.25 || b.order >= 2.5)
        {
            continue;
        }
        int first = -1, second = -1;
        for(const int nb : neighbors_[b.ai])
        {
            if (nb != b.aj && first < 0)
            {
                first = nb;
            }
        }
        for(const int nb : neighbors_[b.aj])
        {
            if (nb != b.ai && nb != first && second < 0)
            {
                second = nb;
            }
        }
        if (first >= 0 && second >= 0)
        {
            planar_.push_back({ { particles_[first], particles_[b.ai], particles_[b.aj], particles_[second] } });
        }
    }
    for(int i = 0; i < natom; i++)
    {
        if (neighbors_[i].size() == 4)
        {
            centers_.push_back({ { particles_[neighbors_[i][0]], particles_[neighbors_[i][1]],
                                   particles_[neighbors_[i][2]], particles_[neighbors_[i][3]] } });
        }
    }
}

int ConformationGenerator::defaultNumber() const
{
    if (0 == nmoves())
    {
        return 0;
    }
    // A minimization takes longer for more atoms
    const size_t forSize = std::max<size_t>(10, 360000/(particles_.size()*particles_.size()));
    return static_cast<int>(std::min({ static_cast<size_t>(300), 15*nmoves(), forSize }));
}

bool ConformationGenerator::invert(size_t inversion, std::vector<gmx::RVec> *x) const
{
    const auto &inv    = inversions_[inversion];
    auto        normal = cross(difference(*x, inv.a[0], inv.a[1]), difference(*x, inv.a[0], inv.a[2]));
    const double length = std::sqrt(dot(normal, normal));
    // Two bonds of 0.1 nm at an angle of a few degrees
    if (length < 1e-4)
    {
        return false;
    }
    for(auto &n : normal)
    {
        n /= length;
    }
    if (std::abs(dot(difference(*x, inv.a[0], inv.moving[0]), normal)) < 0.01)
    {
        return false;
    }
    for(const int p : inv.moving)
    {
        const double height = dot(difference(*x, inv.a[0], p), normal);
        for(int m = 0; m < 3; m++)
        {
            (*x)[p][m] -= 2*height*normal[m];
        }
    }
    return true;
}

void ConformationGenerator::rotate(size_t rotation, double angle, std::vector<gmx::RVec> *x) const
{
    const auto &rot  = rotations_[rotation];
    auto        axis = difference(*x, rot.ai, rot.aj);
    const double length = std::sqrt(dot(axis, axis));
    if (length <= 0)
    {
        return;
    }
    for(auto &a : axis)
    {
        a /= length;
    }
    const double c = std::cos(angle);
    const double s = std::sin(angle);
    for(const int p : rot.moving)
    {
        // The formula of Rodrigues
        const auto   v    = difference(*x, rot.ai, p);
        const auto   kxv  = cross(axis, v);
        const double kv   = dot(axis, v);
        for(int m = 0; m < 3; m++)
        {
            (*x)[p][m] = (*x)[rot.ai][m] + v[m]*c + kxv[m]*s + axis[m]*kv*(1 - c);
        }
    }
}

bool ConformationGenerator::overlap(const std::vector<gmx::RVec> &x) const
{
    const double limit2 = overlapDistance()*overlapDistance();
    for(size_t i = 0; i < particles_.size(); i++)
    {
        for(size_t j = i + 1; j < particles_.size(); j++)
        {
            if (!excluded_[i][j])
            {
                const auto d = difference(x, particles_[i], particles_[j]);
                if (dot(d, d) < limit2)
                {
                    return true;
                }
            }
        }
    }
    return false;
}

double ConformationGenerator::shortestContact(const std::vector<gmx::RVec> &x,
                                              bool                          heavy,
                                              int                          *ai,
                                              int                          *aj) const
{
    double shortest2 = -1;
    for(size_t i = 0; i < particles_.size(); i++)
    {
        if (heavy && atomicNumbers_[i] == 1)
        {
            continue;
        }
        for(size_t j = i + 1; j < particles_.size(); j++)
        {
            if (excluded_[i][j] || (heavy && atomicNumbers_[j] == 1))
            {
                continue;
            }
            const auto   d  = difference(x, particles_[i], particles_[j]);
            const double d2 = dot(d, d);
            if (shortest2 < 0 || d2 < shortest2)
            {
                shortest2 = d2;
                if (ai)
                {
                    *ai = particles_[i];
                }
                if (aj)
                {
                    *aj = particles_[j];
                }
            }
        }
    }
    return shortest2 < 0 ? 0.0 : std::sqrt(shortest2);
}

bool ConformationGenerator::sameIsomer(const std::vector<gmx::RVec> &reference,
                                       const std::vector<gmx::RVec> &x) const
{
    for(const auto &bond : bonds_)
    {
        const auto   dref = difference(reference, bond.first, bond.second);
        const auto   d    = difference(x, bond.first, bond.second);
        const double ref2 = dot(dref, dref);
        const double len2 = dot(d, d);
        // Written such that a coordinate that is not a number fails
        if (!(len2 > 0.75*0.75*ref2 && len2 < 1.25*1.25*ref2))
        {
            return false;
        }
    }
    for(const auto &center : centers_)
    {
        // A tetrahedron of bonds of 0.1 nm has a volume of 0.003 nm^3,
        // a flat atom has no isomers
        const double vref = signedVolume(reference, center.a);
        if (std::abs(vref) > 1e-4 && vref*signedVolume(x, center.a) < 0)
        {
            return false;
        }
    }
    for(const auto &bond : planar_)
    {
        double cref = 0, c = 0;
        // A bond that is twisted already has no side
        if (torsionCosine(reference, bond.a, &cref) && std::abs(cref) > 0.5 &&
            torsionCosine(x, bond.a, &c) && cref*c < 0)
        {
            return false;
        }
    }
    return true;
}

std::vector<std::vector<gmx::RVec>> ConformationGenerator::generate(const std::vector<gmx::RVec> &x,
                                                                    int                           number,
                                                                    std::mt19937                 *rng) const
{
    std::vector<std::vector<gmx::RVec>> conformations;
    const int nrot  = static_cast<int>(rotations_.size());
    const int nmove = static_cast<int>(nmoves());
    if (0 == nmove || number <= 0)
    {
        return conformations;
    }
    // Each bond and each nitrogen alone
    int              done  = 0;
    constexpr int    nturn = 5;
    constexpr double sixty = M_PI/3;
    const int        nsingle = nturn*nrot + static_cast<int>(inversions_.size());
    if (nsingle <= number)
    {
        for(int r = 0; r < nrot; r++)
        {
            for(int k = 1; k <= nturn; k++)
            {
                auto y = x;
                rotate(r, k*sixty, &y);
                if (!overlap(y))
                {
                    conformations.push_back(std::move(y));
                }
            }
        }
        for(size_t i = 0; i < inversions_.size(); i++)
        {
            auto y = x;
            if (invert(i, &y) && !overlap(y))
            {
                conformations.push_back(std::move(y));
            }
        }
        done = nsingle;
    }
    // Some of them together
    const int mmax = std::min(nmove, 5);
    const int mmin = (done > 0 && nmove > 1) ? 2 : 1;
    std::uniform_int_distribution<int>     howMany(mmin, mmax);
    std::uniform_real_distribution<double> turn(-M_PI, M_PI);
    std::vector<int>                       order(nmove);
    std::iota(order.begin(), order.end(), 0);
    for(; done < number; done++)
    {
        for(int attempt = 0; attempt < 10; attempt++)
        {
            const int m       = howMany(*rng);
            auto      y       = x;
            bool      changed = false;
            for(int i = 0; i < m; i++)
            {
                std::uniform_int_distribution<int> pick(i, nmove - 1);
                std::swap(order[i], order[pick(*rng)]);
                if (order[i] < nrot)
                {
                    rotate(order[i], turn(*rng), &y);
                    changed = true;
                }
                else if (invert(order[i] - nrot, &y))
                {
                    changed = true;
                }
            }
            if (changed && !overlap(y))
            {
                conformations.push_back(std::move(y));
                break;
            }
        }
    }
    return conformations;
}

} // namespace alexandria
