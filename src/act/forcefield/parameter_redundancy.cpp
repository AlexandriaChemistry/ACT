/*
 * This source file is part of the Alexandria program.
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
 * Implements the analysis of exact parameter redundancy.
 * \author David van der Spoel <david.vanderspoel@icm.uu.se>
 */

#include <algorithm>
#include <cmath>
#include <tuple>

#include "act/basics/mutability.h"
#include "act/forcefield/forcefield.h"
#include "act/forcefield/forcefield_parameter.h"
#include "act/forcefield/forcefield_parameterlist.h"
#include "act/forcefield/potential.h"
#include "gromacs/utility/stringutil.h"
#include "parameter_redundancy.h"

namespace alexandria
{

bool operator<(const ParameterKey &a, const ParameterKey &b)
{
    return std::tie(a.itype, a.id, a.name) < std::tie(b.itype, b.id, b.name);
}

bool operator==(const ParameterKey &a, const ParameterKey &b)
{
    return !(a < b) && !(b < a);
}

std::string parameterKeyToString(const ParameterKey &key)
{
    return gmx::formatString("%s %s %s", interactionTypeToString(key.itype).c_str(),
                             key.id.id().c_str(), key.name.c_str());
}

const char *redundancyKindName(RedundancyKind kind)
{
    switch (kind)
    {
    case RedundancyKind::EnergyConstant:
        return "energy constant";
    case RedundancyKind::Electronegativity:
        return "electronegativity";
    case RedundancyKind::Hardness:
        return "hardness";
    }
    return "";
}

namespace
{

//! \return the parameter if it exists, nullptr otherwise
const ForceFieldParameter *findParameter(const ForceField &pd, const ParameterKey &key)
{
    if (!pd.interactionPresent(key.itype))
    {
        return nullptr;
    }
    const auto &fs = pd.findForcesConst(key.itype);
    if (!fs.parameterExists(key.id))
    {
        return nullptr;
    }
    const auto &pmap = fs.findParameterMapConst(key.id);
    const auto  p    = pmap.find(key.name);
    return pmap.end() == p ? nullptr : &p->second;
}

//! \return the parameter for editing if it exists, nullptr otherwise
ForceFieldParameter *findParameter(ForceField *pd, const ParameterKey &key)
{
    if (nullptr == findParameter(*pd, key))
    {
        return nullptr;
    }
    return pd->findForces(key.itype)->findParameterType(key.id, key.name);
}

//! \return whether the parameter exists and is trained
bool trained(const ForceField &pd, const ParameterKey &key, const RedundancyOptions &options)
{
    const auto p = findParameter(pd, key);
    if (!p)
    {
        return false;
    }
    if (options.trained)
    {
        return options.trained(key);
    }
    return (p->isMutable() &&
            (options.fit.empty() || options.fit.count(key.name) > 0));
}

/*! \brief Columns of a matrix that are linearly independent
 * The columns are added one at a time. A column that is a linear
 * combination of the ones that were kept is not kept, and its
 * coefficients are returned. Modified Gram-Schmidt with a second pass.
 */
class ColumnBasis
{
public:
    /*! \brief Constructor
     * \param[in] tolerance Relative norm below which a column is dependent
     */
    explicit ColumnBasis(double tolerance) : tolerance_(tolerance) {}

    /*! \brief Add a column
     * \param[in]  a     The column
     * \param[out] coeff The coefficients of the kept columns, if dependent
     * \return whether the column is independent of the kept ones and kept
     */
    bool add(const std::vector<double> &a, std::vector<double> *coeff)
    {
        const size_t k = q_.size();
        std::vector<double> r(k, 0.0);
        std::vector<double> v(a);
        double anorm = norm(a);
        for (int pass = 0; pass < 2; pass++)
        {
            for (size_t i = 0; i < k; i++)
            {
                double h = dot(q_[i], v);
                r[i]    += h;
                for (size_t m = 0; m < v.size(); m++)
                {
                    v[m] -= h*q_[i][m];
                }
            }
        }
        double vnorm = norm(v);
        if (anorm > 0 && vnorm > tolerance_*anorm)
        {
            for (auto &x : v)
            {
                x /= vnorm;
            }
            q_.push_back(std::move(v));
            r.push_back(vnorm);
            rcol_.push_back(std::move(r));
            return true;
        }
        // Solve R c = r, R is upper triangular with column j in rcol_[j]
        coeff->assign(k, 0.0);
        for (size_t ii = k; ii > 0; ii--)
        {
            size_t i   = ii - 1;
            double sum = r[i];
            for (size_t j = i+1; j < k; j++)
            {
                sum -= rcol_[j][i]*(*coeff)[j];
            }
            (*coeff)[i] = sum/rcol_[i][i];
        }
        return false;
    }

private:
    //! \return the dot product
    static double dot(const std::vector<double> &a, const std::vector<double> &b)
    {
        double s = 0;
        for (size_t i = 0; i < a.size(); i++)
        {
            s += a[i]*b[i];
        }
        return s;
    }
    //! \return the norm
    static double norm(const std::vector<double> &a) { return std::sqrt(dot(a, a)); }

    //! Relative tolerance
    double                           tolerance_;
    //! Orthonormal basis of the kept columns
    std::vector<std::vector<double>> q_;
    //! Columns of R
    std::vector<std::vector<double>> rcol_;
};

/*! \brief A column of a linear system
 * A parameter, or a free variable that is not a parameter, such as the
 * constant of a fragment.
 */
struct Column
{
    //! Whether it is a parameter
    bool                isParameter = false;
    //! The parameter
    ParameterKey        key;
    //! The values
    std::vector<double> values;
};

/*! \brief The dependent parameters of a system, in the order of the columns
 * \param[in] columns   The columns, the free variables first
 * \param[in] kind      What kind of parameters
 * \param[in] tolerance Relative tolerance
 * \return the null directions
 */
std::vector<NullDirection> dependentColumns(const std::vector<Column> &columns,
                                            RedundancyKind             kind,
                                            double                     tolerance)
{
    std::vector<NullDirection> dirs;
    ColumnBasis                basis(tolerance);
    std::vector<size_t>        kept;
    for (size_t c = 0; c < columns.size(); c++)
    {
        std::vector<double> coeff;
        if (basis.add(columns[c].values, &coeff))
        {
            kept.push_back(c);
        }
        else if (columns[c].isParameter)
        {
            NullDirection dir;
            dir.kind  = kind;
            dir.fixed = columns[c].key;
            for (size_t i = 0; i < kept.size(); i++)
            {
                const auto &col = columns[kept[i]];
                if (col.isParameter && std::abs(coeff[i]) > tolerance)
                {
                    dir.others.emplace_back(col.key, coeff[i]);
                }
            }
            dirs.push_back(std::move(dir));
        }
    }
    return dirs;
}

//! \brief Order of the ACM types: fewest atoms first, then by name
std::vector<Identifier> acmOrder(const std::map<Identifier, size_t> &count)
{
    std::vector<Identifier> order;
    for (const auto &c : count)
    {
        order.push_back(c.first);
    }
    std::stable_sort(order.begin(), order.end(),
                     [&count](const Identifier &a, const Identifier &b)
                     { return count.find(a)->second < count.find(b)->second; });
    return order;
}

//! \brief Electronegativity: chi and delta_chi
void electronegativity(const ForceField                      &pd,
                       const std::vector<RedundancyFragment> &fragments,
                       const RedundancyOptions               &options,
                       RedundancyReport                      *report)
{
    const auto eem = InteractionType::ELECTRONEGATIVITYEQUALIZATION;
    const auto bcc = InteractionType::BONDCORRECTIONS;
    // A row for each atom
    std::vector<size_t> offset;
    size_t nrow = 0;
    for (const auto &f : fragments)
    {
        offset.push_back(nrow);
        nrow += f.acm.size();
    }
    std::map<Identifier, size_t> count;
    std::map<ParameterKey, std::vector<double>> chi, dchi;
    for (size_t f = 0; f < fragments.size(); f++)
    {
        const auto &frag = fragments[f];
        for (size_t i = 0; i < frag.acm.size(); i++)
        {
            const ParameterKey key = { eem, frag.acm[i], "chi" };
            if (trained(pd, key, options))
            {
                count[frag.acm[i]] += 1;
                auto &col = chi.insert({ key, std::vector<double>(nrow, 0.0) }).first->second;
                col[offset[f] + i] += 1;
            }
        }
        for (const auto &b : frag.bonds)
        {
            const ParameterKey key = { bcc, b.bcc, "delta_chi" };
            if (trained(pd, key, options))
            {
                auto &col = dchi.insert({ key, std::vector<double>(nrow, 0.0) }).first->second;
                col[offset[f] + b.ai] += b.sign;
                col[offset[f] + b.aj] -= b.sign;
            }
        }
    }
    report->nparameters[RedundancyKind::Electronegativity] = chi.size() + dchi.size();
    // The constant of each fragment, then delta_chi, then chi
    std::vector<Column> columns;
    for (size_t f = 0; f < fragments.size(); f++)
    {
        Column gauge;
        gauge.values.resize(nrow, 0.0);
        for (size_t i = 0; i < fragments[f].acm.size(); i++)
        {
            gauge.values[offset[f] + i] = -1;
        }
        columns.push_back(std::move(gauge));
    }
    for (auto &d : dchi)
    {
        columns.push_back({ true, d.first, std::move(d.second) });
    }
    for (const auto &a : acmOrder(count))
    {
        const ParameterKey key = { eem, a, "chi" };
        columns.push_back({ true, key, std::move(chi[key]) });
    }
    for (auto &d : dependentColumns(columns, RedundancyKind::Electronegativity, options.tolerance))
    {
        report->directions.push_back(std::move(d));
    }
}

/*! \brief The rows of the hardness for SQE
 * The matrix of SQE has, for bonds b = (i, j) and b' = (k, l), the entry
 * J_ik - J_il - J_jk + J_jl, plus delta_eta on the diagonal, where J_ii is
 * eta_i, see QgenAcm::solveSQE. Each entry that holds an eta is a row.
 * With charges, the right hand side holds eta_j q0 - eta_i q0 for each
 * bond, with the reference charge q0 the total charge divided by the
 * number of atoms.
 */
std::vector<Column> hardnessColumns(const ForceField                      &pd,
                                    const std::vector<RedundancyFragment> &fragments,
                                    const RedundancyOptions               &options,
                                    bool                                   charges,
                                    size_t                                *nparam)
{
    const auto eem = InteractionType::ELECTRONEGATIVITYEQUALIZATION;
    const auto bcc = InteractionType::BONDCORRECTIONS;
    // Row index of each entry
    typedef std::tuple<size_t, size_t, size_t> Entry;
    std::map<Entry, size_t> rows;
    for (size_t f = 0; f < fragments.size(); f++)
    {
        const auto &bonds = fragments[f].bonds;
        for (size_t b = 0; b < bonds.size(); b++)
        {
            for (size_t c = b; c < bonds.size(); c++)
            {
                if (c == b ||
                    bonds[b].ai == bonds[c].ai || bonds[b].ai == bonds[c].aj ||
                    bonds[b].aj == bonds[c].ai || bonds[b].aj == bonds[c].aj)
                {
                    rows.insert({ Entry(f, b, c), rows.size() });
                }
            }
            if (charges && fragments[f].charge != 0)
            {
                // The right hand side, c == bonds.size() is not a bond
                rows.insert({ Entry(f, b, bonds.size()), rows.size() });
            }
        }
    }
    const size_t nrow = rows.size();
    std::map<Identifier, size_t> count;
    std::map<ParameterKey, std::vector<double>> eta, deta;
    const auto addEta = [&](size_t f, size_t atom, size_t row, double value)
    {
        const ParameterKey key = { eem, fragments[f].acm[atom], "eta" };
        if (value != 0 && trained(pd, key, options))
        {
            auto &col = eta.insert({ key, std::vector<double>(nrow, 0.0) }).first->second;
            col[row] += value;
        }
    };
    for (const auto &r : rows)
    {
        auto [f, b, c] = r.first;
        const auto &bonds = fragments[f].bonds;
        const auto &bi    = bonds[b];
        if (c == bonds.size())
        {
            double q0 = static_cast<double>(fragments[f].charge)/fragments[f].acm.size();
            addEta(f, bi.aj, r.second, q0);
            addEta(f, bi.ai, r.second, -q0);
            continue;
        }
        const auto &bk = bonds[c];
        // J_ik - J_il - J_jk + J_jl, the diagonal of J only
        const double sign[2][2] = { { 1, -1 }, { -1, 1 } };
        const size_t ij[2]      = { bi.ai, bi.aj };
        const size_t kl[2]      = { bk.ai, bk.aj };
        for (int m = 0; m < 2; m++)
        {
            for (int n = 0; n < 2; n++)
            {
                if (ij[m] == kl[n])
                {
                    addEta(f, ij[m], r.second, sign[m][n]);
                }
            }
        }
        if (b == c)
        {
            const ParameterKey key = { bcc, bi.bcc, "delta_eta" };
            if (trained(pd, key, options))
            {
                auto &col = deta.insert({ key, std::vector<double>(nrow, 0.0) }).first->second;
                col[r.second] += 1;
            }
        }
    }
    for (const auto &f : fragments)
    {
        if (f.bonds.empty())
        {
            continue;
        }
        for (const auto &a : f.acm)
        {
            if (eta.count({ eem, a, "eta" }) > 0)
            {
                count[a] += 1;
            }
        }
    }
    *nparam = eta.size() + deta.size();
    std::vector<Column> columns;
    for (auto &d : deta)
    {
        columns.push_back({ true, d.first, std::move(d.second) });
    }
    for (const auto &a : acmOrder(count))
    {
        const ParameterKey key = { eem, a, "eta" };
        columns.push_back({ true, key, std::move(eta[key]) });
    }
    return columns;
}

//! \brief Hardness: eta and delta_eta, for SQE only
void hardness(const ForceField                      &pd,
              const std::vector<RedundancyFragment> &fragments,
              const RedundancyOptions               &options,
              RedundancyReport                      *report)
{
    size_t nparam = 0;
    auto neutral  = dependentColumns(hardnessColumns(pd, fragments, options, false, &nparam),
                                     RedundancyKind::Hardness, options.tolerance);
    auto charged  = dependentColumns(hardnessColumns(pd, fragments, options, true, &nparam),
                                     RedundancyKind::Hardness, options.tolerance);
    report->nparameters[RedundancyKind::Hardness] = nparam;
    for (auto &d : neutral)
    {
        d.weak = std::none_of(charged.begin(), charged.end(),
                              [&d](const NullDirection &c) { return c.fixed == d.fixed; });
        report->directions.push_back(std::move(d));
    }
}

//! \brief Energy constants of the bonded interactions
void energyConstants(const ForceField                      &pd,
                     const std::vector<RedundancyCompound> &compounds,
                     const RedundancyOptions               &options,
                     RedundancyReport                      *report)
{
    std::vector<size_t> absolute;
    for (size_t c = 0; c < compounds.size(); c++)
    {
        if (compounds[c].absoluteEnergy)
        {
            absolute.push_back(c);
        }
    }
    // Sorted by interaction type, so bonds come first
    std::map<ParameterKey, std::vector<double>> cols;
    for (const auto &comp : compounds)
    {
        for (const auto &k : comp.constants)
        {
            if (k.second != 0 && trained(pd, k.first, options))
            {
                cols.insert({ k.first, std::vector<double>(absolute.size(), 0.0) });
            }
        }
    }
    for (size_t r = 0; r < absolute.size(); r++)
    {
        for (const auto &k : compounds[absolute[r]].constants)
        {
            const auto col = cols.find(k.first);
            if (cols.end() != col)
            {
                col->second[r] += k.second;
            }
        }
    }
    report->nparameters[RedundancyKind::EnergyConstant] = cols.size();
    std::vector<Column> columns;
    for (auto &c : cols)
    {
        if (std::all_of(c.second.begin(), c.second.end(), [](double x) { return x == 0; }))
        {
            report->undetermined.push_back(c.first);
        }
        else
        {
            columns.push_back({ true, c.first, std::move(c.second) });
        }
    }
    for (auto &d : dependentColumns(columns, RedundancyKind::EnergyConstant, options.tolerance))
    {
        report->directions.push_back(std::move(d));
    }
}

} // namespace

RedundancyReport analyseRedundancy(const ForceField                      &pd,
                                   const std::vector<RedundancyFragment> &fragments,
                                   const std::vector<RedundancyCompound> &compounds,
                                   const RedundancyOptions               &options)
{
    RedundancyReport report;
    energyConstants(pd, compounds, options, &report);
    electronegativity(pd, fragments, options, &report);
    hardness(pd, fragments, options, &report);
    return report;
}

bool energyConstantKey(const ForceField &pd,
                       InteractionType   itype,
                       const Identifier &id,
                       ParameterKey     *key,
                       int              *sign)
{
    if (!pd.interactionPresent(itype))
    {
        return false;
    }
    std::string name;
    if (!potentialEnergyConstant(pd.findForcesConst(itype).potential(), &name, sign))
    {
        return false;
    }
    *key = { itype, id, name };
    return true;
}

size_t fixRedundantParameters(ForceField *pd, const RedundancyReport &report)
{
    size_t nfixed = 0;
    const auto fix = [pd, &nfixed](const ParameterKey &key)
    {
        auto p = findParameter(pd, key);
        if (p && p->isMutable())
        {
            p->setMutability(Mutability::Fixed);
            nfixed += 1;
        }
    };
    for (const auto &k : report.undetermined)
    {
        fix(k);
    }
    for (const auto &d : report.directions)
    {
        fix(d.fixed);
    }
    return nfixed;
}

bool moveAlongNullDirection(ForceField *pd, const NullDirection &dir, double value)
{
    auto fixed = findParameter(pd, dir.fixed);
    if (!fixed || value < fixed->minimum() || value > fixed->maximum())
    {
        return false;
    }
    const double delta = value - fixed->value();
    std::vector<std::pair<ForceFieldParameter *, double>> others;
    for (const auto &o : dir.others)
    {
        auto p = findParameter(pd, o.first);
        if (!p)
        {
            return false;
        }
        double v = p->value() - o.second*delta;
        if (v < p->minimum() || v > p->maximum())
        {
            return false;
        }
        others.emplace_back(p, v);
    }
    fixed->forceSetValue(value);
    for (auto &o : others)
    {
        o.first->forceSetValue(o.second);
    }
    return true;
}

std::string redundancyReportToString(const RedundancyReport &report)
{
    std::string out;
    out += "A ~ B means that A has the same effect on the training observables as B.\n";
    for (const auto &n : report.nparameters)
    {
        size_t nred = std::count_if(report.directions.begin(), report.directions.end(),
                                    [&n](const NullDirection &d) { return d.kind == n.first; });
        if (n.first == RedundancyKind::EnergyConstant)
        {
            nred += report.undetermined.size();
        }
        out += gmx::formatString("Parameters of %s: %zu trained, %zu redundant\n",
                                 redundancyKindName(n.first), n.second, nred);
    }
    for (const auto &k : report.undetermined)
    {
        out += gmx::formatString("Undetermined: %s, no compound with a trained absolute energy has it\n",
                                 parameterKeyToString(k).c_str());
    }
    for (const auto &d : report.directions)
    {
        out += gmx::formatString("Redundant %s: %s", redundancyKindName(d.kind),
                                 parameterKeyToString(d.fixed).c_str());
        if (!d.others.empty())
        {
            // The column of the parameter is this combination of the others
            out += " ~";
            for (const auto &o : d.others)
            {
                out += gmx::formatString(" %+g*(%s)", o.second, parameterKeyToString(o.first).c_str());
            }
        }
        if (d.weak)
        {
            out += " (exact for neutral fragments only)";
        }
        out += "\n";
    }
    return out;
}

JsonTree redundancyReportToJson(const RedundancyReport &report)
{
    JsonTree jr = JsonTree::object("redundancy");
    JsonTree jn = JsonTree::object("trained");
    for (const auto &n : report.nparameters)
    {
        jn.addObject(redundancyKindName(n.first), static_cast<int>(n.second));
    }
    jr.addObject(jn);
    std::vector<std::string> undetermined;
    for (const auto &k : report.undetermined)
    {
        undetermined.push_back(parameterKeyToString(k));
    }
    jr.addArray("undetermined", undetermined);
    JsonTree jdirs = JsonTree::array("redundant");
    for (const auto &d : report.directions)
    {
        JsonTree jd("direction");
        jd.addObject("kind", std::string(redundancyKindName(d.kind)));
        jd.addObject("parameter", parameterKeyToString(d.fixed));
        jd.addBool("weak", d.weak);
        JsonTree jo = JsonTree::array("same_effect_as");
        for (const auto &o : d.others)
        {
            JsonTree term("term");
            term.addObject("parameter", parameterKeyToString(o.first));
            term.addObject("coefficient", o.second);
            jo.addObject(term);
        }
        jd.addObject(jo);
        jdirs.addObject(jd);
    }
    jr.addObject(jdirs);
    return jr;
}

} // namespace alexandria
