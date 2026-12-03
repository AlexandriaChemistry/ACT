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
 * Tests of the whole bond orders and formal charges of wholeOrders.
 * \author David van der Spoel <david.vanderspoel@icm.uu.se>
 */
#include "actpre.h"

#include <chrono>
#include <cmath>
#include <gtest/gtest.h>
#include <memory>
#include <string>
#include <utility>
#include <vector>

#include "act/import/bond_orders.h"

#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wpragmas"
#pragma GCC diagnostic ignored "-Wdeprecated-copy"
#pragma GCC diagnostic ignored "-Wdeprecated-copy-dtor"
#pragma GCC diagnostic ignored "-Wdeprecated-copy-with-user-provided-dtor"
#pragma GCC diagnostic ignored "-Wdeprecated-literal-operator"
#pragma GCC diagnostic ignored "-Wdeprecated-redundant-constexpr-static-def"
#include <GraphMol/GraphMol.h>
#include <GraphMol/inchi.h>
#include <GraphMol/MolOps.h>
#include <GraphMol/SmilesParse/SmilesParse.h>
#pragma GCC diagnostic pop

namespace alexandria
{

namespace
{

//! A molecule as wholeOrders sees it
struct Problem
{
    //! The elements
    std::vector<int>            elements;
    //! The bonds
    std::vector<BondOrderRange> bonds;
    //! The InChI of the molecule, the same for all resonance structures
    std::string                 inchi;
    //! Its formal charge
    int                         charge = 0;
};

/*! \brief A molecule from a SMILES string
 * \param[in] smiles The SMILES string
 * \param[in] fromConnectivity Whether all bonds may have the orders one to
 *            three, as in a file without bond orders. Otherwise aromatic
 *            bonds and the bonds of groups that ACT has with order 1.5
 *            (carboxylate, guanidinium, nitro, sulfate, phosphate) are
 *            one or two and the others keep their order.
 * \return the molecule
 */
Problem problemOf(const std::string &smiles, bool fromConnectivity)
{
    Problem                             problem;
    const std::unique_ptr<RDKit::RWMol> mol(RDKit::SmilesToMol(smiles));
    EXPECT_TRUE(mol != nullptr);
    if (!mol)
    {
        return problem;
    }
    RDKit::MolOps::addHs(*mol);
    RDKit::ExtraInchiReturnValues rv;
    problem.inchi  = RDKit::MolToInchi(*mol, rv);
    problem.charge = RDKit::MolOps::getFormalCharge(*mol);
    for (const auto atom : mol->atoms())
    {
        problem.elements.push_back(atom->getAtomicNum());
    }
    // The bonds of a center to atoms with one bond, for which ACT has the order 1.5
    std::vector<bool> resonant(mol->getNumBonds(), false);
    for (const auto atom : mol->atoms())
    {
        int nterminal = 0, nmultiple = 0, ncharged = 0;
        for (const auto bond : mol->atomBonds(atom))
        {
            const auto other = bond->getOtherAtom(atom);
            if (other->getAtomicNum() != 1 && (other->getDegree() == 1 || other->getAtomicNum() == 7))
            {
                nterminal += 1;
                nmultiple += bond->getBondType() == RDKit::Bond::DOUBLE ? 1 : 0;
                ncharged  += other->getFormalCharge() != 0 ? 1 : 0;
            }
        }
        if (nterminal >= 2 && nmultiple >= 1 && ncharged >= 1)
        {
            for (const auto bond : mol->atomBonds(atom))
            {
                const auto other = bond->getOtherAtom(atom);
                if (other->getAtomicNum() != 1 && (other->getDegree() == 1 || other->getAtomicNum() == 7))
                {
                    resonant[bond->getIdx()] = true;
                }
            }
        }
    }
    for (const auto bond : mol->bonds())
    {
        BondOrderRange range;
        range.ai = bond->getBeginAtomIdx();
        range.aj = bond->getEndAtomIdx();
        if (fromConnectivity)
        {
            range.low  = 1;
            range.high = 3;
        }
        else if (bond->getIsAromatic() || resonant[bond->getIdx()])
        {
            range.low  = 1;
            range.high = 2;
        }
        else
        {
            range.low  = static_cast<int>(std::lround(bond->getBondTypeAsDouble()));
            range.high = range.low;
        }
        problem.bonds.push_back(range);
    }
    return problem;
}

/*! \brief The InChI of a molecule with whole bond orders and charges
 * \param[in] problem The molecule
 * \param[in] whole   Its orders and charges
 * \return the InChI, empty if RDKit cannot make the molecule
 */
std::string inchiOf(const Problem &problem, const WholeOrders &whole)
{
    RDKit::RWMol mol;
    for (size_t i = 0; i < problem.elements.size(); i++)
    {
        auto *atom = new RDKit::Atom(problem.elements[i]);
        atom->setNoImplicit(true);
        atom->setFormalCharge(whole.charges[i]);
        mol.addAtom(atom, true, true);
    }
    const RDKit::Bond::BondType types[] = { RDKit::Bond::SINGLE, RDKit::Bond::DOUBLE, RDKit::Bond::TRIPLE };
    for (size_t b = 0; b < problem.bonds.size(); b++)
    {
        mol.addBond(problem.bonds[b].ai, problem.bonds[b].aj, types[whole.orders[b] - 1]);
    }
    try
    {
        RDKit::MolOps::sanitizeMol(mol);
    }
    catch (const std::exception &)
    {
        return "";
    }
    RDKit::ExtraInchiReturnValues rv;
    return RDKit::MolToInchi(mol, rv);
}

//! Molecules that wholeOrders gets right, from connectivity and from ACT orders
std::vector<std::string> molecules()
{
    return {
        "c1ccccc1", "c1ccncc1", "c1cc[nH]c1", "c1ccoc1", "c1ccsc1",
        // Histidine without and with a proton, and both tautomers
        "Cc1c[nH]cn1", "Cc1cnc[nH]1", "Cc1c[nH]c[nH+]1",
        "c1ccc2[nH]ccc2c1", "c1ncc2[nH]cnc2n1", "Cn1cnc2c1c(=O)n(C)c(=O)n2C",
        "O=c1cccc[nH]1", "c1nnn[nH]1", "c1cc[nH+]cc1", "c1ccc2ccccc2c1", "c1ccc2cccc2cc1",
        "CC(=O)[O-]", "CC(=O)O", "CCCNC(N)=[NH2+]", "NC(N)=[NH2+]", "[O-]S(=O)(=O)[O-]",
        "[O-]P(=O)([O-])[O-]", "OP(=O)(O)[O-]", "CS(C)=O", "[O-][N+](=O)c1ccccc1",
        "[O-]C(=O)c1ccccc1", "Oc1ccc(C)cc1", "CC#N", "C=C=O", "O=C=O", "C#C",
        "[NH3+]CC(=O)[O-]", "CC(=O)NC", "C[S-]", "C[NH-]", "[Cl-]", "[Na+]",
        "c1cc2ccc3ccc4ccc5ccc6ccc1c7c2c3c4c5c67",
        "C1=CC2=NC1=CC3=CC=C(N3)C=C4C=CC(=N4)C=C5C=CC(=C2)N5",
        "c12c3c4c5c1c1c6c7c2c2c8c3c3c9c4c4c%10c5c5c1c1c6c6c%11c7c2c2c7c8c3c3c8c9c4c4c9c%10c5c5c1c1c6c6c%11c2c2c7c3c3c8c4c4c9c5c1c1c6c2c3c41"
    };
}

// Test: The bond orders and charges of a molecule given by its bonds only,
// as in a file without bond orders, are those of its SMILES string.
TEST(WholeOrdersTest, FromConnectivity)
{
    for (const auto &smiles : molecules())
    {
        SCOPED_TRACE(smiles);
        const auto problem = problemOf(smiles, true);
        const auto whole   = wholeOrders(problem.elements, problem.bonds);
        ASSERT_TRUE(whole.ok);
        EXPECT_EQ(problem.charge, whole.totalCharge);
        EXPECT_EQ(problem.inchi, inchiOf(problem, whole));
    }
}

// Test: The bond orders of ACT, 1.5 for aromatic rings and groups such as
// carboxylate, are written with whole orders and charges, as a PDB file
// needs them, and give the same molecule.
TEST(WholeOrdersTest, FromFractionalOrders)
{
    for (const auto &smiles : molecules())
    {
        SCOPED_TRACE(smiles);
        const auto problem = problemOf(smiles, false);
        const auto whole   = wholeOrders(problem.elements, problem.bonds);
        ASSERT_TRUE(whole.ok);
        EXPECT_EQ(problem.charge, whole.totalCharge);
        EXPECT_EQ(problem.inchi, inchiOf(problem, whole));
        for (size_t b = 0; b < problem.bonds.size(); b++)
        {
            EXPECT_LE(problem.bonds[b].low, whole.orders[b]);
            EXPECT_GE(problem.bonds[b].high, whole.orders[b]);
        }
    }
}

// Test: Molecules that need valences that wholeOrders does not consider
// get no orders, or another total charge, after which RDKit is asked.
// Carbon monoxide needs a carbon with three bonds. Sulfur dioxide, with a
// sulfur with two neighbours and four bonds, is found as [O-][S+]=O.
TEST(WholeOrdersTest, LeftToRDKit)
{
    for (const std::string smiles : { "[C-]#[O+]" })
    {
        SCOPED_TRACE(smiles);
        const auto problem = problemOf(smiles, true);
        const auto whole   = wholeOrders(problem.elements, problem.bonds);
        EXPECT_TRUE(!whole.ok || whole.totalCharge != problem.charge);
    }
}

// Test: Rings with a charge on carbon are not found, which leaves them to RDKit
TEST(WholeOrdersTest, ChargedCarbonRings)
{
    for (const std::string smiles : { "[cH-]1cccc1", "[cH+]1cccccc1" })
    {
        SCOPED_TRACE(smiles);
        const auto problem = problemOf(smiles, false);
        EXPECT_FALSE(wholeOrders(problem.elements, problem.bonds).ok);
    }
}

// Test: A long chain of fused rings, with many Kekule structures, is fast
TEST(WholeOrdersTest, Polyacene)
{
    const std::string smiles = "c1ccc2cc3cc4cc5cc6cc7cc8cc9ccccc9cc8cc7cc6cc5cc4cc3cc2c1";
    const auto problem = problemOf(smiles, false);
    const auto start   = std::chrono::steady_clock::now();
    const auto whole   = wholeOrders(problem.elements, problem.bonds);
    const auto seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    ASSERT_TRUE(whole.ok);
    EXPECT_EQ(problem.inchi, inchiOf(problem, whole));
    EXPECT_GT(1.0, seconds);
}

// Test: An unknown element or an invalid bond gives no orders
TEST(WholeOrdersTest, Invalid)
{
    BondOrderRange bond;
    bond.ai = 0;
    bond.aj = 1;
    // Selenium is not known, and a bond to an atom that is not there
    EXPECT_FALSE(wholeOrders({ 34, 1 }, { bond }).ok);
    bond.aj = 2;
    EXPECT_FALSE(wholeOrders({ 6, 1 }, { bond }).ok);
}

} // namespace

} // namespace alexandria
