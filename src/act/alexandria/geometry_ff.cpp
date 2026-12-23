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
 */

#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <ctime>
#include <map>
#include <string>
#include <vector>

#include "act/alexandria/alex_modules.h"
#include "act/alexandria/allbondeds.h"
#include "act/alexandria/molselect.h"
#include "act/alexandria/train_utility.h"
#include "act/basics/dataset.h"
#include "act/basics/identifier.h"
#include "act/basics/interactiontype.h"
#include "act/basics/mutability.h"
#include "act/forcefield/forcefield_json.h"
#include "act/forcefield/forcefield_parameter.h"
#include "act/forcefield/forcefield_parameterlist.h"
#include "act/forcefield/forcefield_validation.h"
#include "act/forcefield/forcefield_xml.h"
#include "act/forcefield/particletype.h"
#include "act/molprop/molprop.h"
#include "act/molprop/molprop_util.h"
#include "act/topology/actmol.h"
#include "act/utility/communicationrecord.h"
#include "act/utility/jsontree.h"
#include "act/utility/memory_check.h"
#include "gromacs/commandline/filenm.h"
#include "gromacs/commandline/pargs.h"
#include "gromacs/fileio/filetypes.h"
#include "gromacs/utility/basedefinitions.h"
#include "gromacs/utility/exceptions.h"
#include "gromacs/utility/real.h"

namespace alexandria
{

/*! \brief Generate bond charge corrections from the bonds in the compounds
 * There is one correction for each pair of ACM types and bond order that
 * occurs in the compounds. These are taken from the particle types of the
 * atoms, not from the bond types, since several particle types can share
 * a bond type and still have their own ACM types, e.g. all hydrogens with
 * one bond type.
 * \param[inout] pd        The force field
 * \param[in]    actmols   The compounds with their topologies
 * \param[in]    delta_eta Default value for delta_eta
 */
static void generate_bcc(ForceField                *pd,
                         const std::vector<ACTMol> &actmols,
                         double                     delta_eta)
{
    auto itype  = InteractionType::BONDCORRECTIONS;
    if (!pd->interactionPresent(itype))
    {
        auto canSwap = CanSwap::No;
        const ForceFieldParameterList newparam("", canSwap);
        pd->addForces(itype, newparam);
    }
    auto bcc   = pd->findForces(itype);
    bcc->clearParameters();

    const auto delta_etaParam = ForceFieldParameter("eV/e", delta_eta, 0, 0, -8, 20, Mutability::Bounded, true, false);
    const auto enpBounded     = ForceFieldParameter("eV", 0, 0, 0, -8, 8, Mutability::Bounded, true, false);
    const auto enpFixed       = ForceFieldParameter("eV", 0, 0, 0, 0, 0, Mutability::Fixed, true, true);

    auto entype = InteractionType::ELECTRONEGATIVITYEQUALIZATION;
    // The ACM type of a particle type, empty if it has none
    std::map<std::string, std::string> acmType;
    for (const auto &pt : pd->particleTypesConst())
    {
        if (pt.second.hasInteractionType(entype))
        {
            acmType[pt.first.id()] = pt.second.interactionTypeToIdentifier(entype).id();
        }
    }
    for (const auto &mol : actmols)
    {
        const auto &atoms = mol.topology()->atoms();
        if (!mol.topology()->hasEntry(InteractionType::BONDS))
        {
            continue;
        }
        for (const auto &bond : mol.topology()->entry(InteractionType::BONDS))
        {
            const auto &aa = bond->atomIndices();
            const auto  zi = acmType.find(atoms[aa[0]].ffType());
            const auto  zj = acmType.find(atoms[aa[1]].ffType());
            // Only make bcc entries if needed.
            if (zi == acmType.end() || zj == acmType.end() ||
                zi->second.empty() || zj->second.empty())
            {
                continue;
            }
            // Fall back to a single bond (1.0) if the order is missing
            double bondorder = bond->bondOrders().empty() ? 1.0 : bond->bondOrders()[0];
            // The same order of the ACM types, whichever order the atoms have
            const auto &z1 = std::min(zi->second, zj->second);
            const auto &z2 = std::max(zi->second, zj->second);
            const Identifier bccId1({ z1, z2 }, { bondorder }, bcc->canSwap());
            const Identifier bccId2({ z2, z1 }, { bondorder }, bcc->canSwap());
            if (!bcc->parameterExists(bccId1) &&
                !bcc->parameterExists(bccId2))
            {
                if (z1 == z2)
                {
                    bcc->addParameter(bccId1, "delta_chi", enpFixed);
                }
                else
                {
                    bcc->addParameter(bccId1, "delta_chi", enpBounded);
                }
                bcc->addParameter(bccId1, "delta_eta", delta_etaParam);
            }
        }
    }
    printf("Have generated %zu entries for bond charge correction (SQE algorithm).\n", bcc->parameters()->size());
}

/*! \brief Tool to analyze molecular geometries and update a force field
 * \param[in] argc Number of arguments on the cmd line
 * \param[in] argv The actual arguments
 * \return 0 if ok, 1 otherwise
 */
int geometry_ff(int argc, char *argv[])
{
    std::vector<const char *> desc = {
        "geometry_ff read a series of molecules and extracts average geometries from",
        "those. First atomtypes are determined and then bond-lengths, bond-angles",
        "and dihedral angles are extracted. The results are stored in the updated force field file (aff_out.xml).[PAR]",
        "With [TT]-json[tt] a summary is written in json format to the given",
        "file, geometry_ff.json by default: the number of compounds that were",
        "used, how many different bonds, angles and dihedrals were extracted,",
        "and the force field that was made with the result of the checks of",
        "edit_ff -validate, in the same form as edit_ff writes them, and the",
        "histograms of the bond lengths, angles and dihedrals. With",
        "[TT]-samples[tt] each bin of a histogram also lists some of its values",
        "with the compound, the calculation and the atoms they come from.[PAR]",
        "The log file lists each bond and angle type with its average, standard",
        "deviation (sigma) and number of values, with a warning if sigma is",
        "above [TT]-bond_tol[tt] or [TT]-angle_tol[tt]. With [TT]-analyse[tt]",
        "the values of each bond and angle type are tested for a normal",
        "distribution as well, with the Anderson-Darling test at the",
        "significance level [TT]-alpha[tt]. A type that fails gets a warning",
        "with the p-value, the skewness (not zero if there is a tail to one",
        "side) and the excess kurtosis (positive with outliers, negative with",
        "two peaks). The log file ends with the number of types that are not",
        "normal, and the json file has the result for each type under the key",
        "analysis.[PAR]",
        "The energies of the bonds cannot be derived from the structures. If",
        "the molprop file has atomization energies (DeltaE0) the bonds start",
        "with the energies of a least squares fit to those, see",
        "[TT]-De_fit[tt], otherwise all bonds start with the same energy",
        "([TT]-De[tt]). The fit uses the neutral compounds of the training",
        "set, and the log file lists the energy of each bond type."
    };

    std::vector<t_filenm> fnm = {
        { efXML, "-mp",  "allmols",      ffRDMULT },
        { efXML, "-ff",  "aff",          ffOPTRD },
        { efXML, "-o",   "aff_out",      ffWRITE },
        { efDAT, "-sel", "molselect",    ffOPTRD },
        { efJSON, "-json", "geometry_ff", ffOPTWR }
    };

    real                             delta_eta    = 5;
    int                              compress    = 0;
    int                              maxwarn     = 0;
    int                              nBootStrap  = 0;
    gmx_bool                         bHisto      = false;
    int                              nSamples    = 0;
    gmx_bool                         bBondOrder  = true;
    gmx_bool                         genBCC      = true;
    gmx_bool                         strict      = true;
    std::vector<t_pargs> pa = {
        { "-strict", FALSE, etBOOL, {&strict},
          "Whether or not to be pedantic about the level of theory" },
        { "-maxwarn", FALSE, etINT, {&maxwarn},
          "Will only write output if number of warnings is at most this." },
        { "-bootstrap", FALSE, etINT, {&nBootStrap},
          "Use bootstrap analysis for determining the uncertainty in the dissocation energy. If the value is less than 2 no bootstrapping will be done." },
        { "-samples", FALSE, etINT, {&nSamples},
          "With -json, the most values that each bin of a histogram lists with the compound, the calculation and the atoms they come from, to find where odd values come from. 0 for none." },
        { "-histo", FALSE, etBOOL, {&bHisto},
          "Print (hundreds of) xvg files containing histograms for bonds, angles and dihedrals" },
        { "-compress", FALSE, etBOOL, {&compress},
          "Compress output XML file" },
        { "-bondorder", FALSE, etBOOL, {&bBondOrder},
          "Make separate bonds for different bond orders" },
        { "-gen_bcc", FALSE, etBOOL, {&genBCC},
          "Re-generate bond charge corrections based on the list of bonds" },
        { "-delta_eta", FALSE, etREAL, {&delta_eta},
          "Default bond delta_eta when generating bond charge corrections based on the list of bonds" },
    };

    time_t                           my_t;
    gmx_output_env_t                *oenv      = nullptr;
    ForceField                       pd;
    MolSelect                        gms;
    std::vector<alexandria::MolProp> mp;
    std::string                      method, basis;
    AllBondeds bonds;
    MsgHandler msghandler;
    msghandler.addOptions(&pa, &fnm, "geometry_ff");
    bonds.addOptions(&pa);    
    if (!parse_common_args(&argc, argv, PCA_CAN_VIEW, fnm.size(), fnm.data(),
                           pa.size(), pa.data(), desc.size(), desc.data(),
                           0, nullptr, &oenv))
    {
        return 0;
    }
    CommunicationRecord cr;
    cr.init(cr.size());
    msghandler.optionsFinished(fnm, &cr);

    auto tw = msghandler.tw();
    msghandler.writeDebug(memory_usage());
    time(&my_t);
    tw->writeStringFormatted("# This file was created %s", ctime(&my_t));
    tw->writeStringFormatted("# The Alexandria Chemistry Toolkit.\n#\n");

    auto selfile = opt2fn_null("-sel", fnm.size(), fnm.data());
    if (selfile)
    {
        gms.read(selfile);
        msghandler.writeDebug(memory_usage());
        if (gms.nMol() == gms.countDimers())
        {
            msghandler.fatal("Selection file contains dimers instead of monomers.");
        }
        printf("There are %d molecules in the selection file %s.\n",
               (gms.count(iMolSelect::Train) + gms.count(iMolSelect::Test)), selfile);
        tw->writeStringFormatted("# There are %d molecules.\n#\n", (gms.count(iMolSelect::Train) + gms.count(iMolSelect::Test)));
    }
    else
    {
        printf("Will use all molecules in the molprop file(s) as the selection.\n");
    }
    /* Read standard atom properties */
    msghandler.writeDebug(memory_usage());

    /* Read ForceField file */
    auto myff = opt2fn_null("-ff", fnm.size(), fnm.data());
    if (!myff)
    {
        msghandler.fatal("Please pass me a force field file name");
    }
    try
    {
        readForceField(myff, &pd, &msghandler);
    }
    GMX_CATCH_ALL_AND_EXIT_WITH_FATAL_ERROR;
    msghandler.writeDebug(memory_usage());

    // This a hack to prevent that no bonds will be found to shells.
    bool polar = pd.polarizable();
    pd.setPolarizable(false);

    /* Read Molprops */
    merge_xml(&msghandler, opt2fns("-mp", fnm.size(), fnm.data()), &mp);
    msghandler.writeDebug(memory_usage());
    if (!selfile)
    {
        // Extract molecule names from the molprops
        int index = 0;
        for (const auto &m : mp)
        {
            gms.addOne(m.getIupac(), index++, iMolSelect::Train);
        }
    }
    if (!msghandler.ok())
    {
        fprintf(stderr, "Too many warnings. Terminating.\n");
        return 1;
    }
    std::vector<ACTMol> actmols;
    const char *jsonFile = opt2fn_null("-json", fnm.size(), fnm.data());
    if (nSamples < 0)
    {
        msghandler.fatal("The number of values listed in a bin (-samples) cannot be negative.");
    }
    if (bonds.analyse() && (bonds.alpha() <= 0 || bonds.alpha() >= 1))
    {
        msghandler.fatal("The significance level (-alpha) should be more than 0 and less than 1.");
    }
    bonds.setKeepSamples(jsonFile && nSamples > 0);
    bonds.extractGeometries(&msghandler, &mp, &actmols, &pd, gms);
    
    msghandler.writeDebug(memory_usage());
    if (bHisto)
    {
        bonds.writeHistogram(oenv);
    }
    bonds.updateForceField(tw, &pd);
    pd.setPolarizable(polar);
    if (genBCC)
    {
        generate_bcc(&pd, actmols, delta_eta);
    }
    msghandler.writeDebug(memory_usage());
    pd.updateTimeStamp();
    pd.updateCheckSum();
    writeForceField(opt2fn("-o", fnm.size(), fnm.data()), &pd, compress);
    bonds.writeSummary(tw);
    if (bonds.analyse() && bonds.notNormal() > 0)
    {
        printf("Warning: the values of %zu bond or angle types are not normally distributed, see the log file.\n",
               bonds.notNormal());
    }
    if (jsonFile)
    {
        // What was done and the force field as it was written, for
        // programs that show it
        JsonTree jtree("geometry_ff");
        jtree.addObject("compounds", static_cast<int>(actmols.size()));
        auto extracted = JsonTree::object("extracted");
        for (const auto &n : bonds.counts())
        {
            extracted.addObject(interactionTypeToString(n.first), static_cast<int>(n.second));
        }
        jtree.addObject(extracted);
        jtree.addObject(forceFieldToJson(pd));
        jtree.addObject(forceFieldIssuesToJson(validateForceField(pd)));
        jtree.addObject(bonds.histogramsToJson(nSamples));
        if (bonds.analyse())
        {
            jtree.addObject(bonds.analysisToJson());
        }
        jtree.write(jsonFile, true);
    }
    msghandler.writeDebug(memory_usage());
    return 0;
}

} // namespace alexandria
