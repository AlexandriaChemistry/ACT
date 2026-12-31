/*
 * This source file is part of the Alexandria Chemistry Toolkit.
 *
 * Copyright (C) 2023-2026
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
 * \author David van der Spoel <david.vanderspoel@icm.uu.se>
 */

#ifndef ACT_ALLMOLS_H
#define ACT_ALLMOLS_H

#include <cstdio>
#include <map>
#include <set>
#include <string>

#include "act/utility/jsonreader.h"

namespace alexandria
{
    /*! \brief Identifying and chemical information for one compound
     * from the Alexandria library file alexandria.json
     */
    class AlexandriaMol
    {
    public:
        //! IUPAC name
        std::string iupac;
        //! Formula
        std::string formula;
        //! Charge
        int         charge;
        //! Multiplicity
        int         mult;
        //! Mass
        double      mass;
        //! CAS number
        std::string cas;
        //! ChemSpider ID
        int         csid;
        //! PubChem ID
        int         pubid;
        //! InChi
        std::string inchi;
        //! InChiKey
        std::string inchikey;
        //! Point group
        std::string pointGroup;
        //! Rotational symmetry number, 0 if unknown
        int         symmetryNumber = 0;
        //! Class identifiers
        std::set<std::string> classid;
        //! Synonyms
        std::set<std::string> synonyms;

        /*! \brief Constructor
         * \param[in] mol A molecule of alexandria.json, see mol_json.py of ACT-utilities
         */
        explicit AlexandriaMol(const JsonValue &mol);
    };
    
    /*! \brief Database of all compounds in alexandria.json, which
     * can be looked up by InChi or by name
     */
    class AlexandriaMols
    {
    private:
        //! The actual data
        std::map<std::string, AlexandriaMol> mols_;
        //! Translation map from synonym to InChi
        std::map<std::string, std::string>   nameToInChi_;
    public:
        //! Constructor, reads alexandria.json of the library, see findLibrary
        AlexandriaMols();

        /*! \brief Constructor, reads a file in the format of alexandria.json
         * \param[in] fileName The file, nothing if empty
         */
        explicit AlexandriaMols(const std::string &fileName);
      
        /*! \brief Look up an AlexandriaMol
         * \param[in] inchi The Standard InChi of the compound
         * \return pointer to AlexandriaMol or nullptr if not found
         */
        const AlexandriaMol *findInChi(const std::string &inchi) const;

        /*! \brief Look up an AlexandriaMol
         * \param[in] name A molecule name
         * \return pointer to AlexandriaMol or nullptr if not found
         */
        const AlexandriaMol *findMol(const std::string &name) const;

        /*! \brief Write all molecules to a file
         * \param[in] fp The file pointer
         */
        void dump(FILE *fp);
    };

    /*! \brief The compounds of alexandria.json of the library
     * The file is read at the first call and kept until the program
     * ends: it holds more than 9000 compounds in 5 MB, and reading it
     * takes about 0.1 s, more than the rest of what gentop does for a
     * small compound. Code that needs the compounds of the library uses
     * this, such that a program reads them once, and not again for each
     * file it imports or for the names in an OpenMM force field file.
     * \return the compounds
     */
    const AlexandriaMols &alexandriaMols();

} // namespace

#endif
