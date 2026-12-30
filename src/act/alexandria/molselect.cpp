/*
 * This source file is part of the Alexandria Chemistry Toolkit.
 *
 * Copyright (C) 2014-2020,2026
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

#include <cctype>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>
#include <string>
#include <vector>

#include "act/basics/dataset.h"
#include "act/molprop/molprop.h"
#include "act/utility/stringutil.h"
#include "gromacs/utility/textreader.h"
#include "molselect.h"

namespace alexandria
{

void MolSelect::addOne(const std::string &iupac,
                       int                index,
                       iMolSelect         ims,
                       double             weight)
{
    ims_.emplace_back(iupac, ims, index, weight);
}

/*! \brief The weight of a compound in a selection file
 * \param[in]  field  The text of the third field of the line
 * \param[out] weight The weight
 * \return Whether the text is a number that is finite and not negative,
 *         nothing but white space may come before or after it
 */
static bool readWeight(const std::string &field, double *weight)
{
    // A decimal number, with or without exponent: no hexadecimal numbers,
    // infinity or the like, which strtod reads as well
    if (field.find_first_not_of("0123456789+-.eE \t\r") != std::string::npos)
    {
        return false;
    }
    const char *start = field.c_str();
    char       *end   = nullptr;
    const double w    = std::strtod(start, &end);
    if (end == start)
    {
        return false;
    }
    while (*end != '\0' && std::isspace(static_cast<unsigned char>(*end)))
    {
        end++;
    }
    if (*end != '\0' || !std::isfinite(w) || w < 0)
    {
        return false;
    }
    *weight = w;
    return true;
}

void MolSelect::read(const char *fn)
{
    gmx::TextReader tr(fn);
    std::string     tmp;
    int             index = 0;

    while (tr.readLine(&tmp))
    {
        while (!tmp.empty() && tmp[tmp.length()-1] == '\n')
        {
            tmp.erase(tmp.length()-1);
        }
        auto ptr = split(tmp, '|');
        if ((ptr.size() == 2 || ptr.size() == 3) && (ptr[0].length() > 1)
            && (ptr[1].length() > 1))
        {
            iMolSelect status;
            if (!name2molselect(ptr[1], &status))
            {
                fprintf(stderr, "Unknown status '%s' for molecule %s on line %d in file %s\n",
                        ptr[1].c_str(), ptr[0].c_str(), index, fn);
                continue;
            }
            double weight = 1.0;
            if (ptr.size() == 3)
            {
                if (!readWeight(ptr[2], &weight))
                {
                    // Not used, rather than used with a weight that was not meant
                    fprintf(stderr, "Warning: the weight '%s' of %s in selection file %s is not a number that is zero or larger, it is ignored instead of used for %s\n",
                            ptr[2].c_str(), ptr[0].c_str(), fn, ptr[1].c_str());
                    weight = 1.0;
                    status = iMolSelect::Ignore;
                    wrongWeights_.push_back(ptr[0]);
                }
                else if (weight == 0 && status != iMolSelect::Ignore)
                {
                    fprintf(stderr, "The weight of %s in selection file %s is zero, it is ignored instead of used for %s\n",
                            ptr[0].c_str(), fn, ptr[1].c_str());
                    status = iMolSelect::Ignore;
                }
            }
            addOne(ptr[0], index++, status, weight);
        }
        else
        {
            fprintf(stderr, "Invalid line '%s' in selection file\n",
                    tmp.c_str());
        }
    }
}

const IMolSelect *MolSelect::findIupac(const std::string &iupac) const
{
    std::string newiupac;
    auto ii = split(iupac, '#');
    if (ii.size() == 2)
    {
        newiupac.assign(ii[1] + "#" + ii[0]);
    }
    auto imi = ims_.begin();
    for( ; imi < ims_.end(); ++imi)
    {
        if (imi->iupac() == iupac ||
            (!newiupac.empty() &&
             imi->iupac() == newiupac))
        {
            break;
        }
    }
    if (imi == ims_.end())
    {
        return nullptr;
    }
    else
    {
        return &(*imi);
    }
}

bool MolSelect::status(const std::string &iupac, iMolSelect *ims) const
{
    auto imi = findIupac(iupac);

    if (!imi)
    {
        return false;
    }
    *ims = imi->status();
    return true;
}

bool MolSelect::index(const std::string &iupac, int *index) const
{
    auto imi = findIupac(iupac);

    if (!imi)
    {
        return false;
    }
    *index = imi->index();
    return true;
}

bool MolSelect::weight(const std::string &iupac, double *weight) const
{
    auto imi = findIupac(iupac);

    if (!imi)
    {
        return false;
    }
    *weight = imi->weight();
    return true;
}

void MolSelect::bcast(const CommunicationRecord *cr)
{
    std::map<iMolSelect, int> mmm = {
        { iMolSelect::Train,  13 },
        { iMolSelect::Test,   23 },
        { iMolSelect::Ignore, 37 }
    };
    std::map<int, iMolSelect> rmm;
    for(const auto &m : mmm)
    {
        rmm[m.second] = m.first;
    }

    if (cr->isMaster())
    {
        int isize = ims_.size();
        cr->bcast(&isize, cr->comm_world());
        for(int i = 0; i < isize; i++)
        {
            std::string iupac = ims_[i].iupac();
            cr->bcast(&iupac, cr->comm_world());
            int index = ims_[i].index();
            cr->bcast(&index, cr->comm_world());
            int ims = mmm[ims_[i].status()];
            cr->bcast(&ims, cr->comm_world());
            double weight = ims_[i].weight();
            cr->bcast(&weight, cr->comm_world());
        }
    }
    else
    {
        int isize;
        cr->bcast(&isize, cr->comm_world());
        for(int i = 0; i < isize; i++)
        {
            std::string iupac;
            cr->bcast(&iupac, cr->comm_world());
            int         ims, index;
            cr->bcast(&index, cr->comm_world());
            cr->bcast(&ims, cr->comm_world());
            double      weight;
            cr->bcast(&weight, cr->comm_world());
            iMolSelect  status = rmm[ims];
            addOne(iupac, index, status, weight);
        }
    }
}

}
