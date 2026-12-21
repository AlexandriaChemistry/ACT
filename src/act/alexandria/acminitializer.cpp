/*
 * This source file is part of the Alexandria Chemistry Toolkit.
 *
 * Copyright (C) 2014-2022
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
 * \author Oskar Tegby <oskar.tegby@it.uu.se>
 * \author Julian Ramon Marrades Furquet <julian@marrad.es>
 */


#include <cmath>
#include <cstddef>
#include <random>
#include <string>

#include "acmindividual.h"
#include "acminitializer.h"
#include "act/alexandria/staticindividualinfo.h"
#include "act/basics/msg_handler.h"
#include "act/ga/genome.h"
#include "gromacs/utility/exceptions.h"
#include "gromacs/utility/stringutil.h"


namespace alexandria
{


/* * * * * * * * * * * * * * * * * * * *
* BEGIN: ACMInitializer                *
* * * * * * * * * * * * * * * * * * * */

ACMInitializer::ACMInitializer(StaticIndividualInfo *sii,
                               bool                  randInit,
                               int                   seed)
    : gen_(rd_()), dis_(std::uniform_real_distribution<double>(0.0, 1.0)),
      sii_(sii), randInit_(randInit)
{
    gen_.seed(seed);
}

ACMIndividual *ACMInitializer::initialize()
{
    int id   = sii_->commRec()->middleManOrdinal();
    auto ind = new ACMIndividual(id, sii_);
    if (randInit_)
    // Insert random value in range
    {
        for (size_t i = 0; i < sii_->nParam(); i++)
        {
            ind->addParam(dis_(gen_)*(sii_->upperBoundAtIndex(i) - sii_->lowerBoundAtIndex(i))
                          + sii_->lowerBoundAtIndex(i));
        }
    }
    else  // Insert default values in StaticIndividualInfo
    {
        for (const double val : sii_->defaultParam())
        {
            ind->addParam(val);
        }
    }
    ind->setBestGenome(ind->genome());
    return ind;
}

void ACMInitializer::randomizeGenome(ga::Genome *genome)
{
    for (size_t i = 0; i < sii_->nParam(); i++)
    {
        genome->setBase(
            i,
            dis_(gen_)*(sii_->upperBoundAtIndex(i) - sii_->lowerBoundAtIndex(i)) + sii_->lowerBoundAtIndex(i)
        );
    }
}

/* * * * * * * * * * * * * * * * * * * *
* END: ACMInitializer                  *
* * * * * * * * * * * * * * * * * * * */


void checkInitialChi2(MsgHandler *msghandler,
                      double      chi2,
                      bool        randInit)
{
    // Energies of this size do not come from a force field that describes
    // the compounds at all: the limit is that of deviations of a million
    // kJ/mol. A training of 1400 compounds that started at 1e6 with the
    // values in its force field started between 1e18 and 1e33 with random
    // values, due to a pole of the Hua potential for bonds.
    const double largeChi2 = 1e12;
    if (std::isfinite(chi2) && chi2 <= largeChi2)
    {
        return;
    }
    const std::string origin = randInit ?
        "With -random_init each trained parameter starts at a random value between its minimum and maximum in the force field, and these bounds allow values at which a potential gives such energies, for instance a positive c of the Hua potential for bonds, which has a pole at a distance below the bond length unless c*exp(b*bondlength) is less than 1, or a sigma that is much larger than the distance between two atoms of a compound. Narrow the bounds of such parameters in the force field (edit_ff), or start all individuals from the values in the force field with -norandom_init." :
        "The parameter values in the force field give such energies for the compounds in the training set, check them.";
    if (std::isnan(chi2))
    {
        GMX_THROW(gmx::InvalidInputError(gmx::formatString("The chi2 of the training set is not a number for any individual of the initial population, nothing can be trained from that. %s", origin.c_str()).c_str()));
    }
    if (msghandler)
    {
        msghandler->msg(ACTStatus::Warning,
                        gmx::formatString("The lowest chi2 of the training set in the initial population is %g. %s The training continues from there.", chi2, origin.c_str()));
    }
}

} // namespace alexandria
