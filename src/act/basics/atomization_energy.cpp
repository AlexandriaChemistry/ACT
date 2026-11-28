/*
 * This source file is part of the Alexandria Chemistry Toolkit.
 *
 * Copyright (C) 2022,2026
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
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

#include "act/basics/libraryfile.h"
#include "act/basics/msg_handler.h"
#include "act/utility/stringutil.h"
#include "atomization_energy.h"
#include "gromacs/utility/exceptions.h"
#include "gromacs/utility/stringutil.h"
#include "gromacs/utility/textreader.h"
#include "gromacs/utility/textwriter.h"
    
namespace alexandria
{

/*! \brief One entry from the atomization energy library files: a
 * thermochemical property of an atom or ion from a given source
 */
class AtomizationEnergyTerm
{
 private:
    //! Element / atom
    std::string elem_;
    //! Charge of the particle
    int         charge_;
    //! Data source
    std::string source_;
    //! The property
    std::string prop_;
    //! Temperature
    double      T_;
    //! The value of the property
    double      value_;
    //! The spin multiplicity
    int         mult_;
    //! The unit
    std::string unit_;
    //! The reference
    std::string ref_;
 public:
    //! Constructor, see descriptions above
    AtomizationEnergyTerm(const std::string &elem,
                          int                charge,
                          const std::string &source,
                          const std::string &prop,
                          double             T,
                          double             value,
                          int                mult,
                          const std::string &unit,
                          const std::string &ref) :
    elem_(elem), charge_(charge), source_(source), prop_(prop),
        T_(T), value_(value), mult_(mult), unit_(unit), ref_(ref) {}
    
    //! \return the element / atom
    const std::string &elem() const { return elem_; }

    //! \return the charge of the particle
    int charge() const { return charge_; }

    //! \return the data source
    const std::string &source() const { return source_; }

    //! \return the property
    const std::string &prop() const { return prop_; }

    //! \return the temperature
    double T() const { return T_; }

    //! \return the value of the property
    double value() const { return value_; }

    //! \return the spin multiplicity
    int mult() const { return mult_; }

    //! \return the unit of the value
    const std::string &unit() const { return unit_; }

    //! \return the reference
    const std::string &ref() const { return ref_; }
};

void AtomizationEnergy::read(MsgHandler *msg_handler)
{
    const std::vector<const char *> ahof = {
              "atomization-energies.csv", "atomization-energies-dft.csv"
          };
    bool useCWD = false;
    for (const auto &aa : ahof)
    {
        const std::string infile = findLibrary(aa, useCWD);
        if (infile.empty())
        {
            continue;
        }
        try
        {
            gmx::TextReader tr(infile);
            std::string     line;
            while (tr.readLine(&line))
            {
                if (line.find("#") == std::string::npos)
                {
                    auto words = gmx::splitDelimitedString(line, '|');
                    if (words.size() >= 9)
                    {
                        int    charge      = my_atoi(words[1], "charge");
                        double temperature = my_atof(words[4], "temperature");
                        double value       = my_atof(words[5], "value");
                        int    mult        = my_atoi(words[6], "multiplicity");
                        terms_.push_back(new AtomizationEnergyTerm(words[0], charge, words[2], words[3], temperature,
                                                                   value, mult, words[7], words[8]));
                    }
                    else if (msg_handler)
                    {
                        msg_handler->writeDebug(gmx::formatString("Funny line '%s' in '%s'\n", line.c_str(), infile.c_str()));
                    }
                }
            }
            tr.close();
        }
        catch (gmx::FileIOError const&)
        {
            fprintf(stderr, "Cannot find %s\n", infile.c_str());
        }
    }
    if (msg_handler)
    {
        msg_handler->msg(ACTStatus::Info,
                         gmx::formatString("Read %zu terms for atomization energy\n", terms_.size()));
    }
}

AtomizationEnergy::~AtomizationEnergy()
{
    for(auto &t : terms_)
    {
        delete t;
    }
}
        
double AtomizationEnergy::term(const std::string &elem,
                               int                charge,
                               const std::string &source,
                               const std::string &prop,
                               double             T,
                               std::string       *unit,
                               std::string       *ref) const
{
    // The nearest temperatures below and above T in the table, or a
    // temperature that matches.
    const AtomizationEnergyTerm *below = nullptr;
    const AtomizationEnergyTerm *above = nullptr;
    for (const auto *x : terms_)
    {
        if (elem != x->elem() || charge != x->charge() ||
            source != x->source() || prop != x->prop())
        {
            continue;
        }
        if (std::abs(T - x->T()) < 1e-3)
        {
            below = x;
            above = x;
            break;
        }
        if (x->T() < T && (nullptr == below || x->T() > below->T()))
        {
            below = x;
        }
        else if (x->T() > T && (nullptr == above || x->T() < above->T()))
        {
            above = x;
        }
    }
    // Outside the range of the table there is no value
    if (nullptr == below || nullptr == above)
    {
        return 0;
    }
    if (nullptr != unit)
    {
        *unit = below->unit();
    }
    if (nullptr != ref)
    {
        *ref = below->ref();
    }
    if (below == above)
    {
        return below->value();
    }
    // Linear interpolation between the two temperatures
    const double lambda = (T - below->T())/(above->T() - below->T());
    return (1-lambda)*below->value() + lambda*above->value();
}

void AtomizationEnergy::dump(const std::string &filenm)
{
    gmx::TextWriter tw(filenm);
    for(const auto &t : terms_)
    {
        tw.writeStringFormatted("%s|%d|%s|%s|%g|%g|%d|%s|%s|\n",
                                t->elem().c_str(), 
                                t->charge(),
                                t->source().c_str(),
                                t->prop().c_str(),
                                t->T(),
                                t->value(),
                                t->mult(),
                                t->unit().c_str(),
                                t->ref().c_str());
    }
    tw.close();
}

}
