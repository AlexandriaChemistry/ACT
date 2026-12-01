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
#ifndef PARTICLETYPE_H
#define PARTICLETYPE_H

#include <cstdlib>
#include <map>
#include <string>
#include <vector>

#include "act/basics/act_particle.h"
#include "act/basics/identifier.h"
#include "act/basics/interactiontype.h"
#include "act/forcefield/forcefield_parameter.h"
#include "act/utility/communicationrecord.h"
#include "gromacs/utility/gmxmpi.h"

namespace alexandria
{

//! Name of the parameter for the second charge of a particle, see ParticleType::chargeVS
const char chargeVSName[] = "chargeVS";
//! Name of the parameter for the width of the second charge
const char zetaVSName[]   = "zetaVS";
//! Name of the parameter for the width of the charge distribution, see ParticleType::zeta
const char zetaName[]     = "zeta";
/*! The option of the virtual site of a second charge, with the atom type it
 * belongs to, see ParticleType::secondChargeSite
 */
const char secondChargeOption[] = "secondchargeof";
//! Name of the option for the row of the second charge
const char rowVSName[]    = "rowVS";

/*! \brief Produce a string. Will crash if there is no corresponding string.
 * \param[in] itype The interaction type
 * \return a topology option corresponding to the input. 
 */
const std::string &interactionTypeToParticleSubtype(InteractionType itype);

/*! \brief
 * Contains all the information realted to
 * alexandria force field partice types.
 *
 * \inpublicapi
 * \ingroup module_alexandria
 */
class ParticleType
{
 public:

    //! Empty constructor
    ParticleType() = default;
        
    /*! \brief
     * ParticleType constructor
     *
     * \param[in] id     Identifier
     * \param[in] desc   Description
     * \param[in] apType ACT particle type
     */
    ParticleType(const Identifier  &id,
                 const std::string &desc,
                 ActParticle        apType) :
    id_(id), desc_(desc), apType_(apType) {}

    /*! \brief Return the identifier
     * \return the identifier
     */
    const Identifier &id() const { return id_; }

    /*! \brief Return the decription of particle
     * \return the description
     */
    const std::string &description() const { return desc_; }

    /*! \brief Return the type of particle
     * \return the ACT particle type
     */
    ActParticle apType() const { return apType_; }

    /*! \brief Set optional values
     * 
     * Optional key/value pairs that are interpreted by the routine
     * \param[in] key   Key
     * \param[in] value Value
     * \throws if the option is not supported
     */
    void setOption(const std::string &key,
                   const std::string &value);

    /*! \brief Remove an option, if present
     * \param[in] key Key
     */
    void removeOption(const std::string &key) { option_.erase(key); }
    
    /*! \brief Return true if option is present
     * \param[in] type The key value of the option
     * \return true or false
     */
    bool hasOption(const std::string &type) const
    {
        return option_.find(type) != option_.end();
    }
    
    /*! \brief Get option value
     * 
     * \param[in] type   Key
     * \throws if option does not exist
     * \return value
     */
    const std::string &optionValue(const std::string &type) const;
    
    /*! \brief Return the option map
     * \return All the options in a map data structure
     */
    const std::map<std::string,std::string> optionsConst() const { return option_; }
    
    /*! \brief Return whether the interaction type is supported
     * \param[in] itype The interaction type to look for
     * \return true if this particle has an option (subtype) for \p itype
     */
    bool hasInteractionType(InteractionType itype) const;
    /*! \brief Get identifier corresponding to interactiontype
     * 
     * \param[in] itype The interaction type to look for
     * \return the identifier
     * \throws if option does not exist for this particle.
     */
    Identifier interactionTypeToIdentifier(InteractionType itype) const;
    
    /*! \brief Add a force field parameter to the atype
     * \param[in] type  The type of parameter
     * \param[in] param The value etc. in a param structure
     */
    void addForceFieldParameter(const std::string         &type,
                                const ForceFieldParameter &param)
    {
        if (!parameterMap_.insert({type, param}).second)
        {
            // The first one is used, see duplicates
            duplicates_.push_back(type);
            return;
        }
        if (type.compare("charge") != 0 && type.compare(chargeVSName) != 0)
        {
            parameterMap_.find(type)->second.setNonNegative();
        }
    }
    
    //! \return the types of the parameters that were added more than once, of which the first is used
    const std::vector<std::string> &duplicates() const { return duplicates_; }

    /*! \brief Return all parameters
     * \return Editable map of parameters
     */
    ForceFieldParameterMap *parameters() { return &parameterMap_; }

    /*! \brief Return all parameters
     * \return Constant map of parameters
     */
    const ForceFieldParameterMap parametersConst() const { return parameterMap_; }

    /*! \brief Return true when this parameter exists
     * \param[in] type The parameter name
     * \return whether the type is present
     */
    bool hasParameter(const std::string &type) const
    {
        return parameterMap_.find(type) != parameterMap_.end();
    }
    /*! \brief Return force field parameter corresponding to type
     * \param[in] type The parameter name
     * \return the parameter
     * \throws if not present
     */
    const ForceFieldParameter &parameterConst(const std::string &type) const;

    /*! \brief Return mutable force field parameter corresponding to type
     * \param[in] type The parameter name
     * \return pointer to the parameter
     * \throws if not present
     */
    ForceFieldParameter *parameter(const std::string &type);

    /*! \brief Return mass
     * \return mass of the particle if present, zero otherwise
     */
    double mass() const;
        
    /*! \brief Return charge
     * \return charge of the particle if present, zero otherwise
     */
    double charge() const;

    //! \return whether the particle has a second charge, see chargeVS
    bool hasChargeVS() const { return hasParameter(chargeVSName); }

    /*! \return whether this is a virtual site that carries the second
     * charge of an atom type, for programs without second charges, see
     * ForceField::expandSecondCharges. It has the charge only: its other
     * interactions are those of the atom without energy.
     */
    bool secondChargeSite() const;

    /*! \return The second charge of the particle, at the same position
     * but with its own distribution, see zetaVS and rowVS, or 0. It
     * replaces a virtual site of type VSITE1 on top of the particle,
     * see ForceField::convertVsite1.
     */
    double chargeVS() const;

    //! \return The width of the distribution of the second charge, 0 for a point charge
    double zetaVS() const;

    //! \return The width of the charge distribution, 0 for a point charge, see ForceField::convertCoulomb
    double zeta() const;

    //! \return The row of the second charge, for Slater distributions
    int rowVS() const;
        
    /*! \brief Return atomnumber
     * \return atomnumber of the particle or 0 if not available
     */
    int atomnumber() const;
    
    /*! \brief Return row in periodic table
     * \return row of the particle or 0 if not available
     */
    int row() const;
    
    /*! \brief Return element if present
     * \return element or empty string
     */
    std::string element() const;

    /*! \brief Distribute my data
     * \param[in] cr   communication record
     * \param[in] dest Destination processor
     * \return the status of the communication
     */
    CommunicationStatus Send(const CommunicationRecord *cr, int dest);
    
    /*! \brief Broadcast my data
     * \param[in] cr   communication record
     * \param[in] root The MPI root
     * \param[in] comm MPI communicator
     * \return the status of the communication
     */
    CommunicationStatus BroadCast(const CommunicationRecord *cr,
                                  int                        root,
                                  MPI_Comm                   comm);

    /*! \brief Receive my data
     * \param[in] cr  communication record
     * \param[in] src Source processor
     * \return the status of the communication
     */
    CommunicationStatus Receive(const CommunicationRecord *cr, int src);

 private:
    /*! \brief Return parameter value
     * \param[in] type The parameter name
     * \return the value
     * \throws if not present
     */
    double paramValue(const std::string &type) const;

    //! My identifier
    Identifier                         id_;
    //! String with particle type description
    std::string                        desc_;
    //! Particle type (Atom,  etc.)
    ActParticle                        apType_;
    //! Map of options including sub types
    std::map<std::string, std::string> option_;
    //! The force field parameters associated with this particle type
    ForceFieldParameterMap             parameterMap_;
    //! The types of parameters added more than once, see duplicates
    std::vector<std::string>           duplicates_;
};

} // namespace

#endif
