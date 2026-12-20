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
 
#ifndef MOLGEN_H
#define MOLGEN_H

#include <cstddef>
#include <functional>
#include <map>
#include <set>
#include <string>
#include <vector>

#include "act/alexandria/molselect.h"
#include "act/basics/chargemodel.h"
#include "act/basics/dataset.h"
#include "act/basics/interactiontype.h"
#include "act/basics/msg_handler.h"
#include "act/forcefield/forcefield.h"
#include "act/forcefield/parameter_redundancy.h"
#include "act/forces/forcecomputer.h"
#include "act/import/chargemap.h"
#include "act/import/compound_reader.h"
#include "act/molprop/molprop.h"
#include "act/molprop/molpropobservable.h"
#include "act/topology/actmol.h"
#include "act/utility/communicationrecord.h"
#include "gromacs/commandline/filenm.h"
#include "gromacs/commandline/pargs.h"
#include "gromacs/utility/real.h"

namespace alexandria
{

//! Different components of the chi-squared used in fitting
enum class eRMS { 
    //! Parameters going out of bound
    BOUNDS,
    //! Molecular dipole
    MU,
    //! Molecular quadrupole
    QUAD,
    //! Molecular octupole
    OCT,
    //! Molecular hexadecapole
    HEXADEC,
    //! Vibrational frequencies
    FREQUENCY,
    //! Infrared intensities
    INTENSITY,
    //! Deviation from Electrostatic potential
    ESP,
    //! Potential energy deviation
    EPOT,
    //! Interaction energy deviation
    Interaction,
    //! SAPT component deviation Electrostatics
    Electrostatics,
    //! SAPT component deviation Exchange
    Exchange,
    //! SAPT component deviation Dispersion
    Dispersion,
    //! SAPT component deviation Induction
    Induction,
    //! Sum of electrostatic terms
    AllElec,
    //! Sum of exchange and induction terms
    ExchInd,
    //! Sum of exchange and dispersion terms, the van der Waals energy
    Vdw,
    //! Rest term for SAPT
    DeltaHF,
    //! Mean square force on the atoms
    Force2,
    //! Deviation of polarizability components
    Polar,
    //! Total root mean square deviation
    TOT
};

//! \return map from each eRMS to its string name
const std::map<eRMS, const char *> &geteRMSNames();

//! \brief Return string corresponding to eRMS
const char *rmsName(eRMS e);

/*! \brief Class to manage one of the fitting targets
 */
class FittingTarget 
{

private:

    //! The actual term stored here
    eRMS       erms_;
    //! The data set used
    iMolSelect ims_;
    //! The weighting factor in the total chi squared
    real       weight_             = 0;
    //! The total weight corresponding to all data points
    double     totalWeight_ = 0;
    //! The unweighted chi squared for this property, a sum of many terms
    double     chiSquared_         = 0;

public:

    /*! \brief Constructor
     * \param[in] e   The fitting target
     * \param[in] ims The data set used
     */
    FittingTarget(eRMS e, iMolSelect ims) : erms_(e), ims_(ims) {};

    //! \return the eRMS component covered by this FittingTarget
    eRMS erms() const { return erms_; }

    /*! \brief Set the weight factor
     * \param[in] w The new weighting factor
     */
    void setWeight(real w) { weight_ = w; }
    
    //! \return the weighting factor
    real weight() const { return weight_; }
    
    //! \return a pointer to the address of the weighting factor
    real *weightPtr() { return &weight_; }
    
    //! \return the data set used
    iMolSelect ims() const { return ims_; }
    
    /*! \brief Set number of data points
     * \param[in] n The new number of data points
     */
    void setTotalWeight(double n) { totalWeight_ = n; }
    
    //! \return the number of data points
    double totalWeight() const { return totalWeight_; }
    
    /*! \brief Set new value for chi squared
     * \param[in] chi2 The new chi squared
     */
    void setChiSquared(double chi2) { chiSquared_ = chi2; }
    
    //! \return the present chi squared
    double chiSquared() const { return chiSquared_; }
    
    /*! \brief The contribution of this target to the total chi squared
     * A target without weighting factor, without data points or with
     * a chi squared of zero does not contribute. A chi squared or a
     * total weight that is not a number is passed on, such that the
     * total is not a number either and the evaluation is rejected.
     * \return the weighted chi squared
     */
    double chiSquaredWeighted() const 
    { 
        // The comparisons are false for something that is not a number
        if (weight_ == 0 || totalWeight_ <= 0 || chiSquared_ <= 0)
        { 
            return 0;
        }
        return chiSquared_*weight_/totalWeight_;
    } 

    /*! \brief
     * Increase the chi2 by delta. 
     * \param[in] weight Weight to add to totalWeight_
     * \param[in] delta  Change in chiSquared
     */
    void increase(double weight, double delta)
    {
        totalWeight_ += weight;
        chiSquared_  += delta;
    }
    
    //! \brief Rest the number of data points and chi squared to zero.
    void reset()
    {
        totalWeight_ = 0;
        chiSquared_  = 0;
    }
  
    //! \return statistics info
    std::string info() const;
    
};

//! Map from RMS type to FittingTarget structure
// using RmsFittingTarget       = typename std::map<eRMS, FittingTarget>;

/*! \brief Class to manage the molecules in a force field optimization
 */
class MolGen
{

private:

    //! Communication record
    const CommunicationRecord      *cr_;
    //! Minimum number of data points to consider a parameter
    unsigned int                    mindata_    = 1;
    //! Map that holds the number of compounds in each data set
    std::map<iMolSelect, size_t>    targetSize_;
    //! Tell us whether this interaction type needs optimizing
    std::map<InteractionType, bool> iOpt_;
    //! Whether or not to use charge symmetry
    bool                            qsymm_      = false;
    //! String for command line to harvest the options to fit
    char                           *fitString_ = nullptr;
    //! Map to determine whether or not to fit a parameter type
    std::map<std::string, bool>     fit_;
    //! The molecules used in the optimization
    std::vector<alexandria::ACTMol>  actmol_;
    //! Whether or not to load balance the inputs
    bool                            loadBalance_ = true;
    //! Boltzmann weighting temperature of energies, if larger than zero
    real                            ener_boltz_temp_ = 0;
    //! Fraction of ESP points to read (in percent)
    int                             maxpot_ = 100;
    //! Weight for the potential on the atoms in training on ESP. Should be 0 in most cases.
    real                            watoms_ = 0;
    //! Whether the charges of each compound are generated once and copied to all molecules, see -qcompound
    bool                            compoundCharges_ = false;
    //! One molecule per compound, from which its charges are generated, see compoundReferences
    std::vector<ACTMol>             compoundRefs_;
    //! The charges of the compounds, made from compoundRefs_
    ChargeMap                       compoundQ_;
    //! The version of the charge parameters of compoundQ_
    size_t                          compoundQVersion_ = 0;
    //! The parameters whose version compoundQVersion_ is, see compoundChargeMap
    const void                     *compoundQOwner_ = nullptr;
    //! Whether compoundQ_ has been made at all
    bool                            compoundQMade_ = false;
    //! The algorithm that generates the charges of the compounds
    ChargeGenerationAlgorithm       compoundAlg_ = ChargeGenerationAlgorithm::NONE;
    //! What to do with redundant parameters (-redundancy), see analyseRedundancy
    const char                     *redundancy_[6] = { nullptr, "auto", "none", "report", "fix", nullptr };
    //! The parameters that are left out of training because of redundancy
    std::set<ParameterKey>          excluded_;
    //! The analysis of the redundancy, empty if it was not done
    RedundancyReport                redundancyReport_;

    /*! \brief Analyse the redundancy of the trained parameters for the training set
     * Parameters that no trained observable depends on are left out of
     * the training, and with -redundancy fix also one parameter of each
     * redundant combination, see the manual. Done on the master and the
     * middlemen, which have all compounds.
     * \param[in] msghandler For the report
     * \param[in] pd         The force field
     * \param[in] targets    The training targets
     */
    void checkRedundancy(MsgHandler                          *msghandler,
                         const ForceField                    *pd,
                         const std::map<eRMS, FittingTarget> &targets);

    /*! \brief Give the fragments of a molecule the structures of their compounds
     * Such that the charges of the compounds can be generated where the
     * molecule is, for instance on the GPU for each set of parameters, see
     * FragmentHandler::chargeStructure.
     * \param[in]    msghandler For errors
     * \param[inout] actmol     The molecule, with the charges of the compounds
     */
    void setCompoundStructures(MsgHandler *msghandler, ACTMol *actmol) const;

    /*! \brief Make the molecules of the compounds on all processors
     * The master sends them to the other processors, which all make their
     * topologies and generate their charges.
     * \param[in]    msghandler For messages
     * \param[in]    pd         The force field
     * \param[in]    forceComp  For the shells and virtual sites
     * \param[in]    alg        The charge generation algorithm
     * \param[inout] refs       The molecules on the master, see compoundReferences
     */
    void setupCompoundCharges(MsgHandler                *msghandler,
                              ForceField                *pd,
                              const ForceComputer       *forceComp,
                              ChargeGenerationAlgorithm  alg,
                              std::vector<MolProp>      *refs);
    /*! \brief Check that we have enough data 
     * Check that we have enough data for all parameters to optimize
     * in this molecule.
     * \param[in] msghandler For logging information to. May be nullptr.
     * \param[in] pd Pointer to forcefield object
     */
    void checkDataSufficiency(MsgHandler *msghandler,
                              ForceField *pd);
    
    //! Compute amount of compounds in each group
    void countTargetSize();
    
    /*! \brief Return the number of compounds in a data set
     * \param[in] ims The data set
     * \return the number of compounds, or 0 if the data set is not present
     */
    size_t nTargetSize(iMolSelect ims) const
    {
        const auto ts = targetSize_.find(ims);
        if (ts != targetSize_.end())
        {
            return ts->second;
        }
        return 0;
    }

    /*! \brief Fill the  iOpt_ map
     * The second charges and their widths, chargeVS and zetaVS, are added
     * to the parameters to fit if charge and zeta are, and particle types
     * have them.
     * \param[in] pd         Pointer to forcefield
     * \param[in] msghandler For information
     */
    void fillIopt(const ForceField *pd,
                  MsgHandler       *msghandler);

    /*! \brief The parameters of particle types to fit
     * These are the charge and the width of its distribution, and the
     * second charge and the width of its distribution, see
     * ParticleType::chargeVS, all of the interaction type CHARGE.
     * \return the names of those that are fitted
     */
    std::vector<std::string> particleParametersToFit() const;

public:
    
    //! Default constructor
    MolGen() = default;

    /*! \brief 
     * Constructor of MolGen class.
     * \param[in] cr communication record
     */ 
    MolGen(const CommunicationRecord *cr);
    
    /*! \brief Add options to the command line
     * \param[in] pargs   Vector of command line arguments
     * \param[in] targets Pointer to targets map for train dataset. Comes from sharedIndividualInfo
     */
    void addOptions(std::vector<t_pargs>          *pargs,
                    std::map<eRMS, FittingTarget> *targets);
    
    /*! \brief Add options to the command line
     * \param[in] filenms Vector of command line arguments for files
     */
    void addFilenames(std::vector<t_filenm> *filenms);

    /*! \brief Check whether fitting options make sense.
     * Parameters that determine the charges cannot be trained if the
     * charges do not change: with the ESP algorithm, or with charges
     * copied from the monomers in a charge file (train_ff -charges).
     * Such parameters are removed from training with a warning.
     * A name that the force field has no parameter for is an error, the
     * message lists the names and the parameters that the force field has.
     * \param[in] msghandler   For logging and status
     * \param[in] pd           ForceField for information
     * \param[in] alg          Allow checking flags for compatibility with algorithm
     * \param[in] fixedCharges Whether the charges are copied from a charge file
     * \return false if there is a name without parameter in the force field
     */
    bool checkOptions(MsgHandler                *msghandler,
                      const ForceField          *pd,
                      ChargeGenerationAlgorithm  alg,
                      bool                       fixedCharges = false);

    /*! \brief Process options after parsing
     * \param[in] msghandler MsgHandler for output and debugging
     */
    void optionsFinished(MsgHandler *msghandler);

    /*! \brief Manually add fitting option
     * \param[in] opt The string, e.g. sigma or alpha
     */
    void addFitOption(const std::string &opt) { fit_.insert({ opt, true }); }

    /*! Whether data is present
     * \param[in] mpo The observable to look for
     * \return true if any data of the type is present
     */
    bool hasMolPropObservable(MolPropObservable mpo) const;

    //! \brief Return the const vector of molecules
    const std::vector<ACTMol> &actmols() const { return actmol_; }

    //! \return whether the charges of each compound are copied to all molecules, see -qcompound
    bool compoundCharges() const { return compoundCharges_; }

    /*! \brief The charges of the compounds for the current parameters
     * The charges are generated again from the molecules of the compounds
     * if the version of the charge parameters changed, or they are those
     * of other parameters, for instance of another individual.
     * \param[in] msghandler For messages
     * \param[in] pd         The force field
     * \param[in] forceComp  For the shells and virtual sites
     * \param[in] owner      The parameters, for instance the StaticIndividualInfo
     * \param[in] version    The version of the charge parameters
     * \return The charges of all particles of each compound, by InChI
     */
    const ChargeMap &compoundChargeMap(MsgHandler          *msghandler,
                                       ForceField          *pd,
                                       const ForceComputer *forceComp,
                                       const void          *owner,
                                       size_t               version);

    //! \brief Return the mutable vector of molecules
    std::vector<ACTMol> *actmolsPtr() { return &actmol_; }

    /*! \brief Return size of data set
     * \param[in] ims The data set 
     * \return The size of it
     */
    size_t iMolSelectSize(iMolSelect ims) const
    {
        const auto ts = targetSize_.find(ims);
        if (targetSize_.end() == ts)
        {
            return 0;
        }
        else
        {
            return ts->second; 
        }
    }
    
    /*! Tell the user whether this parameter needs to be fitted
     * \param[in] type The parameter type
     * \return whether or not this parameter is part of the fitting target
     */
    bool fit(const std::string &type) const
    { 
        return fit_.find(type) != fit_.end(); 
    }
    
    //! Return all the parameter types to fit
    std::map<std::string, bool> typesToFit() const { return fit_; }

    /*! \brief Whether a parameter is left out of training because of redundancy
     * \param[in] itype The interaction type
     * \param[in] id    The identifier
     * \param[in] name  The name of the parameter
     * \return true if it is not trained, see checkRedundancy
     */
    bool redundant(InteractionType itype, const Identifier &id, const std::string &name) const
    {
        return excluded_.count({ itype, id, name }) > 0;
    }

    //! \return the analysis of the redundancy, empty if it was not done
    const RedundancyReport &redundancyReport() const { return redundancyReport_; }

    //! Boltzmann weighting temperature for energies
    double enerBoltzTemp() const { return ener_boltz_temp_; }

    //! Tell the user whether this interaction type needs optimization
    bool optimize(InteractionType itype) const
    {
        return iOpt_.find(itype) !=  iOpt_.end(); 
    }
    
    //! \brief Return minimum amount of data needed
    unsigned int mindata() const { return mindata_; }
  
    /*! \brief Read the molecular property data file to generate molecules.
     * \param[in] msghandler Message handler
     * \param[in] filenms   Information about filenames
     * \param[in] pd        Pointer to ForceField object
     * \param[in] gms       The molecule selection
     * \param[in] targets   The Fitting Targets
     * \param[in] compR     Compound reader with charge information
     * \param[in] forceComp Force Computer
     * \param[in] masterRead Called by every process when the master has made
     *                       its molecules and before they are sent to the
     *                       others, may be empty. It may set the roles of the
     *                       processes, see CommunicationRecord::init; a
     *                       process that is idle after it returns 0.
     * \return number of molecules read and processed correctly
     */
    size_t Read(MsgHandler                          *msghandler,
                const std::vector<t_filenm>         &filenms,
                ForceField                          *pd,
                const MolSelect                     &gms,
                const std::map<eRMS, FittingTarget> &targets,
                CompoundReader                      *compR,
                const ForceComputer                 *forceComp,
                const std::function<void()>         &masterRead = {});

};

} //namespace alexandria

#endif //MOLGEN_H
