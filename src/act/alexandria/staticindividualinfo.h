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
 * \author Julian Ramon Marrades Furquet <julian@marrad.es>
 */


#ifndef ALEXANDRIA_STATICINDIVIDUALINFO_H
#define ALEXANDRIA_STATICINDIVIDUALINFO_H

#include <algorithm>
#include <cstddef>
#include <map>
#include <set>
#include <string>
#include <vector>

#include "act/alexandria/optimizationindex.h"
#include "act/basics/dataset.h"
#include "act/basics/interactiontype.h"
#include "act/basics/msg_handler.h"
#include "act/basics/mutability.h"
#include "act/forcefield/forcefield.h"
#include "act/utility/communicationrecord.h"
#include "gromacs/utility/gmxassert.h"
#include "gromacs/utility/stringutil.h"
#include "molgen.h"

namespace gmx
{
class TextWriter;
}

namespace alexandria
{

/*! \brief Weights of the temperature of the Monte Carlo simulation
 *
 * With weighting the weight of parameter j is sqrt(ntrain[j]/max(ntrain)).
 * The inverse temperature is divided by the weight, such that the
 * parameter with most copies in the training set has the temperature of the
 * simulation, and a parameter with fewer copies a lower one: an uphill step
 * of such a parameter, which is determined by few data points, is accepted
 * less often.
 * \param[in] ntrain     The number of copies in the training set of each parameter, all positive
 * \param[in] tempWeight Whether to weight, if not all weights are one
 * \return the weight for each parameter, in the range (0, 1]
 */
std::vector<double> temperatureWeights(const std::vector<int> &ntrain,
                                       bool                    tempWeight);

/*!
 * \brief Contains all information that is shared among ACMIndividual objects and other classes that manage them
 */
class StaticIndividualInfo
{

private:
    //! My identy
    int                                                  id_ = -1;
    //! Communication record
    CommunicationRecord                                 *cr_;
    //! ForceField for this individual
    ForceField                                           pd_;
    //! Number of calls of updateForceField, used for the versions below
    size_t                                               nUpdate_          = 0;
    //! Last update of the parameters of each interaction type
    std::map<InteractionType, size_t>                    typeUpdate_;
    //! Last update that may have changed the parameters of all interaction types
    size_t                                               allUpdate_        = 0;
    //! Last update that may have changed the charges
    size_t                                               chargeUpdate_     = 0;
    /*! The index of each interaction type and identifier of the trained
     * parameters of interaction types whose parameters are identified,
     * see identifiedParameters
     */
    std::map<std::pair<InteractionType, Identifier>, int> identifierIndex_;
    //! For each element of optIndex_ the index of its identifier, -1 if none
    std::vector<int>                                     optIdentifier_;
    //! Last update of the parameters of each identifier
    std::vector<size_t>                                  identifierUpdate_;

    //! Make identifierIndex_ and optIdentifier_ for optIndex_ if needed
    void makeIdentifierIndex();
    //! Base targets_ from which to make copies
    std::map<iMolSelect, std::map<eRMS, FittingTarget>>  targets_;
    //! Default parameter values as specified by input file
    std::vector<double>                                  defaultParam_;
    //! Training datapoints per parameter
    std::vector<int>                                     ntrain_;
    //! Lower bound per parameter
    std::vector<double>                                  lowerBound_;
    //! Upper bound per parameter
    std::vector<double>                                  upperBound_;
    //! Mutability per parameter
    std::vector<Mutability>                              mutability_;
    //! Step size per parameter
    std::vector<double>                                  stepSize_;
    //! Weighted temperature
    std::vector<double>                                  weightedTemperature_;
    //! Optimization index for each parameter
    std::vector<OptimizationIndex>                       optIndex_;
    //! Class+name for each parameter
    std::vector<std::string>                             paramNames_;
    //! Name for each parameter
    std::vector<std::string>                             paramNamesWOClass_;
    //! Classes in the system
    std::vector<std::string>                             paramClass_;
    //! Class-index for each parameter
    std::vector<size_t>                                  paramClassIndex_;
    //! Base name for parameter convergence files
    std::string                                          xvgconv_;
    //! Base name for Chi2 convergence file
    std::string                                          xvgepot_;
    //! name for best Force field output file
    std::string                                          outputFile_;
    //! Output file prefix
    std::string                                          prefix_;

public:

    /*!
     * Constructor
     * \param[in] cr The communication record
     */
    StaticIndividualInfo(CommunicationRecord *cr);

    /*! \brief Fills the fitting targets data structure
     * This needs to know what compounds are present in the input
     * \param[in] ims Selection to add
     */
    void fillFittingTargets(iMolSelect ims);

    /*! \brief Fill the \p id_ and \p prefix_ fields
     * (to be called after the communication record structure has been initialized)
     */
    void fillIdAndPrefix();
    
    /*! \brief Set the output file name
     * \param[in] outputFile The base force field file name for output
     */
    void setOutputFile(const std::string &outputFile);
    
    /*!
     * \brief Set the \f$ \chi^2 \f$ to 0 for a given data set.
     * \param[in] ims The data set to reset
     */
    void resetChiSquared(iMolSelect ims);
    
    /*! \brief Add up the \f$ \chi^2 \f$ components
     * Sum over the energies of the cores if desired.
     * Also multiplies the terms by the weighting factors.
     * An evaluation fails if one of the processes that computed it failed,
     * or if the total is not a number. Its total is then infinite, such
     * that the Monte Carlo step is rejected, see MCMCMutator::finishStep.
     * \param[in] msghandler MsgHandler for output and debugging
     * \param[in] parallel  Whether or not to sum in parallel
     * \param[in] ims       The selection dataset to sum
     * \param[in] failed    Whether the evaluation failed in this process,
     *                      see ACMFitnessComputer::calcDeviation
     * \return whether the evaluation failed
     */
    bool sumChiSquared(MsgHandler       *msghandler,
                       bool             parallel,
                       iMolSelect       ims,
                       bool             failed = false);

    /* * * * * * * * * * * * * * * * * * * * * *
    * BEGIN: ForceField stuff                     *
    * * * * * * * * * * * * * * * * * * * * * */

    /*!
     * \brief Fill the ForceField attribute by reading from a file
     * \param[in] msghandler MsgHandler for output and debugging
     * \param[in] pd_fn     name of the gentop (Force Field) file
     */
    void fillForceField(MsgHandler     *msghandler,
                        const char     *pd_fn);

    /*! \brief Copy the Force Field parameters to the ForceField structure
     * \param[in] msghandler Write (debugging) info and handle errors
     * \param[in] changed List over the parameters that have changed. If empty,
     *                    all parameters will be updated. The numbers are indices
     *                    in the internal optIndex structure.
     * \param[in] bases   The parameters in the current genome. If size equals zero
     *                    the routine will do nothing and return.
     * \throws if length of bases > 0 and the length does not match the known number of parameters.
     */
    void updateForceField(MsgHandler                *msghandler,
                          const std::set<int>       &changed,
                          const std::vector<double> &bases);

    /*! \brief Version of the parameters of an interaction type
     * \param[in] itype The interaction type
     * \return A number that changes when updateForceField may have changed
     *         the parameters of itype, including the ones generated from
     *         them, for instance with combination rules.
     */
    size_t parameterVersion(InteractionType itype) const
    {
        const auto tu = typeUpdate_.find(itype);
        return std::max(allUpdate_, typeUpdate_.end() == tu ? 0 : tu->second);
    }

    /*! \return A number that changes when updateForceField may have changed
     * parameters that the charges depend on.
     */
    size_t chargeParameterVersion() const { return chargeUpdate_; }

    /*! \brief Whether the parameters of an interaction in a topology are
     * those of the force field with the same identifier only
     * Then the interaction only changes when that parameter changes, or
     * when all may have changed, see identifierVersion. Those of other
     * interaction types are also generated from others, see
     * generateDependentParameter.
     * \param[in] itype The interaction type
     * \return true for the bonded interaction types
     */
    static bool identifiedParameters(InteractionType itype);

    /*! \brief The index of the trained parameters of an identifier
     * \param[in] itype The interaction type, see identifiedParameters
     * \param[in] id    The identifier
     * \return the index for identifierVersion, -1 if no parameter of it is trained
     */
    int identifierIndex(InteractionType itype, const Identifier &id);

    /*! \brief Version of the parameters of an identifier
     * \param[in] index The index, see identifierIndex
     * \return A number that changes when updateForceField may have changed
     *         the parameters of the identifier, comparable with parameterVersion
     */
    size_t identifierVersion(int index) const
    {
        return std::max(allUpdate_, identifierUpdate_[index]);
    }

    //! \return the last update that may have changed the parameters of all interaction types
    size_t allParameterVersion() const { return allUpdate_; }
    
    /*! \brief Save the current state of the Force Field to the output file
     * \param[in] updateCheckSum If true, the checksum is updated, typically
     *                           this should only be done at the end of a run
     *                           since it is expensive.
     */
    void saveState(bool updateCheckSum);

    /*! \brief Save the current state of the Force Field to the output file
     * \param[in] updateCheckSum If true, the checksum is updated, typically
     *                           this should only be done at the end of a run
     *                           since it is expensive.
     * \param[in] fname          name of the output file
     */
    void saveState(bool updateCheckSum, const std::string &fname);

    /* * * * * * * * * * * * * * * * * * * * * *
    * END: ForceField stuff                       *
    * * * * * * * * * * * * * * * * * * * * * */

    //! \return the communication record
    const CommunicationRecord *commRec() const { return cr_; }

    //! \return mutable communication record
    CommunicationRecord *commRecPtr() { return cr_; }

    /* * * * * * * * * * * * * * * * * * * * * *
    * BEGIN: FittingTarget stuff               *
    * * * * * * * * * * * * * * * * * * * * * */

    /*! \brief In the  fitting targets structure, 
     * propagate the \f$ \chi^2 \f$ component weights from 
     * the training set to the other sets.
     */
    void propagateWeightFittingTargets();

    /*!
     * \brief Return the fitting targets for editing for a given dataset
     * \param[in] ims The selection dataset to return
     * \return The map of eRMS to FittingTarget, or nullptr
     */
    std::map<eRMS, FittingTarget> *fittingTargets(iMolSelect ims)
    {
        const auto tt = targets_.find(ims);
        if (targets_.end() == tt)
        {
            return nullptr;
        }
        else
        {
            return &tt->second;
        }
    }
    /*! \brief Check whether a dataset is present
     * \param[in] ims The data set
     * \return whether it is present
     */
    bool haveFittingTargetSelection(iMolSelect ims)
    {
        return (targets_.find(ims) != targets_.end());
    }
    /*!
     * \brief Return the fitting targets for a given dataset as constant
     * \param[in] ims The selection dataset to return
     * \return The map of eRMS to FittingTarget or nullptr
     */
    const std::map<eRMS, FittingTarget> &fittingTargetsConst(iMolSelect ims) const
    {
        const auto tt = targets_.find(ims);
        GMX_RELEASE_ASSERT(targets_.end() != tt, gmx::formatString("Cannot find selection %s", iMolSelectName(ims).c_str()).c_str());
        return tt->second;
    }

    /*! \brief Whether the induction correction is an energy term of its own
     * It is only if it is trained on, which takes a weight for it in the
     * training set and reference data. If not, the induction correction is
     * part of the induction energy, both that of ACT and the reference.
     * The training and the statistics, correlation plots and lists of
     * outliers that train_ff prints all use this, for all compounds,
     * whether or not a compound has data for the induction correction.
     * \param[in] haveInductionCorrectionData Whether any compound has
     *                                        reference data for the induction correction
     * \return whether to treat it separately
     */
    bool separateInductionCorrection(bool haveInductionCorrectionData) const
    {
        const auto itarget = targets_.find(iMolSelect::Train);
        if (!haveInductionCorrectionData || targets_.end() == itarget)
        {
            return false;
        }
        const auto dhf = itarget->second.find(eRMS::DeltaHF);
        return itarget->second.end() != dhf && dhf->second.weight() > 0;
    }

    /*!
     * \brief get a pointer to a FittingTarget given a dataset choice and \f$ \chi^2 \f$ component
     * \param[in] ims The selection dataset
     * \param[in] rms The \f$ \chi^2 \f$ component
     * \return FittingTarget pointer or nullptr if not found
     */
    FittingTarget *target(iMolSelect ims, eRMS rms)
    {
        const auto itarget = targets_.find(ims);
        if (itarget == targets_.end())
        {
            return nullptr;
        }
        const auto ift = itarget->second.find(rms);
        if (ift == itarget->second.end())
        {
            return nullptr;
        }
        return &ift->second;
    }

    /* * * * * * * * * * * * * * * * * * * * * *
    * END: FittingTarget stuff                 *
    * * * * * * * * * * * * * * * * * * * * * */

    /* * * * * * * * * * * * * * * * * * * * * *
    * BEGIN: Weighted temperature stuff        *
    * * * * * * * * * * * * * * * * * * * * * */

    /*!
     * \brief Compute weighted temperature for each parameter (for MCMC optimization)
     * If weighting is not required, it will just be a vector of 1s,
     * see temperatureWeights. May be called more than once.
     * @param tempWeight    whether weighting is required
     */
    void computeWeightedTemperature(const bool tempWeight);

    /* * * * * * * * * * * * * * * * * * * * * *
    * END: Weighted temperature stuff          *
    * * * * * * * * * * * * * * * * * * * * * */

    /* * * * * * * * * * * * * * * * * * * * * *
    * BEGIN: OptimizationIndex stuff           *
    * * * * * * * * * * * * * * * * * * * * * */

    /*!
     * \brief Generate the vector of OptimizationIndex instances
     * This is done on middlemen, who then distribute it to their helpers.
     * \param[in] msghandler MsgHandler for output and debugging
     * \param[in] mg MolGen pointer
     * \param[in] cr Communication Information
     */
    void generateOptimizationIndex(MsgHandler                *msghandler,
                                   const MolGen              *mg,
                                   const CommunicationRecord *cr);

    /* * * * * * * * * * * * * * * * * * * * * *
    * END: OptimizationIndex stuff             *
    * * * * * * * * * * * * * * * * * * * * * */

    /* * * * * * * * * * * * * * * * * * * * * *
    * BEGIN: Vector stuff                      *
    * * * * * * * * * * * * * * * * * * * * * */

    /*!
     * \brief Fills some vector structures for parameter information.
     * Per parameter, we have: its default value, required amount of training steps, lower bound, upper bound, Mutability, and name<br>
     * Dev: Fills \p defaultParam_ \p ntrain_ \p lowerBound_ \p upperBound_ \p mutability_ \p stepSize_ and \p paramNames_
     * \param[in] mindata mininum number of existing datapoints to consider a parameter for optimization
     * \param[in] step    Fraction of the range (upper-lower) to use as maximum step size in MC moves.
     */
    void fillVectors(unsigned int mindata,
                     double   step);

    /* * * * * * * * * * * * * * * * * * * * * *
    * END: Vector stuff                      *
    * * * * * * * * * * * * * * * * * * * * * */

    /* * * * * * * * * * * * * * * * * * * * * *
    * BEGIN: ParamClassIndex stuff             *
    * * * * * * * * * * * * * * * * * * * * * */

    //! \brief Assign a class index to each parameter
    void assignParamClassIndex();

    /* * * * * * * * * * * * * * * * * * * * * *
    * END: ParamClassIndex stuff               *
    * * * * * * * * * * * * * * * * * * * * * */

    /* * * * * * * * * * * * * * * * * * * * * *
    * BEGIN: File stuff                        *
    * * * * * * * * * * * * * * * * * * * * * */

    /*!
    * \brief Set the output file names.
    *
    * The parameter values are split over
    * a number of files in order to make it easier to visualize the
    * results. The parameter classes should therefore match the
    * parameter names. E.g. a class could be alpha, another zeta.
    *
    * \param[in] xvgconv    The parameter convergence base name
    * \param[in] paramClass The parameter classes (e.g. zeta, alpha)
    * \param[in] xvgepot    The base filename to print the \f$ \chi^2 \f$ value
    */
    void setOutputFiles(const char                     *xvgconv,
                        const std::vector<std::string> &paramClass,
                        const char                     *xvgepot);

    //! \brief Create a working directory for the local individual
    void makeIndividualDir();

    //! \return the output file prefix
    const std::string &prefix() const { return prefix_; }
    
    //! \return my id
    int id() const { return id_; }
    
    /* * * * * * * * * * * * * * * * * * * * * *
    * END: File stuff                          *
    * * * * * * * * * * * * * * * * * * * * * */

    /* * * * * * * * * * * * * * * * * * * * * *
    * BEGIN: Getters and setters               *
    * * * * * * * * * * * * * * * * * * * * * */

    //! \return the vector of OptimizationIndex instances as a const reference
    const std::vector<OptimizationIndex> &optIndex() const { return optIndex_; }

    //! \return a pointer to the vector of OptimizationIndex instances
    std::vector<OptimizationIndex> *optIndexPtr() { return &optIndex_; }
    
    //! \return the vector of default parameter values as const reference
    const std::vector<double> &defaultParam() const { return defaultParam_; }

    //! \return the vector of parameter class+names as a const reference
    const std::vector<std::string> &paramNames() const { return paramNames_; }

    //! \return the vector of parameter names as a const reference
    const std::vector<std::string> &paramNamesWOClass() const { return paramNamesWOClass_; }

    //! \return the number of parameters to optimize
    size_t nParam() const { return paramNames_.size(); }

    //! \return the vector of existing parameter classes as const reference
    const std::vector<std::string> &paramClass() const { return paramClass_; }

    //! \return a vector which links parameters to a class via the class index
    const std::vector<size_t> &paramClassIndex() const { return paramClassIndex_; }

    //! \return the vector of lower bounds as a const reference
    const std::vector<double> &lowerBound() const { return lowerBound_; }

    /*!
     * Get the lower bound of a given parameter
     * \param[in] i the index of the parameter
     * \return the lower bound of the parameter at index \p i
     */
    double lowerBoundAtIndex(const size_t i) const { return lowerBound_[i]; }

    //! \return the vector of upper bounds as a const reference
    const std::vector<double> &upperBound() const { return upperBound_; }

    /*!
     * Get the upper bound of a given parameter
     * \param[in] i the index of the parameter
     * \return the upper bound of the parameter at index \p i
     */
    double upperBoundAtIndex(const size_t i) const { return upperBound_[i]; }

    //! \return the vector of step size as a const reference
    const std::vector<double> &stepSize() const { return stepSize_; }

    /*! \brief Update step size
     *
     * Not implemented yet: the step size is not changed, and therefore
     * the optimizer does not do a sensitivity analysis for it.
     * \param[in] index The parameter number
     * \param[in] fc    The force constant corresponding to the parameter number
     */
    void updateStepSize(size_t index,
                        double fc);

    //! \return the vector of training datapoints as a const reference
    const std::vector<int> &nTrain() const { return ntrain_; }

    //! \return the vector of Mutability instances as a const reference
    const std::vector<Mutability> &mutability() const { return mutability_; }

    //! \return the base name for parameter convergence files as a const reference
    const std::string &xvgConv() const { return xvgconv_; }

    //! \return the base name for the \f$ \chi_2 \f$ convergence file as a const reference
    const std::string &xvgEpot() const { return xvgepot_; }

    //! \return the name for best Force Field output files as a const reference
    const std::string &outputFile() const { return outputFile_; }

    //! \return the vector of weighted temperatures as a const reference
    const std::vector<double> &weightedTemperature() const { return weightedTemperature_; }

    //! \return the fitting targets data structure as a const reference
    const std::map<iMolSelect, std::map<eRMS, FittingTarget>> &targets() const { return targets_; }
    
    //! \return a pointer to the const ForceField structure (for const objects)
    const ForceField *forcefield() const { return &pd_; }
    
    //! \return a pointer to the ForceField structure
    ForceField *forcefield() { return &pd_; }

    /*!
     * \brief Compute the (hypervolume) of the parameter space
     * 
     * We assume orthongal axes, leading to a parallelogram.
     * \param[in] logScale true if we compute the volume in log scale, false otherwise
     * \return the (hyper)volume of the parameter space
     */
    double getParamSpaceVolume(const bool logScale) const;

    /* * * * * * * * * * * * * * * * * * * * * *
    * END: Getters and setters                 *
    * * * * * * * * * * * * * * * * * * * * * */

};


} //namespace alexandria


#endif //ALEXANDRIA_STATICINDIVIDUALINFO_H
