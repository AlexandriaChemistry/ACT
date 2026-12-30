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

#ifndef ACT_ACTMOL_H
#define ACT_ACTMOL_H

#include <cstddef>
#include <cstdio>
#include <map>
#include <string>
#include <utility>
#include <vector>

#include "act/basics/chargemodel.h"
#include "act/basics/dataset.h"
#include "act/basics/interactiontype.h"
#include "act/basics/msg_handler.h"
#include "act/forcefield/forcefield.h"
#include "act/forces/conformationdata.h"
#include "act/forces/forcecomputer.h"
#include "act/import/chargemap.h"
#include "act/molprop/experiment.h"
#include "act/molprop/molprop.h"
#include "act/molprop/molpropobservable.h"
#include "act/qgen/qgen_acm.h"
#include "act/qgen/qgen_resp.h"
#include "act/qgen/qtype.h"
#include "act/topology/actmol_low.h"
#include "act/topology/coords_energy.h"
#include "act/topology/fragmenthandler.h"
#include "act/topology/polinfo.h"
#include "act/topology/topology.h"
#include "act/utility/communicationrecord.h"
#include "gromacs/math/vectypes.h"
#include "gromacs/utility/gmxmpi.h"
#include "gromacs/utility/real.h"
namespace alexandria
{

//! Determine on which core/processor this compound is supported
enum class eSupport {
    //! Not supported at all
    No,
    //! Supported on this core
    Local,
    //! Supported on another core
    Remote
};

/*! \brief Class to hold corresponding QM (reference) adn ACT props
 */
class ACTQprop
{
private:
    //! Whether or not a particle is a real atom
    std::vector<bool>  isAtom_;
    //! Reference Qprops
    QtypeProps         qPqm_;
    //! Calculated Qprops
    QtypeProps         qPact_;
    //! Resp calculation structure
    QgenResp           QgenResp_;
    //! The data file, the method and the basis set of the calculation that the properties are of
    std::string        datafile_, method_, basisset_;
public:
    /*! \brief Constructor initializing both QtypeProps
     * \param[in] atoms The atoms
     * \param[in] x     The coordinates
     */
    ACTQprop(const std::vector<ActAtom>   &atoms,
             const std::vector<gmx::RVec> &x);

    //! \return constant QM property    
    const QtypeProps &qPqmConst() const { return qPqm_; }

    //! \return constant ACT property    
    const QtypeProps &qPactConst() const { return qPact_; }

    //! \return QM property for editing
    QtypeProps *qPqm() { return &qPqm_; }

    //! \return ACT property for editing
    QtypeProps *qPact() { return &qPact_; }

    /*! \brief Return internal structure
     * \return the QgenResp_ data structure
     */
    QgenResp *qgenResp() { return &QgenResp_; }

    /*! \brief Note the calculation that the reference properties are of
     * \param[in] datafile The data file of the calculation
     * \param[in] method   The method
     * \param[in] basisset The basis set
     */
    void setCalculation(const std::string &datafile,
                        const std::string &method,
                        const std::string &basisset)
    {
        datafile_ = datafile;
        method_   = method;
        basisset_ = basisset;
    }

    //! \return the data file of the calculation that the reference properties are of, empty if not known
    const std::string &datafile() const { return datafile_; }

    //! \return the method of the calculation that the reference properties are of, empty if not known
    const std::string &method() const { return method_; }

    //! \return the basis set of the calculation that the reference properties are of, empty if not known
    const std::string &basisset() const { return basisset_; }

    //! Copy the charges from Resp to the QtypeProps
    void copyRespQ();
};

/*! \brief
 * Contains molecular properties from a range of sources.
 * Overloads the regular molprop and adds a lot of functionality.
 * For one thing, it can generate molprop contents from a coordinate
 * file if needed.
 *
 * \inpublicapi
 * \ingroup module_alexandria
 */
class ACTMol : public MolProp
{
private:
    //! Periodic box.
    matrix                            box_;
    //! The energy storage (currently unused)
    std::map<InteractionType, double> energies_;
    // Optimized coordinates from the input.
    //std::vector<gmx::RVec>           optimizedCoordinates_;
    // Older stuff
    //! Whether virtual sites are present (currently unused)
    bool                             bHaveVSites_    = false;
    //! Tolerance for converged SQE or EEM calculations
    double                           qTolerance_     = 1e-6;
    //! Max iterations for SQE or EEM calculations
    int                              maxQiter_       = 5;
    //! How to renumber input atom numbers to numbers with shells
    std::vector<int>                 shellRenumber_;
    //! This points to the atom indices before shells were added
    std::map<int, int>               originalAtomIndex_;
    //! The job type corresponding to the coordinates
    JobType                          myJobType_        = JobType::UNKNOWN;
    //! Vector of charge type dependent properties
    std::vector<ACTQprop>            qProps_;
    //! Information about polarization stuff
    PolInfo                          polinfo_;
    //! Is this a linear molecule? Will be checked first when generating a topology.
    bool                             isLinear_ = false;
    //! The conformations from all experiments, with the data for computing
    //! them, of the two monomers first, then of the dimer, and last the
    //! structures of the multipoles, see setMultipoleConformations
    ConformationData                 conformationData_[4];
    //! \brief Routine to gather the CoordsEnergy
    
    /*! \brief
     * Add vsites on bonds to hos bond shell particles
     *
     * \param[in]  fp    File to write (debug) information to
     * \param[in]  pd    Data structure containing atomic properties
     */
    void addBondVsites(FILE             *fp,
                       const ForceField *pd);
    
    /*! \brief
     * Add shell particles
     *
     * \param[in]  fp    File to write (debug) information to
     * \param[in]  pd    Data structure containing atomic properties
     */
    void addShells(FILE             *fp,
                   const ForceField *pd);
    
    /*! \brief
     * Check whether atom types exist in the force field
     * also check whether the multiplicity is correct.
     *
     * \param[in] msghandler Message handler
     * \param[in] pd    The force field structure
     */
    void checkAtoms(MsgHandler       *msghandler,
                    const ForceField *pd);
    
    /*! \brief extract frequencies and intensities if present.
     * This will use the optimized structure only.
     */
    void getHarmonics();
    
    //! Energy terms for this compounds
    std::map<MolPropObservable, double> energy_;
    //! Molecular Topology
    Topology                       topology_;
    //! All the atoms, but not shells or vsites
    std::vector<int>               realAtoms_; 
    //! Reference data for devcomputer
    std::vector<double>            ref_frequencies_;
    //! Reference intensities for devcomputer
    std::vector<double>            ref_intensities_;
    //! QM method used for data
    std::string                    method_;
    //! QM basis set used for data
    std::string                    basis_;
    //! Charge symmetry 
    std::vector<int>               symmetric_charges_;
    //! How this compound is supported on this processor
    eSupport                       eSupp_         = eSupport::Local;
    //! Structure to manage charge generation
    FragmentHandler                fraghandler_;
    //! Whether the charges are those of the force field, see setChargesFromForceField
    bool                           chargesFromForceField_ = true;
    //! The dataset this compound belongs to
    iMolSelect                     dataset_type_  = iMolSelect::Ignore;
    //! The weight of this compound in the fitting targets, see weight
    double                         weight_        = 1.0;
    //! Internal storage for original coords
    mutable std::vector<gmx::RVec> xOriginal_;

    /*! Extract the coordinates and observables in easy to digest chunks
     * \param[in] msghandler For reporting. May be nullptr.
     */
    void collectCoordsEnergy(MsgHandler *msghandler);

    //! \return the level of theory used for data
    std::string levelOfTheory();

    /*! \brief
     * Generate atomic partial charges using EEM or SQE.
     * If shells are present they will be minimized.
     *
     * \param[in]  msg_handler Message and status handler 
     * \param[in]  pd          Data structure containing atomic properties
     * \param[in]  forceComp   The force computer
     * \param[out] coords      The coordinates, will be updated for shells
     * \param[out] forces      The forces
     * \param[in]  needCoords  Whether the coordinates with relaxed shells and the
     *                         forces are needed, see generateCharges
     * \return ACTMessage::OK if successful, an error code otherwise
     */
    ACTMessage GenerateAcmCharges(MsgHandler             *msg_handler,
                                  ForceField             *pd,
                                  const ForceComputer    *forceComp,
                                  std::vector<gmx::RVec> *coords,
                                  std::vector<gmx::RVec> *forces,
                                  bool                    needCoords);

public:

    //! \return a GROMACS style array with energy terms
    const real *energyTerms() const;

    /*! \brief
     * Return a coordinate vector of the molecule corresponding to the first experiment
     * with Jobtype Opt or Topology or SP. The array includes shells and/or vsites.
     * \return the coordinates
     * \throws if not suitable experiment is present.
     */
    std::vector<gmx::RVec> xOriginal() const;

    /*! \brief
     * Return a modified coordinate vector of the molecule based on the input.
     * The output array includes shells and/or vsites.
     * \param[in] xxx    Input coordinates
     * \param[in] vsites Whether to construct the positions of the virtual
     *                   sites, which needs their parameters. Otherwise they
     *                   are at their first parent atom, like the shells.
     * \return Modified coordinate array.
     */
    std::vector<gmx::RVec> experCoords(const std::vector<gmx::RVec> &xxx,
                                       bool                          vsites = true) const;

    /*! \brief
     * Constructor
     */
    ACTMol();

    //! \return the molprop object
    MolProp *molProp() { return MolProp::self(); }

    //! \return the dataset type
    iMolSelect datasetType() const { return dataset_type_; }

    /*! \brief Update the dataset type
     * \param[in] dataset_type The new type
     */
    void set_datasetType(iMolSelect dataset_type) 
    {
        dataset_type_ = dataset_type;
    }

    /*! \brief The weight of this compound in the fitting targets
     * A compound with weight w counts as if it were in its data set w
     * times: the weights and the losses of all its deviations from the
     * reference data are multiplied by w when they are added to the
     * fitting targets, see addMoleculeIncrease. The weight is that of the
     * selection file, see MolSelect::read, one unless given.
     * \return the weight
     */
    double weight() const { return weight_; }

    /*! \brief Set the weight of this compound in the fitting targets, see weight
     * \param[in] weight The weight, must be larger than zero
     */
    void setWeight(double weight) { weight_ = weight; }
    
    //! \return the job type corresponding to coordinates
    const JobType &jobType() const { return myJobType_; }
    
    //! \return true if shells are present
    bool haveShells() const { return topology_.hasShells(); }
    //! \return whether this is a linear molecule
    bool linearMolecule() const { return isLinear_; }
    
    //! \return how this compound is supported on this processor
    eSupport support() const { return eSupp_; }
    //! \return the polarization info
    const PolInfo &polInfo() const { return polinfo_; }
    /*! \brief Set the support type
     * \param[in] esup The support type
     */
    void setSupport(eSupport esup) { eSupp_ = esup; }

    //! \return whether an actmol really is a dimer     
    bool isDimer() const { return fragments().size() == 2; };

    //! \return the dimerCoords
    std::vector<CoordsEnergy> *dimerCoords() { return &conformationData_[2].confs; }
    /*! \return the monomerCoords
     * \param[in] index Must be zero or one, otherwise bad things will happen.
     */
    std::vector<CoordsEnergy> *monomerCoords(size_t index) { return &conformationData_[index].confs; }
    /*! \brief Data for computing all conformations at once
     * \param[in] what 0 or 1 for the monomers, 2 for the dimer, 3 for the
     *                 structures of the multipoles, see setMultipoleConformations
     * \return The data
     */
    ConformationData *conformationData(size_t what) { return &conformationData_[what]; }
    /*! \brief The conformations of the monomers and the dimer whose shells
     * did not converge in the last energy calculation, see ConformationData::shellFailures
     * \return The number of conformations
     */
    size_t shellFailures() const
    {
        return conformationData_[0].shellFailures + conformationData_[1].shellFailures +
            conformationData_[2].shellFailures;
    }

    /*! \brief The structures of the multipoles as conformations, for the GPU
     * Those of the charge properties with a dipole or a quadrupole of
     * reference, in their order, with their coordinates now, see
     * MultiPoleDevComputer. They are conformationData(3) of the whole topology.
     * \return The number of structures
     */
    size_t setMultipoleConformations();
    //! \return the number of real atoms, i.e. not shells or vsites
    int nRealAtoms() const { return realAtoms_.size(); }
    
    //! \return the indexex of real atoms
    const std::vector<int> &realAtoms() const { return realAtoms_; }

    /*! Return an energy component
     * \param[in]  mpo  The particular term that is requested
     * \param[out] ener The value found
     * \return whether or not the energy is found
     */
    bool energy(MolPropObservable mpo, double *ener) const 
    {
        if (energy_.find(mpo) == energy_.end())
        {
            return false;
        }
        *ener = energy_.find(mpo)->second;
        return true;
    }
    
    /*! \brief Compute energies and forces for all structures
     * The optimized structure as well as all the excited
     * structures will be used to compute the energy and
     * forces. Store the results in vectors containing two
     * doubles, first the reference, then the calculated one.
     * Forces are stored as a vector of structures and then a
     * vector of atoms. Energies are stored as a 1D vector pair.
     * All energy components are stored as a vector of
     * reference energies paired with a map of ACT energy components. The 
     * InteractionType index points to the energy type in the
     * energyComponentsMap.
     * The structures of each kind are computed together, the conformations
     * of the molecule stay as they are.
     * \param[in]  msghandler                 A message handler
     * \param[in]  pd                         The force field structure
     * \param[in]  forceComp                  The force computer utility
     * \param[out] forceMap                   The forces
     * \param[out] energyMap                  The energy components for a single structure
     * \param[out] interactionEnergyMap       The interaction energies
     * \param[out] energyComponentMap         The energy components
     * \param[in] separateInductionCorrection Whether to store InductionCorrection separately or add it to Induction
     */
    void forceEnergyMaps(MsgHandler                                                        *msghandler,
                         const ForceField                                                  *pd,
                         const ForceComputer                                               *forceComp,
                         std::vector<std::vector<std::pair<double, double> > >             *forceMap,
                         std::vector<ACTEnergy>                                            *energyMap,
                         ACTEnergyMapVector                                                *interactionEnergyMap,
                         std::vector<std::pair<double, std::map<InteractionType, double>>> *energyComponentMap,
                         bool                                                               separateInductionCorrection);
      
    //! \return the reference frequencies collected earlier
    const std::vector<double> &referenceFrequencies() const { return ref_frequencies_; }
    
    //! \return the reference intensities collected earlier
    const std::vector<double> &referenceIntensities() const { return ref_intensities_; }

    /*! \brief
     * \return atoms data for editing
     */
    std::vector<ActAtom> *atoms()
    {
        return topology_.atomsPtr();
    }
    /*! \brief
     * \return atoms data for reading only
     */
    const std::vector<ActAtom> &atomsConst()
    {
        return topology_.atoms();
    }

    //! \return the QtypeProps vector for editing
    std::vector<ACTQprop> *qProps() { return &qProps_; }

    //! \return the QtypeProps vector for reading
    const std::vector<ACTQprop> &qPropsConst() const { return qProps_; }

    /*! \brief Set QM basis set 
     * \param[in] basis Will be new basis set if not empty
     */
    void setBasisset(const std::string &basis) { if (!basis.empty()) basis_ = basis; }

    /*! \brief Set QM method 
     * \param[in] method Will be new method if not empty
     */
    void setMethod(const std::string &method) { if (!method.empty()) method_ = method; }

    /*! Whether data is present
     * \param[in] mpo The observable to look for
     * \return true if any data of the type is present 
     */
    bool hasMolPropObservable(MolPropObservable mpo) const;

    //! \return the fragment handler for editing
    FragmentHandler *fragmentHandler() { return &fraghandler_; }
    
    //! \return the fragment handler
    const FragmentHandler *fragmentHandler() const { return &fraghandler_; }

    //! \return which charges are equal by symmetry, an index for each particle
    const std::vector<int> &symmetricCharges() const { return symmetric_charges_; }

    /*! \brief Set only the fixed charges from the force field, when the GPU
     * generates the others, see FragmentHandler::updateFixedCharges
     * \param[in] pd        The force field
     * \param[in] algorithm The charge generation algorithm
     */
    void updateFixedCharges(const ForceField *pd, ChargeGenerationAlgorithm algorithm)
    {
        fraghandler_.setChargeGenerationAlgorithm(algorithm);
        fraghandler_.updateFixedCharges(pd, atoms());
    }
    
    /*! \brief
     * \return atoms data
     */
    const std::vector<ActAtom> &atomsConst() const { return topology_.atoms(); }

    /*! \brief Return the bond order
     * \param[in] ai Atom I
     * \param[in] aj Atom J
     * \return bond order or 0 if not present
     */
    double bondOrder(int ai, int aj) const;
    
    /*! \brief
     * It generates the atoms structure which will be used to print the topology file.
     *
     * \param[in]  msghandler Message handler
     * \param[in]  pd         Data structure containing atomic properties
     * \param[in]  missing    How to treat missing parameters
     */
    /*! \brief Say whether the charges will be those of the force field
     * If not, such as when they are read or given otherwise, GenerateTopology
     * keeps the Coulomb pairs of particles whose charge is fixed at zero in
     * the force field, see Topology::setLeaveOutUnchargedPairs. Call this
     * before GenerateTopology.
     * \param[in] fromForceField Whether they are, true by default
     */
    void setChargesFromForceField(bool fromForceField) { chargesFromForceField_ = fromForceField; }

    void GenerateTopology(MsgHandler        *msghandler,
                          ForceField        *pd,
                          missingParameters  missing);
    
    //! \return the ACT topology structure
    const Topology *topology() const { return &topology_; }
    
    //! \return the ACT topology structure for editing
    Topology *topologyPtr() { return &topology_; }
    /*! \brief
     * Update internal structures with electric moments etc.
     * \param[in]  pd        Data structure containing atomic properties
     * \param[in]  forceComp Force computer utility
     * \param[out] forces    This routine will compute energies and forces.
     */
    void updateQprops(const ForceField          *pd,
                      const ForceComputer       *forceComp,
                      std::vector<gmx::RVec>    *forces);

    /*! \brief Minimize shell positions
     *
     * \param[in]  msghandler Message Handler
     * \param[in]  pd        Data structure containing atomic properties
     * \param[in]  forceComp Force computer utility
     * \param[out] coords    The coordinates, will be updated for shells
     * \param[out] forces    This routine will compute energies and forces.
     */
    void minimizeShells(MsgHandler                *msghandler,
                        const ForceField          *pd,
                        const ForceComputer       *forceComp,
                        std::vector<gmx::RVec>    *coords,
                        std::vector<gmx::RVec>    *forces);
    /*! \brief Copy charges from input (molprop)
     * \param[in] msghandler Message Handler
     * \param[in] pd         The force field
     * \param[in] qread      The type to read, e.g. Mulliken
     */
    void setCharges(MsgHandler        *msghandler,
                    const ForceField  *pd,
                    const std::string &qread);
    /*! \brief Copy charges from force field to topologies
     * \param[in] msghandler Message Handler
     * \param[in] pd         The force field
     */
    void setCharges(MsgHandler       *msghandler,
                    const ForceField *pd);
    /*! \brief Copy charges from array to topologies
     * \param[in] qcustom    The charges
     */
    void setCharges(const std::vector<double> &qcustom);
    /*! \brief Copy charges from qmap to topologies
     * \param[in] msghandler Message Handler
     * \param[in] qmap       The charge map
     * \param[in] shared     Whether the charges are those of the compounds,
     *                       see FragmentHandler::setCharges
     */
    void setCharges(MsgHandler       *msghandler,
                    const ChargeMap  &qmap,
                    bool              shared = false);
    /*! \brief
     * Generate or copy atomic partial charges
     *
     * \param[in]  msghandler   Message Handler
     * \param[in]  pd           Data structure containing atomic properties
     * \param[in]  forceComp    Force computer utility
     * \param[in]  algorithm    The algorithm for determining charges.
     * \param[out] coords       The coordinates, will be updated for shells
     * \param[out] forces       This routine will compute energies and forces.
     * \param[in]  updateQProps Whether or not to update the qprops (dipoles, quadrupoles etc.)
     * \param[in]  needCoords   Whether the caller needs the coordinates with
     *                          relaxed shells and the forces. If not, and the
     *                          charges do not depend on the positions of the
     *                          shells, as with SQE, the shells are not relaxed
     *                          and only the virtual sites are constructed.
     */
    void generateCharges(MsgHandler                *msghandler,
                         ForceField                *pd,
                         const ForceComputer       *forceComp,
                         ChargeGenerationAlgorithm  algorithm,
                         std::vector<gmx::RVec>    *coords,
                         std::vector<gmx::RVec>    *forces,
                         bool                       updateQProps = false,
                         bool                       needCoords   = true);
    /*! \brief
     * Collect the properties from QM (Optimized structure) or
     * from experiment.
     *
     * \param[in] msghandler Message and status handler 
     * \param[in] pd   The force field   
     * \param[in] iqm  Determine whether to allow exp or QM results or both for each property
     * \param[in]  watoms  Weight for the potential on the atoms in 
     *                     doing the RESP fit. Should be 0 in most cases.
     * \param[in]  maxESP  Percentage of the ESP points to consider (<= 100)
     */
    void getExpProps(MsgHandler                                 *msghandler,
                     const ForceField                           *pd,
                     const std::map<MolPropObservable, iqmType> &iqm,
                     real                                        watoms = 0,
                     int                                         maxESP = 100);


    /*!\brief Generate molecule info
     *
     * \param[in] msghandler  For error messages
     * \param[in] pd          The force field
     * \param[in] forceComp   The force computer utility
     * \param[in] coords      The coordinates
     * \return a text about the compound including properties and citation infor
     */
    std::vector<std::string> generateCommercials(MsgHandler                   *msghandler,
                                                 const ForceField             *pd,
                                                 const ForceComputer          *forceComp,
                                                 const std::vector<gmx::RVec> &coords);

    /*! \brief
     * Print the topology that was generated previously in GROMACS format.
     *
     * \param[in] msg_handler For warning and status
     * \param[in] fn          File name
     * \param[in] pd          Data structure containing atomic properties
     * \param[in] forceComp   The force computer utility
     * \param[in] coords      The coordinates
     * \param[in] bITP        Whether or not to write an itp file iso top file
     */
    void PrintTopology(MsgHandler                   *msg_handler,
                       const char                   *fn,
                       const ForceField             *pd,
                       const ForceComputer          *forceComp,
                       const std::vector<gmx::RVec> &coords,
                       bool                          bITP = false);
    
    /*! \brief
     * Generate cube
     *
     * \param[in] msghandler  For debugging and information
     * \param[in] pd          Data structure containing atomic properties
     * \param[in] coords      Atomic coordinates
     * \param[in] forceComp   Force computer
     * \param[in] spacing     The grid space
     * \param[in] border      The amount of space around the molecule
     * \param[in] reffn
     * \param[in] pcfn
     * \param[in] pdbdifffn
     * \param[in] potfn
     * \param[in] rhofn
     * \param[in] hisfn
     * \param[in] difffn
     * \param[in] diffhistfn
     * \param[in] oenv
     */
    void GenerateCube(MsgHandler                   *msghandler,
                      const ForceField             *pd,
                      const std::vector<gmx::RVec> &coords,
                      const ForceComputer          *forceComp,
                      real                          spacing,
                      real                          border,
                      const char                   *reffn,
                      const char                   *pcfn,
                      const char                   *pdbdifffn,
                      const char                   *potfn,
                      const char                   *rhofn,
                      const char                   *hisfn,
                      const char                   *difffn,
                      const char                   *diffhistfn,
                      const gmx_output_env_t       *oenv);
    
    /*! \brief
     * Print the coordinates corresponding to topology after adding shell particles and/or vsites.
     *
     * \param[in] fn          The filename.
     * \param[in] coords      The atomic coordinates
     * \param[in] writeShells Whether or not to write the shell particles
     * \param[in] box         The simulation box / unitcell
     */
    void PrintConformation(const char                   *fn,
                           const std::vector<gmx::RVec> &coords,
                           bool                          writeShells,
                           const matrix                  box);
    
    /*! \brief
     * Equal operator for ACTMol object
     * \param[in] mol The other molecule
     * \return whether the molecule names are the same
     */
    bool operator==(const ACTMol &mol) const
    {
        return (this->getMolname() == mol.getMolname());
    }
    
    /*! \brief
     * Receives this object over an MPI connection
     *
     * \param[in] cr   data structure for MPI communication
     * \param[in] root The MPI root
     * \param[in] comm The MPI communicator
     * \return the CommunicationStatus of the operation
     */
    CommunicationStatus BroadCast(const CommunicationRecord *cr,
                                  int                        root, 
                                  MPI_Comm                   comm);
    
};

} // namespace

#endif
