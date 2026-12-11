/*
 * This source file is part of the Alexandria Chemistry Toolkit.
 *
 * Copyright (C) 2022-2026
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
#ifndef ACT_TOPOLOGY_FRAGMENTHANDLER_H
#define ACT_TOPOLOGY_FRAGMENTHANDLER_H
#include <cstddef>
#include <string>
#include <vector>

#include "act/basics/chargemodel.h"
#include "act/import/chargemap.h"
#include "act/molprop/fragment.h"
#include "act/qgen/qgen_acm.h"
#include "act/topology/actmol_low.h"
#include "act/topology/polinfo.h"
#include "act/topology/topology.h"
#include "gromacs/math/vectypes.h"

namespace alexandria
{

/*! Class to control charge generation for fragments
 */
class FragmentHandler
{
private:
    //! We need one ACM structure for each fragment
    std::vector<QgenAcm>               QgenAcm_;
    //! What algorithm do we use for generating charges
    ChargeGenerationAlgorithm          algorithm_ = ChargeGenerationAlgorithm::EEM;
    //! A complete topology for each fragment is needed to compute energies
    std::vector<Topology>              topologies_;
    //! And a vector of bonds
    std::vector<std::vector<Bond> >    bonds_;
    //! And polarization infor
    std::vector<PolInfo>               polinfo_;
    //! Fragment InChi identifiers
    std::vector<std::string>           ids_;
    //! Array denoting where the atoms start in the global system
    std::vector<size_t>                atomStart_;
    //! Pointer to copy of the fragments
    std::vector<double>                qtotal_;
    //! Whether charges are fixed or not. They are when set from a charge map.
    bool                               fixedQ_ = false;
    //! Whether the charges are those of the compounds, which change with the parameters, see MolGen::compoundCharges
    bool                               sharedQ_ = false;
    //! The structure of the compound of each fragment with shared charges, from which they are generated, see setSharedStructure
    std::vector<std::vector<gmx::RVec>> sharedX_;
    //! Whether the topologies leave out the Coulomb pairs of particles without charge, see Topology::setLeaveOutUnchargedPairs
    bool                               leaveOutUncharged_ = true;
    //! Total number of atoms
    size_t                             natoms_ = 0;
    //! The particle type of each atom of each fragment, nullptr if the force field has none
    std::vector<std::vector<const ParticleType *>> ptypes_;
    //! The ForceField::particleTypeVersion that ptypes_ are of, 0 if none
    size_t                             ptypesVersion_ = 0;
    /*! \brief The particle types of the atoms of a fragment, found again only
     * when the particle types of the force field may have moved
     * \param[in] pd The force field
     * \param[in] ff The fragment
     * \return the particle type of each atom, nullptr if the force field has none
     */
    const std::vector<const ParticleType *> &particleTypes(const ForceField *pd, size_t ff);
public:
    //! Constructor does nothing
    FragmentHandler() = default;
    /*! Initialize stuff
     * \param[in] msghandler    Message handler
     * \param[in] pd            Force field data
     * \param[in] coordinates   The atomic coordinates, may be extended if shells are present.
     * \param[in] atoms         The ActAtoms
     * \param[in] bonds         The bonds
     * \param[in] fragments     The fragmentation information
     * \param[in] missing       How to deal with missing parameters
     */
    /*! \brief Whether init makes topologies without the Coulomb pairs of particles without charge
     * \param[in] leaveOut Whether to leave them out, see Topology::setLeaveOutUnchargedPairs
     */
    void setLeaveOutUnchargedPairs(bool leaveOut) { leaveOutUncharged_ = leaveOut; }

    void init(MsgHandler                   *msghandler,
              ForceField                   *pd,
              const std::vector<gmx::RVec> &coordinates,
              const std::vector<ActAtom>   &atoms,
              const std::vector<Bond>      &bonds,
              const std::vector<Fragment>  *fragments,
              missingParameters             missing);

    /*! \brief Fetch charges for all atoms
     * \param[in]  msg_handler MsgHandler for output and debugging
     * \param[out] qq Vector that will be reinitialized at correct length
     */
    void fetchCharges(MsgHandler *msg_handler, std::vector<double> *qq);

    //! \return the fragment ids
    const std::vector<std::string> &ids() const { return ids_; }

    //! \return the atomStart_ vector, containing one extra index more than the number of fragments.
    const std::vector<size_t> atomStart() const { return atomStart_; }

    //! \return the vector of Topology structures
    const std::vector<Topology> &topologies() const { return topologies_; }

    //! \return the vector of Topology structures
    std::vector<Topology> &topologiesPtr() { return topologies_; }

    //! \return the polarization info
    const std::vector<PolInfo> &polInfo() const { return polinfo_; }

    //! \return the bonds of each fragment
    const std::vector<std::vector<Bond> > &bonds() const { return bonds_; }

    /*! \brief Whether the charges of all fragments can be generated on the GPU
     * \param[in] pd The force field
     * \return true for SQE with Gaussian or point charges, or fixed charges.
     *         The charges of the compounds are generated from their
     *         structures, see chargeStructure.
     */
    bool sqeOnGpu(const ForceField *pd) const;

    /*! \brief The particles of a fragment whose charges are generated,
     * none if the charges are fixed
     * \param[in] ff The fragment
     */
    const std::vector<int> &acmParticles(size_t ff) const;

    /*! \brief The force field parameters of the SQE of a fragment, see QgenAcm::sqeSources
     * \param[in]  ff  The fragment
     * \param[in]  pd  The force field
     * \param[out] src The parameters
     */
    void sqeSources(size_t ff, const ForceField *pd, QgenAcm::SqeSources *src) const
    {
        QgenAcm_[ff].sqeSources(src, bonds_[ff].size(), pd, &topologies_[ff]);
    }

    //! \return the total charge of a fragment, as an integer as QgenAcm keeps it
    int fragmentCharge(size_t ff) const { return static_cast<int>(qtotal_[ff]); }

    /*! \brief Set the fixed charges, second charges and widths from the force field
     * in the fragments and the atoms, but not the charges that the GPU generates
     * \param[in]    pd    The force field
     * \param[inout] atoms The atoms of the complete topology
     */
    void updateFixedCharges(const ForceField *pd, std::vector<ActAtom> *atoms);

    /*! \brief Generate charges for all fragments
     * \param[in]  msg_handler Debug storage, may be nullptr
     * \param[in]  molname Molecule name for printing
     * \param[in]  x       Atomic coordinates
     * \param[in]  pd      Force field file
     * \param[out] atoms   Atoms to store the charges in
     * \param[in]  symmetric_charges Information on which charges should be symmetrized according to FF
     * \return Error code or OK if all is fine.
     */
    eQgen generateCharges(MsgHandler                   *msg_handler,
                          const std::string            &molname,
                          const std::vector<gmx::RVec> &x,
                          ForceField                   *pd,
                          std::vector<ActAtom>         *atoms,
                          const std::vector<int>       &symmetric_charges);

    /*! \brief Copy charges from the atoms to the fragments
     * \param[in] atoms The atoms from the complete topology for all fragments
     */
    void setCharges(const std::vector<ActAtom> &atoms);
    /*! \brief Copy charges from fragments back to atoms
     * \param[inout] atoms The atoms to copy to.
     * \return whether atoms->size() equals the sum of the number of atoms in the fragments.
     */
    bool fetchCharges(std::vector<ActAtom> *atoms);
    /*! \brief Copy charges from a charge map
     * \param[in] q The charges
     */
    void setCharges(const std::vector<double> &q);
    /*! \brief Copy charges from a charge map. Check msghandler status on return
     * The charges of all particles, including shells and virtual sites, are
     * copied, and are then fixed, or shared with the other molecules with
     * the same compounds. A compound missing from the map, or a map with
     * other particles or in another order, is an error.
     * \param[in] msghandler For status and messaging
     * \param[in] qmap       The charge map
     * \param[in] shared     Whether the charges are those of the compounds,
     *                       which are copied again when the parameters change,
     *                       rather than fixed
     */
    void setCharges(MsgHandler      *msghandler,
                    const ChargeMap &qmap,
                    bool             shared = false);
    //! \return whether charges are fixed or not
    bool fixedCharges() const { return fixedQ_; }
    //! \return whether the charges are copied from those of the compounds, see setCharges
    bool sharedCharges() const { return sharedQ_; }
    /*! \brief Set the structure of the compound of a fragment with shared charges
     * The charges of the compound are generated from it, for instance by the
     * GPU, see chargeStructure.
     * \param[in] f The fragment
     * \param[in] x The coordinates of all particles of the fragment. Those
     *              of the virtual sites are constructed again from the atoms
     *              where the charges are generated, with the parameters of
     *              the moment.
     * \return whether the number of particles is that of the fragment
     */
    bool setSharedStructure(size_t f, const std::vector<gmx::RVec> &x);
    /*! \brief The structure from which the charges of a molecule are generated
     * \param[in] x The coordinates of the molecule, for instance ACTMol::xOriginal
     * \return The coordinates, with those of each fragment with shared
     *         charges replaced by those of its compound, see setSharedStructure
     */
    std::vector<gmx::RVec> chargeStructure(const std::vector<gmx::RVec> &x) const;
    /*! \brief Set the charge generation algorithm to use
     * \param[in] alg The algorithm to use. Only Read or EEM/SQE are supported.
     */
    void setChargeGenerationAlgorithm(ChargeGenerationAlgorithm alg) { algorithm_ = alg; }
};

} // namespace alexandria

#endif
