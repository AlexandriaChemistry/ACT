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
 
#ifndef QGEN_ACM_H
#define QGEN_ACM_H

#include <cstdio>
#include <string>
#include <utility>
#include <vector>

#include "act/basics/chargemodel.h"
#include "act/forcefield/forcefield_parameter.h"
#include "gromacs/math/vectypes.h"
#include "gromacs/utility/basedefinitions.h"

/*! \brief Charge generation status
 */
enum class eQgen {
    //! Charge generation status
    OK,
    //! Did not converge
    NOTCONVERGED,
    //! No support for all atom types
    NOSUPPORT,
    //! Problem solving the matrix equation
    MATRIXSOLVER,
    //! Incorrect molecule
    INCORRECTMOL,
    //! Unknown error
    ERROR
};

namespace alexandria
{

class ParticleType;

class ActAtom;
class Bond;
class ForceField;
class ForceFieldParameter;
class MsgHandler;
class Topology;

/*! \brief How the fixed charges, those of shells, virtual sites and second
 * charges, enter the generation of the other charges
 */
enum class FixedCharges
{
    /*! With SQE the sum of the fixed charges is taken in equal parts from
     * all the generated charges of the compound. With EEM the shells of an
     * atom count in its hardness and the other fixed charges interact with
     * the generated charges where they are.
     */
    Uniform,
    /*! The charge of a shell is assigned to its atom and that of a virtual
     * site to the atoms it is constructed from, see vsiteWeights. SQE and
     * EEM generate the net charges of the atoms, and the charge of an atom
     * is its net charge minus the fixed charge assigned to it.
     */
    Atom
};

//! Name of the option of the electronegativity equalization with the FixedCharges
const char fixedChargesOption[] = "fixedcharges";

/*! \return the name of a treatment of the fixed charges
 * \param[in] fc The treatment
 */
const std::string &fixedChargesName(FixedCharges fc);

/*! \brief Look up a treatment of the fixed charges
 * \param[in] name The name, uniform or atom
 * \return the treatment
 * \throws gmx::InvalidInputError for an unknown name
 */
FixedCharges nameToFixedCharges(const std::string &name);

/*! \brief The treatment of the fixed charges of a force field
 * It is the option fixedChargesOption of the electronegativity
 * equalization. Force fields without the option use FixedCharges::Uniform,
 * as they were made with it.
 * \param[in] pd The force field
 * \return the treatment
 * \throws gmx::InvalidInputError for an unknown value of the option
 */
FixedCharges fixedCharges(const ForceField *pd);

/*! \brief The net charges of the atoms of a compound
 *
 * The charge of each shell is added to that of its atom, and the charge
 * of each virtual site to those of the particles it is constructed from,
 * in parts given by the weights of vsiteWeights. This is how the charge
 * generation assigns the fixed charges with FixedCharges::Atom, such that
 * for a force field with that option these are the charges that EEM or
 * SQE generated. The second charge of an atom is part of its net charge.
 * \param[in] top The topology of the compound with the charges of all particles
 * \param[in] x   The positions of all particles, for the virtual sites
 *                of which the weights depend on the structure
 * \return the net charge of each particle, zero for shells and virtual sites
 */
std::vector<double> netAtomCharges(const Topology               *top,
                                   const std::vector<gmx::RVec> &x);

/*! \brief Class governing charge generation
 *
 * The QgenACM supports two algorithms:
 * Electronegativity equalization method (EEM)
 * Split-charge equilibration (SQE)
 * Which one of the two is used is decided by the
 * presence of interaction of 
 * InteractionType::BONDCORRECTIONS in the ForceField
 * file and structure.
 */
class QgenAcm
{
public:
    
    /*! \brief Constructor
     * 
     * Note that the force field cannot be const because we copy pointer
     * to data inside it. If the force field is const, these pointers
     * disappear after closing the constructor.
     * \param[in] msghandler For error messages
     * \param[in] pd     Force field information
     * \param[in] atoms  Atoms data
     * \param[in] bonds  Bond data
     * \param[in] qtotal The total charge in this compound
     */
    QgenAcm(MsgHandler                 *msghandler,
            const ForceField           *pd,
            const std::vector<ActAtom> &atoms,
            const std::vector<Bond>    &bonds,
            int                         qtotal);
    
    /*! \brief Routine that computes the charges
     * 
     * \param[in]  msg_handler For logging and debugging
     * \param[in]  molname     Molecule name for output
     * \param[in]  pd          Force field information
     * \param[out] atoms       Atoms structure, charges will be updated in this
     * \param[in]  x           Atomic coordinates    
     * \param[in]  bonds       List of bonds in this compound
     * \param[in]  top         The topology of this compound with the virtual
     *                         sites, used with FixedCharges::Atom. Without
     *                         it the charges of virtual sites are not
     *                         assigned to atoms.
     * \return the status of the charge generation
     */
    eQgen generateCharges(MsgHandler                   *msg_handler,
                          const std::string            &molname,
                          const ForceField             *pd,
                          std::vector<ActAtom>         *atoms,
                          const std::vector<gmx::RVec> &x,
                          const std::vector<Bond>      &bonds,
                          const Topology               *top = nullptr);
                          
    /*! \brief Return a status message
     * \return A string
     */
    const char *status() const;
    /*! \brief Set the total charge
     * \param[in] qtotal The new total charge
     */
    void setQtotal(int qtotal) { qtotal_ = qtotal; }

    /*! \brief Whether generateCharges would use SQE with bond corrections
     * and Gaussian charges, point charges or Slater charges of the first
     * row, as the GPU supports it. With FixedCharges::Atom the GPU needs
     * the fixed charge of each atom as a function of the force field
     * parameters, see sqeAssigned.
     * \param[in] pd    Force field information
     * \param[in] bonds The bonds of this compound
     * \param[in] top   The topology of this compound, for the shells and
     *                  virtual sites with FixedCharges::Atom
     * \return true if so, also for compounds without charges to generate
     */
    bool sqeOnGpu(const ForceField        *pd,
                  const std::vector<Bond> &bonds,
                  const Topology          *top = nullptr) const;

    //! The particles whose charges are generated
    const std::vector<int> &acmParticles() const { return nonFixed_; }

    /*! \brief A part of a fixed charge that an ACM particle holds, see sqeAssigned
     * The part is the fixed charge times a weight, that is constant + the
     * sum over m of factor[m] times the value of param[m].
     */
    struct SqeAssigned
    {
        //! The ACM particle, as index in acmParticles()
        size_t                     acm;
        //! The fixed charge, as index in SqeSources::fixedCharges
        size_t                     fixed;
        //! The part of the weight without parameters
        double                     constant;
        //! The parameters of the virtual site the weight depends on, nullptr for none
        const ForceFieldParameter *param[3];
        //! The factor of each of these
        double                     factor[3];
    };

    //! Where the SQE parameters of a compound come from, see sqeSources
    struct SqeSources
    {
        //! For each ACM particle its electronegativity, hardness and width, nullptr for zero
        std::vector<const ForceFieldParameter *> chi, eta, zeta;
        //! For each bond the electronegativity difference and hardness, nullptr for zero
        std::vector<const ForceFieldParameter *> dchi, deta;
        //! For each bond the factor of the electronegativity difference
        std::vector<double>                      dchiFactor;
        //! The fixed charges, including the second charges, in the order of solveSQE
        std::vector<const ForceFieldParameter *> fixedCharges;
        //! With FixedCharges::Atom, the parts of the fixed charges that the ACM particles hold
        std::vector<SqeAssigned>                 assigned;
    };

    /*! \brief The force field parameters that solveSQE uses
     * \param[out] src    The parameters
     * \param[in]  nbonds Number of bonds
     * \param[in]  pd     Force field information, for FixedCharges::Atom
     * \param[in]  top    The topology of this compound, for FixedCharges::Atom
     */
    void sqeSources(SqeSources       *src,
                    size_t            nbonds,
                    const ForceField *pd  = nullptr,
                    const Topology   *top = nullptr) const;

    /*! \brief The fixed charge assigned to each ACM particle as a function
     * of the force field parameters, as assignFixedCharges computes it
     *
     * The charge of a shell goes to its atom, a second charge to its atom
     * and the charge of a virtual site to the particles it is constructed
     * from. This is possible only if the weights of the sites with charge
     * do not depend on the positions, see vsiteLinearWeights, and those
     * sites are not constructed from other sites.
     * \param[in]  pd       Force field information
     * \param[in]  top      The topology of this compound
     * \param[out] assigned The parts of the fixed charges, in no particular
     *                      order, may be nullptr
     * \return whether it is possible. Without FixedCharges::Atom true and
     *         nothing is assigned.
     */
    bool sqeAssigned(const ForceField         *pd,
                     const Topology           *top,
                     std::vector<SqeAssigned> *assigned) const;

    /*! \brief Set only the fixed charges and the second charges of the
     * particles from the force field, when the GPU generates the others
     * \param[inout] atoms The particles
     */
    void updateFixedCharges(std::vector<ActAtom> *atoms);

private:
    /*! \brief Write debug information
     * \param[in] msg_handler To write to
     * \param[in] atoms       Information about the atoms
     */
    void dump(MsgHandler                 *msg_handler,
              const std::vector<ActAtom> *atoms) const;
    
    //! Status of the algorithm
    eQgen                            eQGEN_       = eQgen::OK;
    //! Total charge
    int                              qtotal_      = 0;
    //! Whether or not shells are present
    gmx_bool                         bHaveShell_  = false;
    //! Whether the fixed charges are assigned to the atoms, see FixedCharges::Atom
    bool                             perAtom_     = false;
    //! For each ACM particle the fixed charge assigned to it, see assignFixedCharges
    std::vector<double>              qAssigned_;
    /*! The other particles that hold fixed charge after assignFixedCharges,
     * and that charge
     */
    std::vector<std::pair<size_t, double>> qExternal_;
    //! The charge type used in the force field
    ChargeDistributionType           ChargeDistributionType_  = ChargeDistributionType::Point;
    //! Number of particles in the compound
    size_t                           natom_       = 0;
    //! Atomic number for each of the atoms
    std::vector<int>                 atomicNumber_;
    //! Parameters for EEM algorithm, chi is electronegativity
    std::vector<double>              chi0_;
    //! Parameters for EEM algorithm, eta is atomic hardness
    std::vector<double>              eta_;
    //! Right/hand side in the matrix equation
    std::vector<double>              rhs_;
    //! Atomic coordinates
    std::vector<gmx::RVec>           x_;
    //! Store ids locally, first for charge distristribution
    std::vector<const ForceFieldParameter *> qdist_id_;
    //! Store parameters locally, first for charges
    std::vector<const ForceFieldParameter *> charge_;
    //! Store ids locally, second for EEM and bond charge corrections
    std::vector<const ForceFieldParameterMap *> acm_id_;
    //! Store bcc paramas
    std::vector<const ForceFieldParameterMap *> bcc_;
    //! Factor to multiply delta chi by ( 1 or -1 )
    std::vector<double>                   dchi_factor_;
    //! The atoms/shells to optimize charges for
    std::vector<int>                 nonFixed_;
    //! The atoms/shells not to optimize charges for
    std::vector<int>                 fixed_;
    /*! The atom of each second charge, see ParticleType::chargeVS. The
     * second charges are fixed, they are stored after the atoms.
     */
    std::vector<size_t>              parentVS_;
    //! The particle type of each second charge
    std::vector<const ParticleType *> typeVS_;
    //! The row number for each of the atoms
    std::vector<int>                 row_;
    //! The atomic charges
    std::vector<double>              q_;
    //! The distribution widths
    std::vector<double>              zeta_;
    //! The Coulomb matrix
    std::vector<std::vector<double>> Jcc_;
    
    /*! \brief Re-read the EEM parameters from the FF
     *
     * Update the parameters for the Alexandria Charge model.
     * This includes, chi, eta, zeta. In case a split charge
     * equilibration algorithm is used also the bond charge
     * correction parameters will be updated.
     */
    void updateParameters();
    
    /*! \brief Compute Coulomb interaction
     * \param[in] xI       Coordinates for atom I
     * \param[in] xJ       Coordinates for atom J
     * \param[in] zetaI    zeta for atom I
     * \param[in] zetaJ    zeta for atom J
     * \param[in] rowI     row for atom I
     * \param[in] rowJ     row for atom J
     * \return the coulomb interaction
     */
    double calcJ(const rvec xI, 
                 const rvec xJ,
                 double     zetaI,
                 double     zetaJ,
                 int        rowI,
                 int        rowJ);
    
    /*! \brief Store the atoms in their destination structure
     * \param[inout] atoms The array with atom properties
     */
    void copyChargesToAtoms(std::vector<ActAtom> *atoms);

    
    /*! \brief Compute the Jcc matrix
     *
     * The diagonal is filled with the atomic hardness values. The
     * off-diagonal elements are half the Coulomb interaction between
     * unit charges on the two atoms, and the matrix is symmetric. The
     * charges follow from the chemical potential
     * chi_i + eta_i q_i + sum_l Jcc_il q_l, see the manual (Charge
     * Equilibration, Eq. eem_j and eem_mu). The interaction between
     * the atoms therefore has half the weight it has in the original
     * EEM and in the electrostatic energy. The parameters of all
     * models are trained with this definition, which is why the factor
     * must stay. The interaction with fixed charges in calcRhs has the
     * same factor.
     */
    void calcJcc();
    
    /*! \brief Compute shell potential at atom position
     * This takes into account all the shells in the molecule.
     * \param[in] msg_handler For debug output
     * \param[in] top_ndx     Atom number
     * \param[in] atoms       Atom information
     * \return The potential
     */
    double calcJcs(MsgHandler                 *msg_handler,
                   int                         top_ndx,
                   const std::vector<ActAtom> &atoms);
    
    /*! \brief Solve the matrix equation to determine charges
     * \param[in] msg_handler For debug output and info
     * If something goes wrong, eQGEN_ will be set.
     */
    void solveEEM(MsgHandler *msg_handler);
    
    /*! \brief Perform the split charge equilibration algorithm
     *
     * \param[in] msg_handler For debug output and info
     * \param[in] bonds       List of bonds in the compound
     * If something goes wrong, eQGEN_ will be set.
     */
    void solveSQE(MsgHandler              *msg_handler,
                  const std::vector<Bond> &bonds);
    
    /*! \brief Assign the fixed charges to the atoms, for FixedCharges::Atom
     *
     * A second charge goes to its atom, the charge of a shell to the
     * particle it belongs to and that of a virtual site to the particles
     * it is constructed from, with the weights of vsiteWeights. What ends
     * up on an ACM particle is stored in qAssigned_. The rest, on atoms
     * with a fixed charge or on virtual sites that the topology does not
     * tell about, is in qExternal_.
     * \param[in] atoms Atom information
     * \param[in] x     The coordinates
     * \param[in] top   The topology with the virtual sites, may be nullptr
     */
    void assignFixedCharges(const std::vector<ActAtom>   &atoms,
                            const std::vector<gmx::RVec> &x,
                            const Topology               *top);

    /*! \brief update the positions
     * \param[in] msg_handler For error messages
     * \param[in] x The new coordinates
     */        
    void updatePositions(MsgHandler                   *msg_handler,
                         const std::vector<gmx::RVec> &x);
    
    /*! \brief Compute the right/hand side of the matrix equation
     * \param[in] msg_handler For debug output
     * \param[in] atoms       Atom information
     */
    void calcRhs(MsgHandler                 *msg_handler,
                 const std::vector<ActAtom> &atoms);
};
}
#endif
