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
 * \author Julian Marrades <julian@marrad.es>
 */

#ifndef ACT_MOLHANDLER_H
#define ACT_MOLHANDLER_H

#include <functional>
#include <map>
#include <string>
#include <vector>

#include "act/basics/interactiontype.h"
#include "act/forcefield/forcefield.h"
#include "act/forces/forcecomputer.h"
#include "act/qgen/qgen_resp.h"
#include "act/topology/actatom.h"
#include "act/topology/coords_energy.h"
#include "act/utility/regression.h"
#include "confighandler.h"
#include "gromacs/math/vectypes.h"

namespace alexandria
{

class ACTMol;

//! \brief enum to distinguish result of minimizer
enum class eMinimizeStatus {
    OK, TooManySteps, Solver, NoMinimum, Constraints
};

/*! \brief The motion of the particles in a normal mode
 *
 * The displacements of the atoms are normalized such that the sum of their
 * squares is one, as quantum chemistry programs print them. With l the
 * normalized eigenvector of the mass weighted Hessian, the displacement of
 * atom i is sqrt(mu) l_i/sqrt(m_i), where the reduced mass mu is
 * 1/sum_i(l_i^2/m_i). Note that for a diatomic molecule this is
 * (m1+m2) m1 m2/(m1^2+m2^2) and not m1 m2/(m1+m2).
 */
struct NormalMode
{
    //! Displacement of each particle. Shells and virtual sites move with their atoms.
    std::vector<gmx::RVec> displacement;
    //! The reduced mass (g/mol)
    double                 reducedMass = 0;
};

/*! \brief Convert enum to string
 * \param[in] e The minimizer status
 * \return the string corresponding to the status
 */
const std::string &eMinimizeStatusToString(eMinimizeStatus e);

/*! \brief Whether a minimization stopped without converging, after which
 * the structure with the lowest energy found can still be used
 * \param[in] e The minimizer status
 * \return true for too many steps or no minimum
 */
inline bool minimizationDidNotConverge(eMinimizeStatus e)
{
    return eMinimizeStatus::TooManySteps == e || eMinimizeStatus::NoMinimum == e;
}

/*! \brief Whether the structure of a minimization can be used as a minimum
 * Without convergence the minimizer may not find a lower energy, close to
 * a minimum because the energy cannot decrease within its precision,
 * which for practical purposes is usually good enough.
 * \param[in] e The minimizer status
 * \return true for OK or no lower minimum
 */
inline bool minimumUsable(eMinimizeStatus e)
{
    return eMinimizeStatus::OK == e || eMinimizeStatus::NoMinimum == e;
}

/*! \brief Describe the result of a minimization
 * \param[in] e      The minimizer status
 * \param[in] energy The potential energy of the structure found
 * \return the status, with the energy if no lower minimum was found
 */
std::string minimizeStatusMessage(eMinimizeStatus e, double energy);

/*! \brief What a program gets from a simulation while it runs, see MolHandler::simulate
 *
 * For a program that uses the simulation as a library and wants the
 * energies and the coordinates themselves instead of files. Each function
 * may be empty. A function that returns false ends the simulation after
 * the step it was called for.
 */
struct SimulationObserver
{
    /*! \brief Called each time the energies are due, see SimulationConfigHandler::nstener
     * With the step, the time in ps, the temperature in K, the kinetic
     * energy in kJ/mol and the potential energy by term in kJ/mol.
     */
    std::function<bool(int, double, double, double, const std::map<InteractionType, double> &)> energies;
    /*! \brief Called each time the coordinates are due, see SimulationConfigHandler::nstxout
     * With the step, the time in ps and the positions of all particles in nm.
     */
    std::function<bool(int, double, const std::vector<gmx::RVec> &)>                           coordinates;
};

/*! \brief Handles molecules by performing algorithms on them
 * For example, energy minimization and hessian computation.
 * This class can access private members of ACTMol as it is a friend class
 */
class MolHandler
{
public:

    /*! \brief Compute the second derivative matrix of the potential energy
     *
     * \param[in]  pd          Pointer to force field structure
     * \param[in]  topology   Topology of the molecule to get the hessian for
     * \param[in]  forceComp  Force Computer utility
     * \param[inout] coords   Atomic coordinates to operate on
     * \param[in]  atomIndex  Vector containing the indices of the real 
     *                        atoms, not shells or vsites.
     *                        \todo Create another method without this argument, then
     *                        get it and call this one
     * \param[out] hessian    MatrixWrapper object that must be pre-
     *                        allocated to NxN where N = 3*atomIndex.size()
     * \param[out] forceZero  The forces on the atoms in the input structure,
     *                        that is, not on the shells or vsites. Will be cleared
     *                        and overwritten
     * \param[out] energyZero The energies corresponding to the input structure.
     * \param[out] dpdq       Derivative of dipole moment with respect to atomic coordinates,
     *                        element i*DIM+k is the derivative with respect to
     *                        coordinate k of atom atomIndex[i].
     *                        If nullptr it will not be used. This can be used to compute
     *                        infrared intensities from a NMA. See Henschel et al.
     *                        J. Chem. Theory Comput. 16 (2020) 3307-3315.
     */
    void computeHessian(const ForceField                  *pd,
                        const Topology                    *topology,
                        const ForceComputer               *forceComp,
                        std::vector<gmx::RVec>            *coords,
                        const std::vector<int>            &atomIndex,
                        MatrixWrapper                     *hessian,
                        std::vector<double>               *forceZero,
                        std::map<InteractionType, double> *energyZero,
                        std::vector<gmx::RVec>            *dpdq = nullptr) const;

    /*! \brief Compute the Hessian matrix with integer coordinates
     * As the other computeHessian, the displaced coordinates are exact, see
     * coordinate.h, and the coordinates on return are not rounded to real.
     * \param[in]    pd         The force field
     * \param[in]    topology   The topology
     * \param[in]    forceComp  The force computer
     * \param[inout] coords     The coordinates, the shells are relaxed on return
     * \param[in]    atomIndex  The indices of the real atoms
     * \param[out]   hessian    The Hessian, NxN with N = 3*atomIndex.size()
     * \param[out]   forceZero  The forces on the atoms in the input structure
     * \param[out]   energyZero The energies of the input structure
     * \param[out]   dpdq       Derivative of the dipole moment, if not nullptr
     */
    void computeHessian(const ForceField                  *pd,
                        const Topology                    *topology,
                        const ForceComputer               *forceComp,
                        Coordinates                       *coords,
                        const std::vector<int>            &atomIndex,
                        MatrixWrapper                     *hessian,
                        std::vector<double>               *forceZero,
                        std::map<InteractionType, double> *energyZero,
                        std::vector<gmx::RVec>            *dpdq = nullptr) const;

    /*! \brief Perform normal-mode analysis on a molecule.
     * Computes vibrational frequencies and intensities and 
     * optionally prints them.
     *
     * Also prints eigenvalues and eigenvectors of the mass-weighted 
     * hessian matrix to the debug file, if not nullptr.
     * 
     * \param[in]  pd          Pointer to force field structure
     * \param[in]  mol          The molecule to analyze
     * \param[in]  forceComp    Force Computer utility
     * \param[in]  coords       Coordinates for a minimized structure
     * \param[out] frequencies  The normal mode frequencies of the vibrations (in 1/ps)
     * \param[out] intensities  The infrared intensities of the vibrations, the integrated
     *                          absorption coefficients in the double harmonic approximation (in km/mol)
     * \param[out] output       Vector of string to write information such as frequencies to, may be nullptr (default)
     * \param[in]  debugNMA     Will provide excessive printing statements
     * \param[out] modes        The motion of the particles in each mode, in the order
     *                          of the frequencies, may be nullptr (default)
     */
    void nma(const ForceField         *pd,
             const ACTMol             *mol,
             const ForceComputer      *forceComp,
             std::vector<gmx::RVec>   *coords,
             std::vector<double>      *frequencies,
             std::vector<double>      *intensities,
             std::vector<std::string> *output = nullptr,
             bool                      debugNMA = false,
             std::vector<NormalMode>  *modes = nullptr) const;

    /*! \brief
     * The routine will energy minimize the atomic coordinates of a molecule while
     * relaxing the shells. The minimized coordinates will be stored in the 
     * actmol object. If the msForceToler = 0, the value will be derived from the
     * tolerance inside the forceComp, accoring to:
     * toler = 10*forceComp->rmsForce()^2
     *
     * \param[in] msghandler   For output and debugging
     * \param[in] pd           Pointer to force field structure
     * \param[in] topology     The topology
     * \param[in] forceComp    Force Computer utility
     * \param[in] simConfig    Configuration options
     * \param[inout] coords    The coordinates to be minimized, on return
     *                         those with the lowest energy found, also if
     *                         the minimization did not converge
     * \param[out] energies    The energies per interaction type, may be nullptr
     * \param[in] freeze       List of atoms (not shells) that will not be
     *                         moved during the minimization.
     * \return OK if converged, TooManySteps if the maximum number of
     *         iterations was reached, NoMinimum if no lower energy
     *         could be found while the forces are larger than the
     *         tolerance, see minimumUsable
     */
    eMinimizeStatus minimizeCoordinates(MsgHandler                        *msghandler,
                                        const ForceField                  *pd,
                                        const Topology                    *topology,
                                        const ForceComputer               *forceComp,
                                        const SimulationConfigHandler     &simConfig,
                                        std::vector<gmx::RVec>            *coords,
                                        std::map<InteractionType, double> *energies,
                                        const std::vector<int>            &freeze) const;
    /*! \brief
     * The routine will perform a MD simulation of a molecule or multiple
     * molecules, while relaxing shells if present.
     *
     * \param[in] msghandler     MsgHandler
     * \param[in] pd             Pointer to force field structure
     * \param[in] mol            The molecule object (will be modified)
     * \param[in] xmol           The starting coordinates
     * \param[in] forceComp      Force Computer utility
     * \param[in] simConfig      Simulation configuration handler
     * \param[in] trajectoryFile Filename for writing coordinates, nullptr for no file
     * \param[in] energyFile     Filename for writing energies, nullptr for no file
     * \param[in] oenv           GROMACS output environment, not used without energy file
     * \param[in] progressFile   Filename for writing the progress, may be nullptr (default).
     *                           Each time the energies are written, a line with a JSON
     *                           object is added that has the step, the time, the
     *                           temperature and the energies.
     * \param[in] observer       Gets the energies and the coordinates when they are due,
     *                           and can end the simulation, may be nullptr (default)
     *
     * The output files are flushed a few times per second, such that
     * another program can follow the simulation while it runs.
     */
    void simulate(MsgHandler                    *msghandler,
                  const ForceField              *pd,
                  ACTMol                        *mol,
                  const std::vector<gmx::RVec>  &xmol,
                  const ForceComputer           *forceComp,
                  const SimulationConfigHandler &simConfig,
                  const char                    *trajectoryFile,
                  const char                    *energyFile,
                  const gmx_output_env_t        *oenv,
                  const char                    *progressFile = nullptr,
                  const SimulationObserver      *observer = nullptr) const;

    /*! \brief
     * The routine will compute the RMSD between two sets of coordinates
     * for a set of ActAtoms.
     *
     * \param[in]    atoms The atoms
     * \param[in]    xref  The reference coordinate set.
     * \param[inout] xfit  The coordinate set before alignment (input)
     *                     respectively after (output)
     * \return Root mean square atomic deviation of atomic
     *         coordinates after superposition.
     */
    double coordinateRmsd(const std::vector<ActAtom>   &atoms,
                          const std::vector<gmx::RVec> &xref,
                          std::vector<gmx::RVec>       *xfit) const;

};

} // namespace alexandria


#endif // ACT_MOLHANDLER_H
