/*
 * This file is part of the GROMACS molecular simulation package.
 *
 * Copyright (c) 2017,2018,2019,2020,2023 by the GROMACS development team, led by
 * Mark Abraham, David van der Spoel, Berk Hess, and Erik Lindahl,
 * and including many others, as listed in the AUTHORS file in the
 * top-level source directory and at http://www.gromacs.org.
 * Copyright (C) 2026, the Alexandria Chemistry Toolkit developers.
 *
 * GROMACS is free software; you can redistribute it and/or
 * modify it under the terms of the GNU Lesser General Public License
 * as published by the Free Software Foundation; either version 2.1
 * of the License, or (at your option) any later version.
 *
 * GROMACS is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
 * Lesser General Public License for more details.
 *
 * You should have received a copy of the GNU Lesser General Public
 * License along with GROMACS; if not, see
 * http://www.gnu.org/licenses, or write to the Free Software Foundation,
 * Inc., 51 Franklin Street, Fifth Floor, Boston, MA  02110-1301  USA.
 *
 * If you want to redistribute modifications to GROMACS, please
 * consider that scientific software is very special. Version
 * control is crucial - bugs must be traceable. We will be happy to
 * consider code for inclusion in the official distribution, but
 * derived work must not be called official GROMACS. Details are found
 * in the README & COPYING files - if they are missing, get the
 * official version at http://www.gromacs.org.
 *
 * To help us fund GROMACS development, we humbly ask that you cite
 * the research papers on the package. Check out http://www.gromacs.org.
 */
/*! \internal \file
 * \brief
 * Code for computing entropy and heat capacity from eigenvalues
 *
 * \author David van der Spoel <david.vanderspoel@icm.uu.se>
 */
#ifndef ALEXANDRIA_THERMOCHEMISTRY_H
#define ALEXANDRIA_THERMOCHEMISTRY_H

#include <map>
#include <string>
#include <vector>

#include "act/basics/atomization_energy.h"
#include "gromacs/math/vectypes.h"

namespace alexandria
{

class ACTMol;
class MsgHandler;

//! Components of thermochemistry propertis
enum class TCComponent {
    Translation, Rotation, Vibration, Conformation, Total
};

/*! \brief Get name corresponding to TCComponent
 * \param[in] tc The ThermoChemistry component
 * \return string corresponding to tcc
 */
const std::string &tcComponentName(TCComponent tc);

/*! \return map of TCCs and strings
 */
const std::map<TCComponent, std::string> &tccmap();

/*! \brief Thermochemical properties of a molecule in the ideal gas
 * and harmonic approximation, computed from its structure and
 * vibrational frequencies
 */
class ThermoChemistry
{
private:
    //! Zero point energy (kJ/mol)
    double zpe_             = 0;
    //! Enthalpy of formation (kJ/mol)
    double dhForm_          = 0;
    //! Rotational symmetry number used for the rotational entropy
    int    symmetryNumber_  = 1;
    //! Number of rotatable bonds, see numberOfRotatableBonds()
    int    rotatableBonds_  = 0;
    //! Heat capacity at constant volume per component (J/mol K)
    std::map<TCComponent, double> cv_;
    //! Standard entropy per component (J/mol K)
    std::map<TCComponent, double> S0_;
    //! Internal energy per component (kJ/mol), that of the vibrations includes the zero point energy
    std::map<TCComponent, double> E_;

    /*! \brief Compute zero point energy from an array of eigenvalues.
     *
     * This routine computes the zero point energy.
     *
     * \param[in] frequencies  The frequencies in 1/ps
     * \param[in] scale_factor Factor to scale frequencies by before computing cv
     * \return The zero point energy (kJ/mol)
     */
    double zeroPointEnergy(const std::vector<double> &frequencies,
                           double                     scale_factor);
    
    
    /*! \brief Compute properties due to vibrational motion
     *
     * Results for cv, S0 and E are stored in internal variables.
     * The zero point energy is part of the energy at all temperatures.
     * \param[in] msghandler   MsgHandler for output and debugging, may be nullptr
     * \param[in] frequencies  The vibrational frequencies in 1/ps
     * \param[in] temperature  Temperature (K)
     * \param[in] scale_factor Factor to scale frequencies by before computing properties
     */
    void calcVibrationalProperties(MsgHandler                *msghandler,
                                   const std::vector<double> &frequencies,
                                   double                     temperature,
                                   double                     scale_factor);
                                       
    /*! \brief Compute entropy due to translational motion
     *
     * Following the equations in J. W. Ochterski,
     * Thermochemistry in Gaussian, Gaussian, Inc., 2000
     * Pitssburg PA
     *
     * \param[in] mass         Molecular mass (Dalton)
     * \param[in] temperature  Temperature (K)
     * \param[in] pressure     Pressure (bar) at which to compute
     * \returns The translational entropy (J/mol K), zero at zero temperature
     */
    double translationalEntropy(double mass,
                                double temperature,
                                double pressure);

    /*! \brief Compute entropy due to rotational motion
     *
     * Following the equations in J. W. Ochterski,
     * Thermochemistry in Gaussian, Gaussian, Inc., 2000
     * Pitssburg PA
     *
     * \param[in] temperature  Temperature (K)
     * \param[in] natom        Number of atoms, without shells and virtual sites
     * \param[in] linear       TRUE if this is a linear molecule
     * \param[in] theta        The principal moments of inertia (unit of Energy)
     * \param[in] sigma_r      Symmetry factor, should be >= 1
     * \returns The rotational entropy (J/mol K), zero for an atom and at zero temperature
     */
    double rotationalEntropy(double      temperature,
                             int         natom,
                             bool        linear,
                             const rvec &theta,
                             double      sigma_r);
    
public:
    /*! \brief Constructor that computes everything at once
     *
     * At zero temperature there is no entropy or heat capacity, and
     * the internal energy is the zero point energy. An atom has no
     * rotational contributions. The enthalpy of formation follows
     * Ochterski, Thermochemistry in Gaussian (2000): it needs a
     * potential energy relative to the separated atoms, and a
     * temperature for which the enthalpies of the elements are in
     * the table of atomization energies.
     *
     * The normal mode analysis knows one conformation only. The
     * component Conformation of the standard entropy is an empirical
     * correction for the other conformations of a flexible compound,
     * the gas constant for each rotatable bond, see
     * conformationalEntropy(). It is part of the total.
     * \param[in] msghandler   MsgHandler for output and debugging, may be nullptr
     * \param[in] actmol       Molecule info
     * \param[in] coords       The coordinates
     * \param[in] atomenergy   Atomization energies
     * \param[in] frequencies  The vibrational frequencies in 1/ps
     * \param[in] epot         The potential energy for the molecule
     * \param[in] temperature  Temperature (K)
     * \param[in] pressure     Pressure (bar) at which to compute
     * \param[in] scale_factor Factor to scale frequencies by before computing properties
     * \param[in] conformations Whether to add the entropy of the conformations
     */
    ThermoChemistry(MsgHandler                   *msghandler,
                    const alexandria::ACTMol     *actmol,
                    const std::vector<gmx::RVec> &coords,
                    const AtomizationEnergy      &atomenergy,
                    const std::vector<double>    &frequencies,
                    double                        epot,
                    double                        temperature,
                    double                        pressure,
                    double                        scale_factor,
                    bool                          conformations = true);

    //! return the zero point energy
    double ZPE() const { return zpe_; }

    //! return the heat capacity
    double cv(TCComponent tcc) const { return cv_.find(tcc)->second; }
    
    //! return the internal energy, including the zero point energy
    double Einternal(TCComponent tcc) const { return E_.find(tcc)->second; }
    
    //! return the standard entropy
    double S0(TCComponent tcc) const { return S0_.find(tcc)->second; }
    
    //! return the enthalpy of formation
    double DHform() const { return dhForm_; }

    //! return the rotational symmetry number used for the rotational entropy
    int symmetryNumber() const { return symmetryNumber_; }

    //! return the number of rotatable bonds, also if their entropy is not added
    int rotatableBonds() const { return rotatableBonds_; }
};

}

#endif
