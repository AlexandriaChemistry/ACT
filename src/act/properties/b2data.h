/*
 * This source file is part of the Alexandria Chemistry Toolkit.
 *
 * Copyright (C) 2024-2026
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
#ifndef ACT_ALEXANDRIA_B2DATA_H
#define ACT_ALEXANDRIA_B2DATA_H

#include <cstddef>
#include <limits>
#include <string>
#include <vector>

#include "act/basics/msg_handler.h"
#include "act/utility/communicationrecord.h"
#include "gromacs/fileio/oenv.h"
#include "gromacs/math/vectypes.h"

namespace alexandria
{

/*! \brief Terms of the temperature derivatives for structures that change with the temperature
 *
 * For monomers with a distribution of structures that depends on the
 * temperature, such as ring polymers, given by variables in which the
 * weight is \f$e^{-S(\beta)}\f$ and in which the energy u of a dimer
 * changes with beta as well. For ring polymers these are the centroids
 * and the distances of the beads to them divided by the square root of
 * beta. With the Mayer function \f$f = e^{-\beta u}-1\f$, the derivatives
 * of its average are
 * \f[ \frac{d\langle f\rangle}{d\beta} = \langle f'\rangle - \langle f\,\delta S'\rangle \f]
 * \f[ \frac{d^2\langle f\rangle}{d\beta^2} = \langle f''\rangle - 2\langle f'\delta S'\rangle
 *    - \langle f\,\delta S''\rangle + \langle f\,[(\delta S')^2 - \langle(\delta S')^2\rangle]\rangle \f]
 * where \f$\delta\f$ denotes the difference from the average, and the
 * derivatives of f are at fixed variables, with
 * \f$f' = -e^{-\beta u}\Phi'\f$ and \f$f'' = e^{-\beta u}(\Phi'^2-\Phi'')\f$
 * for \f$\Phi = \beta u\f$. Each vector has one element for each dimer.
 */
struct StructureDerivatives
{
    //! \f$\delta S'\f$, the energy estimator of the structures minus its average, see RingPolymer::energy
    std::vector<double> efluct;
    //! \f$\beta\,du/d\beta\f$, such that \f$\Phi' = u + \beta\,du/d\beta\f$, may be empty for zero
    std::vector<double> ubeta;
    //! \f$\Phi''\f$, may be empty, then the second derivative is not complete
    std::vector<double> phi2;
    //! \f$\delta S'' - [(\delta S')^2 - \langle(\delta S')^2\rangle]\f$, with phi2
    std::vector<double> chi;
};

/*! Temporary arrays for weighted properties.
 * For the two dimensional arrays, the first is the temperature index
 */
class B2Data
{
private:
    //! The sums of each distance and temperature, see sum
    enum Sum
    {
        //! Mayer function
        sumU12,
        //! Squared forces on the two compounds
        sumF0, sumF1,
        //! Squared torque components on the first compound
        sumT0,
        //! Squared torque components on the second compound
        sumT1 = sumT0 + DIM,
        //! The weights
        sumN  = sumT1 + DIM,
        //! Number of sums without the derivatives
        nSum,
        /*! With the temperature derivatives, see the constructor: the energy
         * U times the terms of sumU12 to sumT1+ZZ, of which that of the Mayer
         * function is the Boltzmann factor g, and U squared times them
         */
        sumUg  = nSum,
        sumU2g = sumUg + sumN,
        //! Number of sums with the derivatives
        nSumDerivatives = sumU2g + sumN
    };
    //! Whether the sums of the temperature derivatives are kept
    bool                                derivatives_ = false;
    //! Number of sums of a distance, nSum or nSumDerivatives
    size_t                              nsum_        = nSum;
    /*! All sums. Those of a distance are contiguous, with the temperatures
     * of each sum in the inner loop, such that adding the dimers of a range
     * of distances accesses a contiguous range of memory, and the loops over
     * the temperatures can be vectorized.
     */
    std::vector<double>                 sums_;
    //! Number of distances
    size_t                              nbins_;
    //! 1/(kB T) of each temperature, zero for a temperature of zero
    std::vector<double>                 beta_;
    //! Whether all temperatures are larger than zero
    bool                                allFinite_ = true;
    /*! Distance between the sums of consecutive terms of a distance, the
     * number of temperatures rounded up to a multiple of the explicit SIMD
     * width, such that the sums of all temperatures can be added to with it
     */
    size_t                              tstride_   = 0;
    //! beta_ followed by zeros up to tstride_, for the explicit SIMD
    std::vector<double>                 betaPadded_;
    //! Boltzmann factors of one dimer at all temperatures, kept to use the memory again
    std::vector<double>                 g_;

    /*! \brief A sum
     * \param[in] j     Distance index
     * \param[in] iTemp Temperature index
     * \param[in] k     The sum, see Sum
     * \return the sum
     */
    double &sum(size_t j, size_t iTemp, int k)
    {
        return sums_[(j*nsum_ + k)*tstride_ + iTemp];
    }
    //! Mayer functions
    std::vector<std::vector<double>>    mayer_;
    //! Distance scale
    std::vector<double>                 dist_;
    //! Copy of temperature array
    std::vector<double>                 temperatures_;
    //! Dimers with a lower energy are treated as overlapping atoms
    double                              eMin_;
    //! Number of dimers added
    double                              nDimer_   = 0;
    //! Number of dimers with an energy below eMin_
    double                              nOverlap_ = 0;
    //! The data of the dimers of one orientation, see addOrientation
    struct Orientation
    {
        //! Energy of each dimer
        std::vector<double>    energy;
        //! Weight of each dimer
        std::vector<double>    weight;
        //! Squared force on each molecule of each dimer
        std::vector<double>    force2[2];
        //! Torque on each molecule of each dimer
        std::vector<gmx::RVec> torque[2];
        //! Terms of the structures of each dimer, may be empty, see addOrientation
        StructureDerivatives   structure;
    };
    //! Number of orientations kept before they are added to the sums, see flush
    static constexpr size_t             maxPending_ = 32;
    //! Orientations not yet in the sums, the first npending_, kept to use the memory again
    std::vector<Orientation>            pending_;
    //! Number of orientations not yet in the sums
    size_t                              npending_ = 0;

    /*! \brief Add a range of the dimers of one orientation to the sums
     * At all temperatures, see addOrientation.
     * \param[in] o     The orientation
     * \param[in] index Distance index of each dimer, if nullptr the index
     *                  of the dimer
     * \param[in] i0    The first dimer
     * \param[in] i1    One past the last dimer
     */
    void addRange(const Orientation &o, const size_t *index, size_t i0, size_t i1);

    /*! \brief Add the terms of one dimer to the sums of its distance
     * \param[in]    o      The orientation
     * \param[in]    ii     The dimer
     * \param[in]    w      Its weight
     * \param[in]    g      Its Boltzmann factors, one for each temperature
     * \param[inout] s      The first sum of its distance, see sum
     * \param[in]    stride Distance between the sums of a temperature
     * \param[in]    nT     Number of temperatures
     */
    void addTerms(const Orientation &o, size_t ii, double w, const double *g,
                  double *s, size_t stride, size_t nT);

    /*! \brief Add the pending orientations to the sums
     * In blocks of distances, see the implementation, with the same
     * sums as adding each orientation when it is given. Called before
     * the sums are used.
     */
    void flush();

    /*! \brief Apply a function to all sums, always in the same order
     * \param[in] func Function that takes a reference to a sum
     */
    template<typename Func>
    void forEachSum(Func func);
public:
    /*! \brief Constructor
     * \param[in] nbins        Number of bins
     * \param[in] temperatures Ts at which to compute the second virial
     * \param[in] eMin         Dimers with a lower energy are treated as
     *                         overlapping atoms, see addOrientation
     * \param[in] derivatives  Whether to keep the sums of the energies
     *                         times the terms, for the temperature
     *                         derivatives, see integrateDerivatives
     */
    B2Data(int                        nbins,
           const std::vector<double> &temperatures,
           double                     eMin        = -std::numeric_limits<double>::infinity(),
           bool                       derivatives = false);

    //! \return whether the sums of the temperature derivatives are kept
    bool derivatives() const { return derivatives_; }

    //! \return the number of dimers added with addOrientation
    double nDimer() const { return nDimer_; }

    //! \return the number of dimers with an energy below eMin
    double nOverlap() const { return nOverlap_; }

    /*! \brief Dump some info using a MsgHandler
     * \param[in] msghandler The message handler
     */
    void dump(MsgHandler *msghandler);

    /*! \brief Add the sums of all processes on the master
     * All processes have to call this. The sums are added with a
     * reduction, the order of the additions depends on the MPI library.
     * \param[in] cr Communication information
     */
    void aggregate(CommunicationRecord *cr);

    /*! \brief Add the sums of other data
     * For the same distances and temperatures, as when the dimers of the
     * other data had been added to this.
     * \param[inout] other The other data, its pending orientations are added to its sums
     * \throws gmx::InternalError if the distances or temperatures differ
     */
    void add(B2Data *other);

    //! \return the distances, -1 for those without dimers
    const std::vector<double> &distances() const { return dist_; }

    /*! \brief Set the distances
     * Otherwise they are those of the dimers that were added. A process
     * that adds no dimers itself has to set them before aggregate.
     * \param[in] dist The distance of each bin
     * \throws gmx::InternalError if the number of distances is wrong
     */
    void setDistances(const std::vector<double> &dist);

    /*! \brief The Mayer function at a temperature, after integrate
     * \param[in] iTemp Temperature index
     * \return the Mayer function at each distance
     */
    const std::vector<double> &mayer(size_t iTemp) const { return mayer_[iTemp]; }

    /*! \brief Add one data point.
     * Adds all values times the weight, and the weight to the internal
     * counter, such that the averages are weighted.
     * \param[in] iTemp    Temperature index
     * \param[in] index    Distance index
     * \param[in] dist     The distance between molecules
     * \param[in] exp_U12  Exp of the energy
     * \param[in] exp_F0   Exp weighted Force on molecule 0
     * \param[in] exp_F1   Exp weighted Force on molecule 1
     * \param[in] exp_tau0 Exp weighted Torque on molecule 0
     * \param[in] exp_tau1 Exp weighted Torque on molecule 1
     * \param[in] weight   Weight of the orientation, see DimerGenerator
     */
    void addData(size_t iTemp, size_t index, double dist,
                 double exp_U12, double exp_F0, double exp_F1,
                 const gmx::RVec exp_tau0, const gmx::RVec exp_tau1,
                 double weight = 1);

    /*! \brief Add the dimers of one orientation at all temperatures.
     * Gives the same sums as addData for each dimer and temperature, with
     * the Boltzmann factor g = exp(-beta U) of the energy U of each dimer,
     * g-1 as Mayer function, g times the squared forces and g times the
     * squared torque components, see Gray and Gubbins Eqns. 3.261, 3.272
     * and 3.282. Temperatures of zero are skipped. Dimers with an energy
     * below eMin are treated as overlapping atoms, with g = 0 as for a
     * strong repulsion, since their energy is not physical. Otherwise the
     * Boltzmann factor can overflow and make the second virial infinite.
     * If the dimers are in the order of their distance indices, the
     * orientation is kept and added to the sums together with the next
     * ones, which is faster, see flush.
     * \param[in] index  Distance index of each dimer
     * \param[in] dist   Distance between the molecules of each dimer
     * \param[in] energy Energy of each dimer
     * \param[in] force2 Squared force on each molecule of each dimer
     * \param[in] torque Torque on each molecule of each dimer
     * \param[in] weight Weight of each dimer, see DimerGenerator
     * \param[in] structure For monomers with a distribution of structures
     *                   that depends on the temperature, the terms of the
     *                   derivatives, see StructureDerivatives. They are
     *                   added to the sums of the derivatives of the Mayer
     *                   function, such that integrateDerivatives gives the
     *                   derivatives of the classical second virial with the
     *                   change of the structures. Without its phi2 and chi
     *                   the second derivative is not complete. Only with
     *                   derivatives, may be nullptr.
     */
    void addOrientation(const std::vector<size_t>    &index,
                        const std::vector<double>    &dist,
                        const std::vector<double>    &energy,
                        const std::vector<double>     force2[2],
                        const std::vector<gmx::RVec>  torque[2],
                        const std::vector<double>    &weight,
                        const StructureDerivatives   *structure = nullptr);

    /*! \brief Do the integration of the exponent weight functions
     * Compute classical B2 and quantum correction. The bins hold equidistant
     * distances, starting at the shortest distance of the dimers. Below it
     * the Mayer function is assumed to be -1, which gives a hard core
     * contribution to the classical B2.
     * \param[in]  msghandler For debugging
     * \param[in]  iTemp      Temperature index
     * \param[in]  beta       Boltzmann factor
     * \param[in]  mass       The atomic masses
     * \param[in]  inertia    Moments of inertia of the two compounds
     * \param[out] Bclass     Classical B2
     * \param[out] BqmForce   Force contribution to B2 (first order only)
     * \param[out] BqmTorque1 Contribution due to torque on compound 1
     * \param[out] BqmTorque2 Contribution due to torque on compound 2
     */
    void integrate(MsgHandler                   *msghandler,
                   int                           iTemp,
                   double                        beta,
                   const std::vector<double>    &mass,
                   const std::vector<gmx::RVec> &inertia,
                   double                       *Bclass,
                   double                       *BqmForce,
                   double                       *BqmTorque1,
                   double                       *BqmTorque2);

    //! The terms of the second virial, see integrate
    struct Terms
    {
        double classical = 0;
        double force     = 0;
        double torque1   = 0;
        double torque2   = 0;
    };

    /*! \brief The first and second temperature derivatives of the terms of integrate
     * From the same dimers, at the same temperature: the derivative of
     * the Boltzmann factor g = exp(-beta U) with respect to beta is -U g,
     * so the derivatives of the averages of g - 1, g F^2 and g tau^2 are
     * those of U g and U^2 g times them, see the constructor. The quantum
     * corrections are proportional to beta^3. Below the shortest distance
     * the Mayer function is -1 at all temperatures, which adds nothing.
     * The dimers added with addData have no energy and add nothing to the
     * derivatives.
     * \param[in]  msghandler For errors
     * \param[in]  iTemp      Temperature index
     * \param[in]  mass       The masses, as for integrate
     * \param[in]  inertia    The moments of inertia, as for integrate
     * \param[out] first      dB/dT of each term, in the units of integrate per K
     * \param[out] second     d^2B/dT^2 of each term, per K^2
     * \throws gmx::InternalError if the derivatives are not kept
     */
    void integrateDerivatives(MsgHandler                   *msghandler,
                              int                           iTemp,
                              const std::vector<double>    &mass,
                              const std::vector<gmx::RVec> &inertia,
                              Terms                        *first,
                              Terms                        *second);

    /*! \brief The Mayer function at the shortest distance, see integrate
     * Below that distance it is taken as -1.
     * \param[in] iTemp Temperature index
     * \return the Mayer function, -1 if it has not been computed
     */
    double mayerAtShortestDistance(size_t iTemp) const
    {
        return (iTemp < mayer_.size() && !mayer_[iTemp].empty()) ? mayer_[iTemp][0] : -1.0;
    }

    /*! \brief Generate plot with Mayer functions for all temperatures
     * \param[in] fmayer The output file name
     * \param[in] oenv   GROMACS output environment
     */
    /*! \brief Plot the potential of mean force along the distance, see plotPotentialOfMeanForce
     * Call it after integrate has been called for all temperatures.
     * \param[in] file The output file name
     * \param[in] oenv GROMACS output environment
     */
    void plotPmf(const std::string &file,
                 gmx_output_env_t  *oenv) const;

    void plotMayer(const char                *fmayer,
                   gmx_output_env_t          *oenv);
};

/*! \brief Plot the potential of mean force along the distance between two compounds
 *
 * The Mayer function f at a distance is the average over the orientations,
 * and for flexible compounds over their structures, of the Boltzmann factor
 * of the interaction energy minus one. The potential of mean force is
 * \f[ W(r) = -k_B T \ln\left(1 + f(r)\right) \f]
 * The distances at which the atoms overlap in nearly all dimers at one of
 * the temperatures, where 1 + f is below 1e-12 and W above 27 k_B T, are
 * left out, since f is not known more precisely.
 * \param[in] file         The output file name, nothing is written if empty
 * \param[in] oenv         GROMACS output environment
 * \param[in] temperatures The temperatures
 * \param[in] dist         The distances in nm
 * \param[in] mayer        The Mayer function at each temperature and distance
 * \param[in] mayerError   Its standard error, empty if not known. The standard
 *                         error of W is then written next to it.
 */
void plotPotentialOfMeanForce(const std::string                      &file,
                              gmx_output_env_t                       *oenv,
                              const std::vector<double>              &temperatures,
                              const std::vector<double>              &dist,
                              const std::vector<std::vector<double>> &mayer,
                              const std::vector<std::vector<double>> &mayerError);

} // namespace

#endif
