.. _sec-properties:
        
*******************************
Predicting Molecular Properties
*******************************

.. index::
   single: molecular properties

The ACT can be used to perform MD simulations of clusters in the gas-phase using the *alexandria simulate* command. This module includes the possibility to perform energy minimizations with the flag *-minimize*.
For simulations employing periodic boundaries the OpenMM package :cite:p:`Eastman2023a` should be used instead. 
For more details about MD simulations, see Section :ref:`sec-simulations`.

Below we describe some of the properties that can be computed using the ACT.

.. _sec-esp:

=======================
Electrostatic Potential
=======================

.. index::
   single: electrostatic potential (ESP)
   see: MEP; electrostatic potential (ESP)

The charge distribution :math:`\rho` of a molecule is determined by the nuclear position of the :math:`N` atoms at positions :math:`\mathbf{x}` and the electron density :math:`n(\mathbf{r})`. The molecular electrostatic potential (MEP) at a point in space :math:`r^\prime` is thus given by

.. math:: \Phi(\mathbf{r}^\prime) = \frac{1}{4\pi\varepsilon_0}\left[\sum_{i=1}^N \frac{z_i}{ \|\mathbf{x}_i-\mathbf{r}^\prime\|} - \int \frac{n(\mathbf{r})}{\|\mathbf{r}-\mathbf{r}^\prime\|}{\mathrm d}r \right]
   :label: phi

where :math:`N` is the number of atoms, :math:`z_i` are the nuclear charges, :math:`\varepsilon_0` is the permittivity of vacuum and integration is over the entire space. The minus sign before the integral is due to the negative charge of electrons. 

Accurate knowledge of the MEP contributes to, for example, the understanding of interactions and function of biological macromolecules in solution :cite:p:`Larsson2012b`. For a molecule in the gas phase, Eqn. :eq:`phi` can be evaluated using density functional theory and wave function quantum chemistry, albeit at a significant computational cost. 
Databases of such calculations for small molecules are available to facilitate reuse :cite:p:`Kriz2023a`. For  large condensed-phase systems, however, it is common to apply classical force fields, where electrons are not taken into account explicitly. Instead, effective partial charges on atoms are used. The electronic degrees of freedom, charge polarization, is sometimes taken into account through induced point dipoles and higher electrostatic moments, or by using a core-shell model :cite:p:`Dick1958a,Jordan1995a,Maaren2001a`. For additional background we refer to some excellent reviews :cite:p:`Dauber-Osguthorpe2019a,Hagler2019a,Jing2019a`.

The MEP can be used as a target in model development in the ACT, however we recommend against that for both fundamental and practical reasons :cite:p:`Hosseini2026a`.

.. index::
   single: gentop; electrostatic potential

To see how well the charges of a force field reproduce the MEP of a compound, *alexandria gentop* compares the two at the points for which the molprop file has the potential from quantum chemistry::

    alexandria gentop -ff actff.xml -charges molprop.xml -db ethanol -esp esp.json

The compound is read from the molprop file, with *-db* or with a selection file (*-sel*), since a structure file has no potential. The file *esp.json* has for each compound its particles and, for each calculation that has a potential, the coordinates of all particles with the shells relaxed, the points, and the potential of the quantum chemistry (*qm*) and of the force field (*act*) at each point in kJ/mol e, with the root mean square difference and the mean signed error. The :ref:`molprop workspace of ACT-GUI <sec-gui-potential>` draws these potentials on a surface around the compound.

=====================
Electrostatic Moments
=====================

.. index::
   single: multipole moments
   single: dipole moment
   single: quadrupole moment

If point :math:`{\bf r}^\prime` in Eqn. :eq:`phi` is outside the distribution of electron
density and :math:`{\bf r}^\prime >> {\bf r}`, the electrostatic potential can be evaluated through the  
Taylor expansion of :math:`|{\bf r}-{\bf r}^\prime|^{-1}`  :cite:p:`Berendsen2007a`:

.. math:: \frac{1}{|{\bf r^\prime}-{\bf r}|} \approx \frac{1}{r} + \left({\bf \hat r} \cdot
   {\bf r} \right)\frac{1}{r^2} + \frac{1}{2} \left[3\left({\bf \hat r} \cdot
   {\bf r} \right)^2 - r^{2}{\mathrm \bf I}\right]\frac{1}{ r^3} + \cdots
   :label: Rexpansion

where :math:`{\bf \hat r} = {\bf r}^\prime/r` and :math:`{\mathrm \bf I}` is the
identity matrix. By inserting Eqn. :eq:`Rexpansion` into Eqn. :eq:`phi`, we get

.. math:: \Phi({\bf r}^\prime) \approx \frac{1}{4 \pi \epsilon_0} { \frac{Q}{r}
   + \frac{{\bf \mu_0}}{r^2} + \frac{\boldsymbol{\Theta_0} }{r^3} + \cdots}

:math:`Q` is the monopole moment, sometimes called the zeroth
moment of the molecular electron density.  In principle this is the total charge of the molecule. In what follows we combine both the atomic cores and the electron density into :math:`n(r)`. Then, :math:`Q` is given by

.. math:: Q = \int n(\mathbf{r}) d {\bf r}  

:math:`{\bf \mu_0}` is the vector of the permanent dipole moment, which measures 
the polarity of the molecular electron density. :math:`{\bf \mu_0}` is given by

.. math:: {\bf \mu_0} = \int n(\mathbf{r}) \left({\bf \hat r} \cdot {\bf r}\right) d {\bf r} 

:math:`\boldsymbol{\Theta_0}` is the tensor of the permanent quadrupole moment,  which exhibits 
the deviation of the distribution of the molecular electron density
from spherical symmetry. :math:`\boldsymbol{\Theta_0}` is given by

.. math:: \boldsymbol{\Theta_0} = \frac{1}{2}\int n(\mathbf{r}) \left[3\left({\bf \hat r}
   \cdot {\bf r}\right)^2 - r^2 {\mathrm \bf I} \right] d {\bf r} 

The quadrupole tensor can be written as a traceless :math:`3 \times 3` matrix 
in the Cartesian coordinate if one writes :math:`\left({\bf \hat r} \cdot
{\bf r} \right)^2` as:

.. math:: \left({\bf \hat r} \cdot {\bf r} \right)^2 = {\bf \hat r} \cdot \left({\bf r} {\bf r} \right) \cdot {\bf \hat r}

where :math:`{\bf rr}` is the outer product of vector :math:`{\bf r}` with itself. This
results in a matrix that can be written in terms of the Cartesian 
components of the vector :math:`{\bf r}` as follows:

.. math:: {\bf rr} = 
   \left[\begin{array}{cccc}
   x^2 & xy   & zx \\
   yx  &  y^2 & yz \\
   zx  &  zy   & z^2 \\
   \end{array}\right]

Finally, we get

.. math:: \begin{align}
   \frac{1}{2} \left[3\left({\bf \hat r} \cdot
   {\bf r} \right)^2 - r^{2} {\mathrm \bf I}\right] = {\bf \hat r} \cdot
   \frac{1}{2}\left[\begin{array}{cccc}
   3x^2- r^2 & 3xy   & 3zx \\
   3yx  &  3y^2- r^2 & 3yz \\
   3zx  &  3zy   & 3z^2- r^2 \\
   \end{array}\right]
   \cdot
   {\bf \hat r} 
   \end{align}

This is the traceless quadrupole in the definition of Buckingham, which ACT computes
relative to the center of the nuclear charge and compares to the reference quadrupole in a
molecular property file. Quantum chemistry programs may print another traceless tensor:
the "Traceless Quadrupole moment" in a Gaussian log file is
:math:`{\bf Q} - \frac{1}{3}{\rm Tr}({\bf Q}){\mathrm \bf I}` with
:math:`{\bf Q} = \int n(\mathbf{r})\,{\bf rr}\, d{\bf r}`,
which is two thirds of :math:`\boldsymbol{\Theta_0}`. Such values have to be multiplied
by 3/2 when a molecular property file is made.
For water, for instance, the largest component is 2.63 Buckingham in experiment
and 1.79 Buckingham in the other form.

==============
Polarizability
==============

.. index::
   single: polarizability; molecular
   single: hyperpolarizability
   single: polarizability; anisotropy

The shape of the molecular electron density changes when it interacts with an external electric
field; hence, the total energy of the molecule
changes. The static response of a molecule to a homogeneous external
electric field, (:math:`\bf F`), can be studied by expanding its energy in a
Taylor series  :cite:p:`Jensen2007a,Calaminici1998a`: 

.. math:: E \left( {\bf F} \right) = E\left({\bf 0}\right) + \frac{\partial E}{\partial {\bf F}}\biggm\lvert_{{\bf F}=0}
   {\bf F} + \frac{1}{2}
   \frac{\partial^2E}{\partial {\bf F}^2 }\biggm\lvert_{{\bf F}=0}
   {\bf F}^2 + \frac{1}{6}
   \frac{\partial^3E}{\partial {\bf F}^3 }\biggm\lvert_{{\bf F}=0}
   {\bf F}^3 + \cdots

where

.. math:: -\frac{\partial E}{\partial {\bf F}}\biggm\lvert_{{\bf F}=0}  = {\bf \mu_0}

.. math:: - \frac{\partial^2E}{\partial {\bf F}^2}\biggm\lvert_{{\bf F}=0} = {\bf \alpha}

.. math:: - \frac{\partial^3E}{\partial {\bf F}^3}\biggm\lvert_{{\bf F}=0} = {\bf \beta}

where :math:`{\bf \mu_0}` is the vector of permanent dipole moment, :math:`{\bf \alpha}`
is the tensor of polarizability, which is the 
linear part of the response of the molecular electron density 
with respect to the external electric field, and :math:`\boldsymbol{\beta}` is the
first hyperpolarizability  :cite:p:`Jensen2007a`. 

Instead of expanding the energy, we can expand the dipole moment of a molecule in an
external electric field  :cite:p:`Calaminici1998a`, written as

.. math:: \mu = \mu_0 + {\bf \alpha} {\bf F} +
   \frac{1}{2} {\bf \beta} {\bf F}^2 + \cdots

where :math:`{\bf \alpha} {\bf F}` gives the vector of induced dipole
moment, :math:`{\bf \mu_1}`  :cite:p:`Jensen2007a`: 

.. math:: {\bf \mu_1} = {\bf \alpha}{\bf F}

that can be written in matrix form as

.. math:: \left[\begin{array}{c}
   \mu_x \\
   \mu_y \\
   \mu_z \\
   \end{array}
   \right] =
   \left[\begin{array}{cccc}
   \alpha_{xx} & \alpha_{xy} & \alpha_{xz} \\
   \alpha_{yx} & \alpha_{yy} & \alpha_{yz} \\
   \alpha_{zx} &\alpha_{zy}  & \alpha_{zz} \\
   \end{array}
   \right]
   \left[\begin{array}{c}
   F_x\\
   F_y\\
   F_z\\
   \end{array}
   \right]
   :label: matrix2

From the polarizability tensor the polarizability isotropy
:cite:p:`Stone2013a,Calaminici1998a`,

.. math:: \bar \alpha = \frac{\left(\alpha_{xx} + \alpha_{yy} + \alpha_{zz} \right)}{3}

and the polarizability anisotropy  :cite:p:`Stone2013a`, 

.. math:: \Delta \alpha = \sqrt{[(\alpha_{xx} - \alpha_{yy})^2 + (\alpha_{xx} -
   \alpha_{zz})^2 + (\alpha_{yy} - \alpha_{zz})^2 + 6 (\alpha_{xy}^2 +
   \alpha_{xz}^2 + \alpha_{yz}^2)]/2}

can be calculated.

.. _sec-nma:

====================
Normal Mode Analysis
====================

.. index::
   single: normal mode analysis
   single: vibrational frequencies
   single: Hessian

Please note that the text below is largely taken (with permission) from a paper by Henschel *et al.* :cite:p:`Henschel2020a`.

The ACT contains the *alexandria nma* tool that performs a normal mode analysis to determine the vibrational frequencies of a compound.
Vibrational frequencies are required to compute the IR spectra and thermochemistry of molecules. The normal modes of molecular vibrations can be obtained by eigenvalue decomposition of the Hessian matrix, whose elements are the second derivatives of the energy with respect to the atomic coordinates :math:`q`.

.. math:: H_{ij} = \frac{\partial^2E}{\partial q_i \partial q_j}

where :math:`i` and :math:`j` run from :math:`0` to :math:`N-1`, where :math:`N` is the number of atoms in the molecule. If virtual sites :math:`v` are used, for example, to model the :math:`\sigma`-hole for halogen atoms, the energy,
E, depends on the positions of both atoms and virtual sites;
that is, :math:`E= E(q_0,...,q_{N-1},v_0,...,v_{M-1})`, where the positions of the :math:`M`
virtual sites, :math:`v`, in the compound are a function of the atomic
coordinates q. 

The Hessian is computed numerically---the
N atoms are moved independently in all three spatial dimensions,
and the forces are computed. From these forces, the second
derivative of the energy is then evaluated numerically. Note that the positions of the virtual sites are
updated before each force calculation, which means that their influence on the Hessian is taken into account explicitly when computing :math:`H`.

.. _sec-irspectrum:

----------------
Infrared Spectra
----------------

.. index::
   single: infrared spectrum
   single: IR intensities

For the calculation of a full IR spectrum, in addition to the vibrational frequencies, the intensities and the line shapes are required.

In case of the quantum chemical calculations both the eigenfrequencies and the corresponding IR intensities are produced by default when a frequency calculation is requested in, for instance, the Gaussian software :cite:p:`g16`. The frequencies for about 5000 compounds  are available from the Alexandria library :cite:p:`Ghahremanpour2018a` at the B3LYP/aug-cc-pvtz level of theory :cite:p:`Becke1988a,Kendall1992a,Woon1993a,Woon1993b`.Details of the quantum chemical calculations from which the frequencies were obtained have been presented previously :cite:p:`Ghahremanpour2016a,Ghahremanpour2018a`.

For the force field calculations, the intensities :math:`I_{n}` were derived from the transition dipole derivatives:

.. math:: I_{n}=\frac{N_A}{12\epsilon_0 c^2}\sum_{k=1}^{3}\left(\frac{\partial p_{k}}{\partial Q_{n}}\right)^2
   :label: In

where :math:`k` iterates over cartesian dimensions, :math:`p` is the dipole moment of the molecule, :math:`Q_n` the mass-weighted normal coordinate :math:`n`, :math:`N_A` Avogadro's number, :math:`\epsilon_0` the permittivity of vacuum and :math:`c` the speed of light. This is the integrated absorption coefficient of the mode in the double harmonic approximation. It is given in km/mol, the unit that quantum chemistry programs use, such that computed and reference intensities can be compared, in the output of the normal mode analysis as well as in force field training (flag *-fc_inten*, see :ref:`sec-fitness`). A squared dipole derivative of 1 :math:`e^2`/Da corresponds to 974.88 km/mol and one of 1 (D/Å)\ :sup:`2`/Da to 42.256 km/mol. In order to take into account shells and virtual sites :math:`v` we note that

.. math:: p_{k} = p_{k}(q_0,...,q_{N-1},v_0,...,v_{M-1})

and rewrite equation :eq:`In` as:

.. math:: I_{n}=\frac{N_A}{12\epsilon_0 c^2}\sum_{k=1}^{3}\left(\sum_{s}\frac{\partial p_{k}}{\partial q_s}\frac{\partial q_{s}}{\partial Q_{n}}\right)^2

where :math:`s` iterates over the :math:`3N` atomic coordinates.
The derivative of the dipole moment with respect to the atomic coordinates :math:`\displaystyle{\frac{\partial p_{k}}{\partial{q_s}}}` is computed numerically along with the Hessian, with the shells relaxed and the virtual sites constructed for each displaced structure, and the term :math:`\displaystyle{\frac{\partial q_{s}}{\partial Q_{n}}}` is component :math:`s` of the normalized eigenvector :math:`n` of the mass-weighted Hessian divided by the square root of the mass of the atom that coordinate :math:`s` belongs to. For a diatomic molecule with fixed charges :math:`q` and :math:`-q` and reduced mass :math:`\mu` this gives :math:`I = 974.88\,q^2/\mu` km/mol.

As an example, an infrared spectrum can be generated using the OPLS2020 force field :cite:p:`Jorgensen2023a` and a molprop file using::

    alexandria nma -ff OPLS2020 -charges OPLS2020-charges -db ethanol -ir ir-ethanol

yielding the spectrum in :numref:`fig-ethanol`.

.. figure:: ../images/ethanol-irspectrum-opls2020.pdf
   :name: fig-ethanol
   :width: 90%
   
   Simulated infrared vibrational spectrum for ethanol, based on the OPLS2020 force field.

---------------
Thermochemistry
---------------

.. index::
   single: thermochemistry
   single: entropy
   single: heat capacity
   single: partition function

The `Canonical`_ ensemble :math:`Q(N,V,T)` can be used to compute the molecular `Internal`_ energy :math:`E` (:eq:`intE`),
the standard `Entropy`_ :math:`S^o` (:eq:`S0`), and the `Heat-Capacity`_ :math:`C_v` (:eq:`Cv`) at constant volume, using

.. _Canonical: https://en.wikipedia.org/wiki/Canonical_ensemble

.. _Internal: https://en.wikipedia.org/wiki/Internal_energy

.. _Entropy: https://en.wikipedia.org/wiki/Standard_molar_entropy

.. _Heat-Capacity: https://en.wikipedia.org/wiki/Heat_capacity

.. math:: E = RT^2\left(\frac{\partial {\mathrm ln} Q}{\partial T} \right)_{N,V}
   :label: intE

.. math:: S^o = R {\mathrm ln} Q + RT\left(\frac{\partial {\mathrm ln} Q}{\partial T} \right)_{N,V}
   :label: S0

.. math:: C_v = 2RT\left(\frac{\partial {\mathrm ln} Q}{\partial T} \right)_{N,V} + RT^2 \left(\frac{\partial^2 {\mathrm ln} Q}{\partial T^2} \right)_{N,V}
   :label: Cv

where :math:`R` is the ideal gas constant and :math:`T` the absolute temperature. For an ideal 
gas, :math:`Q(N,V,T)` can be decomposed into `Partition-Function`_ of different degrees of freedom: electronic (el), translational (tr), rotational (rot) and vibrational (vib) motions. Therefore, for a molecular ideal gas, :math:`Q(N,V,T)`  can be expressed as:

.. _Partition-Function: https://en.wikipedia.org/wiki/Partition_function_(statistical_mechanics)

.. math:: Q(N,V,T) = \frac{\left(q_{\mathrm el} q_{\mathrm tr} q_{\mathrm rot} q_{\mathrm vib}\right)^N}{N!}
   :label: Partition


The `Rigid-Rotor`_ and the `Quantum-Harmonic-Oscillator`_ can be used to approximate the contribution of the rotational and vibrational motions. The partition function of a rigid rotator is defined as 

.. _Rigid-Rotor: https://en.wikipedia.org/wiki/Rigid_rotor

.. _Quantum-Harmonic-Oscillator: https://en.wikipedia.org/wiki/Quantum_harmonic_oscillator

.. math:: q_{\mathrm rot} = \frac{T}{\sigma \Theta_{\mathrm rot}}

where :math:`\sigma` is the symmetry number, :math:`\Theta_{\mathrm rot}` the rotational temperature defined as 

.. math:: \Theta_{\mathrm rot} = \frac{h^2}{8\pi^2 {\mathrm I} k_{\beta}}

where :math:`{\mathrm I}` is the moment of inertia, :math:`k_{\beta}` the Boltzmann constant, and :math:`h` the Planck constant. The partition function of a quantum harmonic oscillator is defined as 

.. math:: q_{\mathrm vib} = \frac{e^{\frac{-\beta h \nu}{2}}}{1-e^{-\beta h \nu}}

where :math:`\nu` is the vibrational frequency of the oscillator. If we define the vibrational temperature as :math:`\Theta_{\mathrm vib} = \frac{h \nu}{k_{\beta}}`, then we will have 

.. math:: q_{\mathrm vib} = \frac{e^{\frac{\Theta_{\mathrm vib}}{2T}}}{1- e^{\frac{\Theta_{\mathrm vib}}{T}}}

Applying Eqn. :eq:`Partition` to Eqn. :eq:`intE` followed by the multiplication rule in logarithm yields:

.. math:: E = E_{tr} + E_{rot} + E_{vib}

and similarly, 

.. math:: C_v = C_{tr} + C_{rot} + C_{vib}

.. math:: S^o = S_{tr} + S_{rot} + S_{vib}

Thermochemical properties are computed automatically by the *alexandria nma* command. For more details, please see Van der Spoel *et al.*  :cite:p:`Spoel2018a`.

.. _sec-conformational-entropy:

The normal mode analysis knows one conformation of the compound, the minimum that it starts from. A flexible compound has more of them, and its entropy is underestimated, by more for each bond that can rotate. An empirical correction for this :cite:p:`Ghahremanpour2016a` assumes three conformations for each rotatable bond, of which not all are within reach at room temperature, such that :math:`\ln 3` per bond is approximated by one:

.. math:: S_{conf} = R N_{rot}
   :label: Sconf

where :math:`N_{rot}` is the number of rotatable bonds, and

.. math:: S^o = S_{tr} + S_{rot} + S_{vib} + S_{conf}

The program counts the rotatable bonds from the bonds of the compound. A bond is counted if

* it is a single bond, not an aromatic one,
* it is not part of a ring,
* both atoms have another atom that is not a hydrogen: the bonds to methyl, hydroxyl and amine groups and to halogens do not count,
* neither atom is linear, as the carbons of a nitrile or an alkyne are,
* it is not the bond between the carbon and the nitrogen of an amide (or thioamide),
* neither atom carries a group that turns into itself: three or more of the same end group, as in trifluoromethyl, *tert*-butyl or sulfonate, or two of them on a planar atom, as in a nitro group or a carboxylate.

Without the last two points this is the rotor of the Open Babel program, which was used for the counts in the Alexandria library :cite:p:`Ghahremanpour2016a`. Butane has one rotatable bond, 1-butanol two, hexane three, ethyl acetate two, and acetone, toluene and 2,2-dimethylbutane have none.

The output of *alexandria nma* lists the number of rotatable bonds and has :math:`S_{conf}` as the component *Conformation* of the standard entropy, which is part of the total. With the flag *-nosconf* the component is zero. There is no such term in the energy or the heat capacity, and none at zero temperature.

The thermochemistry is that of the minimum that the minimization ends in, the one next to the structure that was given. With the option *-nconf* the program first looks for the lowest minimum among conformations of the compound, as :ref:`alexandria minimize does <sec-minimize-conformations>`, such that the frequencies and the enthalpy of formation are those of the most stable conformation.

The *alexandria nma* used above to generate the infrared spectrum in :numref:`fig-ethanol`  computes the thermochemical variables as well (:numref:`tab-thermo`).

The values are given at 0 K and at 298.15 K. The internal energy of the vibrations includes the zero point energy

.. math:: E_{\mathrm ZPE} = \frac{1}{2}\sum_i h \nu_i

at all temperatures, so that at 0 K the internal energy is the zero point energy, while the entropy and the heat capacity are zero there. An atom has translational contributions only.

.. index::
   single: enthalpy of formation
   single: zero point energy

The enthalpy of formation follows Ochterski :cite:p:`Ochterski2000a`. At 0 K it is the enthalpy of formation of the gaseous atoms :math:`X` minus the energy needed to take the compound :math:`M` apart

.. math:: \Delta_f H^o(M, 0) = \sum_X \Delta_f H^o(X, 0) + \epsilon_M + E_{\mathrm ZPE}
   :label: dhform0

where :math:`\epsilon_M` is the potential energy of the minimized compound. At temperature :math:`T` the enthalpy that the compound gains is added, and the enthalpy that the elements in their standard states gain is subtracted

.. math:: \Delta_f H^o(M, T) = \Delta_f H^o(M, 0) + \left[ E(T) - E_{\mathrm ZPE} + RT \right] - \sum_X \left[ H^o_X(T) - H^o_X(0) \right]
   :label: dhformT

The values for the atoms and the elements are taken from the `NIST-JANAF`_ tables, interpolated linearly between the temperatures of the tables. Eqn. :eq:`dhform0` has no term for the energy of the atoms: the enthalpy of formation is meaningful only for a force field in which the potential energy is relative to the separated atoms. That holds for bonds that go to zero at large distance, such as the potential of Hua, or for bonds with a constant energy, the parameters *bondenergy* of harmonic bonds and *D0* of Morse bonds, that was trained on atomization energies. Path integral simulations give the enthalpy of formation with the nuclear quantum effects and the anharmonicity, see :ref:`sec-simulate-thermo`.

.. _NIST-JANAF: https://janaf.nist.gov

.. table:: Thermochemical values for ethanol at 298.15 K based on the OPLS2020 force field.
   :name: tab-thermo
   
   +-----------------------+---------------------------------+-----------+
   | Property              | Experiment                      | OPLS2020  |
   +=======================+=================================+===========+
   | :math:`S^o` (J/mol K) | 281 :cite:p:`Handbook2022a`     | 273.0     |
   +-----------------------+---------------------------------+-----------+
   | :math:`C_v` (J/mol K) | 57 :cite:p:`Ghahremanpour2016a` | 62.2      |
   +-----------------------+---------------------------------+-----------+

=========================
Second Virial Coefficient
=========================

.. index::
   single: second virial coefficient
   single: B2(T)
   single: Sobol sequence
   single: second virial coefficient; quantum correction

The second `Virial-Coefficient`_ is the second term in the `Virial-Expansion`_ that describes the deviation from the ideal gas law for real gases:

.. math:: \displaystyle{\frac{P}{RT\rho}} = A + B_2(T)\rho + C_3(T)\rho^2 + ...

.. _Virial-Coefficient: https://en.wikipedia.org/wiki/Virial_coefficient

.. _Virial-Expansion: https://en.wikipedia.org/wiki/Virial_expansion

with :math:`P` the pressure, :math:`R` the gas constant, :math:`T` the temperature and :math:`\rho` the density.

:math:`B_2(T)` is a useful property gauging interactions in the gas phase because experimental values are available for close to 2000 compounds as a function of temperature. It is computed from an integral weighting the interaction between two molecules over three-dimensional space.
The theory behind this is described in textbooks :cite:p:`Gray1984a,McQuarrie1976a` but here we follow the notation due to Schenter *et al.* :cite:p:`Schenter2002a`

.. math:: B_2^{cl}(T) = -\frac{1}{2}\int_0^{\infty} \left< e^{-\beta u_{12}({\mathbf r})} - 1\right> d{\mathbf r}

where :math:`u_{12}({\mathbf r})` is the potential energy of two compounds, Eqn. :eq:`energy`, :math:`\beta = 1/k_BT` and
the integral is over all space and relative orientations of the compounds. If we sample these adequately (including at close, repulsive, distance) we can simplify the integral to a one-dimensional one:

.. math:: B_2^{cl}(T) = -2\pi\int_0^{\infty} r^2 \left< e^{-\beta u_{12}(r)} -1 \right> dr  

The above equation is entirely classical and quantum corrections have to be added according to:

.. math:: B_2^F(T) = \frac{\hbar^2}{24(k_BT)^3} \sum_{j=1}^{2} \left[\frac{\left< {\mathbf F}_j^2 \right>}{m_j}\right]

for the force on the compounds and

.. math:: B_2^{\tau}(T) = \frac{\hbar^2}{24(k_BT)^3} \sum_{j=1}^2\left[\sum_{\alpha=x,y,z} \frac{\left< \tau^2_{j,\alpha}\right>}{I_{j,\alpha}} \right]

for the torque on the compounds,
where :math:`m_j` is the mass of the molecules :math:`j` and :math:`\mathbf{F}^2` is the averaged square force on one molecule given by

.. math:: \left<\mathbf{F}^2\right> = k_B T \int_0^{\infty} \left< e^{\displaystyle{- \beta u_{12}(\mathbf{r})}}\left[\nabla u_{12}(\mathbf{r})\right]^2\right> d \mathbf{r} 

and where :math:`I` is the moment of inertia of the molecule and
:math:`\tau^2` is the average square torque on one molecule defined by

.. math:: \left<\tau^2_{j,\alpha}\right> = k_B T \int_0^{\infty}  \left< e^{{- \beta u_{12}(\mathbf{r})}} \left[\nabla_{\omega} u_{12}(\mathbf{r})\right]_{j,\alpha}^2\right> d \mathbf{r} .

The change in :math:`B_2(T)` as a function of temperature can be used to scrutinize the repulsive and attractive components of the potential energy. :math:`B_2(T)` is negative at low temperatures due to attraction forces, while it becomes positive at higher temperatures as repulsion forces start to dominate, and passes through a maximum and eventually decreases at very high temperatures where repulsion force are fully dominant :cite:p:`Amdur1958a`.

Code to compute the second virial coefficient is available in the *alexandria b2* command. Since the calculation is relatively expensive it has been implemented to use parallel processing using the message passing library. You can run it on a 16-core machine like::

  mpirun -n 16 alexandria b2 -v 3 -g TIP4P -b2 TIP4P -ff TIP4P
  -f water#water.pdb -T1 373.15 -T2 673.15 -dT 25.0
  -maxdimer 32768

where TIP4P corresponds to the well-known water model :cite:p:`Jorgensen1983a`, the :math:`T_1` and :math:`T_2` are the temperature limits (note gas-phase for water), :math:`dT` is the temperature interval and maxdimer determines how many relative orientations will be evaluated.
For each orientation the energies are computed at *-ndist* equidistant distances between the centers of mass from *-mindist* to *-maxdist*, and the integrals are computed over this range. Below *-mindist* the molecules are assumed to overlap, that is the Mayer function :math:`e^{-\beta u_{12}}-1` is -1, which adds :math:`\frac{2\pi}{3} r_{min}^3` to :math:`B_2^{cl}(T)`. Therefore *-mindist* should be well inside the repulsive wall of the potential.

Several algorithms can be used to sample orientations (*-randalg*). 

- If the **Sobol** algorithm for `Quasi-Random`_ numbers is used :cite:p:`Millot1998a`, the number of dimers should be a power of two. 

- If, on the other hand, **Pseudo-random** numbers are used, there is no such requirement.

- The **Gauss** algorithm uses a grid of Euler angles instead, as in the program Orient :cite:p:`Stone2018a`. The cosine of :math:`\beta` of each molecule is integrated with *-nbeta* Gauss-Legendre points, and :math:`\alpha` of the second molecule and :math:`\gamma` of each molecule with *-nalpha* and *-ngamma* equally spaced points. Since rotating both molecules around the line between their centers of mass does not change the dimer, :math:`\alpha` of the first molecule is zero. This gives *-nalpha* :math:`\times` *-nbeta*:sup:`2` :math:`\times` *-ngamma*:sup:`2` orientations, *-maxdimer* is not used, and the orientations are computed in a single round. For linear molecules *-ngamma 1* is sufficient. For water, a grid of 9 points for each angle gives the classical second virial and the quantum corrections within a few tenths of a percent, at a fraction of the cost of Sobol sampling with a similar accuracy.

The result is plotted in :numref:`fig-b2`.

.. index::
   single: second virial coefficient; temperature derivatives

With the option *-dbdt* the first and second derivatives of :math:`B_2(T)` with respect to the temperature are computed as well, from the same dimers, by differentiating the integrands analytically. With :math:`\partial e^{-\beta u_{12}}/\partial\beta = -u_{12}e^{-\beta u_{12}}`, the classical part gives

.. math:: \frac{\partial B_2^{cl}}{\partial\beta} = -2\pi\int_0^{\infty} r^2 \left< -u_{12}\,e^{-\beta u_{12}} \right> dr, \qquad \frac{\partial^2 B_2^{cl}}{\partial\beta^2} = -2\pi\int_0^{\infty} r^2 \left< u_{12}^2\,e^{-\beta u_{12}} \right> dr

and the quantum corrections, which are :math:`\beta^3` times an integral with the weight :math:`e^{-\beta u_{12}}`, are differentiated in the same way. The derivatives with respect to the temperature follow from

.. math:: \frac{dB_2}{dT} = -\frac{\beta}{T}\frac{\partial B_2}{\partial\beta}, \qquad \frac{d^2B_2}{dT^2} = \frac{\beta^2}{T^2}\frac{\partial^2 B_2}{\partial\beta^2} + \frac{2\beta}{T^2}\frac{\partial B_2}{\partial\beta}.

The derivatives of all components are printed in the log file and stored in the json output, and the file given with *-db2* gets the temperature in the first column, followed by :math:`dB_2/dT` (cm\ :sup:`3`/(mol K)) and :math:`d^2B_2/dT^2` (cm\ :sup:`3`/(mol K\ :sup:`2`)) of the total and, unless *-totalOnly* is given, of the classical, force and two torque components. The derivatives are needed for, for instance, the Joule-Thomson coefficient and the second acoustic virial coefficient. For path integral calculations, see :ref:`sec-b2-flexible`.

.. _Quasi-Random: https://en.wikipedia.org/wiki/Sobol_sequence

.. _sec-b2-flexible:

-------------------------------------
Flexible molecules and path integrals
-------------------------------------

.. index::
   single: second virial coefficient; flexible molecules
   single: second virial coefficient; path integral
   single: path integral molecular dynamics
   single: ring polymer

The equations above are for rigid molecules, with the quantum corrections to first order in :math:`\hbar^2`. With the option *-nbeads* the molecules are flexible instead, and the nuclear quantum effects of all motions, including the vibrations within the molecules, can be taken into account by a path integral :cite:p:`Garberoglio2014a`. In a path integral each molecule is replaced by a ring polymer of :math:`P` copies of the molecule, the beads, in which each atom :math:`i` is connected to itself in the next bead by a harmonic spring with the frequency :math:`\omega_P = P k_B T/\hbar`. The quantum mechanical distribution of the atoms of one molecule at the temperature :math:`T`, without exchange of identical nuclei, is the classical distribution of the ring polymer at the temperature :math:`PT` with the Hamiltonian

.. math:: H_P = \sum_{k=1}^{P} \left[ \sum_i \frac{{\mathbf p}_{i,k}^2}{2m_i} + \frac{m_i\omega_P^2}{2}\left({\mathbf q}_{i,k}-{\mathbf q}_{i,k+1}\right)^2 + V({\mathbf q}_k) \right]
   :label: ringpolymer

where :math:`V` is the potential energy of the molecule and bead :math:`P+1` is bead 1. The second virial coefficient then is

.. math:: B_2(T) = -2\pi\int_0^{\infty} r^2 \left< \exp\left[-\frac{\beta}{P}\sum_{k=1}^{P} u_{12}\left(r; {\mathbf q}^{(1)}_k, {\mathbf q}^{(2)}_k\right)\right] -1 \right> dr
   :label: b2pi

where :math:`r` is the distance between the centers of mass of the two ring polymers, :math:`u_{12}` is the interaction energy of bead :math:`k` of the first molecule with bead :math:`k` of the second one, and the average is over the orientations and over the structures of the ring polymers of the two *isolated* molecules. With one bead this is the classical second virial coefficient of flexible molecules, which differs from that of rigid molecules, since flexible molecules adapt their structures to each other. With more beads it converges to the quantum mechanical result, and the corrections :math:`B_2^F` and :math:`B_2^{\tau}` are not added. The number of beads that is needed is a few times :math:`\hbar\omega/k_BT` for the highest frequency :math:`\omega` in the molecule: for water around room temperature 32 beads, and proportionally more at lower temperatures. Please check the convergence with the number of beads.

The interaction energy of a pair of beads is the energy of the dimer minus the energies of the two monomers in the same structures. This holds for any model, also with shells and virtual sites. Only particles with a mass are part of the ring polymers. Virtual sites are constructed for each bead, and shells are relaxed for each bead, in the monomers and in the dimer, such that the energies are those of the adiabatic (Born-Oppenheimer) surface of the model. The charges are those of the monomers in their input structures.

The structures of the monomers are sampled at each temperature by path integral molecular dynamics of the isolated monomers, with the Hamiltonian of Eqn. :eq:`ringpolymer`. The motion in the springs is integrated exactly in the normal modes of the free ring polymer, and each normal mode has a Langevin thermostat :cite:p:`Ceriotti2010a`, which is applied in the middle of each time step. Each process samples *-npolymers* structures, *-pistride* steps of *-pidt* ps apart, after *-piequil* steps, and each orientation uses a random one of them for each molecule. For example::

  mpirun -n 16 alexandria b2 -g SWM4 -b2 SWM4 -ff SWM4-NDP
  -f water#water.pdb -T1 373.15 -T2 673.15 -dT 100.0
  -maxdimer 32768 -nbeads 32

Since the structures depend on the temperature, each temperature is a separate calculation, unlike for rigid molecules, where all temperatures use the same dimers. The log file gives for each temperature the average potential and kinetic energy of the monomers, the latter from the centroid virial estimator, and the spread of the beads. The second virial coefficient is given with a standard error, from eight independent parts of the orientations and structures. With quasi-random numbers or a grid of orientations the true error can be smaller.

For the dimers no forces are needed, and the shells start from their positions in the monomers. Therefore a dimer of beads takes less time than a dimer of rigid molecules: for a polarizable water model 32 beads take about five times as long as rigid molecules at one temperature.

.. index::
   single: potential of mean force

With *-dbdt* the first derivative of Eqn. :eq:`b2pi` with respect to the temperature is computed as well. Since the structures of the ring polymers change with the temperature, it has two parts: the derivative of the Boltzmann factor at fixed structures, and the change of their distribution. The latter is the covariance of the Mayer function with the energy estimators :math:`\varepsilon_1` and :math:`\varepsilon_2` of the two ring polymers. With the centroid virial estimator :cite:p:`Herman1982a,Cao1989a`, in which the distances of the beads to their centroid :math:`\bar{\mathbf{q}}_i` scale with :math:`\sqrt{\beta}`, such that the springs do not depend on the temperature,

.. math:: \frac{\partial \left< f \right>}{\partial\beta} = -\left< e^{-\beta \bar{u}_{12}} \left( \bar{u}_{12} - \frac{1}{2P}\sum_{k=1}^P\sum_i (\mathbf{q}_{i,k}-\bar{\mathbf{q}}_i)\cdot\mathbf{F}^{12}_{i,k} \right) \right> - \left< f \left( \varepsilon_1 - \left<\varepsilon_1\right> + \varepsilon_2 - \left<\varepsilon_2\right> \right) \right>

where :math:`\bar{u}_{12}` is the average of the interaction energy over the beads, :math:`\mathbf{F}^{12}_{i,k}` the intermolecular force on atom :math:`i` in bead :math:`k`, and :math:`\varepsilon = \frac{3N}{2}k_BT - \frac{1}{2P}\sum_{k,i}(\mathbf{q}_{i,k}-\bar{\mathbf{q}}_i)\cdot\mathbf{F}_{i,k} + \frac{1}{P}\sum_k V(\mathbf{q}_k)`. Unlike the primitive estimator, the fluctuations of this one do not grow with the number of beads. For argon at 80 K, the standard error of :math:`dB_2/dT` is then about 0.02 % (0.004 cm\ :sup:`3`/(mol K)), and the derivative agrees with the Wigner-Kirkwood series. The forces of the dimers are needed, which makes the calculation slower.

The second derivative follows in the same way,

.. math:: \frac{\partial^2 \left< f \right>}{\partial\beta^2} = \left< f'' \right> - 2\left< f'\,\delta S' \right> - \left< f\,\delta S'' \right> + \left< f \left[ (\delta S')^2 - \left<(\delta S')^2\right> \right] \right>

where :math:`e^{-S}` is the weight of the two ring polymers in the scaled coordinates, :math:`S' = \varepsilon_1 + \varepsilon_2` apart from a constant, :math:`\delta` denotes the difference from the average, and :math:`f'` and :math:`f''` are the derivatives of the Mayer function at fixed scaled coordinates. Besides the centroid virial these need the centroid curvature, the second derivative of the energy when the distances of the beads to their centroids are scaled,

.. math:: C = \sum_{k=1}^P\sum_{i,j} (\mathbf{q}_{i,k}-\bar{\mathbf{q}}_i)\cdot\frac{\partial^2 V}{\partial\mathbf{q}_{i,k}\partial\mathbf{q}_{j,k}}\cdot(\mathbf{q}_{j,k}-\bar{\mathbf{q}}_j)

which is computed from the centroid virial at distances scaled by 1.01 and 0.99, for the monomers and for the dimers, the latter as the intermolecular part. This is the double virial estimator of the heat capacity of path integrals :cite:p:`Glaesemann2002a`, applied to the second virial. The fluctuations again do not grow with the number of beads: for flexible SPC/E water with 8 beads at 600 K the standard error of :math:`d^2B_2/dT^2` is about 3 %, a little larger than that of :math:`dB_2/dT`, and the dimers are computed three times. The log file, the json output and the file of *-db2* give both derivatives of the total with their standard errors.

The average in Eqn. :eq:`b2pi`, and the corresponding one for rigid molecules, also gives the potential of mean force along the distance between the centers of mass,

.. math:: W(r) = -k_B T \ln\left(1 + f(r)\right)
   :label: b2pmf

where :math:`f(r)` is the Mayer function, the average at the distance :math:`r` that is integrated for the second virial coefficient. The distribution of the distance in a dimer is proportional to :math:`r^2\exp\left[-W(r)/k_BT\right]`. With the option *-pmf* it is written for each temperature, and with *-nbeads* with its standard error from the eight parts. Distances where :math:`W` is more than :math:`27 k_BT` at one of the temperatures are left out, since :math:`1+f` is not known precisely there. At low temperature few orientations dominate the average and many dimers are needed. A simulation of the dimer itself, at one temperature, is described in :ref:`sec-simulate-beads`.


.. figure:: ../images/TIP4P-b2.pdf
   :align: center
   :width: 90%
   :name: fig-b2

   Sample second virial coefficient and components for water using the TIP4P model.

