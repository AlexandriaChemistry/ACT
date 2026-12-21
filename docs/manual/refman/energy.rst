.. _sec-energy:

***************
Energy Function
***************

.. index::
   single: energy function
   single: potential energy

The ACT supports a range of different potentials for classical force field simulations. These potentials are described briefly in what follows. 

=======================
Non-bonded interactions
=======================

.. index::
   single: non-bonded interactions

---------------------------------------
Coulomb Interaction using Point charges
---------------------------------------

.. index::
   single: Coulomb interaction; point charge
   single: point charge

The Coulomb interaction can be computed with point charges:

.. math:: V_{coul}(r_{ij}) ~=~ \frac{q_i q_j} {4\pi\varepsilon_0\varepsilon_r r_{ij}}.
   :label: vcoul

------------------------------------------
Coulomb Interaction using Gaussian charges
------------------------------------------

.. index::
   single: Coulomb interaction; Gaussian charge
   single: Gaussian charge
   single: charge distribution width

Alternatively, the Coulomb interaction can be described using Gaussian shielded charges

.. math:: V_{coul}(r_{ij}) ~=~ \frac{q_i q_j {\rm erf}\left(\zeta_{ij} r_{ij} \right)}{4\pi\varepsilon_0\varepsilon_r r_{ij}}, \quad \zeta_{ij} = \frac{\zeta_i \zeta_j}{\sqrt{\zeta_i^2 + \zeta_j^2}},
   :label: vcoulg

where :math:`\varepsilon_0` is the permittivity of vacuum, :math:`q_{i,j}` are the charges and :math:`\zeta_{i,j}` are the charge distribution widths (screening factors). Note that Eqn. :eq:`vcoulg` includes a relative dielectric constant :math:`\varepsilon_r` that can be used to parameterize a non-polarizable force field using charge-scaling :cite:p:`Kirby2019a`.

.. _sec-slater:

----------------------------------------
Coulomb Interaction using Slater charges
----------------------------------------

.. index::
   single: Coulomb interaction; Slater charge
   single: Slater charge
   single: Slater orbital
   single: Class Library for Numbers (CLN)

In addition, Slater distributed charges can be used as described in ref. :cite:p:`Ghahremanpour2018b`, from which the text below is an adapted version.

The spherical Slater orbital wavefunction is given by

.. math:: \psi_{n}({\bf r}) ~=~ \sqrt{\frac{(2\zeta)^{2n+1}}{4\pi(2n)!}} {\bf r}^{n-1}{\rm e}^{-\zeta {\bf r}}
   :label: SlaterWF

where :math:`n` is the highest  quantum number of the element and :math:`\zeta`
is the  exponent giving the width of the charge density. 
The distribution of  charge  can  be described  
by the charge density, which is the square of the wave function ( :eq:`SlaterWF` ). 
The Coulomb integral
can then be written as :cite:p:`Rick1994a,Hentschke2004a`:

.. math:: J_{ij}({\bf r}) \sim \int \int |\psi_n({\bf r_i})|^2\frac{q_i q_j}{|{\bf r_i}- {\bf r_j}|}|\psi_m({\bf r_j})|^2 d{\bf r_i} d{\bf r_j}
   :label: SlaterIntegral

where :math:`\psi_n` and :math:`\psi_m` are the Slater wave functions of atoms :math:`i` and
:math:`j` with quantum numbers :math:`n` and :math:`m` and with partial charges :math:`q_i` and :math:`q_j`,  respectively.
Both :eq:`vcoulg` and :eq:`SlaterIntegral` have a finite limit as :math:`r \rightarrow 0`.
As a result,  these functions are well behaved at small  :math:`r`. 
A number of methods :cite:p:`Ohrn2016a,Guseinov1970a` have been proposed to evaluate :eq:`SlaterIntegral`. 
Hentschke gives an  analytical solution :cite:p:`Hentschke2004a`:

.. math:: J_{ij}({\bf r}) = \begin{split}
   & \frac{1}{4 \pi \epsilon_0}\frac{q_iq_j}{\|{\bf r_i} - {\bf r_j}\|} \frac{4\zeta_i^{2n+1}\zeta_j^{2m+1}}{(2n)!(2m)!} \frac{\partial^{2n-2}\partial^{2m-2}}{\partial\zeta_i^{2n-2}\partial\zeta_j^{2m-2}} \left(\frac{1}{\zeta_i^3 \zeta_j^3}\right) \\
   & \times\biggl[ 1 -\frac{(3\zeta_i^2 - \zeta_j^2)\zeta_j^4}{(\zeta_i - \zeta_j)^3(\zeta_i + \zeta_j)^3} e^{-2\zeta_ir_{ij}} -\frac{(\zeta_i^2 - 3\zeta_j^2)\zeta_i^4}{(\zeta_i - \zeta_j)^3(\zeta_i + \zeta_j)^3} e^{-2\zeta_jr_{ij}} \\
   & - \frac{\zeta_i\zeta_j^4}{(\zeta_i-\zeta_j)^2(\zeta_i+\zeta_j)^2} r_{ij} e^{-2\zeta_ir_{ij}} - \frac{\zeta_i^4\zeta_j}{(\zeta_i-\zeta_j)^2(\zeta_i+\zeta_j)^2} r_{ij} e^{-2\zeta_jr_{ij}}
   \biggr]. \end{split}
   :label: hentschke


Eqn. :eq:`hentschke` was implemented in a Mathematica :sup:`TM` program from which C++ code was generated for the
analytical computation of :math:`J_{ij}`  and its analytical derivatives with respect to :math:`r`, which are necessary for computing forces.
Due to the nature of Eqn. :eq:`hentschke`, there are many terms with large powers, particularly for :math:`n>3`. Thus,  the equations have to be implemented using the arbitrary precision
arithmetic library Class Library for Numbers ( `CLN`_ ).
to avoid numerical instabilities.  
It should be noted that the  arbitrary  precision library significantly increases the  computational cost to analytically solve Eqn. :eq:`hentschke`

.. _CLN: https://www.ginac.de/CLN/

Without the CLN library the integrals of the first three rows are computed in double precision.
Eqn. :eq:`hentschke` and its counterparts for the higher rows divide by powers of :math:`\zeta_i - \zeta_j`,
up to the eleventh for :math:`n = m = 3`. In double precision the result is then off by a relative :math:`10^{-3}` for two
charges of the third row with widths that are 10% apart, and meaningless for closer widths.
For two different widths in the rows beyond the first, ACT therefore evaluates the same integral in another way.
With :math:`a = 2\zeta_i` and :math:`b = 2\zeta_j`, the potential of charge :math:`j` at distance :math:`t` from its center is

.. math:: \Phi_m(t) = \frac{1}{t}\left[1 - e^{-bt}\sum_{k=0}^{2m-1}\frac{2m-k}{2m\,k!}(bt)^k\right]
   :label: SlaterPotential

and the integral of the density of charge :math:`i` times :math:`\Phi_m` reduces to an integral over the distance :math:`s`
to the center of charge :math:`i`. This gives the potential :math:`\Phi_n(r)` of charge :math:`i`,
sums of positive terms for the parts with :math:`e^{-b(r+s)}` and, for :math:`s > r`, :math:`e^{-b(s-r)}`,
and for :math:`s < r` the integrals

.. math:: \int_0^1 x^p (1-x)^k e^{-(a-b) r x} dx
   :label: SlaterInner

which are where the powers of :math:`\zeta_i - \zeta_j` in Eqn. :eq:`hentschke` come from. They are computed
from a series of positive terms, such that close widths need no special treatment.
At very short distance, :math:`(a+b)r < 0.1`, the integral is taken from its expansion to fourth order in :math:`r`.
The integral is accurate to a relative :math:`10^{-11}` for any two widths, and its derivative with respect
to the distance to :math:`10^{-11} J_{ij}/r`. Two charges of the first row with close widths are computed from the formula for equal widths
and a term of second order in the difference of the widths, which is accurate to :math:`10^{-9}`.

.. index::
   single: Slater charge; GPU
   single: GPU; Slater charge

On a GPU, Slater charges of the first row (:math:`n = m = 1`) and point charges are computed, in single precision.
A charge is a point charge if it has no width or if the row of its particle type is 0.
For the first row the part of Eqn. :eq:`hentschke` in square brackets, here :math:`r_{ij} J/q_iq_j` without the constant of Coulomb's law, is a difference of large numbers in two cases: for close widths, since it divides by the cube of :math:`\zeta_i - \zeta_j`, and at short distances, where it is one minus a number close to one, while the force is of third order in the distance.
In single precision nothing would remain of it, therefore the GPU code uses three forms that take no such differences, with :math:`s = (\zeta_i + \zeta_j) r_{ij}`, :math:`\delta = (\zeta_i - \zeta_j)/(\zeta_i + \zeta_j)` and :math:`d = \delta s`:

* For :math:`s < 2` the Taylor series

  .. math:: \frac{r_{ij} J}{q_iq_j} = \sum_{n=1}^{18} s^n p_n(\delta^2), \qquad \frac{r_{ij}^2 F}{q_iq_j} = -\sum_{n=3}^{18} (n-1) s^n p_n(\delta^2)
     :label: slater1s_series

  in which the :math:`p_n` are polynomials, :math:`p_1 = (1-\delta^2)(5-\delta^2)/16`, :math:`p_3 = -(1-\delta^2)^3/96`, :math:`p_5 = (1-\delta^2)^4/1920`, and :math:`p_2 = p_4 = p_6 = 0`. It also gives the energy of two charges on top of each other.

* Otherwise, for widths that differ less than a factor of two, and for equal widths,

  .. math:: \frac{r_{ij} J}{q_iq_j} = 1 - e^{-s} \left[ k_0(d) \left(1 + c s + K s^2\right) + k_1(d) s^2 \left(\delta^2 (1 + c s) + L s\right) \right]
     :label: slater1s_bessel

  with :math:`c = (11 + 6\delta^2 - \delta^4)/16`, :math:`K = (1-\delta^2)(3+\delta^2)/16`, :math:`L = (1+\delta^2)(1 - 10\delta^2 + \delta^4)/16`, and :math:`k_n(d) = \sum_j d^{2j}/(2^j j! (2n+2j+1)!!)`, the modified spherical Bessel function of the first kind of order :math:`n` divided by :math:`d^n`, such that :math:`k_0(d) = \sinh(d)/d`. The division by the difference of the widths is in the :math:`k_n`, which are computed from their series for :math:`d < 2`.

* Otherwise the terms of both charges, with :math:`\zeta_i > \zeta_j`, :math:`t = \zeta_j/\zeta_i` and :math:`\tau_k(y) = e^{-y} \sum_{j \ge k} y^j/j!`, of which the series is used for small :math:`y`:

  .. math:: \frac{r_{ij} J}{q_iq_j} = \frac{t^4 (3 - t^2) \tau_2(2\zeta_i r_{ij}) + (1 - 3 t^2) \tau_2(2\zeta_j r_{ij}) + t^4 (5 - t^2) \zeta_i r_{ij} e^{-2\zeta_i r_{ij}} + (1 - 5 t^2) \zeta_j r_{ij} e^{-2\zeta_j r_{ij}}}{(1 - t^2)^3}
     :label: slater1s_direct

A Slater charge of the first row and a point charge have :math:`r_{ij} J/q_iq_j = \tau_2(y) + y e^{-y}/2` and :math:`r_{ij}^2 F/q_iq_j = \tau_3(y)` with :math:`y = 2 \zeta r_{ij}`.
The forces of the second and third form follow in the same way.
Compared to a calculation with 80 digits the relative error is below :math:`4 \times 10^{-7}` for the energy and below :math:`3 \times 10^{-6}` for the force, for all widths and distances.
A force field with Slater charges of higher rows is computed on the processor.

On the processor, charges of the first row and point charges are computed with the same three forms in an explicit SIMD kernel, for all conformations of a molecule at once.
In single precision it uses the series and thresholds of the GPU.
In double precision it uses the Taylor series to :math:`s^{22}` for :math:`s < 1`, 11 terms of the series of the :math:`k_n` and 18 terms of the series of :math:`\tau_3`, which gives a relative error of about :math:`2 \times 10^{-15}` for the energy and the force, also for close widths, where the integrals of Eqn. :eq:`hentschke` lose digits.
Charges of higher rows are computed from those integrals, one pair at a time.

.. index::
   single: Slater charge; OpenMM
   single: OpenMM; Slater charge

The same three forms make up the energy expression for Slater charges in an OpenMM force field file (Section :ref:`sec-openmm`), with 16 terms for the series of :math:`\tau_3` and 11 for those of the :math:`k_n`, such that the expression is as accurate in double precision as it is in single precision outside the Taylor series, which has a relative error of :math:`2 \times 10^{-9}` where it ends.
OpenMM derives the force from the expression.
Compared to a calculation with 60 digits the relative error of the energy in single precision is below :math:`3 \times 10^{-7}`, and that of the force below :math:`5 \times 10^{-7}` of the larger of the force and the energy divided by the distance.
As on the GPU, Slater charges of higher rows are not supported there.


-------------------------------
Long range Coulomb interactions
-------------------------------

.. index::
   single: particle-mesh Ewald (PME)
   single: Ewald summation
   single: long-range electrostatics

It is good practice :cite:p:`Spoel2006a` to use the particle-mesh Ewald :cite:p:`Darden1993a,Essmann1995a` method to treat long-range electrostatics interactions in the condensed phase. In short, the method splits the Coulomb potential, either Eqn. :eq:`vcoul`, Eqn. :eq:`vcoulg` or something similar into a short and a long-range part as follows

.. math:: V_{coul}(r_{ij}) ~=~ V_{coul} \,{\rm erfc}(\alpha r_{ij}) +  V_{coul}\, {\rm erf}(\alpha r_{ij})
   :label: vcoullr

using the fact that the complementary error function :math:`{\rm erfc}` equals :math:`1 - {\rm erf}`. The first term here is the short-range part, that is computed in real space, and the second term is the long-range part that is computed in Fourier (reciprocal) space by moving charges on a regular grid :cite:p:`Essmann1995a`.
The constant :math:`\alpha` determines how quickly the short-range potential decays to zero, and it can be computed from a user-specified relative error tolerance related to moving charges on a grid. Given the cut-off distance :math:`rc` and an error tolerance :math:`\epsilon`, typically :math:`10^{-4}`, we have

.. math:: \alpha ~=~ \frac{\sqrt{-{\rm ln}\,2\epsilon}}{rc}
   :label: alphaEwald

where ln is the natural logarithm.
This shows that :math:`\alpha` has the dimension of 1 over distance in the units of rc. :numref:`coulomb` shows how the division over short and long-range interactions works in practice, and how the long range contribution should be incorporated into simulations using a modified Coulomb function.

.. figure:: ../images/coulomb.pdf
   :name: coulomb
   :width: 90%
   :align: center

   Total Coulomb energy V as a function of distance r for two like unit charges, Gaussian-shielded Coulomb and short and long-range parts of the energy function. Ewald-tolerance :math:`\epsilon` 0.0001, rc 0.9 nm, :math:`\alpha` 3.24269/nm and Gaussian screening :math:`\zeta` 5/nm.

------------
Polarization
------------

.. index::
   single: polarization
   single: core-shell model
   single: shell
   see: Drude particle; shell
   single: polarizability

Polarization can be treated explicitly as well in the ACT using the  core-shell model :cite:p:`Dick1958a,Jordan1995a` 

.. math:: V_{pol}(r_{cs}) ~=~ \frac{1}{4\pi\varepsilon_0} \frac{q_s^2}{2\alpha_c}r_{cs}^2,
   :label: vpol

where :math:`q_s` is the shell charge, :math:`\alpha_c` is the polarizability and :math:`r_{cs}` the distance between core and shell particles.

.. index::
   single: kshell
   pair: shell; force constant

The force constant of the spring between core and shell,
:math:`k_s = q_s^2/(4\pi\varepsilon_0\alpha_c)`, normally follows from the
shell charge and the polarizability, which can both be trained. It can be
fixed instead, such that training changes only one of the two and the other
one follows. *alexandria gen_ff -fixkshell alpha* (or *charge*) makes a
force field in which this is so for all shells, with the force constant of
*-kshell*, of a column POLARIZATION:kshell of the table of particle types,
or else of the charge of the shell and the middle of the range of its
polarizability. *alexandria edit_ff -fixkshell alpha* (or *charge*) fixes
the force constants of an existing force field, of the shell types of *-a*
or of all, at *-kshell* or at their current values, and *edit_ff -fixkshell
release* lets them follow from the polarizability and the charge again. In
the force field file, the polarization parameters of the shell type then
have a parameter *kshell* that is not Dependent, and either the
polarizability *alpha* or the charge of the shell particle type has the
mutability Dependent, for instance:

.. code-block:: xml

   <particletype identifier="o3_s" type="Shell" description="">
     ...
     <parameter type="charge" unit="e" value="-4.5" uncertainty="0" minimum="-4.5" maximum="-4.5" ntrain="0" mutability="Dependent" nonnegative="no"/>
   </particletype>
   ...
   <interaction type="POLARIZATION" function="POLARIZATION" canswap="true">
     <parameterlist identifier="o3_s">
       <parameter type="alpha" unit="Angstrom3" value="1" uncertainty="0" minimum="0.5" maximum="2" ntrain="0" mutability="Bounded" nonnegative="yes"/>
       <parameter type="kshell" unit="kJ/mol nm2" value="2813440" uncertainty="0" minimum="2813440" maximum="2813440" ntrain="0" mutability="Fixed" nonnegative="yes"/>
     </parameterlist>

Then :math:`q_s = \pm\sqrt{4\pi\varepsilon_0 k_s\alpha_c}`, with the sign of
the charge in the file (negative if it is zero), or, with *alpha* Dependent,
:math:`\alpha_c = q_s^2/(4\pi\varepsilon_0 k_s)`. ACT computes the dependent
parameter when it reads the force field and after each change of the
parameters in training, and *alexandria train_ff* lists the shells with
their force constant, polarizability and charge at the end of the log file
and under *fixed_shell_force_constants* in its json file. Exactly one of
*alpha* and the charge must be Dependent, and *kshell* must be positive. A
*kshell* that is Dependent, as in older force field files, is not used.
Note that a dependent shell charge changes the total charge of the atom,
unless the charge of its core is generated by the charge algorithm (ACM).

.. _sec-indcorr:

--------------------
Induction correction
--------------------

.. index::
   single: induction correction

A term to add extra attraction between atoms was proposed in ref. :cite:p:`McDaniel2013a`

.. math:: V_{ic}(r_{ij}) ~=~ -A_{ij} {\rm e}^{-b_{ij} r_{ij}}
   :label: vic

with :math:`A_{ij}` and :math:`b_{ij}` constants to be trained. 
The geometric combination rule is used for
:math:`A_{ij}` and the arithmetic combination rule for :math:`b_{ij}`.
It is not certain whether the exponential functional form is optimal to describe this interaction and there is no theory behind this.

-------------------------------------
Pauli Repulsion and London Dispersion
-------------------------------------

.. index::
   single: Pauli repulsion
   single: London dispersion
   single: exchange repulsion
   single: Van der Waals potential
   single: 14-7 potential
   single: Van der Waals potential; 14-7

The repulsion and dispersion interactions acting between atoms :math:`i` and :math:`j` can be described by a number of potentials. In a recent study on noble gases :cite:p:`Kriz2024a` we found that the 14-7 potential due to Halgren :cite:p:`Halgren1992a` was one of the most accurate ones:

.. math:: V_{14-7}(r_{ij}) ~=~ \epsilon_{ij} \left(\frac{1+\delta_{ij}}{\frac{r_{ij}}{\sigma_{ij}} + \delta_{ij}} \right)^7\left(  \frac{1+\gamma_{ij}}{(\frac{r_{ij}}{\sigma_{ij}})^7 +\gamma_{ij}}    -2      \right)       
   :label: 14_7

where  :math:`\epsilon_{ij}` is the well depth at minimum, :math:`\gamma_{ij}` and :math:`\delta_{ij}` are dimensionless numbers that were originally shared for all elements. However, in our previous work :cite:p:`Kriz2024a`, we treated :math:`\gamma` and :math:`\delta` as free atom-specific parameters subject to optimization and combination rules.

.. index::
   single: generalized Buckingham potential
   single: Van der Waals potential; generalized Buckingham

Furthermore, the generalized 4-parameter Buckingham potential with an adjustable long-range attraction is implemented as :cite:p:`Werhahn2015a` 

.. math:: V_{GBH}(r_{ij}) = \epsilon_{ij}\frac{\delta_{ij} + 2\gamma_{ij} + 6}{2\gamma_{ij}} \frac{1}{1+ (\frac{r_{ij}}{r_{min,ij}})^6 } \left[  \frac{6+\delta_{ij}}{\delta_{ij} +2\gamma_{ij}+6}  e^{\gamma_{ij} (1-\frac{r_{ij}}{r_{min,ij}})}  - 1  \right] -\frac{\epsilon_{ij}}{1+(\frac{r_{ij}}{r_{min,ij}})^{\delta}}
   :label: GBH

where :math:`\gamma` and :math:`\delta` again are dimensionless constants and :math:`r_{min}` is the position of the minimum in the potential. :math:`\delta` should be larger than zero for this potential to converge to 0 at long distance, and with :math:`\delta` = 6, the Wang-Buckingham potential (:eq:`vwbh`) is recovered.


.. index::
   single: Wang-Buckingham potential
   single: buffered Buckingham potential
   single: Van der Waals potential; Wang-Buckingham

Another potential that is supported is the buffered (Wang) Buckingham potential :cite:p:`Wang2013a`:

.. math:: V_{WBH}(r_{ij}) = \left(\frac{2\epsilon_{ij}}{1-\frac{3}{\gamma_{ij}+3}}\right) \left( \frac{\sigma_{ij}^6}{\sigma_{ij}^6+r_{ij}^6} \right) \left[\frac{3}{\gamma_{ij}+3}e^{\displaystyle{\gamma_{ij}\left(1-\frac{r_{ij}}{\sigma_{ij}}\right)}} - 1 \right] 
   :label: vwbh

.. index::
   single: Buckingham potential
   single: Van der Waals potential; Buckingham

where :math:`\epsilon_{ij}` is the well depth at minimum, :math:`\sigma_{ij}` is the Van der Waals radius and :math:`\gamma_{ij}` determines the steepness of the potential and :math:`r_{ij}` is the distance between particles :math:`i` and :math:`j`. 
The buffered Buckingham potential mentioned above have been used to develop an accurate phase-transferable  model for alkali-halides :cite:p:`Walz2018a,Walz2019a,Walz2019b,Walz2019c,Walz2021a`
and the original Buckingham potential :cite:p:`Buckingham1938a` is implemented as

.. math:: V_{BH}(r_{ij}) ~=~ A_{ij}{\rm e}^{\displaystyle -b_{ij}r_{ij}} - \frac{C_{ij}}{r_{ij}^6}
   :label: vbh

.. index::
   single: modified Buckingham potential
   single: exp-6 potential

where :math:`A_{ij}`, :math:`b_{ij}` and :math:`C_{ij}` are parameters to be trained.
An alternative way of formulating the Buckingham potential :cite:p:`mason_transport_2004` is

.. math:: E_{MBH} = \frac{\epsilon}{1-\frac{6}{\gamma}} \left[  \frac{6}{\gamma}  e^{\gamma (1-\frac{r}{\sigma})}  - \left(\frac{\sigma}{r}\right)^6  \right]
   :label: MBH

where :math:`\epsilon` is the well-depth :math:`\sigma` reflects the position of the minimum and :math:`\gamma` is again a dimensionless constant.
Although mathematically identical to Eqn. :eq:`vbh` we have shown that the potentials behave differently when combination rules are applied :cite:p:`Kriz2024a`.


.. index::
   single: Tang-Toennies potential
   single: Van der Waals potential; Tang-Toennies

The well-known Tang-Toennies potential :cite:p:`Tang1984a,Tang2003a` containing five parameters is implemented according to:

.. math:: V_{TT}(x) = Ae^{-b x} - \sum_{n=3}^5\left[1-e^{-b x}\sum_{k=0}^{2n}\frac{(b x)^k}{k!}\right]\frac{C_{2n}}{x^{2n}}
   :label: TT

where repulsion and dispersion terms shared the parameter :math:`b`. Here, all five parameters can be trained by the ACT.
This potential was used in our recent work on noble gases published where we investigated combination rules :cite:p:`Kriz2024a`.

In other works, the Tang-Toennies potential is extended with an additional parameter :cite:p:`Sheng2020a` giving the exponential functions a different decay length :math:`b`:

.. math:: V_{TT2}(x) = Ae^{-b_{exp} x} - \sum_{n=3}^5\left[1-e^{-b_{disp} x}\sum_{k=0}^{2n}\frac{(b_{disp} x)^k}{k!}\right]\frac{C_{2n}}{x^{2n}}
   :label: TT2

.. index::
   single: Slater-ISA exchange

and the ACT supports both these functions.
Van Vleet *et al.* described a more accurate formula for the Pauli repulsion :cite:p:`Vleet2016a` that was applied to derive a force field later :cite:p:`Vleet2018a`. In this model the exchange repulsion is given by the Slater-ISA formula

.. math:: V_{exch} ~=~ A\left(\frac{1}{3}(br)^2 + br + 1\right){\rm exp}^{-br}
   :label: slater_isa

where it can be noted, that no additional parameters are needed for equation :eq:`slater_isa` compared to the repulsion part in the Tang-Toennies potential (Eqn. :eq:`TT`). In the ACT the Slater-ISA exchange can be combined with the damped dispersion part of the latter potential.

.. index::
   single: Lennard-Jones potential
   single: 12-6-4 potential
   single: Van der Waals potential; Lennard-Jones

The Lennard-Jones 12-6 potential :cite:p:`Lennard-Jones1924b` is available as well:

.. math:: V_{LJ}(r_{ij}) ~=~ 4\varepsilon_{ij}\left(\frac{\sigma_{ij}^{12}}{r_{ij}^{12}}-\frac{\sigma_{ij}^{6}}{r_{ij}^6}\right)
   :label: 12_6

and, in addition, the 12-6-4 potential 

.. math:: V_{LJ}(r_{ij}) ~=~ 4\varepsilon_{ij}\left(\frac{\sigma_{ij}^{12}}{r_{ij}^{12}}-\frac{\sigma_{ij}^{6}}{r_{ij}^6}\right) - \frac{\gamma}{r^4}
   :label: 12_6_4

which is meant to model ion-dipole interactions is supported too. The first two terms are part of the exchange and the dispersion, while the :math:`1/r^4` term, the interaction of a charge with the dipole it induces, is part of the induction. With shell particles, the induction from their relaxation (section :ref:`sec-indcorr`) is added to it, and if the second order induction is computed separately, the :math:`1/r^4` term is part of that.

.. index::
   single: sigma hole
   single: exchange correction
   single: combination rule; Kronecker

It is worth noting that in all these potentials (except Buckingham, Eqn. :eq:`vbh`) parameters describe both the exchange and dispersion interactions at the same time, which necessitates simultaneous training of these interaction.
To account for anisotropy in exchange, a correction can be implemented using a virtual site particle on the atom that has a :math:`\sigma`-hole interacting with other particles :cite:p:`Kriz2024b`: 

.. math:: V_{EXCH,Corr}(r_{ij}) = -A_{ij}{\rm e}^{\displaystyle -b_{ij}r_{ij}}
   :label: exch_corr

where :math:`A_{ij}` and :math:`b_{ij}` are parameters to be optimized. This correction term (Eqn. :eq:`exch_corr`) does not need to be applied to all possible atom pairs, therefore a new combination rule, dubbed "Kronecker" is introduced

.. math:: A_{ij} ~=~ (1-\delta_{ij})\frac{A_i + A_j}{2}

where :math:`\delta_{ij}` is the Kronecker delta operating on particle types :math:`i` and :math:`j`. This means that only interactions between :math:`\sigma`-holes (represented by a virtual site) and atoms are non-zero. To avoid parameter explosion, the atomic :math:`A_i` are set to zero and only the virtual site :math:`A_j` is non-zero. This is reasonable since the virtual site represents a property of the :math:`\sigma`-hole of the atom it is connected to.
The arithmetic combination rule is used for :math:`b_{ij}`.

Multiple different combination rules can be used for parameters involved in van der Waals interactions, both within ACT and through the interface to OpenMM. For details, see the paper by Kříž *et al.* :cite:p:`Kriz2024a`.

----------------------------------
Treatment of long range dispersion
----------------------------------

.. index::
   single: long-range dispersion
   single: LJ-PME

The different Van der Waals potentials described above can be used with Lennard-Jones PME :cite:p:`Darden1993a,Wennberg2013a` if treated carefully. LJ-PME assumes a simple dispersion interaction given by

.. math:: V_{LJPME}(r_{ij}) ~=~ -\frac{C_{ij}}{r_{ij}^6}
   :label: ljpme

for atoms :math:`i` and :math:`j`, which differs from the potentials mentioned above. For LJ-PME, it is beneficial to use the geometric combination rule, hence

.. math:: V_{LJPME}(r_{ij}) ~=~ -\frac{C_iC_j}{r_{ij}^6}

where :math:`C_i` and :math:`C_j`, in contrast to Eqn. :eq:`ljpme`, have units of distance to the third power.

To minimize the difference between the potential used and the LJ dispersion over the whole volume outside the cut-off, and to specify correct inputs to OpenMM, starting from e.g. Eqn. :eq:`vwbh` we have to solve the following equation:

.. math:: 0 ~=~ \int_{rc}^{\infty} 4\pi r_{ij}^2\left[\left(-\frac{2\epsilon_{ij}}{1-\frac{3}{\gamma_{ij}+3}}\right) \left( \frac{\sigma_{ij}^6}{\sigma_{ij}^6+r_{ij}^6} \right) + \frac{C_iC_j}{r_{ij}^6} \right] {\rm d}r_{ij}
   :label: dispint

where we integrate from the cut-off :math:`rc` to infinity.
In this notation, we have to insert the combination rules for :math:`\epsilon`, :math:`\sigma` and :math:`\gamma`. For the special case that :math:`i` = :math:`j`,
the constant :math:`C_{ii}` can be derived using Mathematica :sup:`TM` as

.. math:: C_{ii} ~=~ \epsilon_{i}\frac{3+\gamma_{i}}{\gamma_{i}}rc^3\sigma_{i}^3\left(\pi-2 {\rm arctan}\left[\left(\frac{rc}{\sigma_{i}}\right)^3\right]\right)

which we can then convert back to a :math:`\sigma'` compatible with standard Lennard-Jones by

.. math:: \sigma'_{i} = \left(\frac{C_{ii}}{4\epsilon_{i}}\right)^{1/6}.

Note however, that we need to get effective :math:`\sigma'` for all atoms, which means the problem turns into a minimization problem where 

.. math:: \varepsilon^2 ~=~ \sum_{i,j}\left[ \int_{rc}^{\infty} 4\pi r_{ij}^2\left[\left(-\frac{2\epsilon_{ij}}{1-\frac{3}{\gamma_{ij}+3}}\right) \left( \frac{\sigma_{ij}^6}{\sigma_{ij}^6+r_{ij}^6} \right) + \frac{C_iC_j}{r_{ij}^6} \right] {\rm d}r_{ij}\right]^2
   :label: dispintsum

has to be minimized with respect to :math:`C_i` independently for each set of combination rules. In the Alexandria alkali-halide model we used the Wang-Buckingham potential (Eqn. :eq:`vwbh`) in conjunction with the combination rules due to Kong :cite:p:`Kong1973a` in which :math:`\sigma_{ij}` depends on all the :math:`\sigma`, :math:`\epsilon` and :math:`\gamma`. This makes it cumbersome to analytically derive integrals like Eqn. :eq:`dispintsum` for many combinations of potentials and combination rules.

Another problem is, that the parameters :math:`C_i` that we need to compute the long-range dispersion interaction now depend on the cut-off, which means they should preferably not be computed beforehand. In summary, the :math:`C_i` should be derived numerically given the potential and combination rules at the start of a simulation.

The ACT python interface to OpenMM does this as follows. In reciprocal space OpenMM computes, for all pairs of particles,

.. math:: V_{rec}(r_{ij}) ~=~ -\frac{C_iC_j}{r_{ij}^6}\left[1 - g(\beta r_{ij})\right], \qquad g(x) ~=~ e^{-x^2}\left(1 + x^2 + \frac{x^4}{2}\right)
   :label: disprec

where :math:`\beta` is the Ewald parameter :cite:p:`Essmann1995a`. For a pure dispersion interaction the remainder, :math:`-C_iC_j\,g(\beta r_{ij})/r_{ij}^6`, is short-ranged and is computed in direct space. That multiplication by :math:`g` cannot be applied to another potential, since its other terms, such as the repulsion, would be changed at short distances. Instead, the direct space part within the cut-off is the potential of the force field minus what reciprocal space gives the pair, as GROMACS does when the combination rules in direct and reciprocal space differ :cite:p:`Wennberg2013a`:

.. math:: V_{dir}(r_{ij}) ~=~ V_{ij}(r_{ij}) + \frac{C_iC_j}{r_{ij}^6}\left[1 - g(\beta r_{ij})\right] + S_{ij} \qquad (r_{ij} < rc)
   :label: dispdir

such that a pair has the potential of the force field, with its combination rules, up to the cut-off, and Eqn. :eq:`disprec` beyond it. The excluded pairs get the second term as well, since reciprocal space includes them.

The coefficient that a pair of particle types should have follows from the requirement that Eqn. :eq:`disprec` has the same integral over the volume beyond the cut-off as the potential,

.. math:: C_{ij} ~=~ -\int_{rc}^{\infty} r^2\, V_{ij}(r)\, {\rm d}r \left/ \int_{rc}^{\infty} \frac{1 - g(\beta r)}{r^4}\, {\rm d}r \right.
   :label: dispnum

which the interface computes numerically for every pair of particle types when a simulation starts. The second integral is close to :math:`1/(3\,rc^3)`. This is the solution of Eqn. :eq:`dispint` for any potential and any combination rules, and it contains all terms of the potential beyond the cut-off, for instance the repulsion and higher order dispersion. Since reciprocal space can only use the product :math:`C_iC_j`, the :math:`C_i` are then found by minimizing

.. math:: \varepsilon^2 ~=~ \sum_{i \le j} N_{ij} \left( C_iC_j - C_{ij} \right)^2
   :label: dispfit

where the sum is over the pairs of particle types and :math:`N_{ij}` is the number of pairs of particles of these types in the system. This is the minimization of Eqn. :eq:`dispintsum`, of which the integral is a constant times :math:`C_iC_j - C_{ij}`, starting from :math:`C_i = \sqrt{C_{ii}}`. For combination rules that yield a geometric mean for the dispersion the fit is exact, for others something remains. For a uniform density beyond the cut-off that remainder is an energy that depends on the volume :math:`V` of the box only,

.. math:: V_{res} ~=~ \frac{4\pi}{V} \sum_{i \le j} N_{ij} \left( C_iC_j - C_{ij} \right) \int_{rc}^{\infty} \frac{1 - g(\beta r)}{r^4}\, {\rm d}r
   :label: dispres

which is added to the energy, such that the pressure has it as well.

Using the whole potential in Eqn. :eq:`dispnum`, and not only its :math:`r^{-6}` term, is a choice. The other terms of a potential are not always short-ranged on the scale of the cut-off. The integral beyond the cut-off of the :math:`r^{-8}` repulsion of the 8-6 potential is :math:`0.45\,(\sigma/rc)^2` times that of its dispersion, which is 15% for :math:`\sigma` = 0.35 nm and a cut-off of 0.6 nm, where the :math:`r^{-12}` repulsion of Lennard-Jones has :math:`(\sigma/rc)^6/3`, about 1%. With the :math:`r^{-6}` term alone such terms would either be cut off, as OpenMM does for its own Lennard-Jones potential, or be in Eqn. :eq:`dispres` only. In tests with a box of water the energy then depends two to seven times more on the cut-off for the 8-6, Tang-Toennies and 14-7 potentials, the last of which has no :math:`r^{-6}` term at all, whereas it makes no difference for the Lennard-Jones, Wang-Buckingham and Buckingham potentials. The price is that the :math:`C_{ij}`, and with them the :math:`C_i`, depend on the cut-off and are no constants of the force field.

At the cut-off the potential of a pair goes from that of the force field to Eqn. :eq:`disprec`. The two are not equal there, since :math:`C_iC_j` matches an integral, not the value at the cut-off. The constant

.. math:: S_{ij} ~=~ -V_{ij}(rc) - \frac{C_iC_j}{rc^6}\left[1 - g(\beta\, rc)\right]
   :label: dispshift

in Eqn. :eq:`dispdir`, one for each pair of particle types, makes the energy continuous at the cut-off, as the potential shift of GROMACS and that of OpenMM for its own Lennard-Jones potential do. It does not change the forces. With a switching function the direct space part goes to zero at the cut-off by itself and :math:`S_{ij}` is zero.

For a box of water with test parameters, the energy beyond the cut-off that this gives is within 0.5% of a sum over the periodic images for potentials and rules with a geometric mean for the dispersion, and within 1.5% for an 8-6 potential with an arithmetic mean of :math:`\sigma` and for the 14-7 potential, for cut-offs of 0.5 and 0.6 nm. Three things should be kept in mind. For a potential that does not decay as :math:`r^{-6}`, such as the 14-7 potential or the :math:`r^{-4}` term of the 12-6-4 potential, only the integral beyond the cut-off is correct, not the dependence on the distance. The sum of the :math:`S_{ij}` over the pairs within the cut-off is part of the energy; it is small for a cut-off of 1 nm, about 0.03 kJ/mol per molecule or less in these tests, but grows rapidly for shorter cut-offs. Finally, a potential that decays as :math:`r^{-3}` or more slowly cannot be integrated and cannot be used with LJ-PME.


----------------------------------------------
Combination Rules for Van der Waals Potentials
----------------------------------------------

.. index::
   single: combination rule

In a recent paper :cite:p:`Kriz2024a` we studied the effect of combination rules on potentials for noble gases and introduced two new combination rules (Eqn. :eq:`cr_volumetric` and Eqn. :eq:`cr_invsquare` ). Here is a brief summary, copied (with permission) from that paper.

Combination rules reduce the number of parameters required for the pair-wise potentials introduced  above because
the parameters describing the interaction between dissimilar  X--Y atoms are reconstructed from parameters of homodimers X--X and Y--Y. In this way, it is necessary only to fit atomic parameters on data for homodimers.
Different sets of mathematical expression were considered, as detailed below.

.. index::
   single: combination rule; geometric
   single: geometric combination rule
   single: combination rule; arithmetic
   single: arithmetic combination rule

The two simplest expressions that have historically been used as combination rules are the geometric :cite:p:`Berthelot1898a` and arithmetic :cite:p:`Lorentz1881a` averages, respectively:

.. math:: X_{12} = \sqrt{x_{1} x_{2}}
   :label: cr_geometric

.. math:: X_{12} = \frac{x_{1}+ x_{2}}{2}
   :label: cr_arithmetic

where :math:`x_1` and :math:`x_2` are the atomic parameters. Both these rules can in principle be applied to all parameters in the Van der Waals potentials described above and the rules are well-behaved mathematically.

.. index::
   single: combination rule; Hogervorst

Hogervorst introduced a set of combination rules for 12-6 Lennard-Jones and exp-6, modified Buckingham, potential (Eqn. :eq:`MBH`) :cite:p:`Hogervorst1971a`. He proposed using Eqn. :eq:`cr_hogervorst_epsilon` for :math:`\epsilon` for both potential forms. For the :math:`\sigma` of 12-6 potential (Eqn. :eq:`12_6`), the
arithmetic mean (Eqn. :eq:`cr_arithmetic`) was used. In the case of the modified Buckingham potential (eqn. :eq:`MBH`), expression :eq:`cr_sigma5`, which depends on the combined parameters :math:`\epsilon_{1,2}` and :math:`\gamma_{1,2}` was advocated for the :math:`\sigma`, along with arithmetic mean for :math:`\gamma`. 

.. math:: X_{12} = \frac{2 x_{1} x_{2}}{x_{1} + x_{2}}
   :label: cr_hogervorst_epsilon

.. math:: \sigma_{12}^6 = \sqrt{\frac{\epsilon_1\gamma_1\sigma_1^6}{\gamma_1 - 6}  \frac{\epsilon_2\gamma_2\sigma_2^6}{\gamma_2 - 6}} \frac{(\gamma_{1,2}-6)}{\gamma_{1,2}\epsilon_{1,2}}
   :label: cr_sigma5

.. index::
   single: combination rule; Yang

Where the :math:`\gamma`:sup:`1,2` used Eqn. :eq:`cr_arithmetic` and :math:`\epsilon`:sup:`1,2` Eqn. :eq:`cr_hogervorst_epsilon`. 
It should be noted that equation :eq:`cr_hogervorst_epsilon` is ill-behaved if both :math:`x_1` and :math:`x_2` are zero, while Eqn. :eq:`cr_sigma5`
is ill-behaved if either :math:`\gamma_{1,2}` or :math:`\epsilon_{1,2}` is zero.
Yang *et al.* :cite:p:`Yang2018_combination` introduced an expression  for the Morse potential :cite:p:`Morse1929a`, using Eqn. :eq:`cr_hogervorst_epsilon` for :math:`\epsilon`, while eqn. :eq:`cr_yang` is used for :math:`\sigma` and  :math:`\gamma`. 

.. math:: X_{12} = \frac{x_{1} x_{2}(x_1 + x_2)}{x_{1}^2 + x_{2}^2}
   :label: cr_yang

.. index::
   single: combination rule; Mason

The expression for :math:`\gamma`  proposed by Mason :cite:p:`Mason1955a` for the exp-6 potential has the form

.. math:: \gamma_{12} = \sqrt{\sigma_1 \sigma_2} \left(\frac{\gamma_1}{2\sigma_1}+  \frac{\gamma_2}{2\sigma_2}\right)
   :label: f10

.. index::
   single: combination rule; Waldman-Hagler
   single: combination rule; Qi

Waldman and Hagler :cite:p:`Waldman1993a` introduced expressions :eq:`cr_whepsilon` for :math:`\epsilon` and  :eq:`cr_whsigma` for :math:`\sigma`
 to reproduce experimental well-depths and interaction distances.

.. math:: \epsilon_{12} = \sqrt{\epsilon_1  \epsilon_2}\frac{2\sigma_1^3\sigma_2^3}{\sigma_1^6+\sigma_2^6}\\
   :label: cr_whepsilon

.. math:: X_{12} = \left(\frac{X_1^6+X_2^6}{2}\right)^{1/6}
   :label: cr_whsigma

Although Eqn. :eq:`cr_whsigma` was devised for :math:`\sigma` we have evaluated it for other parameters here as well, hence the notation with :math:`X`. Qi and coworkers advocated the use of buffered 14-7 Lennard-Jones potential (Eqn. :eq:`14_7`) due to Halgren :cite:p:`Halgren1992a`, alongside  combination expressions :eq:`cr_whepsilon` for :math:`\epsilon` and  :eq:`f7` for :math:`\sigma`: :cite:p:`qi_general_2016` 

.. math:: X_{12} = \frac{x_1^3+x_2^3}{x_1^2+x_2^2}
   :label: f7

.. index::
   single: combination rule; harmonic mean

A further relation, the harmonic mean rule, was proposed by Halgren :cite:p:`Halgren1992a`:

.. math:: X_{12} =  \frac{4 x_1 x_2}{(x_1^{1/2}+x_2^{1/2})^2}
   :label: cr_harmonic_mean


.. index::
   single: combination rule; volumetric
   single: combination rule; inverse square

Finally, we introduce two new combination rules that we have not seen published previously. Since the :math:`\sigma` in most potentials can be interpreted as a Van der Waals radius, we introduced a relation averaging  third powers, corresponding to an atomic volume :cite:p:`Kriz2024a`:

.. math:: \sigma_{12} = \left(\frac{\sigma_1^3+\sigma_2^3}{2}\right)^{1/3}.
   :label: cr_volumetric

In addition, we applied the following rule for in particular :math:`\epsilon` since it yield an :math:`X_{12}` that is smaller than the geometric one (Eqn. :eq:`cr_geometric`):

.. math:: X_{12} = \left(\frac{2}{x_1^{-2}+x_2^{-2}}\right)^{1/2}
   :label: cr_invsquare

The combination relations described above were permuted with each other into new combination rules. In this way, relations that depend on only one parameter type were used for any parameter. Relations depending on multiple parameters  were used only for the specific parameter type combination they depend on (e.g. Eqn. :eq:`cr_whepsilon` was only used for :math:`\epsilon`, using homodimer :math:`\epsilon` and :math:`\sigma`). 
In our previous work on alkali halides :cite:p:`Walz2018a` we used combination rules according to eqn. :eq:`cr_sigma5` for :math:`\sigma`, eqn. :eq:`cr_hogervorst_epsilon` for :math:`\epsilon` and eqn. :eq:`cr_arithmetic` for :math:`\gamma` with the Wang-Buckingham potential (Eqn. :eq:`vwbh`).

.. index::
   single: combination rule; generalized mean

A number of these combination rules can be written using the generalized mean equation :cite:p:`Hohm2026a`

.. math:: M_p(x_1,x_2,...,x_N) = \left(\frac{1}{N}\sum_{i=1}^N x_i^p\right)^{1/p}
   :label: cr_genmean

for :math:`p \ne 0`. For :math:`p = 0`, Eqn. :eq:`cr_genmean` turns into the geometric rule. :numref:`tab-genmean` lists other well-known combination rules and their respective exponent :math:`p`. Hohm also describes combinations of the generalized mean and other similar expressions, but the most important observation he made was that the exponent :math:`p` can be varied at will :cite:p:`Hohm2026a`. In the ACT it is possible to train this parameter along with the Van der Waals parameters.

.. table:: Correspondence between well-known combination rules and the generalized mean equation :eq:`cr_genmean`.
   :name: tab-genmean
   
   +------+-------------------------------+-----------------------------+
   | p    |  Name                         | Equation                    |
   +======+===============================+=============================+
   |  -2  | Inverse Square                | :eq:`cr_invsquare`          |
   +------+-------------------------------+-----------------------------+
   |  -1  | Hogervorst :math:`\epsilon`   | :eq:`cr_hogervorst_epsilon` |
   +------+-------------------------------+-----------------------------+
   | -1/2 | Harmonic Mean                 | :eq:`cr_harmonic_mean`      |
   +------+-------------------------------+-----------------------------+
   |   0  | Geometric                     | :eq:`cr_geometric`          |
   +------+-------------------------------+-----------------------------+
   |   1  | Arithmetic                    | :eq:`cr_arithmetic`         |
   +------+-------------------------------+-----------------------------+
   |   3  | Volumetric                    | :eq:`cr_volumetric`         |
   +------+-------------------------------+-----------------------------+
   |   6  | Waldman-Hagler :math:`\sigma` | :eq:`cr_whsigma`            |
   +------+-------------------------------+-----------------------------+

The ACT does not evaluate Eqn. :eq:`cr_genmean` as it stands for two values, since the power :math:`1/p` loses precision for a small exponent, the relative error being the machine precision divided by :math:`p`, and since the powers overflow for a large one. With the geometric mean :math:`g = \sqrt{x_1 x_2}` and :math:`u = \frac{1}{2}\ln(x_2/x_1)` the same function is

.. math:: M_p(x_1,x_2) = g\,\exp\left(\frac{\ln\cosh(p u)}{p}\right)
   :label: cr_genmean_cosh

which is precise for any exponent. For a small :math:`p` the argument of the exponential function is :math:`p u^2/2`, such that :math:`M_p` passes through the geometric mean at :math:`p = 0` without a step, which matters when the exponent is trained. The values have to be non-negative. If one of them is zero the result is the limit of Eqn. :eq:`cr_genmean`: the other value times :math:`2^{-1/p}` for :math:`p > 0`, and zero for :math:`p \le 0`.

===================
Bonded interactions
===================

.. index::
   single: bonded interactions

------------------
Harmonic potential
------------------

.. index::
   single: bond; harmonic potential

Bond vibrations can be described using a harmonic term based on the bond length :math:`r_{ij}`

.. math:: V_b(r_{ij}) ~=~ \frac{k_{ij}^{b}}{2}\left(r_{ij}-r_{ij}^0\right)^2 + E_{ij}^{b},
   :label: harmonic_bond

where :math:`k_{ij}^{b}` is the force constant (parameter *kb*), :math:`r_{ij}^0` is the equilibrium bond length (parameter *bondlength*) and :math:`E_{ij}^{b}` is the energy of the bond at its minimum (parameter *bondenergy*), which only matters for absolute energies, see :ref:`sec-redundancy`. 

------------------
Morse potential
------------------

.. index::
   single: Morse potential
   single: bond; Morse potential

A Morse potential :cite:p:`Morse1929a` can be used, with one addition:

.. math:: V_M(r_{ij}) ~=~ D_{ij}^e\left[{\rm e}^{\displaystyle{-2\beta_{ij}(r_{ij}-r_{ij}^0)}}-2{\rm e}^{\displaystyle{-\beta_{ij}(r_{ij}-r_{ij}^0)}}\right] + D_{ij}^0
   :label: morse

The term :math:`D_{ij}^e` roughly corresponds to a dissociation energy, however since there are Coulomb and/or Buckingham interactions between the atoms as well, the total "bond" potential is given by the sum of three terms and a correction term :math:`D_{ij}^0` is needed to get the correct energy minimum. 

------------------
Wei-Hua potential
------------------

.. index::
   single: Wei-Hua potential
   single: bond; Wei-Hua potential

In a very recent study we found the potential due to Hua :cite:p:`Hua1990a,Hua1990b` to be the best compromise between accuracy of the vibrational frequencies and computational cost :cite:p:`Maaren2025a`. 
It is given by:

.. math:: U(r) ~=~ D_e\left(\left[ \frac{1-e^{-b(r-r_e)}}{1-ce^{-b(r-r_e)}} \right]^2 - 1 \right)
   :label: hua

where :math:`D_e` is the well-depth, :math:`r_e` the equilibrium bond length, and :math:`b` and :math:`c` are constants with :math:`\|c\| < 1`. 

For :math:`c = 0` this is the Morse potential. For a positive :math:`c` the denominator is zero, and the potential infinite, at the distance

.. math:: r_p ~=~ r_e + \frac{\ln c}{b}
   :label: hua_pole

which is shorter than the bond length. At distances below :math:`r_p` the potential is finite again and of no use. The pole is at a distance that atoms cannot be at, zero or less, if

.. math:: c\,e^{b r_e} ~\le~ 1
   :label: hua_pole_condition

which holds for the bonds with a positive :math:`c` in the paper of Hua :cite:p:`Hua1990a` (:math:`x_0 < 1` there): HF, H\ :sub:`2` and CO, with :math:`c` from 0.04 to 0.17 and :math:`b` from 16 to 22 nm\ :sup:`-1`. A negative :math:`c` has no pole. Since :eq:`hua_pole_condition` ties three parameters together, *alexandria geometry_ff* sets the bounds for training such that it holds for all values within them: :math:`b` can reach 30 nm\ :sup:`-1` (option *-beta_max*) and the maximum of :math:`c` is, for each bond, :math:`e^{-b r_e}` of the largest :math:`b` and the largest bond length. That leaves a :math:`c` of up to about 0.05 for bonds to hydrogen and almost none for bonds of 0.15 nm and longer. A force field with wider bounds, as *geometry_ff* made them before, can give a pole within the range of the bond lengths of the compounds, in particular when training starts from random values (*train_ff -random_init*), with energies and forces that are beyond any limit.

----------------------
Quartic bond potential
----------------------

.. index::
   single: quartic bond potential
   single: bond; quartic potential

The potential QUARTIC_BONDS is a polynomial of the fourth order in the deviation of the bond length from a reference length :math:`r_{ij}^0`

.. math:: V_{qb}(r_{ij}) ~=~ \sum_{n=0}^4 C_n \left(r_{ij}-r_{ij}^0\right)^n
   :label: quartic_bond

which has the same form as the quartic angle potential (:eq:`quartic_angle`). In the force field file the reference length is called bondlength and the coefficients cb0 to cb4, with units from kJ/mol for :math:`C_0` to kJ/mol/nm\ :sup:`4` for :math:`C_4`. The constant :math:`C_0` is the energy of the bond at the reference length, as the bond energy of the harmonic potential, and with :math:`C_2` only the potential is the harmonic one (:eq:`harmonic_bond`) with :math:`k^b = 2 C_2`. A linear term moves the minimum away from the reference length. The potential has no lower bound if :math:`C_4` is negative, or if it is zero and :math:`C_3` is not.

When *alexandria geometry_ff* makes the parameters, :math:`C_1` is zero and fixed and the other coefficients are those of the expansion of a Morse potential (:eq:`morse`) around its minimum, :math:`C_2 = k^b/2`, :math:`C_3 = -\beta C_2` and :math:`C_4 = 7\beta^2 C_2/12`, with the default force constant of the harmonic bond and the steepness :math:`\beta` of the option *-beta*. GROMACS has no such potential: in a GROMACS topology written by ACT these bonds have no parameters.

---------------
Angle potential
---------------

.. index::
   single: angle potential
   single: angle; harmonic potential

Angle vibrations are described using a harmonic term based on the angle :math:`\theta_{ijk}`

.. math:: V_a(\theta_{ijk}) ~=~ \frac{k_{ijk}^{\theta}}{2}\left(\theta_{ijk}-\theta_{ijk}^0\right)^2,
   :label: harmonic_angle

where :math:`k_{ijk}^{\theta}` is the force constant, and :math:`\theta_{ijk}^0` is the equilibrium angle. 

-----------------------
Quartic angle potential
-----------------------

.. index::
   single: quartic angle potential
   single: angle; quartic potential

The potential QUARTIC_ANGLES is a polynomial of the fourth order in the deviation of the angle from a reference angle :math:`\theta_{ijk}^0`

.. math:: V_q(\theta_{ijk}) ~=~ \sum_{n=0}^4 C_n \left(\theta_{ijk}-\theta_{ijk}^0\right)^n
   :label: quartic_angle

as the quartic angle potential of GROMACS (angle of type 6), which is what it becomes in a GROMACS topology written by ACT. In the force field file the reference angle is called angle, in degrees, and the coefficients ct0 to ct4, with units from kJ/mol for :math:`C_0` to kJ/mol/rad\ :sup:`4` for :math:`C_4`. With :math:`C_2` only the potential is the harmonic one (:eq:`harmonic_angle`) with :math:`k^{\theta} = 2 C_2`. A linear term moves the minimum away from the reference angle, and the potential has no lower bound if :math:`C_4` is negative, or if it is zero and :math:`C_3` is not.

When *alexandria geometry_ff* makes the parameters the potential starts as the harmonic one: :math:`C_2` is half the force constant of the option *-kt*, :math:`C_0` and :math:`C_1` are zero and fixed, and :math:`C_3` and :math:`C_4` are zero and can be trained, where :math:`C_3` can get either sign and :math:`C_4` cannot become negative.

------------------------------------
Angle potential for linear compounds
------------------------------------

.. index::
   single: linear angle potential
   single: angle; linear

The reference position, corresponding to a minimum energy structure, :math:`\mathbf{x}_j^0` for a central atom :math:`j` in a linear triplet of atoms 
:math:`i,j,k` is given by

.. math:: \mathbf{x}_j^0 ~=~ {\rm a}\, \mathbf{x}_i + (1-{\rm a})\, \mathbf{x}_k 
   :label: linang

where :math:`a` is a constant defined by the bond-lengths :math:`i-j` and :math:`j-k`.  In a group with bonds :math:`i-j` and :math:`j-k` with lengths :math:`b_{ij}` and :math:`b_{jk}` respectively, the constant is

.. math:: a ~=~ \frac{b_{jk}}{b_{ij}+b_{jk}}.
   :label: eqna

If the order of atoms is flipped  :math:`a` will change to :math:`1-a`. The potential :math:`V_{lin}` is then given by

.. math:: V_{lin} ~=~ \frac{{\rm k}_{lin}}{2} \left(\mathbf{x}_j - \mathbf{x}_j^0\right)^2 
   :label: vlin

with k :sub:`lin` the force constant :cite:p:`Spoel2020a`. 

-------------------------------------
Cross terms between bonds and angle
-------------------------------------

.. index::
   single: bond-angle cross term
   single: bond-bond cross term
   single: angle; cross terms with the bonds
   single: water; flexible TIP4P

The potential CROSS_BOND_ANGLES couples the two bonds of an angle :math:`i,j,k`, with :math:`j` the central atom, to each other and to the distance between the outer atoms :math:`i` and :math:`k`. With the deviations from the equilibrium distances

.. math:: d_1 ~=~ \left|\mathbf{x}_i-\mathbf{x}_j\right|-r_{1e}, \qquad d_2 ~=~ \left|\mathbf{x}_k-\mathbf{x}_j\right|-r_{2e}, \qquad d_3 ~=~ \left|\mathbf{x}_i-\mathbf{x}_k\right|-r_{3e}

it is the sum of three terms

.. math:: V_{cross} ~=~ k_{r\theta}\, d_3 \left(d_1 + d_2\right) + k_{rr'}\, d_1 d_2 + \frac{k_{UB}}{2}\, d_3^2
   :label: crossba

where :math:`r_{1e}` and :math:`r_{2e}` are the equilibrium lengths of the bonds :math:`i-j` and :math:`k-j`, and :math:`r_{3e}` is the equilibrium distance between :math:`i` and :math:`k`. The first term is the bond-angle cross term and the second the bond-bond cross term of GROMACS (angles of type 4 and 3), the third is a harmonic potential on the distance between the outer atoms, as in the Urey-Bradley potential. The force constants :math:`k_{r\theta}` and :math:`k_{rr'}` can be negative. In the force field file the parameters are called r1e, r2e, r3e, krt, krr and kub, where r1e belongs to the bond of the first atom in the identifier of the angle, for instance the C-O bond in c3_b~o3_b~h_b, whatever the order of the atoms in the molecule.

Together with a Morse potential (:eq:`morse`) for the bonds this is the intramolecular potential of the flexible TIP4P model of water :cite:p:`Lawrence2003a`. The harmonic term is what keeps the angle in place: the two cross terms are zero for any angle as long as the bonds have their equilibrium lengths, and a molecule like water has no stable bent structure with these alone. In a GROMACS topology written by ACT the angle becomes up to three angles, of type 4, of type 3 and of type 5 (Urey-Bradley) without angle part, where the last two are left out if their force constant is zero.

-----------------------
Out-of-plane vibrations
-----------------------

.. index::
   single: out-of-plane vibration
   single: improper dihedral

Finally, out-of-plane vibrations are treated by another harmonic potential

.. math:: V_i(\phi_{ijkl}) ~=~ \frac{k_{ijkl}^{\phi}}{2}\phi_{ijkl}^2,
   :label: vimproper

where :math:`k_{ijkl}^{\phi}` is the force constant and :math:`\phi_{ijkl}` is defined by the angle between the two planes :math:`i,j,k` and :math:`j,k,l`. This potential was historically termed *improper dihedral*.

------------------
Torsion potential
------------------

.. index::
   single: torsion potential
   single: Ryckaert-Bellemans potential

A torsion potential is implemented using a Fourier series:

.. math:: V_{d}(\phi_{ijkl}) ~=~ \sum_{n=0}^5 c_n {\rm cos}^n(\pi+\phi_{ijkl})
   :label: vfourier

where :math:`c_n` are constants and the torsion angle is defined as above. The constant :math:`\pi` is added to be compatible with the Ryckaert-Bellemans potential :cite:p:`Ryckaert1975a` that is implemented in simulation codes like GROMACS :cite:p:`Spoel2005a` and OpenMM :cite:p:`Eastman2010a`.

---------------
Proper dihedral
---------------

.. index::
   single: proper dihedral

A simpler torsion potential is implemented for backward compatibility as:

.. math:: V_{d}(\phi_{ijkl}) ~=~ k_p \left(1 + {\rm cos}(n \phi_{ijkl} - \phi_0)\right)
   :label: vproper

where :math:`k_p` is the force constant (parameter *kp*), :math:`n` is the multiplicity (parameter *mult*, the number of minima in 360 degrees) and :math:`\phi_0` is an offset angle (parameter *phi0*). For a positive :math:`k_p` the energy is between zero and :math:`2k_p`. This is the same form as the periodic torsion of GROMACS and OpenMM.

==================
Special potentials
==================

.. index::
   single: flat-bottom position restraint
   single: position restraint

The ACT includes a flat-bottom position restraint potential according to

.. math:: 
   V_{fbpr}(r) = \begin{cases}
   0 & \hspace{2cm} r \leq r_0 \\
   \frac{k}{2}(r-r_0)^2 & \hspace{2cm} r > r_0
   \end{cases}
   :label: vfbpr

where :math:`k` is the force constant and :math:`r_0` the radius of the sphere (centered at the origin) in which the potential is zero.
The flat-bottom potential is activated by flags to the *alexandria simulate* command. It is useful
mainly to keep molecules close to the origin and prevent them from flying into outer space.

==================
Virtual Sites
==================

.. index::
   single: virtual site
   single: lone pair
   single: TIP4P

A virtual site is an extra point, located at a defined position in a molecule. A variety of virtual site options is currently implemented within the ACT framework:

  * a virtual site on top of an atom (VSITE1) :cite:p:`Spoel2025a`
  * a virtual sites along the bond (VSITE2) for the description of anisotropic charge distribution and exchange :cite:p:`Kriz2024b` such as encountered in :math:`\sigma` holes
  * a virtual site on the bisector of a angle, like in the TIP4P water model :cite:p:`Jorgensen1983a` (VSITE3S) or in alcohol (VSITE3)
  * off-plane virtual sites for modeling lone-pairs in :math:`{\mathrm sp}^3` hybridized compounds, such as water (VSITE3SOUT, symmetric) or asymmetric for compounds like alcohols :cite:p:`Mahoney2000a,Kriz2024b`.
  * Four-particle virtual sites (VSITE4) to model a lone-pair on an amine group.


==================
Total energy
==================

.. index::
   single: total energy
   single: exclusions

The total energy :math:`E` of a compound then follows from 

.. math::
    E ~=~ V_{vdw}(r_{ij})+V_{coul}(r_{ij})+V_{pol}(r_{cs})+V_b(r_{ij})+V_a(\theta_{ijk})+V_i(\phi_{ijkl}) + V_{d}(\phi_{ijkl}).
   :label: energy
   
Finally, it should be noted that the number of excluded neighbors is user-configurable. That means that atoms that are covalently bonded can interact both through the Buckingham (or Lennard-Jones) and Coulomb potentials, and through the bonded potentials. The main reason for this is that the
short-range Coulomb interactions yield polarization anisotropy that is difficult to reproduce by a non-interacting model.
To make sure that the forces on the atoms in a molecule are zero in the reference  minimum-energy structure from quantum chemistry, both bond lengths :math:`r_{ij}^0` and angles :math:`\theta_{ijk}^0` can be treated as free parameters, that may differ substantially from the reference geometry. 
The number of exclusions can be selected separately for Coulomb and Van der Waals forces.

In total there are up to seven "atom" parameter types (:math:`\epsilon`, :math:`\sigma`, :math:`\gamma`, :math:`\delta`, :math:`\zeta`, :math:`q_s`,  and :math:`\alpha`) and 7-14 "bond" parameter types (:math:`k^b`, :math:`D^e`, :math:`r^0`, :math:`r^{max}`, :math:`k^{\theta}`, :math:`\theta^0`, :math:`k^{lin}` and :math:`c_{n}`) where :math:`n` is the dihedral term index running from 0 to 6 to determine. 
All the atomic parameters are taken to be hybridization state dependent (corresponding to, for instance, sp :sup:`1`, sp :sup:`2` and sp :sup:`3` carbon atoms).

