.. _sec-redundancy:

********************
Parameter Redundancy
********************

.. index::
   single: parameter redundancy
   single: redundancy; of parameters

Some force field parameters change the training observables only in a fixed
combination with other parameters. Training then cannot determine each of them:
any change of one can be undone by a change of the others, and an MCMC chain
wanders along such a combination without changing :math:`\chi^2`. Parameters on
which no trained observable depends at all are the extreme case: every move is
accepted, which costs steps, and the force field that is written holds an
arbitrary value. The ACT finds these redundancies exactly from the topologies of
the training set, since the three kinds that matter are linear in the parameters.

=========================
Additive energy constants
=========================

Several bonded potentials have a parameter that adds a constant to the energy at
every geometry: *bondenergy* of the harmonic bond (Eq. :eq:`harmonic_bond`),
:math:`D^0` of the Morse potential (Eq. :eq:`morse`), :math:`c_0` of the Fourier
dihedral (Eq. :eq:`vfourier`), *cb0* and *ct0* of the quartic bond and angle
(Eqs. :eq:`quartic_bond` and :eq:`quartic_angle`), and the well depth
:math:`D_e` of the cubic bond. Such a constant does not change forces,
frequencies, or differences of energies between conformations, but only the
absolute energy of a compound, which is

.. math:: E_m ~=~ \sum_{c} n_{mc}\, s_c\, p_c ~+~ \cdots
   :label: redundancy_constants

where :math:`n_{mc}` is the number of interactions of compound :math:`m` with
constant :math:`p_c` and :math:`s_c = \pm 1` its sign in the potential. Only the
compounds whose absolute energy is trained (*-fc_epot* with DeltaE0 reference
data) determine the constants:

* A constant that occurs in none of these compounds is *undetermined*. This is
  always the case when only interaction energies are trained, for instance with
  SAPT data of dimers, since the bonded energies of the monomers in the dimer
  cancel exactly.
* Otherwise the constants are determined up to the null space of the matrix
  :math:`n_{mc} s_c`. The number of dihedrals of a type in a compound often
  follows from the numbers of its bonds, so many :math:`c_0` are redundant with
  the bond energies. In a training set of 184 compounds with DeltaE0 (SPICE),
  79 of 143 :math:`c_0` were redundant.

========================================
Electronegativities and bond corrections
========================================

With the EEM and SQE algorithms (see :ref:`sec-partialq`) the electronegativities
enter the charges only through the right hand side, Eq. :eq:`sqe_rhs`, that is,
through

.. math:: \chi_i' ~=~ \chi_i + \sum_{k=1}^{M_i}\Delta\chi_{ik}
   :label: redundancy_chi

for each atom :math:`i`, and only through differences of :math:`\chi_i'` between
atoms of a fragment. A change of the parameters that changes every
:math:`\chi_i'` of a fragment by the same amount leaves its charges, and so all
electrostatic observables, unchanged. Hence a shift of all :math:`\chi` by a
constant is always redundant, and fixing one :math:`\chi` (in many force fields
that of a hydrogen type) removes it. Fixing more than one is a real restriction
of the model, not a removal of redundancy. Small fragments can add more: in water,
which is always a fragment of its own, :math:`\chi` of the oxygen, :math:`\chi`
of the hydrogen and :math:`\Delta\chi` of the O-H bond only enter through one
difference, so two of the three are redundant.

==========================
Hardness and bond hardness
==========================

The hardness :math:`\eta_i` is on the diagonal of :math:`J` and enters the SQE
matrix, Eq. :eq:`sqe_matrix`, together with :math:`\Delta\eta`. The entries of
the matrix are linear in :math:`\eta` and :math:`\Delta\eta`, and so is the term
with the total charge in Eq. :eq:`sqe_rhs`. A change of the parameters that
leaves all of them unchanged leaves the charges unchanged. The hardness of an
atom with two or more bonds is on the off-diagonal elements of the bonds that
share it and is determined, but the hardness of an atom type that only has one
bond, such as a hydrogen or a carbonyl oxygen, only appears on the diagonal
element of that bond, exactly like the :math:`\Delta\eta` of the bond. One of
the two is redundant. For charged fragments the hardness also enters the right
hand side, through the reference charge :math:`q_{\mathrm{tot}}/N`. Such a
redundancy is reported as *exact for neutral fragments only*: only the charged
fragments determine it, through a term that stems from the choice of the
reference charge.

==================
How it is computed
==================

For each kind, the ACT builds the matrix that maps the trained parameters onto
the quantities above (the absolute energies of the compounds, :math:`\chi_i'` of
the atoms with a free constant for each fragment, and the entries of the SQE
matrix and the right hand side). Fragments and compounds with the same topology
give the same rows and are used once. The parameters are taken in an order of
preference, and a parameter whose column is a linear combination of the columns
before it is redundant: it has the same effect on the observables as that
combination of the others. The order is

* the constants of bonds before those of angles and dihedrals, so that the
  :math:`c_0` rather than the bond energies are reported,
* :math:`\Delta\chi` before :math:`\chi`, and :math:`\chi` of the type with the
  fewest atoms first, so that :math:`\chi` of the most frequent type is reported
  for the shift of all :math:`\chi`,
* :math:`\Delta\eta` before :math:`\eta`, so that :math:`\eta` of an atom type
  with one bond rather than the :math:`\Delta\eta` of its bonds is reported.

Fixing one parameter of each redundant combination, at any value, does not change
what the training can reach, as long as the others stay within their bounds.

==================
Using the analysis
==================

**edit_ff** analyses a force field for a set of compounds, without training:

.. code-block:: bash

   alexandria edit_ff -ff ff.xml -mp compounds.xml -sel selection.dat -redundancy report

Only the Train compounds of the selection are used. *-fit* gives the names of the
trained parameters (all mutable ones by default) and *-noepot* says that no
absolute energy is trained. With *-redundancy fix* the redundant and the
undetermined parameters become Fixed at their values in the force field written
with *-o*. With *-json* the report is part of the JSON output as *redundancy*.
A report looks like::

   Parameters of energy constant: 173 trained, 82 redundant
   Parameters of electronegativity: 33 trained, 1 redundant
   Parameters of hardness: 47 trained, 10 redundant
   Undetermined: BONDS c2_b~h2_b bondenergy, no compound with a trained absolute energy has it
   Redundant electronegativity: ELECTRONEGATIVITYEQUALIZATION ow_z chi ~ -0.333333*(BONDCORRECTIONS hw_z~ow_z delta_chi)
   Redundant hardness: ELECTRONEGATIVITYEQUALIZATION hc_z eta ~ +1*(BONDCORRECTIONS c3_z~hc_z delta_eta) (exact for neutral fragments only)

where *A ~ B* means that A has the same effect on the training observables as B.

**train_ff** analyses the trained parameters for the training set before it
trains, with the option *-redundancy*:

* *auto* (default): parameters on which no trained observable depends are left out
  of the training, and the redundant combinations are listed,
* *fix*: one parameter of each redundant combination is left out as well,
* *report*: the redundancy is only listed,
* *none*: no analysis.

The parameters that are left out keep their value and mutability in the force
field that is written. The report is in the log file and in the JSON output.

Parameters that are only *nearly* redundant, such as :math:`D^e`, :math:`D^0` and
:math:`\beta` of a Morse potential, whose minimum :math:`D^0 - D^e` and curvature
:math:`2D^e\beta^2` determine most of what is trained, are not found from the
topologies. The two-dimensional sensitivity analysis (*-sensitivity 2D*, see
:ref:`sec-sensitivity`) reports them as soft modes of the Hessian of
:math:`\chi^2` after training.
