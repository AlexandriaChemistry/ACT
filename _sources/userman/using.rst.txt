*************
Using the ACT
*************

.. index::
   single: alexandria (program)

To use the ACT, you first need to install the ACT. Once you have finished that, please try the command::

  alexandria -h  

and::

  alexandria help commands

the output of which is given in :numref:`tab-act-commands` .

.. table:: Commands available in the alexandria program.
   :name: tab-act-commands

   +-------------+------------------------------------------------------------+
   | **Command** | **Description**                                            |
   +=============+============================================================+
   | b2          | Compute second virial coefficient as a function of         |
   |             | temperature.                                               |
   +-------------+------------------------------------------------------------+
   | edit_ff     | Manipulate and compare force field files in various ways   |
   |             | and test whether reading and writing works. Can analyze    |
   |             | which parameters are close to their bounds, change values  |
   |             | and bounds, set combination rules, and check the           |
   |             | parameters with *-validate*: values within their bounds,   |
   |             | minimum not above maximum, non-negative parameters not     |
   |             | negative, and each parameter defined once.                 |
   +-------------+------------------------------------------------------------+
   | edit_mp     | Utility to merge a number of molecular property files. Can |
   |             | also test reading and writing the molecular property file. |
   |             | It can also check the molecular                            |
   |             | property file for missing hydrogens and for whether it is  |
   |             | possible to generate topologies for all compounds.         |
   |             | Finally it can generate charges for all compounds. With    |
   |             | *-validate* it checks that all experiments of a compound   |
   |             | and all occurrences of a molecule list the atoms in the    |
   |             | same order, see :ref:`below <sec-validatemp>`.             |
   +-------------+------------------------------------------------------------+
   | gen_ff      | Generate a force field file from a user specification.     |
   +-------------+------------------------------------------------------------+
   | gentop      | Generate a molecular topology and coordinates based on     |
   |             | structure files, as input for OpenMM or GROMACS.           |
   +-------------+------------------------------------------------------------+
   | geometry_ff | Deduce bond/angle/dihedral distributions from a set of     |
   |             | structures and add those to a force field file.            |
   +-------------+------------------------------------------------------------+
   | help        |  Print help information.                                   |
   +-------------+------------------------------------------------------------+
   | merge_ff    | Utility to merge a number of force field files and write a |
   |             | new file with average parameters. Can also write a LaTeX   |
   |             | table.                                                     |
   +-------------+------------------------------------------------------------+
   | min_complex | Generate inputs for an energy scan.                        |
   +-------------+------------------------------------------------------------+
   | minimize    | Minimize the energy of a molecule or complex with respect  |
   |             | to the coordinates, with a force field from the ACT. Atoms |
   |             | can be frozen with an index file and bonds and angles      |
   |             | constrained. Writes the minimized structure and a log      |
   |             | file; *simulate -minimize* does the same before a          |
   |             | simulation.                                                |
   +-------------+------------------------------------------------------------+
   | nma         | Perform normal mode analysis and compute vibrational       |
   |             | frequencies and thermochemistry properties.                |
   +-------------+------------------------------------------------------------+
   | simulate    | Perform a MD simulation and generate a trajectory.         |
   +-------------+------------------------------------------------------------+
   | train_ff    | Train a force field to reproduce reference data.           |
   +-------------+------------------------------------------------------------+




Note that one can get detailed help for the alexandria modules using the -h flag, e.g.::

  alexandria train_ff -h.

.. index::
   single: Python utilities
   single: scripts

In addition to the *alexandria* program, the ACT 
contains a number of python scripts and utilities (:numref:`tab-scripts` ), some of which are needed for the quantum chemistry calculations as well (see Sections :ref:`sapt` and :ref:`qmdata`).

.. table:: Python utilities available in the ACT.
   :name: tab-scripts

   +---------------------+---------------------------------------------------------+
   | **Command**         | **Description**                                         |
   +=====================+=========================================================+
   | coords2molprop      | Read a bunch of structure files containing molecule     |
   |                     | dimers A-B and write a molprop file.                    |
   +---------------------+---------------------------------------------------------+
   | dimer_scan          | Compute dimer potentials for along a user-defined       |
   |                     | distance between two molecules.                         |
   +---------------------+---------------------------------------------------------+
   | donchev2molprop     | Convert dimer interactions from the Donchev paper       |
   |                     | :cite:p:`Donchev2021a`  to a molprop file.              |
   +---------------------+---------------------------------------------------------+
   | gauss2molprop       | Read a Gaussian output file from the Alexandria         |
   |                     | library :cite:p:`Ghahremanpour2018a` to a molprop file. |
   +---------------------+---------------------------------------------------------+
   | generate_mp         | Read and process many Gaussian output files from the    |
   |                     | Alexandria library :cite:p:`Ghahremanpour2018a` and     |
   |                     | generate a molprop file.                                |
   +---------------------+---------------------------------------------------------+
   | install_act         | Script to install the ACT                               |
   +---------------------+---------------------------------------------------------+
   | molselect           | Make a selection file based on compounds from  the      |
   |                     | Alexandria Library.                                     |
   +---------------------+---------------------------------------------------------+
   | ncia2molprop        | Read an xyz file and write a molprop file.              |
   +---------------------+---------------------------------------------------------+
   | plot_convergence    | Read an ACT training log file and plot the converge     |
   |                     | of the parameters as a function of generations in the   |
   |                     | evolution of the gene pool.                             |
   +---------------------+---------------------------------------------------------+
   | reshuffle_selection | Read a selection file and randomly assign Train         |
   |                     | status to entries, then write a new selection file.     |
   +---------------------+---------------------------------------------------------+
   | view_fitness        | Visualizes the fitness per generation of a GA/HYBRID    |
   |                     | by plotting the maximum, minimum, mean, and median,     |
   |                     | for an example see :numref:`fig-ga-ftrain`              |
   +---------------------+---------------------------------------------------------+

.. figure:: ../images/ga_ftrain.pdf
   :name: fig-ga-ftrain
   :align: center  
   :width: 90% 

   Sample convergence plot from a HYBRID training, generated by the view_fitness script.

.. _sec-files:
   
----------------
ACT File formats
----------------

.. index::
   single: file formats
   single: selection file
   single: force field file
   single: molprop file

The ACT contains a number of specific file formats, in principle all of them generated by the ACT itself through scripts (:numref:`tab-scripts`) or *alexandria* (:numref:`tab-act-commands`). The files are listed below:

* Selection file, with *.dat* extension.  List of monomers or dimers and designation on whether they are part of the train or test set. In case of dimers, the two compounds are separated by a hash (#) symbol.::

    water#ethanol|Test
    water#water|Train
    ethanol#ethanol|Train

  A line may have a third field with the weight of the compound in the training, a number that is zero or larger. The compound then counts as if it were in its data set that many times (Sec. :ref:`sec-compound-weights`), without the field the weight is one. A compound with weight zero is not used, and neither is a compound with a weight that is not such a number, for which the program gives a warning::

    water#ethanol|Test
    water#water|Train|50
    ethanol#ethanol|Train|2.5

  Programs other than *train_ff* that read a selection file do not use the weights.

* Force field file, with *.xml* extension. 
* Molprop file, with *.xml* extension.

--------------------------------------------
Creating a new force field file from scratch
--------------------------------------------

.. index::
   single: force field file; creating

Start by copying the examples directory from the source catalog, and change directory to  *examples/NonPol*.

Now, let's see what *alexandria gen_ff* has to offer::

  alexandria gen_ff -h  

(to see the output check the help text).

As we see there are many options, but for Alexandria force fields most can remain default. Make a fresh directory and use the one-line script:

  ./genff.sh

which gives output similar to::

  There are 62 atom types in the force field with 42 properties.
  There are 127 element properties

  Thanks for using the Alexandria Chemistry Toolkit.

The script prints that it has read and processes a number of files from the ACT installation. These data files can be copied and modified by the user. The files should be relatively simple to understand. Installed files are in the share/act directory. Please note that the force field files use the eXtensible Markup Language that provides a structured way of storing data. Do not edit manually if at all possible.

This force field file gives us something to start with, but it is not complete yet. First, we have to add the possible bond lengths, bond angles etc., and those come from the Alexandria Library (see below). For now, we will use the provided file in XML/alcohol.xml. Thus, we need to run::

    ./geomff.sh

which should produce the following output::

     Welcome to the Alexandria Chemistry Toolkit

  There are 5 molecules in the selection file SELECTIONS/alcohol-monomer.dat.
  There are 5 molprops. Will now sort them.
  There were 0 double entries, leaving 5 after merging.
  There were 5 total molecules before merging, 5 after.
  Have generated 34 entries for bond charge correction (SQE algorithm).

  Please check output in file geometry_ff.log.

This generates a ready-to-optimize force field file, myff2.xml and a log file that is good to inspect.  It provides statistics over the geometry of compounds in the input xml file::

  bond-c3_b~h_b len 108.8 sigma 0.3 (pm) N = 28
  bond-c3_b~c3_b len 150.9 sigma 0.6 (pm) N = 7
  
  angle-c3_b~c3_b~c3_b angle 112.1 sigma 0.6 (deg) N = 3
  angle-c3_b~c3_b~o3_b angle 108.6 sigma 3.8 (deg) N = 7

which informs us, for instance, that there are 28 aliphatic c3-h bonds in the input with an average length of 108.8 :math:`\pm` 0.3 pm.

A line ends with ``WARNING`` if the standard deviation is above the tolerance (options *-bond_tol* and *-angle_tol*). With the option *-analyse* the values of each bond and angle type are tested for a normal distribution as well, with the Anderson-Darling test at the significance level *-alpha* (0.01 by default), and a type that fails gets a warning of its own::

  bond-c2_b=n2_b len 127 sigma 7.3 (pm) N = 1170 WARNING not normal (p < 1e-30 skewness 0.66 kurtosis 0.51)

.. index::
   single: normal distribution
   single: Anderson-Darling test
   single: bond length; distribution

Values that are not normally distributed can mean that one type covers different kinds of bonds or angles (two peaks, which gives a negative kurtosis), or that some structures are off (outliers, which give a positive kurtosis, and a skewness if they are on one side). With thousands of values the test finds small deviations as well: the skewness and the kurtosis tell how large the deviation is. Types with fewer than eight values and linear angles are not tested. The log file ends with the number of types that were tested and the number that are not normal, and with *-json* the result for each type is in the json file under the key *analysis*.

.. index::
   single: bond energy; bounds
   single: geometry_ff; bond energy

The energies of the bonds cannot be derived from the structures. Without energies in the molprop file all bonds start with the same one, and with bounds for training that are the same for all bonds and wide, from a weak single bond to a triple bond: 40 to 1200 kJ/mol by default (options *-De_min* and *-De_max*). These are the bounds of the well-depth *De* of Morse, Wei-Hua and cubic bonds, which starts at the value of the option *-De* (400 kJ/mol), and, with a negative sign, those of the energy at the minimum of harmonic and quartic bonds (*bondenergy* and *cb0*, Eqns. :eq:`harmonic_bond` and :eq:`quartic_bond`). When absolute energies are trained (*train_ff -fc_epot*) these parameters have to add up to the atomization energy of each compound, so they have to be in the list of parameters to train (*-fit*), under the name that the bond potential of the force field has for it, see :numref:`bf_parameters`. If they are left out, the other constants in the energy, such as the coefficient *c0* of Fourier dihedrals, are pushed to their bounds instead, and each compound is left with an offset in its energy.

.. index::
   single: bond energy; least squares fit
   single: geometry_ff; atomization energy

If the molprop file has atomization energies (*DeltaE0*, the energy relative to the atoms), *geometry_ff* takes the starting energies of the bonds from those (option *-De_fit*, on by default). The energy of a compound at its minimum is close to minus the sum of the well depths of its bonds, so these follow from a linear least squares fit of the lowest atomization energy of each compound to the number of bonds of each type in it. Only the neutral compounds of the training set are used: the energy of an ion relative to neutral atoms holds an ionization energy or an electron affinity, which is no energy of a bond. A bond type that is in none of these compounds keeps the energy of *-De*, and what the compounds do not determine, such as the two energies of bond types that only occur together, stays as close to that energy as the fit allows. An energy that would come out below *-De_min* or above *-De_max* is set to that bound. The log file lists the energy of each bond type with the number of compounds it comes from, and the root mean square deviation of the sums of the bond energies from the atomization energies before and after the fit. It warns if more than half of the bond types end at a bound, which happens when the energies in the file are relative to something else than the atoms; use *-noDe_fit* then. The fitted energies are starting values only: the angles, dihedrals and non-bonded interactions add to the energy as well, so the bond energies still have to be trained, and *train_ff* starts from them only with *-norandom_init*, since by default it starts from random values within the bounds.

.. index::
   single: Wei-Hua potential; bounds
   single: geometry_ff; Wei-Hua potential

For Wei-Hua bonds *geometry_ff* limits the steepness *b* and the parameter *c* such that the pole of the potential (Eqn. :eq:`hua_pole`) cannot come at a distance above zero: *b* starts at the value of *-beta* (20 nm\ :sup:`-1`) and can reach that of *-beta_max* (30 nm\ :sup:`-1`), and *c*, which starts at zero, can go from -1 to a maximum that differs between bonds, the smaller the longer the bond. A force field made by an older *geometry_ff* has a maximum of 1 for *c* of all bonds, with which training from random values (*train_ff -random_init*, the default) starts with an enormous :math:`\chi^2`. Run *geometry_ff* again on such a force field, or start the training from the values in the force field with *-norandom_init*.

----------------------------
Train your first force field
----------------------------

.. index::
   single: tutorial
   single: correlation plot
   single: xvg file

Now you can run the first part of the example training, the intermolecular interactions, using::

  ./run_inter.sh  

and the adventure has begun! This part will train the van der Waals parameters :math:`\sigma` and :math:`\epsilon` (Eqn. :eq:`12_6`) as well as the charge distribution width :math:`\zeta` (Eqn. :eq:`vcoulg`) and the electronegativity :math:`\chi` and hardness :math:`\eta`. The command will output some text to the terminal::

  There are 16 threads/processes and 5 parameter types to optimize.
  rank: 0/16 nodetype: Master superior: 0
  nmiddlemen: 16 nhelper_per_middleman: 0
  ordinal: 0 nhelper: 0
  middlemen:   1   2   3   4   5   6   7   8   9  10  11  12  13  14  15

showing the genetic algorithm is using 16 individuals and the code is being run on 16 threads in parallel.
Then, at the end you will see something like::

  There were 39 INTERACTION-Train outliers for Train.
  There were 29 INTERACTION-Test outliers for Test.

  Please check output in file train_inter.log.

encouraging you to inspect the log file. It can be very helpful to check outliers that can help you to find inconsistencies in both the data and the model you are trying to train.
After this training instance, a correlation plot *INTERACTION.xvg* of the interaction energies will be produced (:numref:`fig-epot`), as well as one for each energy component, such as *COULOMB.xvg*. With the option *-compound_file* a prefix can be given for the names of these files, for instance *-compound_file inter* gives *interINTERACTION.xvg*. You can use the::

    ./plot-epot.sh

script to make the plot yourself as well.

.. figure:: ../images/example-INTERACTION.pdf
   :name: fig-epot
   :width: 65%
   :align: center
   
   Correlation between interaction energy from SAPT (x-axis) and training (y-axis).
   
You can inspect the different .xvg output files in the generated subdirectory *inds*. :numref:`fig-chi2` shows how the total deviation from SAPT data, you can recreate the figure using the::

    ./plot-chi2.sh    

script. :numref:`fig-zeta` shows how well the Gaussian distribution widths converge.

.. figure:: ../images/chi_squared.pdf
   :name: fig-chi2
   :width: 80%
   :align: center
 
   Convergence of the :math:`\chi^2` fitness value for the first individual in the example training. Note the jump at iteration 100, due to the catastrophe penalizer kicking in.

.. figure:: ../images/zeta_convergence.pdf
   :name: fig-zeta
   :width: 80%
   :align: center
   
   Convergence of the Gaussian distribution widths :math:`\zeta` for five atom types. The jumps in the graphs are due to genetic algorithm performing crossover between individuals.

Note that these graphs were made using the plotxvg script that is based on matplotlib. 

After training the parameters governing intermolecular interactions, it is time to train the bonded forces. For this, we need to modify the selection of compounds to be monomers, we use the force field file that was trained on SAPT interaction energies (Train-inter.xml) and reference energies come from MP2 calculations. ::

    ./run_intra.sh

will do this training. As targets in this training we use both the intramolecular energies and the forces, however the deviations in the forces are weighted down by a factor of 0.1 because of the magnitude of the numbers.
You will get similar output as for the intermolecular training::

  There were 60 EPOT-Train outliers for Train.

  Please check output in file train_intra.log.

Again, please inspect the contents of the log file carefully. A quick check of the intramolecular force field can be done by computing frequencies::

    ./run_nma.sh

which will perform a normal mode analysis (Sec. :ref:`sec-nma`) and compute an infrared spectrum (Sec. :ref:`sec-irspectrum`) based on your new force field. This should yield a spectrum like the one in :numref:`fig-iract`.

.. figure:: ../images/ethanol-ir-act.pdf
   :name: fig-iract
   :width: 80%
   :align: center
   
   Simulated infrared vibrational spectrum for ethanol based on the force field derived in this tutorial (please compare to :numref:`fig-ethanol`).

As a final test of your new force field, we can use *alexandria simulate -minimize* to determine the optimized structure of a methanol dimer. For this, run::

    ./minimize.sh

and check the output structure, *after_em.pdb*. It should look like :numref:`fig-methdimer`.

.. figure:: ../images/after_em.png
   :width: 80%
   :name: fig-methdimer
   :align: center
   
   Structure of a methanol dimer after minimization using the force field derived by the ACT in this tutorial. Visualization using `Avogadro`_.

.. _Avogadro: https://avogadro.cc

Please make sure to inspect all the scripts provided here to learn about the command line options to ACT modules, but be advised that there are many more options and possibilities. 

To design a force field for your own system of choice you will have to provide quantum chemistry data (Sec. :ref:`sec-data`), and create selection files (Sec. :ref:`sec-files`). Most of the steps you have gone through in this tutorial can be adapted to your need. For large trainings it is useful to study the parallellization features of the ACT (Sec. :ref:`sec-parallel`).

------------------------------
Is my training hitting a wall?
------------------------------

.. index::
   single: parameter; bounds

To make training efficient, it is good to limit the search space. In some cases we can use chemical intuition to estimate the search space. For instance, we know that polarizability should be a positive number and that it is highly element dependent. For hydrogen, a likely range is 0.1 < :math:`\alpha <` 0.5 :math:`\text{\AA}^3`. Such boundaries are implemented in the force field file like this::

  <parameterlist identifier="h_s">
    <parameter type="alpha" unit="Angstrom3" value="0.46"
    uncertainty="0.008" minimum="0.1" maximum="0.5"
    ntrain="300" mutability="Bounded" nonnegative="yes"/>
  </parameterlist>

this example is after an optimization where the optimal value ended up being 0.46, based on a dataset comprising 300 hydrogen atoms. Note the nonnegative="yes" which will prevent alexandria tools from making this parameter negative ever.

For many cases, we do not have an *a-priori* intuition of what the values should be and we make a guess. Then, after a series of optimizations, we can check whether the bounds are OK, using an alexandria tool (assuming you have generated and trained a polarizable force field *.xml* )::

  alexandria edit_ff -ff ff.xml -ana EEM
  <snip>
  POLARIZATION n2_s alpha at maximum 1.5
  POLARIZATION n4_s alpha at minimum 0.6
  BONDCORRECTIONS c2_~c3_z hardness at minimum -0.4
  BONDCORRECTIONS c2_z:n2_z hardness at minimum 0
  BONDCORRECTIONS c3_z~c3_z hardness at minimum -0.4


Some of the parameters are indeed hitting the wall. To adjust the parameters we use the same tool again::

  alexandria edit_ff -ff ff.xml -o new.xml -stretch -p alpha
  <snip>
  Thanks for using the Alexandria Chemistry Toolkit.

and then we check the resulting force field file in the same manner as before::

  alexandria edit_ff -ff new.xml -ana EEM
  <snip>
  BONDCORRECTIONS c2_z~c3_z hardness at minimum -0.4
  BONDCORRECTIONS c2_z:n2_z hardness at minimum 0
  BONDCORRECTIONS c3_z~c3_z hardness at minimum -0.4

Now the polarizability minimum (for n4_s) and maximum (for n2_s) have been stretched. The same can now be done for hardness.

You can also do the reverse. When you are confident that the optimization is close to the final result, but want to randomize again without starting from scratch, you can set new minimum and maximum values for the parameters using, e.g.::

  alexandria edit_ff -ff new.xml -o new.xml -p bondlength -limits 0.98

please check the on-line help ( *alexandria edit_ff -h* ) for more information.

When a force field is read, values of trained parameters that are outside their bounds are set to the nearest bound, and of a parameter that is defined more than once the first definition is used. The programs then warn once, in the log file or on the terminal. To see which parameters these are, and to write a force field without these problems, use::

  alexandria edit_ff -ff ff.xml -validate -o fixed.xml

This also lists problems that have to be corrected by hand: values outside the bounds of parameters that may not be changed, a minimum larger than the maximum, and negative values of parameters that are marked as non-negative (attribute *nonnegative* in the file). If the attribute is wrong, for instance for bond energies, which are negative, it can be cleared with::

  alexandria edit_ff -ff fixed.xml -p bondenergy -nonneg no -o fixed2.xml

where *-a* limits the change to some identifiers. Parameters of particle types other than the charge are always non-negative.

.. _sec-validatemp:

.. index::
   single: molprop file; validation

The molecular property files can be checked in a similar way::

  alexandria edit_mp -mp data.xml -validate -o checked.xml

This checks that

* all experiments (calculations) of a molecule list the atoms in the same order, with the same names and types, as the one from which the topology is made; the coordinates are matched to the topology by the order of the atoms. An experiment with another order is removed, with a warning that names its data file. If it is an experiment of a dimer A#B with the atoms in the order of B#A, the warning says so;
* each compound, identified by its InChI and formula, has its atoms in the same order in all molecules it occurs in, for instance water as a monomer and in all dimers with water. The reference is the order that most molecules have, the first of those if several orders are equally common, and the error names the molecules and data files that differ. A fragment needs an InChI as its identifier, otherwise its compound is unknown and its molecule is a problem;
* the atoms of each fragment of a molecule match its formula, the fragments of a dimer are not bonded to each other, and the fragments of a dimer A#B are in the order of A and B.
* a calculation is not present twice: two experiments of a molecule with the same input, that is the same program, method, basis set, type of calculation and coordinates, and the same results, are the same calculation, and the second one is removed with a message at Info level. If the results differ, both are kept, with a warning that names their data files.

A file may contain both a dimer A#B and a dimer B#A, for instance with the other molecule as hydrogen bond donor, as long as each is consistent. The number of problems is printed, and each is written to the log file. The molecules are written to the output file, without the experiments that were removed. The same checks are made when *train_ff* reads the data, which leaves out the molecules with problems, with a warning. If monomers for the charges are given with *train_ff -charges*, the order of the atoms of a compound in that file is the reference, since the charges of the compound are copied from there to the atoms of all molecules.

With *train_ff -charges*, the charges of each compound are generated once, with the initial parameters, from the monomer in the charge file, for instance an energy-minimized structure. The charges of all particles, including shells and virtual sites, are then copied to every occurrence of the compound in the training data, and do not change during training. A molecule with a compound that is missing from the charge file, or with other particles than in the charge file, is left out with an error message. Since the charges are fixed, the parameters that determine them (*chi*, *eta*, bond corrections, *zeta*, *charge* and the virtual site parameters) cannot be trained together with *-charges*, and are removed from the training with a warning. Polarizabilities change only the force constants of the shells, not their charges, and can be trained.

By default *train_ff* generates the charges of each molecule from its own structure, such that a compound may have other charges in each dimer and in its monomer. With *train_ff -qcompound* each compound has one set of charges, generated from one structure of the compound for each set of parameters during the training, and copied to all molecules with that compound. The structure is that of the monomer in the *-charges* file, if given, or else that of a monomer in the *-mp* file, or else that of the compound in the first molecule it is in; the log file says which one is used for each compound. Unlike with *-charges* alone, the charges change with the parameters, which can therefore all be trained. This needs a charge generation algorithm, EEM or SQE. On the GPU, the charges of the compounds are generated by the GPU for each set of parameters, as those of the molecules otherwise are, but from the structures of the compounds, which takes as long.

.. _sec-parallel:

------------------------------------------
Running training using parallel processing
------------------------------------------

.. index::
   single: parallel processing
   single: MPI
   single: Slurm

The training process is heavy in computer time. Therefore, it has been parallellized using the MPI library. Since this is a prerequisite for compiling the ACT, you likely have it installed if you got this far. In fact this is used in the example scripts, where N is the number of cores you have available. Please consult with your cluster manager if in doubt. Clusters using the `Slurm`_ queueing system may need to use *srun* instead of *mpirun*. 
As far as we have tested :cite:p:`Spoel2025b`, the code is quite efficient down to 4-5 molecules per core. In the above example there are 10 compounds in the training set, such that it is not worthwhile to use more than 2-3 cores, but do experiment with the number of cores. 

.. _Slurm: https://slurm.schedmd.com/overview.html
