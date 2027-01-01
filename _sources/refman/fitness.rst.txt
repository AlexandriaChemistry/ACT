.. _sec-fitness:

****************
Fitness function
****************

.. index::
   single: fitness function
   single: chi-squared

In genetic algorithm terminology, the idea is to maximize the fitness of the population. However, in practice the ACT minimizes a function :math:`F(\Theta)` where :math:`\Theta` is the force field genome, containing all the parameters. Zero indicates perfect correspondence to reference data and algorithmic bounds.
The function consists of multiple components corresponding to observables that can be combined at will by the user:

.. math::  F(\Theta) = \sum_{i=1}^{N_{obs}} \Omega_i \sum_{j=1}^{N_i}\mathcal{L}\left(x_{i,j}^{calc}(\Theta)-x_{i,j}^{ref}\right) + \Lambda(\Theta)

where :math:`N_{obs}` is the number of observables, the :math:`\Omega_i` are the corresponding user-supplied weights for each of these and :math:`N_{i}` is the number of individual data points :math:`x` for observable i and :math:`\mathcal{L}` is the loss function selected. 
Finally, :math:`\Lambda` adds a penalty to keep (some of the) parameters within bounds. 

.. index::
   single: loss function
   single: loss function; MSE
   single: mean squared error (MSE)
   single: loss function; MAE
   single: mean absolute error (MAE)
   single: loss function; Huber
   single: Huber loss function
   single: loss function; Asinh

The supported loss functions can be described by first defining the deviation 
(for property i and data point j)  where it should be noted that :math:`E` does not have to indicate an energy

.. math:: \delta E = x_{i,j}^{calc}(\Theta)-x_{i,j}^{ref}.

Loss functions that are implemented are the mean squared error (MSE):

.. math:: \mathcal{L}_{MSE} = \delta E^2

the mean absolute error (MAE):

.. math:: \mathcal{L}_{MAE} = \left|\delta E\right|

the Huber function :cite:p:`Huber1964a`:

.. math:: \mathcal{L}_{Huber} = a^2\left(\sqrt{(\delta E/a)^2+1} - 1\right)

where :math:`a` is a scaling factor in the same units as :math:`\delta E`.

and the Asinh function :cite:p:`DelloStritto2025a` which, following the authors, is defined using

.. math:: \delta U = \delta E/a

and

.. math:: s(x) = \sqrt{1+x^2}

as:

.. math:: \mathcal{L}_{Asinh} = a^2\left(1-s(\delta U) + \delta U \mathrm{ln}\left[\delta U + s(\delta U)\right]\right).

--------------------------
Supported training targets
--------------------------

.. index::
   single: training target
   single: observable

Table :ref:`tab-fitness` lists the supported observables and the corresponding command line flags.

.. table:: Overview of command-line flags and corresponding observables that can be used in training a force field in the ACT.
   :name: tab-fitness

   +--------------+------------------------------------------------------------+
   | **Flag**     | **Observable**                                             |
   +==============+============================================================+
   | -fc_epot     | Potential energy of a compound.                            |
   +--------------+------------------------------------------------------------+
   | -fc_force    | Force components on each atom in a compound.               |
   +--------------+------------------------------------------------------------+
   | -fc_freq     | Vibrational frequencies from a normal mode analysis (NMA). |
   +--------------+------------------------------------------------------------+
   | -fc_inten    | Infrared intensities of the vibrations from NMA (km/mol).  |
   +--------------+------------------------------------------------------------+
   | -fc_mu       | Dipole components of a compound.                           |
   +--------------+------------------------------------------------------------+
   | -fc_quad     | Quadrupole components of a compound.                       |
   +--------------+------------------------------------------------------------+
   | -fc_oct      | Octopule components.                                       |
   +--------------+------------------------------------------------------------+
   | -fc_hexadec  | Hexadecapole components.                                   |
   +--------------+------------------------------------------------------------+
   | -fc_esp      | Electrostatic potential (ESP) on all of the grid points.   |
   |              | This can be modulated by the -watoms flag which introduces |
   |              | a weight for the ESP on the atoms.                         |
   +--------------+------------------------------------------------------------+
   | -fc_polar    | Six independent components of the molecular polarizability |
   |              | tensor.                                                    |
   +--------------+------------------------------------------------------------+
   | -fc_inter    | The total interaction energy from SAPT calculations.       |
   +--------------+------------------------------------------------------------+
   | -fc_elec     | Electrostatic component of the interaction energy.         |
   +--------------+------------------------------------------------------------+
   | -fc_induc    | Induction  component of the interaction energy.            |
   +--------------+------------------------------------------------------------+
   | -fc_allelec  | Sum of the electrostatic and induction components.         |
   +--------------+------------------------------------------------------------+
   | -fc_disp     | Dispersion component of the interaction energy.            |
   +--------------+------------------------------------------------------------+
   | -fc_exch     | Exchange component of the interaction energy.              |
   +--------------+------------------------------------------------------------+
   | -fc_exchind  | Sum of exchange and induction components.                  |
   +--------------+------------------------------------------------------------+
   | -fc_vdw      | Sum of exchange and dispersion components, the van der     |
   |              | Waals energy, for potentials that describe both with the   |
   |              | same parameters, such as Buffered 14-7, Wang-Buckingham    |
   |              | and Generalized Buckingham. Only conformations with both   |
   |              | SAPT terms are used.                                       |
   +--------------+------------------------------------------------------------+
   | -fc_deltahf  | The :math:`\Delta` HF part of the induction can be trained |
   |              | independently of the induction component. If this is used, |
   |              | this part should be subtracted from the induction to       |
   |              | prevent double counting. Without this option that part is  |
   |              | added to the induction, of all compounds, both in training |
   |              | and in the statistics and outliers that are printed.       |
   +--------------+------------------------------------------------------------+
   | -fc_bound    | Penalty for going outside bounds (see below).              |
   +--------------+------------------------------------------------------------+

.. _sec-compound-weights:

--------------------
Weights of compounds
--------------------

.. index::
   single: selection file; weight
   single: compound; weight

A compound can be given a weight in the selection file (Sec. :ref:`sec-files`), in an optional third field of its line. A compound with weight :math:`w` counts as if it were in its data set :math:`w` times: for each observable :math:`i` the fitness function has the weighted mean of the losses

.. math:: \chi^2_i = \Omega_i\, \frac{\sum_m w_m \sum_{j=1}^{N_{i,m}}\mathcal{L}\left(x_{i,m,j}^{calc}(\Theta)-x_{i,m,j}^{ref}\right)}{\sum_m w_m N_{i,m}}

where :math:`m` runs over the compounds of the data set and :math:`N_{i,m}` is the number of data points of compound :math:`m` for observable :math:`i`, or the sum of their Boltzmann weights if those are used. This holds for all observables of the compound, including the penalty for charges out of bounds (Sec. :ref:`sec-boundspenalty`), for the training set and for the test set, on the processor and on the GPU.

* Without the field the weight is one. The same weight for all compounds changes nothing.
* Since a weight multiplies the data points of a compound, a compound with many data points, for instance many conformations, counts for more than one with few data points at the same weight.
* A compound with weight zero is not used, as one with *Ignore*, and a message says so. A compound with a weight that is not a number or is negative is not used either: the program gives a warning, also in the log file, and goes on without the compound.
* The log file gives the weight of each compound and the number of compounds with a weight that is not one. The total weight (*TW*) of each component of :math:`\chi^2` in the log file is :math:`\sum_m w_m N_{i,m}`, which is the number of data points only if no weights are used. The statistics of the deviations, such as the RMSD, the lists of outliers and the correlation plots are not weighted.

--------------------
Parameter mutability
--------------------

.. index::
   single: mutability
   single: parameter; mutability

A force field consists many parameters and typically only a subset is trained at any one time. Therefore, parameters are qualified by a mutability value as indicated in Table :ref:`tab-mutability`.

.. table:: Parameter mutabilities and their interpretation in ACT.
   :name: tab-mutability

   +----------------+------------------------------------------------------------+
   | **Mutability** | **Meaning**                                                |
   +================+============================================================+
   | Fixed          | This parameter will not be modified in training.           |
   +----------------+------------------------------------------------------------+
   | Bounded        | Parameter values will be strictly between the minimum      |
   |                | and maximum value specified in the force field. If the     |
   |                | initial value is outside the bounds, it will be reset to   |
   |                | the nearest bound (either minimum or maximum). If the      |
   |                | minimum is equal to the maximum the mutability will be set |
   |                | to Fixed.                                                  |
   +----------------+------------------------------------------------------------+
   | Dependent      | Parameter value is not trained directly, but may change    |
   |                | due to changes in other parameters. An example would be    |
   |                | a pair parameter such as :math:`\sigma_{ij}` that is       |
   |                | derived from :math:`\sigma_{j}` and :math:`\sigma_{j}`     |
   |                | using combination rules.                                   |
   +----------------+------------------------------------------------------------+
   | ACM            | Alexandria Charge Model is used for charges that are       |
   |                | generated using the EEM or SQE algorithms                  |
   |                | (section :ref:`sec-charges`). If different minimum and     |
   |                | maximum values are given in the force field and the        |
   |                | *-fc_bound* flag is used, a bounds penalty will be applied.|
   +----------------+------------------------------------------------------------+
   


.. _sec-boundspenalty:

--------------
Bounds Penalty
--------------

.. index::
   single: bounds penalty
   single: parameter; bounds

A bounds penalty can be applied to charges when the mutability is ACM (Table :ref:`tab-mutability`). In that case the penalty V(q) is

.. math:: V(q) = \begin{split}
   & (q - q_{min})^2  \,\,\mathrm{if}   \,q < q_{min}\\
   & (q - q_{max})^2  \,\,\mathrm{if}   \,q > q_{max}\\
   & 0                \,\,\mathrm{else} \, \\
   \end{split}

Importantly, if a point+distributed model is used :cite:p:`Spoel2025a`, then the sum of these charges is used as the target q. So if your force field specifies::

  <particletype identifier="hw" type="Atom" description="hydrogen">
    <parameter type="charge" unit="e" value="0.5" uncertainty="0" minimum="0.3" maximum="0.7" ntrain="0" mutability="ACM" nonnegative="no"/>
  </particletype>

and the hw atom type is equiped with a distributed charge v1hw at the same position, it is the sum of these charges that will be penalized if it is outside the interval 0.3 - 0.7.

For polarizable force fields the same target, BOUNDS, also contains a penalty of 1 for each conformation of which the shells did not converge in the evaluation, see :ref:`sec-shelltraining`.
