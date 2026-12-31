.. _sec-performance:

*************************************
Getting the best performance from ACT
*************************************

.. index::
   single: performance

Training a force field takes most of the computer time spent with ACT, so this chapter is mainly about *alexandria train_ff*. The run times quoted are examples from our own tests. The best settings depend on the computer and on the training set, so the most useful advice is to do a short test run with a few settings before a long one, see :ref:`sec-measuring`.

======================
Building ACT for speed
======================

.. index::
   single: performance; build

* Build in single precision, the default, and not with *-DACT_DOUBLE=ON*. The explicit SIMD routines then compute twice as many interactions per instruction, and a GPU can only be used in single precision builds. Energies are still summed in double precision.
* On a cluster, set *ACT_SIMD* to the SIMD instructions of the compute nodes if you compile on a head node with another processor, and give the compiler the instructions of the compute nodes in *CMAKE_CXX_FLAGS*, for instance *-march=native* when compiling on a compute node.
* For a GPU, build with *-DACT_GPU=SYCL*, see the installation chapter.

The section *Code used* at the start of each log file tells which SIMD instructions, which precision and which GPU the program uses. Check it once on each new computer.

===============================
How train_ff uses the processes
===============================

.. index::
   single: master process
   single: middleman
   single: population

One process, the master, runs the genetic algorithm. How the others work depends on the size of the population (*-pop_size*):

* **Population no larger than the number of processes.** The processes are divided into one group per individual, a middleman and its helpers, and the molecules of the training set are divided over the processes of a group, see :numref:`fig-trainff-helpers`. The master is the middleman of the first group. Each individual needs the same number of processes, so use a multiple of the population size; otherwise the processes left over are idle, which *train_ff* warns about. Splitting the molecules over helpers stays efficient down to 4-5 molecules per process :cite:p:`Spoel2025b`.
* **Population larger than the number of processes.** This is possible with the GA and HYBRID optimizers. Each process except the master is then a middleman that computes one individual at a time, and gets the next one from a queue at the master when it is done, see :numref:`fig-trainff-queue`. The master itself computes no individuals; the middlemen send it the components of the training function with the fitness of each individual, and it writes those of the best one to the log file in each generation. A middleman holds all molecules of the training set.

.. figure:: ../images/trainff-helpers.pdf
   :name: fig-trainff-helpers
   :width: 100%
   :align: center

   A population of 4 individuals on 12 processes. Each individual is computed by a middleman and two helpers, which each compute a third of the molecules and send their part of the :math:`\chi^2` to the middleman. The master is the middleman of individual A. All individuals are computed at the same time.

.. figure:: ../images/trainff-queue.pdf
   :name: fig-trainff-queue
   :width: 100%
   :align: center

   A population of 8 individuals on 5 processes. The master keeps the individuals of a generation in a queue and gives the next one to the first middleman that is done. Each of the 4 middlemen computes 2 individuals per generation, one per round.

When a GPU trains the force field, see the next section, *train_ff* by default plans the processes itself (*-lockstep 0*, see :ref:`sec-training-gpus`): each middleman computes a group of individuals at once on the GPU, with the queue of the second case also for a small population, and the processes that the plan does not need are idle. Without such a GPU, the two cases above hold and all processes work.

In the second case, a generation ends when the last individual is done. If the number of middlemen does not divide the population, the last round of individuals keeps only some of the middlemen busy, and the others wait. Choose the number of processes such that every middleman computes the same number of individuals: one more than a divisor of the population. For example, a training with a population of 256 on a node with 288 cores (arrhenius, GH200) took:

.. table:: Run time of a training with a population of 256, by the number of processes.
   :name: tab-processes

   +-----------+------------+---------------------------+--------------+
   | Processes | Middlemen  | Individuals per middleman | Run time (s) |
   +===========+============+===========================+==============+
   | 64        | 63         | 4 or 5                    | 89.1         |
   +-----------+------------+---------------------------+--------------+
   | 65        | 64         | 4                         | 82.0         |
   +-----------+------------+---------------------------+--------------+
   | 129       | 128        | 2                         | 40.9         |
   +-----------+------------+---------------------------+--------------+

With 64 processes, 4 middlemen compute a fifth individual in each generation while the 59 others wait. All three runs gave the same result, which does not depend on the number of processes. In general, use as many processes as there are physical cores, one more than a divisor of the population. At the start, *train_ff* notes on the terminal and in the log file when the middlemen would share the individuals unevenly, how long they would wait on average, and which numbers of processes avoid it.

=================
Processor or GPU?
=================

.. index::
   single: GPU; polarizable force field
   single: GPU; force field without shells

If there is a GPU, it computes the training by default (*train_ff -gpu_resident*), in single precision builds, for force fields with SQE charges of which the GPU supports the charge distributions and the potentials, see the installation chapter, with or without shells. Each process then keeps its molecules on the GPU, which computes the charges, the virtual sites, the interactions, the relaxation of the shells and the deviations from the reference data. When the forces on the atoms are a target (*-fc_force* > 0), the GPU computes those too, after the relaxation of the shells, and their deviations from the reference forces. The forces are in single precision, so these deviations agree with those of the processor to about four digits.

For **polarizable** force fields, the relaxation of the shells repeats the force calculation many times in each evaluation, which is expensive on a processor, and this is where the GPU gains most.

For force fields **without shells**, the GPU computes the training if energies or forces are a target: the energies and forces of the molecules (*-fc_epot*, *-fc_force*), the interaction energies of dimers and their components. One evaluation is short then, since only the molecules that a changed parameter affects are computed again, and starting a calculation on the GPU and waiting for the result takes longer than computing those few molecules on a core. The GPU therefore runs the Monte Carlo steps of an MCMC iteration by itself, without the processor in between, and for monomers it computes in each step only the molecules that depend on the parameter of that step, for all individuals of a group at once (*-lockstep*, see below). The sensitivity analysis runs the same way. What the GPU gains comes from the size of the groups: with one individual at a time (*-lockstep 1*), a GPU does about the work of one core of the processor. By default, *-lockstep 0*, *train_ff* makes groups of up to 16 individuals; larger groups, set by hand, can gain more. Training 11089 bonded and Van der Waals parameters on the energies and forces of about 1000 compounds with 100 conformations each, one generation of 10 MCMC iterations, took on a node of dardel with 128 cores, and on one with eight MI250X GCDs and 64 cores:

.. table:: Wall time of the master of a training without shells on energies and forces, on a node without and with GPUs.
   :name: tab-noshells

   +-----------------------+------------+-----------+-------------+---------------+
   | Node                  | Population | Processes | *-lockstep* | Wall time (s) |
   +=======================+============+===========+=============+===============+
   | 128 cores             | 128        | 129       | 1           | 569           |
   +-----------------------+------------+-----------+-------------+---------------+
   |                       | 512        | 129       | 1           | 1299          |
   +-----------------------+------------+-----------+-------------+---------------+
   | 8 MI250X GCDs         | 128        | 33        | 4           | 376           |
   +-----------------------+------------+-----------+-------------+---------------+
   |                       | 128        | 9         | 16          | 316           |
   +-----------------------+------------+-----------+-------------+---------------+
   |                       | 512        | 33        | 16          | 545           |
   +-----------------------+------------+-----------+-------------+---------------+
   |                       | 2048       | 33        | 64          | 1406          |
   +-----------------------+------------+-----------+-------------+---------------+

Of these times, about 200 s without and 100 to 125 s with GPUs are start-up and output. With a population of 512, the node with GPUs was 2.4 times faster, and it computed a population of 2048 in about the time that the 128 cores needed for 512. Few middlemen with large groups use the GPUs better than many with small ones: after the start-up, the GPUs computed 57 Monte Carlo steps of an individual per ms with 32 middlemen and groups of 4, 67 with 8 middlemen and groups of 16, and 177 with 32 middlemen and groups of 64, against 39 to 52 for the 128 cores. Each run was done once.

The GPU is not used, with or without shells:

* in double precision builds, and for force fields that the GPU does not support, for instance with charges from EEM;
* when the only targets are dipoles, quadrupoles or the electrostatic potential (*-fc_mu*, *-fc_quad*, *-fc_esp*) of a force field without shells. The processor computes these, and only for the molecules whose charges a changed parameter affects;
* with *-nogpu_resident* or *-nogpu*.

The log file says which of the two computes the training, and for the processor why, for instance *The GPU computes the training, for this force field without shells, see -gpu_resident.* For dimers without shells, the GPU computes all molecules in each Monte Carlo step, not only those that depend on the changed parameter, while the processor computes of a dimer only the interactions between its two molecules, about a hundred microseconds on a core per evaluation for a training set of small dimers in our tests. Compare the GPU with the processor (*-nogpu_resident*) in a short run for such a training, see :ref:`sec-measuring`.

.. _sec-training-gpus:

================
Training on GPUs
================

.. index::
   single: GPU; training
   single: replica

* **Several processes per GPU.** Each process waits for the GPU part of the time, so several processes per GPU keep it busy. On NVIDIA GPUs, start the multi-process service in the job script when several processes share a GPU, see the installation chapter. The service takes at most 48 or 60 processes per GPU, depending on the NVIDIA driver; the ranks beyond that compute without the GPU.
* **-lockstep.** By default, *-lockstep 0*, *train_ff* chooses the number of individuals that each middleman gets at once and the number of processes that work, see below. With a population larger than the number of processes, *-lockstep k* gives each middleman *k* individuals at once. The GPU runs the MCMC steps of these individuals together, in the same calculations: each step takes as many operations on the GPU, and as much waiting for it, for *k* individuals as for one. Fewer processes are needed, *pop_size/k* + 1, which also shortens the start-up of the GPU in each process. The master then hands out groups of *k* individuals, and a middleman keeps a copy of the molecules on the GPU for each individual of its group, a replica, see :numref:`fig-trainff-lockstep`. The replicas share the topology; each one adds its own parameters, coordinates and shells, about 43 MB for BFdb, on top of about 330 MB for the GPU context of the process and about 270 MB for the first copy of the molecules. With a population *P*, lockstep *k* and *M* middlemen (the processes minus the master), a generation has *P/k* groups, each middleman computes *P/(k M)* of them one after another, in rounds, and the GPU computes *k M* individuals at once. For example, *P* = 512 with 4 middlemen on one GPU and *-lockstep 16* gives 32 groups and 8 rounds per middleman, with 64 individuals on the GPU at once and about 1.3 GB of GPU memory per process for BFdb. *-lockstep 128* would do the same work in one round, but needs about 6 GB per process, which no longer fits 4 processes on a GPU with 21 GB. With a population of 128 on a node with eight AMD MI250X GCDs (dardel) and on a node with four NVIDIA GH200 (arrhenius) we measured:

  .. table:: Wall time of the master in s of short trainings with a population of 128, by *-lockstep*, with *-shell_keep*.
     :name: tab-lockstep

     +---------------------------+------------+----------------+-----------+-----------+------------+
     | Computer                  | Training   | *-lockstep 1*  | *4*       | *8*       | *16*       |
     |                           |            | 129 processes  | 33        | 17        | 9          |
     +===========================+============+================+===========+===========+============+
     | dardel, 8 MI250X GCDs     | HHpol      | 63.3           | 32.4      | **21.0**  | 28.5       |
     +---------------------------+------------+----------------+-----------+-----------+------------+
     |                           | BFdb       | 243.1          | 167.6     | **156.4** | 172.8      |
     +---------------------------+------------+----------------+-----------+-----------+------------+
     | arrhenius, 4 GH200        | HHpol      | 101.0          | 34.8      | 23.5      | **22.0**   |
     +---------------------------+------------+----------------+-----------+-----------+------------+
     |                           | BFdb       | 156.5          | 84.6      | 76.2      | **75.5**   |
     +---------------------------+------------+----------------+-----------+-----------+------------+

  HHpol is a small training set (10 generations of 10 MCMC iterations), and most of what it gains from *-lockstep 8* is start-up time. BFdb is a large one (5 generations of 5 iterations); its GPUs are busy already with *-lockstep 4*, and computing more individuals at once does not make them faster. With 9 processes on 8 GCDs the GPUs have too little to do. *-lockstep 8* is a good choice on both computers. With *-noshell_keep*, each individual gets the same result as when it is computed by itself; with *-shell_keep* it may differ slightly, see there. With the same seed, the BFdb runs above gave the same force field for all values of *-lockstep*; the HHpol runs, made before each individual started from its own shells, did not.

  Without the GPU, or when the processor computes the training, see above, *train_ff* notes that *-lockstep* has no effect and hands out one individual at a time, which shares them more evenly over the middlemen: in a training with 256 individuals and 64 processes on dardel this took 1062 s, against 1601 s with groups of 4 individuals, since then one middleman computed a second group in each generation while the others waited. With *-lockstep*, the number of middlemen should divide the number of groups, see the note at the start. Each individual that a process computes at once also needs a copy of the molecules on the GPU, about 43 MB for BFdb; if the GPU runs out of memory, *train_ff* stops with a message that says so.
* **-shell_keep.** By default the relaxation of the shells starts from where the shells were the previous time, which needs fewer iterations when the parameters changed little. On an RTX A4500 this took a training from 179 s to 146 s. The relaxed shells differ within the tolerance on the forces, so the results differ slightly from those of *-noshell_keep*. In the trainings of :numref:`tab-lockstep`, which used *-shell_keep*, the shells needed about 25% fewer iterations than with *-noshell_keep*; BFdb took 7% less time on dardel (156 s against 167 s with *-lockstep 8*), and on arrhenius, where the relaxation is a smaller part of the time, the difference was 1-2%. With a population larger than the number of processes, the shells are kept only between the MCMC steps of an individual: each time a process gets an individual from the queue, its relaxation starts with the shells on their parents. The :math:`\chi^2` of an individual then does not depend on which individuals the process computed before, so the result does not depend on the number of processes: a PC+GS training with a population of 32 gave the same force field with 3 processes and *-lockstep 16* as with 5 processes and *-lockstep 8*, and took 160-180 s against 217 s with *-noshell_keep*. It can still depend on whether the GPU computes the individuals of a group together or one at a time, as with *-lockstep 1*, or in smaller sets when the group does not fit into the GPU memory (see below): the two leave out different molecules whose parameters did not change in an MCMC step, and a molecule that is computed again starts from its kept shells rather than reusing its energies. In the PC+GS training, *-lockstep 1* and *-lockstep 16* with GPU memory for only one individual at a time gave the same force field, which differed from that of *-lockstep 16* with all 16 individuals on the GPU together; with the environment variable ACT_NO_GPU_SKIP, which computes all molecules each time, all three were the same. It may still differ between computers. With *-noshell_keep*, the HHpol trainings reached the same :math:`\chi^2` on dardel and on arrhenius for each value of *-lockstep*, and with *-lockstep 4* the same force field. Both are correct within the tolerance on the forces; use *-noshell_keep* when runs must be reproduced exactly. At the end of a training, *train_ff* computes the :math:`\chi^2` of the best force field again. With *-shell_keep* this starts from other shells than the MCMC step that found the best force field, and with poor parameters, whose shells often do not converge, the result may differ much, since each conformation whose shells do not converge adds a penalty, see :ref:`sec-boundspenalty`; *train_ff* then warns and writes the force field. With *-noshell_keep* the two must be the same, and *train_ff* stops if they are not.
* **The start of the relaxation.** In a step of a Monte Carlo chain on the GPU, the relaxation of the shells can start in two ways that give the same result. It can compute the forces on the shells only, and those on the atoms later, for the conformations that make no progress: these are needed to tell whether such a conformation has converged as far as the precision allows. Or it can compute the forces on all particles before the relaxation. The first way is the faster one when few conformations make no progress, since the forces on their atoms are then computed from a list of their particles: BFdb with 32 processes on one MI250X GCD took 461 s that way, against 977 s with the forces on all particles first. When many make no progress, as with the parameters at the start of a training, there are too many for a list and the GPU passes over all conformations, which costs about as much as the forces on all particles would have, on top of those on the shells and of the iterations that these conformations waited. For a set of 321,000 conformations of which about one in twenty made no progress in each step, the chain took 132 s that way, against 104 s with the forces on all particles first. *train_ff* therefore chooses in each step, in each process: the steps start from the forces on the shells until one needs such a pass over all conformations. Then the next step starts from the forces on all particles, and the one after that from those on the shells again, to see whether the pass is still needed. Each time that it is, twice as many steps start from the forces on all particles before the next try, up to 64, and each time that it is not, half as many. With this choice the two trainings took 473 s and 106 s, close to the faster way for each. The choice follows from what the conformations do and not from the time of the steps, since with several processes on a GPU that time depends on what the other processes compute. In a relaxation that starts from the forces on the shells, the forces on the atoms are computed once, for all conformations that are not done at that moment. The environment variables ACT_GPU_SHELL_START and ACT_NO_GPU_SHELL_START make every step start the one way or the other, and ACT_GPU_SYSTEM_INFO prints how many relaxations started from the forces on the shells, see the installation chapter.
* Molecules that a changed parameter does not affect are not computed again; this happens automatically, also on the GPU. On the processor this is done for the training set of force fields without shells when the targets are energies, interaction energies, forces and the bounds of the charges: before the first evaluation, *train_ff* changes each parameter a little to find the molecules whose topologies or charges it changes, and the log says how many that are on average (*A change of one parameter changes 18.5 of the 184 molecules on average*). Each molecule keeps its deviations for the last two sets of the parameters it depends on, so a rejected MCMC step does not compute it again either. The :math:`\chi^2` is the same as when all molecules are computed. Training the bonded parameters of 184 SPICE compounds (9200 conformations, energies and forces, 3 MCMC iterations, one process) took 7.9 s instead of 10.7 s, of which 4.6 s are start-up and output.

The best value of *-lockstep* depends on the GPU, on the number of GPUs per node and on the training set. The default, *-lockstep 0*, is a good start; to tune it, compare *-lockstep 4*, *8* and *16*, each with *pop_size/k* + 1 processes, in a short run. Without shells, larger groups pay off, see :numref:`tab-noshells`: compare 16 and 64.

With *-lockstep 0*, the default, *train_ff* chooses the value itself. If the GPU trains the force field, which the master checks in the first force field before the processes get their tasks, it aims for at least two middlemen per GPU and groups of at most 16 individuals, with no more middlemen per GPU than the GPU takes, see below, and uses the fewest middlemen that compute the groups in the same number of rounds. For a population of 128 this gives the settings that were the fastest in :numref:`tab-lockstep`: groups of 16 on 8 middlemen with four GPUs, and groups of 8 on 16 middlemen with eight. The processes left over are idle, with a warning that says how many to start; with too few processes, a warning says how many would compute the groups in one round. Without GPU training, each middleman computes one individual at a time with all processes, as with *-lockstep 1*; that is also the case for a build with GPU support on a node without GPUs. The GPUs counted are those that the processes use, on all nodes together, and the processes that work are spread over them: the master always works, and each other one is taken from the GPU with the fewest working processes so far. With more than one GPU, the message of *-lockstep 0* lists the working processes on each GPU, the master included, for instance *3 2 2 2* for 9 working processes on four GPUs. A middleman's share of the GPU memory, see below, is that of the working processes on its own GPU. The elites (*-n_elites*) keep their parameters and are not computed again, so the groups and the middlemen are planned for the other individuals. A group that is not full, as the last one of a generation often is, runs its Monte Carlo steps on the GPU like the others: the replicas without an individual compute the last one once more, and their results are not used.

Two things limit the middlemen that *-lockstep 0* puts on a GPU, and its message says so when one of them keeps the middlemen below the number that the population asks for:

* **The memory of the GPU.** Each process on a GPU takes about 350 MB of its memory for its context, before it puts any molecule there, and the processes on a GPU share 90% of its memory equally. What the molecules take is measured: when the master has read them, it puts those of the training set on its GPU with one replica and with two, which gives the memory of a process that computes one individual and that of each further individual of a group. Both times with what the evaluations add when they first need it: the shells that *-shell_keep* keeps, the state of the relaxation, and the energies before and after the relaxation for the deviations with the positions of the shells at the start of an MCMC step, or, with the induction correction, the coordinates of the dimers. For a force field with shells that is about a third of the total: a set of 3189 dimers with 321,000 conformations took 3077 MB and 2730 MB for each further individual when it was put on a GPU, and 4409 MB and 4062 MB with these. Only the tables of the deviations and of the MCMC steps are not measured, 2% more for that set, which the 10% of the memory that is kept free holds. More middlemen on a GPU have smaller shares of its memory, which hold smaller groups, so the plan is the number of middlemen and the size of their groups that compute the most individuals at once, with groups of at most 16 as before; the message of *-lockstep 0* reports the two measured numbers. For a training set that takes 73 MB and 43 MB for each further individual, a group of 16 needs 350 + 73 + 15 x 43 = 1068 MB per process. On a GPU of 11.7 GB, 8 middlemen next to the master have that, 128 individuals at once, and 9 middlemen hold groups of 15, 135 at once, which is the plan; 14 middlemen would hold 7 each. On a GPU whose memory limits nothing, this is the same plan as without the measurement. If not even one individual fits with one middleman, a warning says that the training will likely run out of GPU memory.
* **The processes that a GPU takes.** The multi-process service of NVIDIA takes 48 processes per GPU, so on NVIDIA GPUs there are at most 40 middlemen per GPU. AMD GPUs have no such limit, there the memory decides. The vendor is that of the device files of the node of the master, */dev/nvidiactl* or */dev/kfd*; if it has neither or both, the limit of 40 holds.

For the measurement the processes get their tasks later than otherwise: all processes read the force field and wait until the master has read the molecules, and only then do the middlemen start their GPU, while the processes that are left over stop without having started one. The GPUs are taken to be like that of the master. The memory is not measured with *-nogpu_master*, where the master starts no GPU, and with a force field file for each individual. Then the middlemen are planned before the molecules are read, with an estimate: each process gets at least 700 MB, twice its context, which is at most 14 middlemen on a GPU of 11.7 GB and 81 on one of 64 GB, or, if the memory of the GPU is not known either, at most 40 middlemen per GPU whatever the vendor. With a value of *-lockstep* other than 0 the number of processes is yours to choose, and nothing is limited.

How *train_ff* finds the processes and GPUs of a node does not depend on the queue system:

* **The node.** The processes that share the memory of a node are found with MPI (*MPI_Comm_split_type*), which every MPI library since version 3 of the standard supports.
* **The number of a process on its node**, by which a process that sees several GPUs chooses one, comes from the environment, since the GPU must be chosen before MPI starts: some MPI libraries start the GPU runtime in *MPI_Init*. The variables of Open MPI (*OMPI_COMM_WORLD_LOCAL_RANK*), MPICH and Intel MPI (*MPI_LOCALRANKID*), Cray MPICH (*PMI_LOCAL_RANK*) and MVAPICH (*MV2_COMM_WORLD_LOCAL_RANK*) are used first, and then Slurm's *SLURM_LOCALID*. With an MPI library that sets none of these, all processes of a node use its first GPU.
* **The GPU of a process** is the one that *CUDA_VISIBLE_DEVICES* gives it on a node with NVIDIA GPUs, or *ROCR_VISIBLE_DEVICES* or *HIP_VISIBLE_DEVICES* on a node with AMD GPUs. Only the variables of the GPUs of the node count, since a queue system may set those of the other vendor too: Slurm sets *ROCR_VISIBLE_DEVICES* on some nodes with NVIDIA GPUs. If such a variable lists several GPUs, ACT keeps that of the process, by its number on the node. If none is set, as with *mpirun* outside a queue system, ACT counts the GPUs of the node, from the device files */dev/nvidia0*, */dev/nvidia1*, ... for NVIDIA GPUs, or from the topology of the AMD kernel driver in */sys/class/kfd* for AMD GPUs, where each GCD of an MI250X counts as a GPU, and sets the variable itself.

It therefore makes no difference whether the processes get their GPU from the queue system, for instance with *srun --gpu-bind=single:N*, which gives each block of *N* processes one GPU, or choose it themselves: in both cases the working processes are spread over all GPUs. On a node with eight MI250X GCDs, 65 processes with *-lockstep 0* and a population of 32 (16 middlemen, groups of 2 individuals) took 8.2 to 8.5 s with *srun --gpu-bind=single:9*, with or without *--cpu-bind=none*, 8.3 s without binding, and 8.6 s with no list of GPUs at all, with the same force field each time. The first one or two runs after building ACT took 19 to 37 s, mostly in the first steps on the GPU, since AdaptiveCpp compiles the GPU code at its first use and stores it for later runs; leave these runs out when comparing run times. Intel GPUs are not supported.

With any value of *-lockstep*, a middleman puts as many replicas on the GPU as fit into its share of the GPU memory: the memory of the GPU divided over the processes that use it, less about 350 MB for the context of each and 10% that is kept free. It measures the memory of one replica at the first evaluation. If fewer fit than the individuals of a group, *train_ff* notes it and the middleman splits the group into smaller sets of equal size that fit into the GPU memory: the largest divisor of the group that fits, for instance 2 sets of 4 for a group of 8 of which 5 fit. It computes these sets one after another, the individuals of each set together, with their MCMC steps on the GPU. Sets of different size would not all have that: in a PC+GS training with groups of 8 on 32 middlemen sharing one GPU, sets of 5 and 3, the set of 3 took about a third of the run time. If only one individual fits, or the group has no divisor that fits, as 7, the individuals are computed one at a time. With *-noshell_keep* the results are the same as with the whole group at once. Fewer processes per GPU, as with *-lockstep 0*, or a smaller *-lockstep*, then let more individuals be computed at once.

.. figure:: ../images/trainff-lockstep.pdf
   :name: fig-trainff-lockstep
   :width: 100%
   :align: center

   A population of 16 individuals on 3 processes with *-lockstep 4*. The master hands out 4 groups of 4 individuals; each of the 2 middlemen computes 2 groups per generation, one per round, with the 4 individuals of a group as 4 replicas on the GPU, computed together. With 5 processes (4 middlemen), each middleman would compute one group, in one round. Below, the GPU memory of one middleman for BFdb with the 6P force field.

.. _sec-measuring:

====================================
Measuring and comparing the run time
====================================

.. index::
   single: run time

At the end of the log file, *train_ff* prints how much time each part of the program took, summed over all processes and as an average per process for the master and for the middlemen, preceded by the wall time of the master. Useful lines are:

* *MPI waiting in Middleman loop*: middlemen waiting for work, for instance at the end of each generation. A large share means that the processes are not used evenly, see :numref:`tab-processes`.
* *MPI waiting in Genetic algorithm*: the master waiting for the middlemen, which is normal.
* *GPU initialization* and *Startup*: one-time costs. In short test runs they can be a large part of the time; leave them out when comparing settings.
* *GPU resident relaxation*, *GPU resident evaluation*, *GPU chain* (the Monte Carlo steps that the GPU runs by itself) and *Charge generation*: the computation itself.

When comparing settings, keep in mind that:

* The run time of the same training on a GPU can vary by about 10% between runs. Compare settings in one job, run them alternately, and repeat them.
* The training may stop before *-max_generations* when the fitness of the test set no longer improves (*-max_test_generations*). Runs that differ in the last digits, for instance on different computers, may then run a different number of generations. Compare the time per generation, which the lines *Generation n/N took ...* in the log file report, for instance *Generation 4/10 took 13 min 32 s*.
* *Wall time of the master* starts after MPI has started. On some clusters starting MPI takes long, so the job takes longer than this time. On the GH200 nodes of arrhenius, for instance, MPICH starts CUDA in *MPI_Init*, which is slow when each process can see several GPUs; let each process see only one GPU, see the installation chapter.
