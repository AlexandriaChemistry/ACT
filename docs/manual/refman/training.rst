.. _sec-training:

*******************************
Force Field Training Algorithms
*******************************

.. index::
   single: training algorithm
   single: optimizer

*This chapter was written by Juli{\'a}n Marrades and is based in part on his M.Sc. thesis :cite:p:`Marrades2022a`.*

Within the *alexandria train_ff* module of the Alexandria Chemistry Toolkit you can choose among three algorithms to optimize force field parameters:

* Markov Chain Monte Carlo (flag *-optimizer MCMC*)
* Genetic Algorithm (flag *-optimizer GA*)
* Hybrid GA/MCMC (flag *-optimizer HYBRID*)

Let us see what they do behind the scenes and how to control them.

====
MCMC
====

.. index::
   single: MCMC
   single: Markov chain Monte Carlo

Assume we want to set the values for five parameters (nParam = 5) by performing ten MCMC iterations (flag *-maxiter 10*). Then, the code "reads"

.. code-block:: c++

   for (int i = 0; i < 10; i++)
     for (int j = 0; j < 5; j++)
       stepMCMC();

That is, we do 10 X 5 = 50 MCMC steps. What is a MCMC step though? In essence,

* *prevDev*: previous deviation from data
* Choose a parameter and alter it
* *newDev*: new deviation from data
* If *newDev* < *prevDev*, we accept the parameter change and continue into the next step. Else, apply Metropolis Criterion. That is, with some probability we accept the change. Otherwise, we restore the parameter to its previous value and proceed into the next step.


Now, let us add some more detail to the algorithm.

#. we already have the deviation from data of the previous step in `prevDev`.
#. we arbitrarily choose a parameter out of the `param` vector, say `param[i]`, which is bounded by its maximum `pmax[i]` and its minimum `pmin[i]`, yielding the range `prange[i] = pmax[i] - pmin[i]`. Here is where the `-step [0, 1]` flag comes into play by specifying a fraction.\\
#. we draw a value of `delta`, which is uniformly distributed in `[- step * prange[i], + step * prange[i]]` and add it to the parameter value `param[i] += delta`. If the parameter has gone beyond its maximum, the part beyond it is reflected back into the range: `pmax[i] + d` becomes `pmax[i] - d`, and again at the minimum if it is still outside. Same goes for the minimum. Unlike setting the value to the bound, this keeps the proposal symmetric, as the Metropolis criterion needs, such that the bounds get no more weight than other values.<br>
#. we compute the deviation `newDev` from data of the modified parameter vector. If `newDev < prevDev`, we accept the change and finish the MCMC step. Otherwise, we apply the Metropolis Criterion and finish the step. Then go back to 1.

--------------------
Metropolis Criterion
--------------------

.. index::
   single: Metropolis criterion
   single: simulated annealing
   single: annealing
   single: MCMC; temperature

If Mathematics is your thing and you *really* want to know the nitty-gritty stuff, you have thorough explanations of this method on \href{https://en.wikipedia.org/wiki/Metropolis%E2%80%93Hastings_algorithm}{Wikipedia} and Shuyi Qin's Master thesis :cite:p:`Qin2021a`.
Here, we shall say that the Metropolis Criterion allows us to take steps that do not get us closer to a minimum, giving the opportunity to explore the parameter space and avoid local minima. How exactly?

The probability of accepting a "bad" parameter change is controlled by the flag *-temp T* flag and follows the equation

.. math:: prob = exp(-deltaDev/T)  

where deltaDev = newDev - prevDev. Note that the unit of temperature is the same as that of the deviation.

Given deltaDev, a higher temperature gives a higher probability  of acceptance, as `-deltaDev/T` tends to `0` and `exp(0) = 1`. On the other hand, a lower `T` gives less chances of acceptance, as `-deltaDev/T` tends to :math:`-\infty` and :math:`exp(-\infty)` = 0.

ACT gives us the possibility to lower the temperature (simulated annealing) during the MCMC optimization with the flag *-anneal_begin [0, 1] -anneal_end [0,1]* flag. If we use flag *-anneal_begin 0.5*, the temperature will be flag *-temp T* until 50% of the iterations have been completed. Then, it will be linearly decreased until it reaches `0` on the last iteration.

There are two remarks to be made here:

*  The temperature is kept constant during the `nParam` MCMC steps that take place for a given iteration.
* Since division by `0` is not defined, we set `T = 1e-6` on the last iteration.

:numref:`fig-annealing` shows a schematic example of the temperature over time with and without global annealing.

.. figure:: ../images/local-global-annealing.pdf
   :name: fig-annealing
   :width: 60%
   :align: center

   A: Annealing during a HYBRID run with global annealing turned off, i.e. using *-maxiter 10 -temp 5 -anneal_begin 0.3 -anneal_end 0.8*. B: With global annealing turned on, i.e. using *-maxiter 10 -temp 5 -anneal_begin 0.1 -anneal_end 0.9 -anneal_global_begin 0.1 -anneal_global_end 0.9*.

------------------
Multiple MCMC runs
------------------

.. index::
   single: MCMC; population

We can optimize several candidate solutions in parallel using the  *-pop_size* flag. If the *-random_init* flag is set (default), each candidate solution will be initialized arbitrarily and respecting parameter ranges. If *-norandom_init* is employed, the candidate solution(s) will be initialized as specified by the force field file(s) provided by the user.

=================
Genetic Algorithm
=================

.. index::
   single: genetic algorithm
   see: GA; genetic algorithm
   single: genome

Quoting `WikipediaGA`_

  | In computer science and operations research, a genetic algorithm is a metaheuristic 
  | inspired by the process of natural selection that belongs to the larger class of
  | evolutionary algorithms. Genetic algorithms are commonly used to generate 
  | high-quality solutions to optimization and search problems by relying on biologically inspired operators such as mutation, crossover and selection.

.. _WikipediaGA: https://en.wikipedia.org/wiki/Genetic_algorithm

In this section, we describe our implementation of a genetic algorithm for force field parameterization. If this is the first time you hear about genetic algorithms and want to acquaint yourself, we recommend you to read Chapter 2 of Steven F. van Dijk's PhD thesis :cite:p:`VanDijk2001a` and/or head over to `Youtube`_.

.. _Youtube: https://www.youtube.com/

Our implementation is based upon a class definition and an external function for computing random numbers (Listing :ref:`listing-genome` ).

.. literalinclude:: ../code/genome.c++
   :linenos:
   :language: c++
   :name: listing-genome
   :caption: Class definition.

then the genome evolution 
boils down to the code in Listing :ref:`listing-evolve` 

.. literalinclude:: ../code/evolve.c++
   :linenos:
   :language: c++
   :name: listing-evolve
   :caption: Schematic of the evolution algorithm


flag *popSize* and flag *nElites* are assumed to be even.
Let us explore the different stages of the process.

--------------
Initialization
--------------

.. index::
   single: genetic algorithm; initialization
   single: load balance

This stage fills the `params` field in the `Genome` class, generating popSize (flag *-pop_size*) genomes.

If we are using flag *-norandom_init*, the genomes will be initialized as specified by the force field file(s) provided. If we are employing flag *-random_init*, each genome will be initialized by setting a random value for each parameter, uniformly distributed over the allowed range.

The population does not have to match the number of processes. With more
genomes than processes, as can be needed for problems with many parameters,
each process is a worker that gets the next genome as soon as it is done
with the previous one, during initialization and for each generation. The
workers therefore balance the load among themselves: those that get genomes
that are quicker to evaluate simply compute more of them. Each genome brings
its own random numbers, so the results do not depend on the number of
processes. This works with the GA and HYBRID optimizers. With a GPU, a few
processes per GPU keep it busy, for instance about a dozen on an NVIDIA RTX
A4500 with MPS, and the population can be much larger than that.

-------------------
Deviation from data
-------------------

.. index::
   single: genetic algorithm; deviation

Here we fill the `deviation` field in for each `Genome` in the population by computing the deviation from the dataset.

-------
Sorting
-------

.. index::
   single: genetic algorithm; sorting

Sorting is not a mandatory step but may be required depending on the GA components selected by the user.
We sort the population in ascending order of `deviation`. Whether we sort or not is controlled by the flag *-sort* flag.

---------
Penalties
---------

.. index::
   single: genetic algorithm; penalty
   single: catastrophe
   single: population volume

At this stage, we may alter the population if certain conditions are met, with the main goal of preventing premature convergence and enforcing solution diversity.

  | Covering such a small portion of the space you are. Broaden your search, you should. - Yoda

To that end, we have a function `penalize()` which returns `true` if the population was penalized and `false` otherwise.

For now, there are two components in this function:

* **Catastrophe.** Each flag *-cp_gen_interval* generations, a fraction flag *-cp_pop_frac [0, 1]* of the genomes in the population will be randomly reinitialized. Genomes to reinitialize are arbitrarily chosen.

* **Volume.** This option enables flag *-sort*.

If there are N parameters p\ :sub:`i`\, the population volume is computed as

.. math:: V_{pop} = \prod_{i=1}^N [MAX(p_i) - MIN(p_i)]

where *MAX* and *MIN* retrieve the maximum and minimum values for each parameter in the population.
If flag *-log_volume* is used, the volume will be computed in logarithmic scale

.. math:: log V_{pop} = \sum_{i=1}^N log[MAX(p_i) - MIN(p_i)]

The total volume V\ :sub:`tot`\  is computed in a similar manner, based on the bounds in the force field.
Then, if the volume spanned by the population divided by the total volume of the parameter space, or

.. math:: \left[\frac{V_{pop}}{V_{tot}}\right]^{1/N} < x

or, in log notation, if

.. math:: log V_{pop}  < N log x + log V_{tot}

where x is given by flag *-vfp_vol_frac_limit (0, 1]*, the *worst* fraction flag *-vfp_pop_frac [0, 1)* of genomes in the population will be randomly reinitialized. This is done repeatedly, but at most 100 times, until :math:`V_{pop}` increases. To summarize it...

  | Death comes equally to us all, and makes us all equal when it comes. - John Donne


-----------------------
Selection probabilities
-----------------------

.. index::
   single: selection probability

We provide three options for computing selection probabilities:

#. Rank (flag *-prob_computer RANK*)
#. Fitness (flag *-prob_computer FITNESS*)
#. Boltzmann (flag *-prob_computer BOLTZMANN*)

The sum of the selection probabilities of the genomes in the population, is 1.

----
Rank
----

.. index::
   single: selection probability; rank

This option enables flag *-sort*.
The selection probability depends exclusively on the index (rank) of genome in the population (Listing :ref:`listing-rank`).

.. literalinclude:: ../code/rank.c++
   :language: c++
   :linenos:
   :name: listing-rank
   :caption: Calculation of the probability from the order of probabilities.

That is, the lower the index, the higher the probability of being selected.
The independence of the `deviation` avoids the possible phenomena of a genome with a very high selection probability dominating the population.

-------
Fitness
-------

.. index::
   single: selection probability; fitness

The selection probability is inversely proportional to the `deviation` (Listing :ref:`listing-fitness`).

.. literalinclude:: ../code/fitness.c++
   :language: c++
   :linenos:
   :name: listing-fitness
   :caption: Calculation of the probability from the deviations from data.

---------
Boltzmann
---------

.. index::
   single: selection probability; Boltzmann

The `temperature` parameter is specified by the flag *-ga_boltz_temp* and controls the smoothing of the selection probabilities (Listing :ref:`listing-boltz`). A higher value will avoid polarization in the probability values and vice versa. The flag *-ga_boltz_anneal* allows us to decrease the temperature over time and has the same logic as flag *-anneal_begin*, except that it targets the Boltzmann selection temperature and operates based on the maximum amount of generations: the temperature decreases linearly to 0 at the last generation.

.. literalinclude:: ../code/boltz.c++
   :language: c++
   :linenos:
   :name: listing-boltz
   :caption: Use of Boltzmann-weighting when calculating the probability

-------
Elitism
-------

.. index::
   single: elitism

In order to avoid losing the best candidate solutions found so far, the GA will move the top nElites flag *-n_elites* genomes, *unchanged*, into the new population. That means, the genome will not undergo crossover nor mutation.

When flag *-n_elites > 0*, flag *-sort* will be enabled.

---------
Selection
---------

.. index::
   single: genetic algorithm; selection

Once the selection probabilities are computed, the population becomes a \href{https://en.wikipedia.org/wiki/Probability_density_function}{probability density function} from which we can sample genomes based on their `probability`.

As of now, only a vanilla selector is available. It only looks at the probability and can select the same genome to be `parent1` and `parent2`.

---------
Crossover
---------

.. index::
   single: crossover

With certain probability `prCross`, controlled by the flag *-pr_cross* flag, two parents will combine their parameters to form two children.
Right now, only an N-point crossover is available, where N is defined by the flag *-n_crossovers* flag.

If `N = 1`, we arbitrarily select on crossover point (`v`) and::

      v                        v
  |X|X|X|X|X|X|X|X|X|  --> |X|X|Y|Y|Y|Y|Y|Y|Y|
  |Y|Y|Y|Y|Y|Y|Y|Y|Y|  --> |Y|Y|X|X|X|X|X|X|X|

If `N = 2`, we arbitrarily select two crossover points (`v`) and::

    v     v                  v     v
  |X|X|X|X|X|X|X|X|X|  --> |X|Y|Y|Y|X|X|X|X|X|
  |Y|Y|Y|Y|Y|Y|Y|Y|Y|  --> |Y|X|X|X|Y|Y|Y|Y|Y|

If `N = 3`, we arbitrarily select three crossover points (`v`) and::

         v     v     v            v     v     v
  |X|X|X|X|X|X|X|X|X|  --> |X|X|Y|Y|Y|X|X|X|Y|
  |Y|Y|Y|Y|Y|Y|Y|Y|Y|  --> |Y|Y|X|X|X|Y|Y|Y|X| 



If `N = 4`... you get the idea (hopefully).

--------
Mutation
--------

.. index::
   single: mutation

Given the mutation probability `prMut`, controlled by flag *-pr_mut*, we iterate through the parameters. If the probability is met, we alter the parameter, otherwise, we leave it unchanged.

.. code-block:: c++
   
   for (int i = 0; i < nParams; i++)
   {
     if (random() <= prMut)
     {
       changeParam(params, i);
     }
   }

The parameter is changed in the same way as in MCMC, by a fraction of its allowed range and not allowing values outside of it. The fraction in this case is controlled by the `-percentage` flag, which has the same meaning as `-step`, but applies to GA instead of MCMC.

-----------
Termination
-----------

.. index::
   single: genetic algorithm; termination

This stage decides whether the GA evolution should continue or halt. We allow the user to tweak the termination criteria with several flags:

#. flag *-max_generations*: evolution will halt after so many generations.
#. flag *-max_test_generations* (disabled by default): evolution will halt if in the last flag *-max_test_generations* the best `deviation` of the test set found so far has not improved.

-------------
Fitness files
-------------

.. index::
   single: fitness file

The `deviation` of each genome in the population is written to the fitness files, one for each data set, given by flag *-fitness*, at the start and then every flag *-nstfitness* fitness evaluations per genome (default 1). The last population is always written. A generation of GA has one fitness evaluation per genome, from the mutation, while a generation of HYBRID has flag *-maxiter* times the number of parameters, the number of MCMC steps. Since GA therefore needs many more generations than HYBRID, the two can be compared by using the same value of flag *-nstfitness* for both, for instance the number of MCMC steps in a HYBRID generation. With MCMC and HYBRID, the flag also sets the number of steps between writing to the parameter and `deviation` convergence files of each individual, which are written with flag *-v 4* or higher.

======
HYBRID
======

.. index::
   single: HYBRID optimizer
   single: global annealing

Even though this optimizer has a very fancy name, it is just a GA with MCMC as its mutator engine.
When MCMC acts as a mutator, it will always alter the genomes independently of flag *-pr_mut*. Also, it is important to note that the simulated annealing by default is applied independently in each MCMC run.
For instance, in case we would use flag *-max_generations 2 -maxiter 10 -temp 5 -anneal_begin 0.5*, :numref:`fig-annealing` A shows the temperature during the MCMC part.

However, when using the flag flag *-anneal_global_begin [0,1]*, the starting temperature of the annealing will be decreased in steps at the beginning of each generation (:numref:`fig-annealing` B).

