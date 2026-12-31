***********************
Installation of the ACT
***********************

.. index::
   single: installation

The Alexandria Chemistry Toolkit (ACT) can be installed in two ways: from a conda package, which is the simplest and is enough for most users, or from the source code, which is needed for double precision, for AMD GPUs, for other processors than those of the packages, and for developing ACT.

.. _install-conda-package:

===================================
Installing ACT from a conda package
===================================

.. index::
   single: conda package
   single: installation; conda

ACT is available as the conda package *alexandria*, built for

* macOS on Apple silicon (M1 and later), with explicit SIMD for ARM NEON and without GPU support;
* Linux on x86-64 processors with AVX2 (Intel since Haswell, AMD since Zen), with GPU support for NVIDIA GPUs through SYCL with AdaptiveCpp; without a GPU, the programs compute on the processor;
* Linux on 64-bit ARM processors (aarch64), such as NVIDIA Grace in the GH200 nodes of clusters, with explicit SIMD for ARM NEON and GPU support for NVIDIA GPUs as on x86-64.

The package is built in single precision with MPI (MPICH or Open MPI). Double precision needs a build from the source code.

The package requires the package *act-utilities*, which conda installs with it: the Python modules and scripts of `ACT-utilities`_ and the data files of ACT, such as *alexandria.json* and *atomprops.csv*.

The packages are in the channel `alexandriachemistry <https://anaconda.org/alexandriachemistry>`_ on anaconda.org. Releases, such as version 1.9b, have the label *main*, which conda uses by default; test builds between the releases have the label *dev*. Install `Miniforge <https://conda-forge.org/download/>`_, or another conda that uses the channel conda-forge, and create an environment for ACT::

  conda create -n act -c alexandriachemistry -c conda-forge alexandria
  conda activate act
  alexandria -version

conda chooses the package for the platform of the computer. For a test build, use *-c alexandriachemistry/label/dev* instead. The output of *alexandria -version* tells the version, the precision, the explicit SIMD (*ARM_NEON* or *AVX2*) and the GPU support of the installed programs. Nothing else needs to be set up: the programs and scripts are in the *PATH* of the environment, Python finds the modules of ACT-utilities, and the programs find the data files in *share/act* of the environment, so *ACTRC* is not needed. The interface to OpenMM, *act_openmm.py*, needs OpenMM, which is not installed with ACT::

  conda install -n act -c conda-forge openmm

The Python package *act*, with which Python runs the programs and uses the classes of ACT, see :ref:`sec-python`, is in a package of its own, since it is compiled for a Python version. It installs *alexandria* with it::

  conda install -n act -c alexandriachemistry -c conda-forge alexandria-python

Programs that run on several processes are started with the *mpirun* of the environment, for instance::

  mpirun -n 4 alexandria train_ff ...

.. _sec-threads:

With the CMake option *-DACT_OPENMP=ON* (see the table of options below), a program divides the interactions of a large system over OpenMP threads, for instance a cluster of a few hundred molecules in *alexandria simulate*, with or without beads. The number of threads is that of *OMP_NUM_THREADS*, by default all cores, and the log file reports it. Small systems, such as a monomer or a dimer, are computed by one thread, since starting the threads takes longer than computing them. A program that runs on several processes uses one thread per process unless *OMP_NUM_THREADS* is set, since the processes usually take all cores already. For 216 polarizable water molecules (SWM4-NDP) the interactions take six times less time with twelve threads than with one, with and without beads. The results differ from those with one thread by rounding only, since the sums are in another order.

On some computers, for instance virtual machines in a cloud, MPICH cannot start because its communication library UCX fails to open the network devices (an error from *MPI_Init* that mentions *ucx* or *uct_iface_open*). On one computer only shared memory is needed, which the following setting selects::

  export UCX_TLS=self,sm,tcp

On a cluster, the MPI library of the cluster is faster than that of conda, since it uses the network of the cluster and works with its queue system. conda-forge provides *external* builds of MPICH that contain no library but use the MPICH-compatible library of the system (for instance Cray MPICH or Intel MPI) when it is in the library path, for instance after *module load*; see the documentation of conda-forge on MPI. Start the programs with the launcher of the queue system, as described in :ref:`building-on-a-cluster`.

The Linux package uses an NVIDIA GPU if there is one. conda installs a build of AdaptiveCpp for the newest CUDA version that the NVIDIA driver of the computer supports, for instance CUDA 12.9 with driver 550, since CUDA 13 needs driver 580 or newer. On a computer without a GPU, such as the login node of a cluster, conda does not know the driver and takes the newest CUDA version, with which the programs on the GPU nodes may find no GPU and compute on the processor. Then give conda the CUDA version of the driver of the GPU nodes, which *nvidia-smi* shows there, when creating the environment::

  CONDA_OVERRIDE_CUDA=12.4 conda create -n act --override-channels -c alexandriachemistry -c conda-forge alexandria

The option *--override-channels* makes conda use only the channels given, also if *~/.condarc* lists others, such as *defaults*, which make solving slow. *conda list -n act adaptivecpp* shows the CUDA version of AdaptiveCpp, for instance *cuda129*. The log file tells which GPU each process uses, or why none was found. :ref:`gpu-support-sycl` describes how the GPU is used, and why several processes per GPU need the NVIDIA multi-process service.

The conda package is not available in double precision, nor for AMD GPUs, for other processors, or with other options of the build. For these, install ACT from the source code, as described in the next section.

.. _install-from-source:

==========================
Installing ACT from source
==========================

.. index::
   single: installation; from source

ACT relies on a number of libraries. Even though we tried to keep it to a minimum, some more or less standard libraries are needed. ACT should compile fine on any UNIX (including macOS) or Linux machine.

-------------
Prerequisites
-------------

.. index::
   single: prerequisites
   single: Eigen
   single: Boost
   single: LibXml2
   single: nlohmann/json

The following software packages are required for the ACT to work:

* C and C++ compilers supporting C++20 at least. On Linux a GNU c++ version newer than 12.0 is recommended.
* Some version of a library that supports the message passing interface (MPI) for parallel programming. A popular version is OpenMPI.
* The cmake tools (at least version 3.13.0) are needed for compiling the code.
* For linear algebra operations we use the Eigen library, version 5 or better.
* The RDKit library (at least version 2025.09.4)
* The Boost developer library of version 1.86.0 (matching RDKit)
* The LibXml2 is needed for processing the XML data files used by the ACT.
* The nlohmann/json library is required for JSON I/O and can be installed via conda as ``nlohmann_json``.
* Python, version 3.8 or better, and a number of Python libraries, namely, NumPy, Matplotlib, and PubChemPy.
* The Python modules and scripts of `ACT-utilities`_, which *cmake* checks for, see :ref:`installing-act-utilities` below.


The following library is optional only, but may be useful for developing the ACT:

* The Class Library for Numbers is used in an optional part of the code (Slater-distributed charges :cite:p:`Ghahremanpour2018a`) and can be omitted.

For developers, the following additional packages are needed:

* doxygen, it is used for generating software documentation,
* graphviz can be optionally added for generating graphs and tree-structures in the doxygen documentation,
* pygments, for source code listings,
* sphinx, which is used for building the manual, with
* sphinxcontrib-bibtex, for the references and
* nbsphinx for including `Jupyter`_ Notebooks.

.. _Jupyter: https://jupyter.org/

-----------------
Conda Environment
-----------------

.. index::
   single: conda environment

There are multiple ways to fulfill the prerequisites.
The simplest way that should suffice on a single computer (i.e. not a cluster), is to first install miniconda on your computer, download the ACT conda environment file `Yml`_ and create and activate a new conda environment.::

  conda create -n ACT
  conda activate ACT
  conda config --add channels anaconda
  conda config --add channels conda-forge
  conda install librdkit-dev>=2025.09.4 libboost-devel>=1.86.0 cmake eigen>=5 libxml2 numpy matplotlib pubchempy pillow nlohmann_json

This should install the libraries mentioned above (note: it will take some time!). If you are installing ACT on a high-performance computing cluster, there likely is support for compilers and a MPI library already. If not, then add the *openmpi* package to your conda install line.
Most Linux installations come bundled with the GNU compiler suite (`GCC`_) and for macOS the Xcode package can be downloaded free of charge from `Xcode`_. If you do not have a compiler, add *gcc* to the conda install line::

  conda install gcc=14 gxx=14 openmpi=5

For developers, please additionally install these packages::

  conda install doxygen graphviz pygments sphinx sphinxcontrib-bibtex nbsphinx

.. _installing-act-utilities:

Installing ACT-utilities
~~~~~~~~~~~~~~~~~~~~~~~~

.. index::
   single: ACT-utilities

The Python modules and scripts of ACT, for instance *coords2molprop*, *gauss2molprop* and the interface to OpenMM, are in the repository `ACT-utilities`_. ACT requires them, and *cmake* stops if the Python it finds cannot import them. Install them before building ACT, into the conda environment of ACT or into the prefix where ACT will be installed::

  git clone https://github.com/AlexandriaChemistry/ACT-utilities.git
  cmake -S ACT-utilities -B ACT-utilities/build -DCMAKE_INSTALL_PREFIX=<prefix>
  cmake --install ACT-utilities/build

The modules go to *<prefix>/lib/pythonX.Y/site-packages/act_utilities* and the scripts to *<prefix>/bin*. A Python that uses this site-packages, such as that of a conda environment, finds the modules by itself; otherwise *source <prefix>/bin/ACTRC* adds them to *PYTHONPATH*, which *cmake* also looks at.

Until version 1.9b the modules were in *site-packages/act*. That directory now holds the Python package *act* of ACT, with which the *alexandria* program is run from Python (*import act*), and which ACT installs itself. If *cmake* reports an ACT-utilities that is too old, install the current one into the same prefix as before: that removes the old files. The class *ACT* of the earlier module *act.py* has been removed, see :ref:`sec-python-legacy`.

.. _ACT-utilities: https://github.com/AlexandriaChemistry/ACT-utilities
.. _Yml: https://github.com/dspoel/ACT/blob/main/ACT.yml
.. _GCC: https://gcc.gnu.org
.. _Xcode: https://developer.apple.com/xcode/ 

.. attention:: If you are installing ACT in a cluster we recommend to use the cluster-provided compilers and in particular the MPI library since it may be tuned to make optimal use of the communication hardware. High-performance computer centers typically provide compilers libraries using some kind of module system.

.. _building-on-a-cluster:

Building on a cluster
~~~~~~~~~~~~~~~~~~~~~

.. index::
   single: cluster; building

On a cluster, use the MPI library of the cluster, which its administrators built for its network and queue system, and conda only for the libraries that the cluster does not provide, such as RDKit. Leave *openmpi* out of the conda environment, or tell *cmake* which MPI to use with the compiler wrappers of the module, for instance::

  module load <compiler and MPI module of the cluster>
  conda activate ACT
  cmake .. -DMPI_C_COMPILER=$(which mpicc) -DMPI_CXX_COMPILER=$(which mpicxx) \
           -DCMAKE_PREFIX_PATH=${CONDA_PREFIX} -DCMAKE_INSTALL_PREFIX=$HOME/tools

The C and C++ compilers may be those of the cluster or those of conda. The compilers of conda link against a system root of their own, in which the linker also looks for the libraries that other libraries depend on. The MPI library of a cluster depends on libraries outside it, for instance those of the network, and of CUDA if it is GPU aware. For an MPI library outside the conda environment, *cmake* therefore gives the linker the library directories of the system, of the MPI library, and of *LIBRARY_PATH* and *LD_LIBRARY_PATH*, which modules set. The output of *cmake* tells when it does so.

Start the programs with the launcher of the queue system, which places the processes on the nodes and cores of the job, for instance with Slurm::

  srun --mpi=pmi2 alexandria train_ff ...

Which *--mpi* option works depends on the MPI library, *srun --mpi=list* lists those that the cluster supports. The tests that use MPI are started with the *mpiexec* of the MPI library, unless *-DMPIEXEC_EXECUTABLE=srun* is given to *cmake*.

For example, on the GH200 nodes of arrhenius (NAISS), with the GPU toolchain of the cluster (GCC 14.3, MPICH 4.3.2, CUDA 13.0) and the libraries and AdaptiveCpp from conda, in a job on such a node since the login node has another processor::

  module load GPU/buildenv-gcccuda/2026.03-cu13.0
  export PATH=<conda environment>/bin:$PATH
  cmake .. -DACT_DOUBLE=OFF -DACT_GPU=SYCL -DCMAKE_PREFIX_PATH=<conda environment> \
           -DAdaptiveCpp_DIR=<AdaptiveCpp environment>/lib/cmake/AdaptiveCpp \
           -DMPI_C_COMPILER=$(which mpicc) -DMPI_CXX_COMPILER=$(which mpicxx)

and the programs are started with *srun --mpi=pmi2*. On these nodes, starting CUDA is slow when the processes can see several GPUs, since they then wait for each other. Let each process see only one GPU: with 128 processes on the 4 GPUs of a node, *srun --mpi=pmi2 --gpu-bind=single:32 -n 128*, where 32 is the number of processes per GPU, started a short *train_ff* job in 56 s instead of 122 s. For a job on one GPU, do not book the node with *--exclusive*, which lets the processes see all four GPUs: with 32 processes, starting CUDA took 1.7 s instead of 21 s.

On a Cray system, such as dardel (PDC), the compiler wrappers *cc* and *CC* of the Cray programming environment include the MPI library of the cluster already. Give them as the compilers and *cmake* finds MPI through them, nothing else is needed. For example, on the AMD MI250X nodes of dardel, with the Cray compilers, the libxml2 of the cluster and the other libraries and AdaptiveCpp from conda::

  cmake .. -DACT_DOUBLE=OFF -DACT_GPU=SYCL -DCMAKE_C_COMPILER=cc -DCMAKE_CXX_COMPILER=CC \
           -DCMAKE_PREFIX_PATH=<conda environment> \
           -DAdaptiveCpp_DIR=<conda environment>/lib/cmake/AdaptiveCpp \
           -DLIBXML2_LIBRARY=/pdc/software/eb/software/libxml2/2.12.3/lib/libxml2.so \
           -DLIBXML2_INCLUDE_DIR=/pdc/software/eb/software/libxml2/2.12.3/include/libxml2

The programs are started with plain *srun*. This libxml2 needs the ICU libraries of the cluster, so load them with *module load icu/74.1* in the job script as well.

------------------------
Running the Installation
------------------------

.. index::
   single: cmake
   single: single precision
   single: double precision

Once you have download ACT either as a release version or by cloning the git repository, enter the directory where the ACT source code is installed, and issue the following commands::

  mkdir build-Release
  cd build-Release
  cmake -DCMAKE_INSTALL_PREFIX=$HOME/tools ..
  make -j 8 install

where the *CMAKE_INSTALL_PREFIX* flag points to the location where ACT will be installed and the *-j 8* flag instructs the make command to utilize 8 cores to speed up compilation.


The programs and python scripts find the data files of ACT, in *share/act* of the installation, by themselves, also when started from the build directory, in which case they use those in *share* of the source code. Most data files, such as *atomprops.csv* and *alexandria.json*, come with ACT-utilities, which installs them in *share/act* as well; the programs also look for them in the installation of ACT-utilities that *cmake* found, if it is in another prefix. To use other data files, set the environment variable *ACTDATA* to their directory; files that are not there are still taken from the installation. All that remains is to add the directory of the programs to your *PATH*, or to run the following command, which does that as well::

  source $HOME/tools/bin/ACTRC

Put either in your .bash_profile (or equivalent, for remote machines) or .bashrc (or equivalent, for local machines), and restart the shell or log in again.
Then you can run the alexandria executable using::

  alexandria -h

To make sure you do have the correct commands in your path, please try the command::

  which alexandria

which should give you something like::

  % which alexandria
  ~/tools/bin/alexandria

ACT is built in single precision by default, which is faster and needed to use a GPU. A build in double precision, with *-DACT_DOUBLE=ON*, names its programs and libraries with the suffix *_d*: *alexandria_d* and *libactgromacs_d*. Both can therefore be installed in the same place, from two build directories::

  cmake -S . -B build-Release -DCMAKE_INSTALL_PREFIX=$HOME/tools
  cmake -S . -B build-Release-double -DCMAKE_INSTALL_PREFIX=$HOME/tools -DACT_DOUBLE=ON
  make -C build-Release -j 8 install
  make -C build-Release-double -j 8 install

after which *alexandria* computes in single and *alexandria_d* in double precision. The python scripts of ACT run *alexandria*, or *alexandria_d* if only that one is installed; the environment variable *ACT_ALEXANDRIA* selects another program, for instance *ACT_ALEXANDRIA=alexandria_d* to use double precision when both are installed. A build directory that was configured with an older version of ACT keeps its precision, which was double by default before.

There are some building options available that are mainly of use for developers (see :ref:`tab-cmake`). These options have to be specified using::

  -DOPTION=Value
  
where *Value* can be *ON* or *OFF* or something more option specific. 

.. table:: cmake flags available to build the alexandria program.
   :name: tab-cmake

   +----------------------+------------------------------------------------------------+
   | **Flag**             | **Description**                                            |
   +======================+============================================================+
   | CMAKE_BUILD_TYPE     | Build Type: either Release (default) Debug (for use with   |
   +----------------------+------------------------------------------------------------+
   |                      | a debugger) or ASAN (Adress Sanitizer, for uncovering      |
   +----------------------+------------------------------------------------------------+
   |                      | memory leaks and debugging crashes).                       |
   +----------------------+------------------------------------------------------------+
   | CMAKE_INSTALL_PREFIX | Path where to install the ACT, see above                   |
   +----------------------+------------------------------------------------------------+
   | CMAKE_PREFIX_PATH    | Path where cmake can look for libraries. Multiple paths    |
   +----------------------+------------------------------------------------------------+
   |                      | can be specified, separated by semicolons, for instance    |
   +----------------------+------------------------------------------------------------+
   |                      | -DCMAKE_PREFIX_PATH=${CONDA_PREFIX}/lib                    |
   +----------------------+------------------------------------------------------------+
   | ACT_DOUBLE           | Double precision, default OFF. Single precision is faster  |
   +----------------------+------------------------------------------------------------+
   |                      | and is needed to use a GPU. The programs and libraries of  |
   +----------------------+------------------------------------------------------------+
   |                      | a double precision build get the suffix _d, see above.     |
   +----------------------+------------------------------------------------------------+
   |                      | Before, this option was                                    |
   +----------------------+------------------------------------------------------------+
   |                      | called GMX_DOUBLE; the old names of this and the next two  |
   +----------------------+------------------------------------------------------------+
   |                      | options still work, with a warning.                        |
   +----------------------+------------------------------------------------------------+
   | ACT_DEFAULT_SUFFIX   | Whether the suffix of the programs and libraries follows   |
   +----------------------+------------------------------------------------------------+
   |                      | the precision, _d in double precision and none in single,  |
   +----------------------+------------------------------------------------------------+
   |                      | default ON. With OFF, ACT_BINARY_SUFFIX and                |
   +----------------------+------------------------------------------------------------+
   |                      | ACT_LIBS_SUFFIX give the suffixes of the programs and of   |
   +----------------------+------------------------------------------------------------+
   |                      | the libraries, empty by default.                           |
   +----------------------+------------------------------------------------------------+
   | BUILD_SHARED_LIBS    | Shared libraries, default ON on Linux and macOS. They are  |
   +----------------------+------------------------------------------------------------+
   |                      | installed in lib (or lib64) of the installation, where the |
   +----------------------+------------------------------------------------------------+
   |                      | programs find them by themselves. OFF builds static        |
   +----------------------+------------------------------------------------------------+
   |                      | libraries, which are linked into the programs.             |
   +----------------------+------------------------------------------------------------+
   | ACT_MPI              | Build with MPI, needed to train with several processes,    |
   +----------------------+------------------------------------------------------------+
   |                      | default ON.                                                |
   +----------------------+------------------------------------------------------------+
   | ACT_OPENMP           | OpenMP threads, default OFF. The interactions of large     |
   +----------------------+------------------------------------------------------------+
   |                      | systems, such as clusters in *simulate*, are divided over  |
   +----------------------+------------------------------------------------------------+
   |                      | the threads of *OMP_NUM_THREADS*, see                      |
   +----------------------+------------------------------------------------------------+
   |                      | :ref:`OpenMP threads <sec-threads>`. Training parallelizes |
   +----------------------+------------------------------------------------------------+
   |                      | with MPI processes. See ACT_OPENMP_SIMD for the            |
   +----------------------+------------------------------------------------------------+
   |                      | vectorization of loops.                                    |
   +----------------------+------------------------------------------------------------+
   | ACT_CLN              | Install ACT using the Class Library for Numbers for high   |
   +----------------------+------------------------------------------------------------+
   |                      | precision calculations, used for Slater integrals.         |
   +----------------------+------------------------------------------------------------+
   |                      | Default OFF, activated when ON.                            |   
   +----------------------+------------------------------------------------------------+
   | ACT_BUILD_MANUAL     | Whether or not to provision for building the manual.       |
   +----------------------+------------------------------------------------------------+
   |                      | Requires installing developer tools, default OFF.          |
   +----------------------+------------------------------------------------------------+
   | CMAKE_C_FLAGS        | By default nothing is needed, but sometimes this linker    |
   +----------------------+------------------------------------------------------------+
   |                      | flag helps to overcome problems:                           |
   +----------------------+------------------------------------------------------------+
   |                      | "-L${CONDA_PREFIX}/lib -Wl,-rpath,${CONDA_PREFIX}/lib"     |
   +----------------------+------------------------------------------------------------+
   | CMAKE_CXX_FLAGS      | See previous entry, you likely need to add both.           |
   +----------------------+------------------------------------------------------------+
   | ACT_SIMD             | Explicit SIMD instructions for the energy and force        |
   +----------------------+------------------------------------------------------------+
   |                      | routines: AUTO (default), NONE, ARM_NEON, AVX2 (with FMA,  |
   +----------------------+------------------------------------------------------------+
   |                      | for instance Intel Haswell and AMD Zen and later) or       |
   +----------------------+------------------------------------------------------------+
   |                      | AVX_512. AUTO selects the best SIMD for the processor that |
   +----------------------+------------------------------------------------------------+
   |                      | cmake runs on, or AVX2 if the compiler cannot produce      |
   +----------------------+------------------------------------------------------------+
   |                      | AVX-512 code. NONE turns explicit SIMD off. Only the       |
   +----------------------+------------------------------------------------------------+
   |                      | explicit SIMD routines are compiled for this SIMD, and     |
   +----------------------+------------------------------------------------------------+
   |                      | they are only used if the processor running the program    |
   +----------------------+------------------------------------------------------------+
   |                      | supports it. Otherwise the routines vectorized by the      |
   +----------------------+------------------------------------------------------------+
   |                      | compiler are used, such that the program also runs on      |
   +----------------------+------------------------------------------------------------+
   |                      | processors with less SIMD.                                 |
   +----------------------+------------------------------------------------------------+
   | ACT_PAIR_UNROLL      | Unroll factor, 1 to 16, of the loops over conformations    |
   +----------------------+------------------------------------------------------------+
   |                      | of the explicit SIMD routines for pair interactions, such  |
   +----------------------+------------------------------------------------------------+
   |                      | as Coulomb, van der Waals and bonds. Empty (default) uses  |
   +----------------------+------------------------------------------------------------+
   |                      | 4 for each SIMD. Changing it compiles only one file again  |
   +----------------------+------------------------------------------------------------+
   |                      | and is meant for finding the fastest value on a computer,  |
   +----------------------+------------------------------------------------------------+
   |                      | see below.                                                 |
   +----------------------+------------------------------------------------------------+
   | ACT_OPENMP_SIMD      | Let the compiler vectorize the loops over conformations    |
   +----------------------+------------------------------------------------------------+
   |                      | marked with OpenMP SIMD directives, using -fopenmp-simd.   |
   +----------------------+------------------------------------------------------------+
   |                      | This does not turn on OpenMP multithreading. Default ON.   |
   +----------------------+------------------------------------------------------------+
   | ACT_VECTOR_MATH      | Use a vector math library for mathematical functions such  |
   +----------------------+------------------------------------------------------------+
   |                      | as exp and erf in the loops vectorized by the compiler:    |
   +----------------------+------------------------------------------------------------+
   |                      | the system math library on macOS, libmvec or SVML          |
   +----------------------+------------------------------------------------------------+
   |                      | otherwise. Without such a library these loops are not      |
   +----------------------+------------------------------------------------------------+
   |                      | vectorized. Default ON.                                    |
   +----------------------+------------------------------------------------------------+
   | ACT_COUNT_FLOPS      | Count the floating point operations, such that the timings |
   +----------------------+------------------------------------------------------------+
   |                      | at the end of the log file report the GFlop/s of the parts |
   +----------------------+------------------------------------------------------------+
   |                      | of the program and the fraction of the peak performance.   |
   +----------------------+------------------------------------------------------------+
   |                      | Default OFF, since counting costs up to 10% of the time of |
   +----------------------+------------------------------------------------------------+
   |                      | molecular dynamics. Meant for developers.                  |
   +----------------------+------------------------------------------------------------+
   | ACT_GPU              | GPU support: NONE (default) or SYCL, which needs           |
   +----------------------+------------------------------------------------------------+
   |                      | AdaptiveCpp, see below.                                    |
   +----------------------+------------------------------------------------------------+

.. index::
   single: SIMD
   single: ACT_SIMD (CMake variable)
   single: ACT_NO_EXPLICIT_SIMD (environment variable)

The SIMD (single instruction, multiple data) instructions of the processor are used to compute the energies and forces of several conformations of a molecule at once, which speeds up training considerably.
At the start of each program the log file reports the SIMD of the processor, the SIMD the compiler could use for the rest of the code and whether explicit SIMD is used, for instance::

  Explicit SIMD:      AVX2, 4 conformations at once, pair loops unrolled 4 times, in use

For most users the defaults are best. To build for a cluster with processors different from the one where you compile, set *ACT_SIMD* to the SIMD of the compute nodes. Since the explicit SIMD routines are only used if the processor supports them, a program built with AVX_512 still runs correctly on a processor with only AVX2, albeit more slowly. The rest of the code is vectorized by the compiler for the instructions given in *CMAKE_CXX_FLAGS*, for instance *-march=native* to use all instructions of the processor where you compile.
Setting the environment variable *ACT_NO_EXPLICIT_SIMD* when running a program turns off the explicit SIMD routines, which can be used to check the results or the speed of the different routines::

  ACT_NO_EXPLICIT_SIMD=1 alexandria train_ff ...

The log file also reports the peak performance of a core, estimated from the SIMD instructions of the processor (floating point operations per cycle) and its maximum clock frequency, which the timings at the end of the log file use to report the efficiency of the potentials, if ACT was configured with *-DACT_COUNT_FLOPS=ON*. For a processor that ACT does not recognize, the environment variable *ACT_PEAK_GFLOPS* sets the peak of a core in GFlop/s in double precision.

The loops over conformations of the explicit SIMD routines for pair interactions are unrolled, such that the processor has the instructions for several SIMD vectors of conformations at once. Which unroll factor is fastest depends on the processor, since a larger factor helps when the loop overhead matters, but helps less with wide SIMD such as AVX-512 and not when only few conformations are computed, as in the last iterations of relaxing shells. To find the best value on your computer, configure with *-DACT_COUNT_FLOPS=ON*, build with several values of *ACT_PAIR_UNROLL* in the same build directory and compare the GFlop/s of the potentials, such as *Potential COULOMB_POINT*, in the timings at the end of the log file of, for instance, a calculation of the second virial coefficient::

  cmake -DACT_PAIR_UNROLL=2 . && make -j 8 install
  cmake -DACT_PAIR_UNROLL=8 . && make -j 8 install
  cmake -DACT_PAIR_UNROLL= . && make -j 8 install

The last command returns to the default. The results do not depend on the unroll factor.

.. _gpu-support-sycl:

GPU support with SYCL
~~~~~~~~~~~~~~~~~~~~~

.. index::
   single: GPU
   single: SYCL
   single: AdaptiveCpp
   single: MPS (multi-process service)

GPU support uses SYCL with `AdaptiveCpp <https://adaptivecpp.github.io>`_, which compiles the GPU code at run time for the GPU found, such that the same build runs on NVIDIA and AMD GPUs. AdaptiveCpp is available from conda-forge, in its own environment, for instance for NVIDIA GPUs::

  conda create -n act-sycl -c conda-forge "adaptivecpp=*=cuda*"
  cmake .. -DACT_GPU=SYCL -DAdaptiveCpp_DIR=$HOME/miniforge3/envs/act-sycl/lib/cmake/AdaptiveCpp

The variant matters: AdaptiveCpp uses a GPU through a backend, CUDA for NVIDIA GPUs and HIP for AMD GPUs, and the *cpu* variants of conda-forge, which other packages may pull into an environment, lack the CUDA backend. *cmake* reports the backends of the AdaptiveCpp it uses, which the line *GPU support* at the start of the log file repeats, and warns if the CUDA backend is missing. If a program finds no GPU, the log file says why, as far as it can tell: for instance that the node has NVIDIA GPUs but AdaptiveCpp has no CUDA backend, that the queue system gave the job no GPU, or that the node has no GPUs. The command *acpp-info -l* of AdaptiveCpp lists the devices it finds.

Only the GPU code is compiled with AdaptiveCpp's compiler acpp, the rest of ACT with the C++ compiler, which needs to be GCC 13 or newer, since the libraries of AdaptiveCpp need its C++ library. The GPU is used in single precision builds only (*-DACT_DOUBLE=OFF*). The section *Code used* at the start of the log file lists the GPUs found, with an estimate of their peak performance in single precision: the number of compute units times the single precision lanes of a compute unit, which depends on the type of GPU, times two operations per fused multiply-add, times the maximum clock frequency. The processes on a node are spread over its GPUs, by their number on the node, which Slurm or the MPI library sets.

In training, by default (*train_ff -gpu_resident*), each process keeps the structures of its molecules on the GPU, and computes there in each evaluation the charges, which must be generated with SQE, the virtual sites, all interactions and the relaxation of the shells, if the force field has them. Force fields without shells are trained on the GPU too if energies or forces are a target, see :ref:`sec-performance`. Only the parameters go to the GPU. In the evaluations of training the GPU also computes the deviations of the energies from the reference data, and those of the forces on the atoms if they are a target (*-fc_force*), such that only those come back; the energies of the molecules themselves are computed for the output at the end. If the GPU does not support the potentials of the force field, the processor computes everything, as with *-nogpu_resident*. Of the charge distributions the GPU has point charges, Gaussian charges and Slater charges of the first row (Section :ref:`sec-slater`), also together with point charges: with Slater charges of a higher row, given by the option *row* of the particle types, the processor computes. Otherwise the GPU computes the Coulomb interactions of several structures of all molecules at once and relaxes the shells of all molecules at once: the interactions with shells, which may be Coulomb, polarization, Lennard-Jones 12-6, buffered 14-7, Wang-Buckingham and MacDaniel-Schmidt, are computed on the GPU until the shells converged, the other interactions once on the processor. Since starting the GPU takes some tens of microseconds, this is only done for at least 100000 interactions times structures of all molecules, which the environment variable *ACT_GPU_MIN_WORK* changes.

Many processes per GPU keep it busy, since each process waits for the GPU part of the time. When several MPI ranks share a GPU, start the NVIDIA multi-process service in the job script, otherwise the GPU switches between the processes, which makes each operation on it about twenty times slower. The service takes at most 48 or 60 processes per GPU, depending on the version of the NVIDIA driver (48 on an RTX A4500 with driver 550, while NVIDIA documents 60 for current drivers), and the ranks beyond that compute without the GPU. *CUDA_DEVICE_MAX_CONNECTIONS* larger than its default of 2 lowers that number::

  export CUDA_MPS_PIPE_DIRECTORY=/tmp/mps-$SLURM_JOB_ID CUDA_MPS_LOG_DIRECTORY=/tmp/mpslog-$SLURM_JOB_ID
  mkdir -p $CUDA_MPS_PIPE_DIRECTORY $CUDA_MPS_LOG_DIRECTORY
  nvidia-cuda-mps-control -d
  srun ... alexandria train_ff ...
  echo quit | nvidia-cuda-mps-control

In *train_ff* with *-nogpu_master* the master process does not use the GPU, which leaves a place among the processes of the GPU and some hundreds of MB of its memory to the other processes. The master then computes the evaluations for the output, at the start and the end, on the processor, which took about 40 s more for the BFdb benchmark on one core.

Each process uses one GPU of the node, chosen by its number on the node, and ACT lets it see only that one: if *CUDA_VISIBLE_DEVICES*, *ROCR_VISIBLE_DEVICES* or *HIP_VISIBLE_DEVICES* lists several GPUs, as Slurm sets them, only that of the process is kept, and without such a list on a node with several NVIDIA GPUs *CUDA_VISIBLE_DEVICES* is set to it, or on a node with several AMD GPUs *ROCR_VISIBLE_DEVICES*. The chapter on performance tells how the processes and GPUs of a node are found with other queue systems and MPI libraries. Otherwise the GPU runtime would make a context on each GPU in each process, and with several GPUs per node the multi-process service would run out of processes. The log file tells which GPU each process uses.

Each process can take several individuals at once (*train_ff -lockstep*). The GPU then runs the MCMC steps of these individuals together, in the same calculations, such that fewer processes use it better. By default, *-lockstep 0*, *train_ff* chooses how many, and how many processes work, from the population and the GPUs; the processes that it does not need are idle, and a note says how many to start. The result of each individual is the same as when it is computed by itself, except for where the relaxation of the shells starts, see *-shell_keep*. With a population of 128, *-lockstep 8* with 17 processes was the fastest on a node with eight AMD MI250X GCDs and on one with four NVIDIA GH200, 1.5 to 4 times faster than one individual per process with 129 processes; see the chapter on performance for the measurements.

The GPU gives the same results as the processor, within single precision. The option *-nogpu*, which all programs have, turns the GPU off, for instance to compare the run time with and without the GPU. The programs set *ACPP_DEBUG_LEVEL* to 1, unless it is set already, such that AdaptiveCpp does not warn about the GPU backends it cannot load. Set it to 2 to see the messages of AdaptiveCpp.

.. index::
   single: ACT_GPU_RESIDENT_CHECK (environment variable)
   single: ACT_NO_GPU_DEVIATIONS (environment variable)

Two environment variables help developers to find out where the GPU and the processor differ in training with *-gpu_resident*. With *ACT_GPU_RESIDENT_CHECK* set, the first five evaluations are computed on the GPU and again on the processor, and for each energy term the largest relative difference of all conformations, :math:`|E_{processor} - E_{GPU}|/(1 + |E_{processor}|)`, is written to the standard error, together with the energy of the processor for that conformation, the largest difference of the charges if the GPU generates them, and that of the forces on the particles if they are a target::

  ACT_GPU_RESIDENT_CHECK=1 alexandria train_ff ...
  GPU resident check: COULOMB                largest relative difference 1.08e-07 (of 9018.74)

With *ACT_NO_GPU_DEVIATIONS* set, the GPU still computes the energies of the molecules, but no longer their deviations from the reference data: the energies come back and the processor computes the deviations, as without the GPU. If training differs only without this variable, the difference is in the deviations computed on the GPU, not in the energies. Both make training slower and are not meant for production runs. :numref:`tab-envvars` lists the environment variables of this kind.

.. table:: Environment variables for developers, which change how the programs compute or report what they compute.
   :name: tab-envvars

   +-------------------------+----------------------------------------------------------------+
   | **Variable**            | **Effect**                                                     |
   +=========================+================================================================+
   | ACT_GPU_CHAIN_CHECK     | Compares the chi-squared of the Monte Carlo steps that the GPU |
   |                         | runs by itself (the chain) with that of the same steps         |
   |                         | computed as separate evaluations, and reports at the end how   |
   |                         | many differ. The chain is then not used for training.          |
   +-------------------------+----------------------------------------------------------------+
   | ACT_GPU_CHAIN_NOPOLL    | In the chain, submits all iterations of the relaxation of the  |
   |                         | shells without asking the GPU whether they are done.           |
   +-------------------------+----------------------------------------------------------------+
   | ACT_GPU_CHAIN_VERIFY    | Computes each step of the Monte Carlo chains on the GPU again  |
   |                         | as an evaluation after the chain, which is used for training   |
   |                         | as without it, and reports the steps whose chi-squared differs |
   |                         | from that of the chain.                                        |
   +-------------------------+----------------------------------------------------------------+
   | ACT_GPU_CHAIN_WHY       | Reports once for each reason why the chain does not run.       |
   +-------------------------+----------------------------------------------------------------+
   | ACT_GPU_DEVIATION_CHECK | Computes the deviations from the reference data both on the    |
   |                         | processor and on the GPU, compares them, and reports at the    |
   |                         | end how many evaluations differ.                               |
   +-------------------------+----------------------------------------------------------------+
   | ACT_GPU_DEVICE_MEMORY   | The memory of a GPU, in MB, that train_ff -lockstep 0 plans    |
   |                         | the middlemen with, instead of that of the GPU of the master.  |
   +-------------------------+----------------------------------------------------------------+
   | ACT_GPU_FAIL_START      | The test of the GPU when it starts fails in the process of     |
   |                         | this local rank, which then computes on the processor and      |
   |                         | reports why, as when a GPU takes no more processes.            |
   +-------------------------+----------------------------------------------------------------+
   | ACT_GPU_MEMORY_BUDGET   | The GPU memory a process may use, in MB, instead of the share  |
   |                         | of the memory of the GPU that train_ff computes.               |
   +-------------------------+----------------------------------------------------------------+
   | ACT_GPU_MIN_WORK        | The least work (interactions times structures) for which the   |
   |                         | GPU is used outside -gpu_resident, 100000 by default, see      |
   |                         | above.                                                         |
   +-------------------------+----------------------------------------------------------------+
   | ACT_GPU_MULTIPOLE_CHECK | Compares the dipoles and quadrupoles computed on the GPU with  |
   |                         | those of the processor, and reports at the end how many differ |
   |                         | by more than 0.001.                                            |
   +-------------------------+----------------------------------------------------------------+
   | ACT_GPU_PARAM_ITEMS     | The number of work items that make the parameters of Coulomb   |
   |                         | on the GPU, each over those that many apart, instead of as     |
   |                         | many as the GPU holds at a time.                               |
   +-------------------------+----------------------------------------------------------------+
   | ACT_GPU_PROFILE         | Measures the time of the parts of the relaxation of the shells |
   |                         | on the GPU (uploads, updates, forces, convergence checks,      |
   |                         | energies, downloads).                                          |
   +-------------------------+----------------------------------------------------------------+
   | ACT_GPU_RECIPE_ROWS     | With the value 0, the processor makes the rows of parameters   |
   |                         | for the GPU, instead of the GPU making them from the recipes   |
   |                         | of the combination rules.                                      |
   +-------------------------+----------------------------------------------------------------+
   | ACT_GPU_RELAX_NOPOLL    | As ACT_GPU_CHAIN_NOPOLL, for the relaxation of the shells in   |
   |                         | an evaluation.                                                 |
   +-------------------------+----------------------------------------------------------------+
   | ACT_GPU_RELAX_POLL      | The number of iterations of the relaxation of the shells on    |
   |                         | the GPU after which it is asked whether all conformations      |
   |                         | are done, 2 by default.                                        |
   +-------------------------+----------------------------------------------------------------+
   | ACT_GPU_REPLICAS_FIT    | At most this many sets of parameters (replicas) on the GPU at  |
   |                         | once, fewer than fit into its memory, for instance to test     |
   |                         | training in parts.                                             |
   +-------------------------+----------------------------------------------------------------+
   | ACT_GPU_RESIDENT_CHECK  | Compares the energies of the first five evaluations with       |
   |                         | -gpu_resident with those of the processor, see above.          |
   +-------------------------+----------------------------------------------------------------+
   | ACT_GPU_SKIP_STATS      | Reports at the end how many molecules were computed and how    |
   |                         | many skipped, since their parameters did not change.           |
   +-------------------------+----------------------------------------------------------------+
   | ACT_GPU_SHELL_START     | In every step of a Monte Carlo chain on the GPU, the           |
   |                         | relaxation of the shells starts from the forces on the shells, |
   |                         | with those on the atoms for the conformations that make no     |
   |                         | progress only, also after a step in which many did, see the    |
   |                         | chapter on performance.                                        |
   +-------------------------+----------------------------------------------------------------+
   | ACT_GPU_SQE_LOCAL_ALL   | The elimination of the charge generation with SQE on the GPU   |
   |                         | is done in local memory if the largest fragment fits, instead  |
   |                         | of in global memory with the pivots found in local memory.     |
   +-------------------------+----------------------------------------------------------------+
   | ACT_GPU_SYSTEM_CHECK    | Compares the first three calculations of the energies on the   |
   |                         | processor with those of the GPU, outside -gpu_resident.        |
   +-------------------------+----------------------------------------------------------------+
   | ACT_GPU_SYSTEM_INFO     | Reports the amount of work of the kernels when the molecules   |
   |                         | are put on the GPU, and at the end how many relaxations        |
   |                         | started from the forces on the shells and how often the forces |
   |                         | on the atoms were computed in these.                           |
   +-------------------------+----------------------------------------------------------------+
   | ACT_HOST_SKIP_CHECK     | Computes all molecules, also those the processor would skip    |
   |                         | since their parameters did not change, and compares their      |
   |                         | deviations with those kept, see the chapter on performance.    |
   +-------------------------+----------------------------------------------------------------+
   | ACT_HOST_SKIP_STATS     | As ACT_GPU_SKIP_STATS, for the molecules that the processor    |
   |                         | computes.                                                      |
   +-------------------------+----------------------------------------------------------------+
   | ACT_NO_EXPLICIT_SIMD    | Turns off the explicit SIMD routines, see above.               |
   +-------------------------+----------------------------------------------------------------+
   | ACT_NO_GPU_CHAIN        | Does not run the Monte Carlo chain on the GPU: the steps are   |
   |                         | evaluations.                                                   |
   +-------------------------+----------------------------------------------------------------+
   | ACT_NO_GPU_CHARGE_SPLIT | The charge generation on the GPU has one work item for each    |
   |                         | molecule outside the solution of the equations, instead of one |
   |                         | for each parameter, particle and class of symmetric particles. |
   +-------------------------+----------------------------------------------------------------+
   | ACT_NO_GPU_COMPACT      | The energies, the forces and the parameters of Coulomb on the  |
   |                         | GPU are computed by work items over all molecules, of which    |
   |                         | those not in use stop, instead of over those in use only.      |
   +-------------------------+----------------------------------------------------------------+
   | ACT_NO_GPU_DEVIATIONS   | The deviations from the reference data are computed on the     |
   |                         | processor, see above.                                          |
   +-------------------------+----------------------------------------------------------------+
   | ACT_NO_GPU_DIMER_LOCAL  | The weights and losses of the conformations of each target of  |
   |                         | each dimer are added on the GPU by one work item, instead of   |
   |                         | by a work-group that loads them into local memory.             |
   +-------------------------+----------------------------------------------------------------+
   | ACT_NO_GPU_EARLY_POLL   | A relaxation on the GPU asks whether all conformations are     |
   |                         | done after the forces on their shells, instead of before the   |
   |                         | shells move.                                                   |
   +-------------------------+----------------------------------------------------------------+
   | ACT_NO_GPU_ELEC_BEFORE  | Before the relaxation in a step of a Monte Carlo chain on the  |
   |                         | GPU, the energies of all interactions with shells are          |
   |                         | computed, instead of those that the deviations use, which are  |
   |                         | the electrostatic ones.                                        |
   +-------------------------+----------------------------------------------------------------+
   | ACT_NO_GPU_ENERGY_REUSE | After the relaxation in a step of a Monte Carlo chain on the   |
   |                         | GPU, the energies of all interactions are computed, instead    |
   |                         | of those with shells only, the others cannot have changed.     |
   +-------------------------+----------------------------------------------------------------+
   | ACT_NO_GPU_FORCES       | With forces as a target (-fc_force), the processor computes    |
   |                         | the molecules, instead of the GPU computing the forces on the  |
   |                         | atoms and their deviations.                                    |
   +-------------------------+----------------------------------------------------------------+
   | ACT_NO_GPU_FORCES_ONCE  | In a relaxation that starts from the forces on the shells, the |
   |                         | forces on the atoms are computed for the conformations that    |
   |                         | make no progress each time there are any, instead of once for  |
   |                         | all conformations that are not done yet, see                   |
   |                         | ACT_GPU_SHELL_START.                                           |
   +-------------------------+----------------------------------------------------------------+
   | ACT_NO_GPU_GATHER_SPLIT | In a Monte Carlo chain on the GPU, one work item gathers the   |
   |                         | deviations and the bound of the charges of each molecule,      |
   |                         | instead of one for each deviation and each bound.              |
   +-------------------------+----------------------------------------------------------------+
   | ACT_NO_GPU_KEEP_SPLIT   | After a step of a Monte Carlo chain on the GPU, the deviations |
   |                         | of each molecule are kept by one work item, instead of one for |
   |                         | each value.                                                    |
   +-------------------------+----------------------------------------------------------------+
   | ACT_NO_GPU_LIST_REUSE   | Before the relaxation in a step of a Monte Carlo chain on the  |
   |                         | GPU, the energies of all interactions without shells are       |
   |                         | computed, instead of those whose parameters, charges or        |
   |                         | coordinates changed since they were computed last.             |
   +-------------------------+----------------------------------------------------------------+
   | ACT_NO_GPU_MEASURE      | train_ff -lockstep 0 plans the middlemen before the molecules  |
   |                         | are read, with an estimate of their GPU memory instead of the  |
   |                         | memory measured on the GPU of the master.                      |
   +-------------------------+----------------------------------------------------------------+
   | ACT_NO_GPU_MULTIPOLES   | The dipoles and quadrupoles are computed on the processor.     |
   +-------------------------+----------------------------------------------------------------+
   | ACT_NO_GPU_ORDER        | The forces on the particles of a molecule are computed on the  |
   |                         | GPU in the order of the particles, instead of in the order     |
   |                         | of their lists of interactions.                                |
   +-------------------------+----------------------------------------------------------------+
   | ACT_NO_GPU_PACK         | The forces on the shells of each set of parameters (replica)   |
   |                         | of a molecule are computed by itself on the GPU, instead of    |
   |                         | side by side with those of the other replicas.                 |
   +-------------------------+----------------------------------------------------------------+
   | ACT_NO_GPU_PARAM_STRIDE | The parameters of Coulomb on the GPU are made by a work item   |
   |                         | for each parameter of all molecules, of which those not in use |
   |                         | stop, instead of a fixed number that go over those in use.     |
   +-------------------------+----------------------------------------------------------------+
   | ACT_NO_GPU_POLL_LISTS   | At a poll of a relaxation on the GPU, what each conformation   |
   |                         | is doing is copied to the host, which counts and lists those   |
   |                         | left, instead of the GPU, with the host adding the counts of   |
   |                         | parts of the conformations only.                               |
   +-------------------------+----------------------------------------------------------------+
   | ACT_NO_GPU_RECORDS      | The forces on the GPU take the partner, the potential and the  |
   |                         | parameters of each interaction of a particle from the lists    |
   |                         | of the interactions, instead of from a record of each.         |
   +-------------------------+----------------------------------------------------------------+
   | ACT_NO_GPU_RELAX_ACTIVE | The kernels of each iteration of a relaxation on the GPU run   |
   |                         | over all conformations, instead of over those left at the      |
   |                         | last poll.                                                     |
   +-------------------------+----------------------------------------------------------------+
   | ACT_NO_GPU_RELAX_ONCE   | In a step of a Monte Carlo chain on the GPU, the shells of     |
   |                         | the monomers are relaxed and then those of the dimers,         |
   |                         | instead of all in one pass.                                    |
   +-------------------------+----------------------------------------------------------------+
   | ACT_NO_GPU_ROW_SKIP     | The parameter tables on the GPU are made again from all values |
   |                         | in each update, instead of only the rows of the parameters     |
   |                         | that changed and those of the shells.                          |
   +-------------------------+----------------------------------------------------------------+
   | ACT_NO_GPU_SHELL_PACK   | The forces on the shells on the GPU have work items for the    |
   |                         | conformations of all replicas of a molecule, instead of those  |
   |                         | of the replicas in use only.                                   |
   +-------------------------+----------------------------------------------------------------+
   | ACT_NO_GPU_SHELL_START  | In every step of a Monte Carlo chain on the GPU, the forces on |
   |                         | all particles are computed before the relaxation of the        |
   |                         | shells, instead of after a step in which many conformations    |
   |                         | made no progress only, see ACT_GPU_SHELL_START.                |
   +-------------------------+----------------------------------------------------------------+
   | ACT_NO_GPU_SKIP         | Computes all molecules in each evaluation, also those whose    |
   |                         | parameters did not change, see the chapter on performance.     |
   +-------------------------+----------------------------------------------------------------+
   | ACT_NO_GPU_SPLIT        | In a relaxation on the GPU, the forces on the shells of the    |
   |                         | conformations left after a poll, and on the particles of those |
   |                         | that stall, are computed one interaction after the other by a  |
   |                         | work item for each particle, instead of side by side.          |
   +-------------------------+----------------------------------------------------------------+
   | ACT_NO_GPU_SQE_LOCAL    | The pivots of the elimination of the charge generation with    |
   |                         | SQE on the GPU are found in global memory, instead of in local |
   |                         | memory.                                                        |
   +-------------------------+----------------------------------------------------------------+
   | ACT_NO_GPU_SQE_ORDER    | The fragments of the charge generation with SQE on the GPU are |
   |                         | eliminated in their order, instead of the costliest first.     |
   +-------------------------+----------------------------------------------------------------+
   | ACT_NO_GPU_STALLED      | In the relaxation on the GPU, the forces on the atoms of the   |
   |                         | conformations that stall are computed by work items over all   |
   |                         | conformations of the molecules in use, of which the others     |
   |                         | stop, instead of over those conformations only.                |
   +-------------------------+----------------------------------------------------------------+
   | ACT_NO_GPU_TERM_LOCAL   | In a Monte Carlo chain on the GPU, one work item loads and     |
   |                         | adds the deviations of each term, instead of a work-group      |
   |                         | that loads them into local memory.                             |
   +-------------------------+----------------------------------------------------------------+
   | ACT_NO_GPU_UPDATE_SKIP  | In each step of a Monte Carlo chain on the GPU, the charges    |
   |                         | of all molecules are generated and all parameters of Coulomb   |
   |                         | are made, instead of those of the molecules whose parameters   |
   |                         | or charges changed.                                            |
   +-------------------------+----------------------------------------------------------------+
   | ACT_NO_GPU_VSITE_SKIP   | The virtual sites on the GPU are constructed again for all     |
   |                         | molecules each time, instead of only for those whose           |
   |                         | parameters or coordinates changed.                             |
   +-------------------------+----------------------------------------------------------------+
   | ACT_NO_HOST_SKIP        | As ACT_NO_GPU_SKIP, for the molecules that the processor       |
   |                         | computes.                                                      |
   +-------------------------+----------------------------------------------------------------+
   | ACT_PEAK_GFLOPS         | The peak performance of a core in GFlop/s in double precision, |
   |                         | for a processor that ACT does not recognize, see above.        |
   +-------------------------+----------------------------------------------------------------+
   | ACT_TEST_ALL_PARAMETERS | In the tests of ParameterUpdateTest, compares all parameters   |
   |                         | with evaluating from scratch, instead of one of each kind.     |
   +-------------------------+----------------------------------------------------------------+

----------------------------
Troubleshooting Installation
----------------------------

.. index::
   single: troubleshooting

Sometimes, the *cmake* process or building using *make* does not work as described above.
For instance, there may be library mismatches like this::

   undefined reference to `__cxa_call_terminate@CXXABI_1.3.15'
   
which is caused by the fact that conda libraries expect specific versions of system libraries, combined with the make process supplying a wrong version of that library.
In that case you can instruct cmake to change the order of libraries by adding the flags to the cmake command line according to :numref:`tab-cmake`.


---------------
Testing the ACT
---------------

.. index::
   single: tests
   single: ctest

To start testing, you first want to familiarize yourself with the test set. If the ACT is in your home directory, you can::

  cd ACT/build-Release

Then you can build the test set using::

  make tests

and run it using::

  make test

which should give the following output::

  Running tests...
  Test project /Users/spoel/GG/ACT/build_Release_DOUBLE
        Start  1: TestUtilsUnitTests
   1/17 Test  #1: TestUtilsUnitTests ...............   Passed    3.10 sec
        Start  2: WangBuckinghamTests
   2/17 Test  #2: WangBuckinghamTests ..............   Passed    0.33 sec
        Start 16: AlexandriaTests

(more tests)::

  16/17 Test #16: AlexandriaTests ..................   Passed    8.80 sec
        Start 17: SobolTests
  17/17 Test #17: SobolTests .......................   Passed    0.16 sec
  
  100% tests passed, 0 tests failed out of 17

You can also run an individual test, like this bin/sobol-test which should give this output::

  [==========] Running 2 tests from 1 test case.
  [----------] Global test environment set-up.
  [----------] 2 tests from SobolTest
  [ RUN      ] SobolTest.Test08
  [       OK ] SobolTest.Test08 (0 ms)
  [ RUN      ] SobolTest.Test09
  [       OK ] SobolTest.Test09 (0 ms)
  [----------] 2 tests from SobolTest (0 ms total)
  
  [----------] Global test environment tear-down
  [==========] 2 tests from 1 test case ran. (0 ms total)
  [  PASSED  ] 2 tests.

Note that these tests are run every time a change in the ACT source code is uploaded to github, to prevent errors in the code from being introduced.


Testing the GPU code
~~~~~~~~~~~~~~~~~~~~

.. index::
   single: tests; GPU

The tests of the GPU code need a GPU, in a single precision build with *-DACT_GPU=SYCL*. Their names end in *Gpu*, and *ctest* runs them separately from the other tests of a test program: *ACTForcesTestsGpu* (the pair potentials on the GPU), *AlexandriaTestsGpu* (the molecules on the GPU, several sets of parameters at once, the deviations on the GPU and *-shell_keep*) and *AlexandriaMpiTestsGpu* (training on the GPU with *-lockstep* and with molecules that are skipped). Without a GPU, or in double precision, *ctest* reports these three as skipped, for instance::

  20/29 Test #20: ACTForcesTestsGpu ................***Skipped   0.85 sec

and lists them at the end under *The following tests did not run*. A test run on a computer without a GPU, such as the head node of a cluster, therefore does not test the GPU code, even when all tests pass. *ACTGpuTests* checks the estimate of the peak performance and the explanation of why no GPU was found, which need no GPU. If a GPU is found but cannot compute the molecules of a test, that test fails.

On a cluster, compile everything on the head node, the tests included, and run the tests in a job on a node with a GPU. The head node needs no GPU to compile, since AdaptiveCpp compiles the GPU code when a program first uses the GPU. Set *ACT_SIMD* to the SIMD instructions of the GPU nodes if their processors differ from that of the head node, see above. If the processors of the GPU nodes are of another type than that of the head node, for instance ARM against x86, compile in a job on a GPU node instead. On csb, for instance, after::

  cd ACT/build_Release_SINGLE_SYCL
  make -j 20 alexandria tests

on the head node, a job script like this runs the tests on a GPU node, with the modules that were loaded for compiling::

  #!/bin/bash -l
  #SBATCH -p CLUSTER-AMD
  #SBATCH -N 1 -n 8
  #SBATCH --gres=gpu:1
  #SBATCH -t 00:40:00
  ml gcc/14 fftw openmpi/5.0.5
  cd $HOME/ACT/build_Release_SINGLE_SYCL
  $HOME/miniforge3/envs/ACT/bin/ctest -j 4 -V > ctest-gpu.log 2>&1
  grep -E "tests passed|Skipped|\*\*\*" ctest-gpu.log

The program *ctest* comes with *cmake*. On csb the *cmake* module does not work on the compute nodes, therefore the script uses the *ctest* of the conda environment of ACT, which has *cmake* as well. The last line should report that all tests passed, and no test should be skipped. Run *make tests* again after each change before submitting the job, since *make* by itself does not rebuild the test programs. To run a single test program on a GPU node interactively, for instance::

  srun -p CLUSTER-AMD --gres=gpu:1 -n 1 -c 8 bin/act-forces-test --gtest_filter='*Gpu'

The first run on a type of GPU takes longer, since AdaptiveCpp then compiles the GPU code, which it keeps in *~/.acpp* for later runs. If the MPI tests fail in the job because MPI programs are started differently there, run the others with *ctest -LE MpiTest*. Most tests have a time limit of 120 s, since some of them take 40 s on older processors.
