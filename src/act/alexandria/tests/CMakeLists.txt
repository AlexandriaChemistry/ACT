#
# This file is part of the GROMACS molecular simulation package.
#
# Copyright (c) 2014,2015,2016, by the GROMACS development team, led by
# Mark Abraham, David van der Spoel, Berk Hess, and Erik Lindahl,
# and including many others, as listed in the AUTHORS file in the
# top-level source directory and at http://www.gromacs.org.
# Copyright (C) 2026, the Alexandria Chemistry Toolkit developers.
#
# GROMACS is free software; you can redistribute it and/or
# modify it under the terms of the GNU Lesser General Public License
# as published by the Free Software Foundation; either version 2.1
# of the License, or (at your option) any later version.
#
# GROMACS is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
# Lesser General Public License for more details.
#
# You should have received a copy of the GNU Lesser General Public
# License along with GROMACS; if not, see
# http://www.gnu.org/licenses, or write to the Free Software Foundation,
# Inc., 51 Franklin Street, Fifth Floor, Boston, MA  02110-1301  USA.
#
# If you want to redistribute modifications to GROMACS, please
# consider that scientific software is very special. Version
# control is crucial - bugs must be traceable. We will be happy to
# consider code for inclusion in the official distribution, but
# derived work must not be called official GROMACS. Details are found
# in the README & COPYING files - if they are missing, get the
# official version at http://www.gromacs.org.
#
# To help us fund GROMACS development, we humbly ask that you cite
# the research papers on the package. Check out http://www.gromacs.org.

set(testname "AlexandriaTests")
set(exename "alexandria-test")

act_add_gpu_unit_test(
    ${testname}
    ${exename}
    # files with code for tests
    allbondedsTest.cpp
    chiSquaredTest.cpp
    confighandlerTest.cpp
    devcomputerTest.cpp
    geometryffTest.cpp
    gentopTest.cpp
    forcecomputerTest.cpp
    lossFunctionTest.cpp
    mincomplexTest.cpp
    molhandlerTest.cpp
    molselectTest.cpp
    openmmTest.cpp
    optimizationindexTest.cpp
    optionsJsonTest.cpp
    parameterUpdateTest.cpp
    pdbwriterTest.cpp
    percentmutatorTest.cpp
    queuebalanceTest.cpp
    mcmcmutatorTest.cpp
    trainRedundancyTest.cpp
    identifierVersionTest.cpp
    nonbondedpairsTest.cpp
    sensitivityTest.cpp
    sensitivityAnalysisTest.cpp
    trainffTest.cpp
    )
target_link_libraries(${exename} actLib ${GMX_EXE_LINKER_FLAGS})
# The tests take about 40 s on some machines, more than the default
# timeout of unit tests, see gmx_register_gtest_test
if (TEST ${testname})
    set_tests_properties(${testname} PROPERTIES TIMEOUT 120)
endif()

act_add_gpu_unit_test(
    AlexandriaMpiTests
    alexandria-mpi-test RANKS 4
    # files with code for tests
    trainffMpiTest.cpp
    )
if (TARGET alexandria-mpi-test)
    target_link_libraries(alexandria-mpi-test actLib ${GMX_EXE_LINKER_FLAGS})
endif()
# The GPU tests compare trainings with and without each developer switch,
# which takes about 115 s on a GH200 and more on an MI250X, more than the
# timeout of unit tests, see gmx_register_gtest_test
if (TEST AlexandriaMpiTestsGpu)
    set_tests_properties(AlexandriaMpiTestsGpu PROPERTIES TIMEOUT 400)
endif()

# The help of a program on several ranks: only the master rank prints it, but
# all ranks run the main function of the program, which for train_ff makes
# collective MPI calls; this hung when the other ranks did not take part
if (ACT_MPI AND MPIEXEC)
    add_test(NAME AlexandriaMpiHelp
             COMMAND ${MPIEXEC} ${MPIEXEC_NUMPROC_FLAG} 2 ${MPIEXEC_PREFLAGS}
                     $<TARGET_FILE:alexandria> train_ff -h ${MPIEXEC_POSTFLAGS})
    set_tests_properties(AlexandriaMpiHelp PROPERTIES
                         TIMEOUT 60
                         LABELS "MpiTest"
                         FAIL_REGULAR_EXPRESSION "MPI_ABORT;Assertion failed")
endif()
