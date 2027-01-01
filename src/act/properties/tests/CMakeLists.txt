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

set(testname "PropertiesTests")
set(exename "properties-test")

gmx_add_unit_test(
    ${testname}
    ${exename}
    # files with code for tests
    annealingTest.cpp
    b2Test.cpp
    conformationgeneratorTest.cpp
    dimergeneratorTest.cpp
    minimizeTest.cpp
    pathintegralmdTest.cpp
    princTest.cpp
    ringpolymerTest.cpp
    rotatablebondsTest.cpp
    simulateTest.cpp
    nmaTest.cpp
    symmetrynumberTest.cpp
    velocityhandlerTest.cpp
    )
target_link_libraries(${exename} actLib ${GMX_EXE_LINKER_FLAGS})

# The second virial tests for water run on four MPI ranks
gmx_add_mpi_unit_test(
    PropertiesMpiTests
    properties-mpi-test 4
    # files with code for tests
    b2MpiTest.cpp
    )
if (TARGET properties-mpi-test)
    target_link_libraries(properties-mpi-test actLib ${GMX_EXE_LINKER_FLAGS})
endif()
