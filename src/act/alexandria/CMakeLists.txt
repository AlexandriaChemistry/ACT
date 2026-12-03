#
#
#  This source file is part of the Alexandria program.
#
#  Copyright (C) 2014-2026
#
#  Developers:
#             Mohammad Mehdi Ghahremanpour,
#             Paul J. van Maaren,
#             David van der Spoel (Project leader)
#
#  This program is free software; you can redistribute it and/or
#  modify it under the terms of the GNU General Public License
#  as published by the Free Software Foundation; either version 2
#  of the License, or (at your option) any later version.
#
#  This program is distributed in the hope that it will be useful,
#  but WITHOUT ANY WARRANTY; without even the implied warranty of
#  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
#  GNU General Public License for more details.
#
#  You should have received a copy of the GNU General Public License
#  along with this program; if not, write to the Free Software
#  Foundation, Inc., 51 Franklin Street, Fifth Floor,
#  Boston, MA  02110-1301, USA.
#

target_sources(actLib
    PRIVATE
           acmfitnesscomputer.cpp
           acmindividual.cpp
           acminitializer.cpp
           acthelper.cpp
           actmiddleman.cpp
           alex_modules.cpp
           allbondeds.cpp
           confighandler.cpp
           devcomputer.cpp
           gentop.cpp
           geometry_ff.cpp
           gromacs_top.cpp
           hybrid.cpp
           loss_function.cpp
           mcmc.cpp
           mcmcmutator.cpp
           molgen.cpp
           molhandler.cpp
           molselect.cpp
           openmm_xml.cpp
           optimizationindex.cpp
           pdbwriter.cpp
           percentmutator.cpp
           redundancy_input.cpp
           sensitivity.cpp
           sensitivity_analysis.cpp
           staticindividualinfo.cpp
           train_ff.cpp
           train_progress.cpp
           train_utility.cpp          
	)

# The deviations from the reference data are summed without fusing
# multiplications and additions, as the GPU sums them, see
# gpu::computeDeviations, such that the results are the same with and
# without GPU and with all compilers
if (CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang|Cray")
    set_source_files_properties(devcomputer.cpp TARGET_DIRECTORY actLib PROPERTIES COMPILE_OPTIONS "-ffp-contract=off")
endif()
	
add_executable(alexandria alexandria.cpp)

target_link_libraries(alexandria actLib ${GMX_EXE_LINKER_FLAGS})
set(BINARY_NAME "alexandria${ACT_BINARY_SUFFIX}")
set_target_properties(alexandria PROPERTIES 
                      OUTPUT_NAME "${BINARY_NAME}")

install(TARGETS alexandria
        RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})


if (BUILD_TESTING)
    add_subdirectory(tests)
endif()
