# ######################################################################################################################
#
# ADCIRC - The ADvanced CIRCulation model Copyright (C) 1994-2025 R.A. Luettich, Jr., J.J. Westerink
#
# This program is free software: you can redistribute it and/or modify it under the terms of the GNU Lesser General
# Public License as published by the Free Software Foundation, either version 3 of the License, or (at your option) any
# later version.
#
# This program is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied
# warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License for more details.
#
# You should have received a copy of the GNU Lesser General Public License along with this program.  If not, see
# <http://www.gnu.org/licenses/>.
#
# ######################################################################################################################

include(CheckFortranCompilerFlag)

message(STATUS "System Architecture: ${CMAKE_SYSTEM_PROCESSOR}")

# Include MPI detection and interface libraries
include(${CMAKE_CURRENT_LIST_DIR}/mpi_check.cmake)
include(${CMAKE_CURRENT_LIST_DIR}/interface_libraries.cmake)

# ######################################################################################################################
# Compiler-specific options
# ######################################################################################################################

# Initialize flag variables
set(Fortran_LINELENGTH_FLAG "")
set(Fortran_COMPILER_SPECIFIC_FLAG "")

# ######################################################################################################################
# Fortran line length flag
# ######################################################################################################################
# Known compilers get their flag by ID. Probing alone is order-dependent: a compiler that only warns about another
# compiler's flag passes the check and gets a flag that does nothing.
set(_known_linelength_flag "")
set(_probe_linelength_flags TRUE)
if(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
  set(_known_linelength_flag "-ffixed-line-length-none")
elseif(CMAKE_Fortran_COMPILER_ID MATCHES "^Intel")
  set(_known_linelength_flag "-132")
elseif(CMAKE_Fortran_COMPILER_ID MATCHES "^(NVHPC|PGI)$")
  set(_known_linelength_flag "-Mextend")
elseif(CMAKE_Fortran_COMPILER_ID STREQUAL "LLVMFlang")
  set(_known_linelength_flag "-ffixed-line-length=132")
elseif(CMAKE_Fortran_COMPILER_ID STREQUAL "XL")
  set(_known_linelength_flag "-qfixed=132")
elseif(CMAKE_Fortran_COMPILER_ID STREQUAL "Cray")
  # Never probe Cray: ftn parses -f, -M and -e as options taking arguments, so the other compilers' flags can give false
  # positives (e.g. -Mextend read as "-M extend")
  set(_known_linelength_flag "-N132")
  set(_probe_linelength_flags FALSE)
endif()

if(_known_linelength_flag)
  string(MAKE_C_IDENTIFIER "COMPILER_SUPPORTS${_known_linelength_flag}" flag_var)
  CHECK_Fortran_COMPILER_FLAG("${_known_linelength_flag}" ${flag_var})
  if(${flag_var})
    set(Fortran_LINELENGTH_FLAG "${_known_linelength_flag}")
  else()
    message(WARNING "${CMAKE_Fortran_COMPILER_ID} compiler rejected expected line length flag "
                    "${_known_linelength_flag}")
  endif()
endif()

# Fall back to probing for unknown compilers, or if a known compiler rejected its flag
if(NOT Fortran_LINELENGTH_FLAG AND _probe_linelength_flags)
  set(LINE_LENGTH_FLAGS
      "-ffixed-line-length-none" # GNU (unlimited)
      "-132" # Intel
      "-Mextend" # PGI/NVHPC
      "-ffixed-line-length=132" # LLVM Flang
      "-qfixed=132" # IBM XL
  )

  foreach(flag ${LINE_LENGTH_FLAGS})
    string(MAKE_C_IDENTIFIER "COMPILER_SUPPORTS${flag}" flag_var)
    CHECK_Fortran_COMPILER_FLAG("${flag}" ${flag_var})
    if(${flag_var})
      set(Fortran_LINELENGTH_FLAG "${flag}")
      break()
    endif()
  endforeach()
endif()

if(NOT Fortran_LINELENGTH_FLAG)
  message(WARNING "Could not determine Fortran line length flag. Long fixed-form lines may fail to compile.")
endif()

# ######################################################################################################################
# Compiler-specific flags
# ######################################################################################################################
# Intel and Cray put automatic arrays and temporaries on the stack; move them to the heap unless the stack is unlimited
set(STACKSIZE "")
if(UNIX AND CMAKE_Fortran_COMPILER_ID MATCHES "^Intel|^Cray$")
  execute_process(
    COMMAND sh -c "ulimit -s"
    OUTPUT_VARIABLE STACKSIZE
    OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET)
  if(STACKSIZE STREQUAL "unlimited")
    message(STATUS "Unlimited stack size detected. No heap array flag added.")
    set(STACKSIZE "")
  endif()
endif()

if(CMAKE_Fortran_COMPILER_ID MATCHES "^Intel")
  list(
    APPEND
    Fortran_COMPILER_SPECIFIC_FLAG
    "-assume"
    "byterecl")

  if(STACKSIZE)
    message(STATUS "Stack size: ${STACKSIZE}KB - adding heap-arrays flag")
    message(STATUS "Note: netcdf-fortran should also be compiled with -heap-arrays ${STACKSIZE}")
    list(
      APPEND
      Fortran_COMPILER_SPECIFIC_FLAG
      "-heap-arrays"
      "${STACKSIZE}")
  endif()
elseif(CMAKE_Fortran_COMPILER_ID STREQUAL "Cray")
  # Cray RECL is already in bytes, so there is no counterpart to Intel's -assume byterecl. Unlike -heap-arrays, -h
  # heap_allocate has no size threshold: every variable-size local array and temporary goes on the heap.
  if(STACKSIZE)
    message(STATUS "Stack size: ${STACKSIZE}KB - adding -hheap_allocate flag")
    list(APPEND Fortran_COMPILER_SPECIFIC_FLAG "-hheap_allocate")
  endif()
endif()

# Display final flags
message(STATUS "Fortran line length flag: ${Fortran_LINELENGTH_FLAG}")
if(Fortran_COMPILER_SPECIFIC_FLAG)
  message(STATUS "Fortran compiler flags: ${Fortran_COMPILER_SPECIFIC_FLAG}")
endif()
