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
if(NOT BUILD_PADCIRC OR NOT MPI_FOUND)
  return()
endif()

set(PADCIRC_SOURCES
    ${CMAKE_CURRENT_SOURCE_DIR}/src/sizes.F90
    ${CMAKE_CURRENT_SOURCE_DIR}/src/constants.F90
    ${CMAKE_CURRENT_SOURCE_DIR}/src/terminate.F90
    ${CMAKE_CURRENT_SOURCE_DIR}/src/io.F90
    ${CMAKE_CURRENT_SOURCE_DIR}/src/logging.F90
    ${CMAKE_CURRENT_SOURCE_DIR}/thirdparty/KDTREE2/kdtree2.F
    ${CMAKE_CURRENT_SOURCE_DIR}/src/global.F
    ${CMAKE_CURRENT_SOURCE_DIR}/src/ramp.F90
    ${CMAKE_CURRENT_SOURCE_DIR}/src/boundaries.F
    ${CMAKE_CURRENT_SOURCE_DIR}/src/global_3dvs.F
    ${CMAKE_CURRENT_SOURCE_DIR}/src/messenger.F90
    ${CMAKE_CURRENT_SOURCE_DIR}/src/mesh.F
    ${CMAKE_CURRENT_SOURCE_DIR}/src/vew1d.F90
    ${CMAKE_CURRENT_SOURCE_DIR}/src/harmonic_analysis.F90
    ${CMAKE_CURRENT_SOURCE_DIR}/wind/vortex.F
    ${CMAKE_CURRENT_SOURCE_DIR}/src/wind.F
    ${CMAKE_CURRENT_SOURCE_DIR}/src/nws08.F90
    ${CMAKE_CURRENT_SOURCE_DIR}/src/hashtable.F90
    ${CMAKE_CURRENT_SOURCE_DIR}/src/owiwind.F
    ${CMAKE_CURRENT_SOURCE_DIR}/src/rs2.F90
    ${CMAKE_CURRENT_SOURCE_DIR}/src/owi_ice.F
    ${CMAKE_CURRENT_SOURCE_DIR}/src/itpackv.F
    ${CMAKE_CURRENT_SOURCE_DIR}/src/nodalattr.F
    ${CMAKE_CURRENT_SOURCE_DIR}/src/globalio.F
    ${CMAKE_CURRENT_SOURCE_DIR}/src/subdomain.F90
    ${CMAKE_CURRENT_SOURCE_DIR}/src/weir_pairs.F90
    ${CMAKE_CURRENT_SOURCE_DIR}/src/gwce.F
    ${CMAKE_CURRENT_SOURCE_DIR}/src/wetdry.F90
    ${CMAKE_CURRENT_SOURCE_DIR}/src/momentum2d.F
    ${CMAKE_CURRENT_SOURCE_DIR}/src/vsmy.F
    ${CMAKE_CURRENT_SOURCE_DIR}/src/momentum3d.F90
    ${CMAKE_CURRENT_SOURCE_DIR}/src/control.F
    ${CMAKE_CURRENT_SOURCE_DIR}/src/writer.F
    ${CMAKE_CURRENT_SOURCE_DIR}/src/write_output.F
    ${CMAKE_CURRENT_SOURCE_DIR}/src/couple2swan.F90
    ${CMAKE_CURRENT_SOURCE_DIR}/src/adcirc.F90
    ${CMAKE_CURRENT_SOURCE_DIR}/src/weir_boundary.F90
    ${CMAKE_CURRENT_SOURCE_DIR}/src/read_input.F
    ${CMAKE_CURRENT_SOURCE_DIR}/src/cstart.F
    ${CMAKE_CURRENT_SOURCE_DIR}/src/hstart.F
    ${CMAKE_CURRENT_SOURCE_DIR}/src/baroclinic.F90
    ${CMAKE_CURRENT_SOURCE_DIR}/src/flux_boundaries.F90
    ${CMAKE_CURRENT_SOURCE_DIR}/src/transport_2d.F90
    ${CMAKE_CURRENT_SOURCE_DIR}/src/timestep.F90
    ${CMAKE_CURRENT_SOURCE_DIR}/src/transport_3d.F
    ${CMAKE_CURRENT_SOURCE_DIR}/src/driver.F90
    ${CMAKE_CURRENT_SOURCE_DIR}/src/sponge_layer.F90
    ${CMAKE_CURRENT_SOURCE_DIR}/src/quadrature.F90
    ${CMAKE_CURRENT_SOURCE_DIR}/src/couple2baroclinic3D.F
    ${CMAKE_CURRENT_SOURCE_DIR}/src/gl2loc_mapping.F90
    ${CMAKE_CURRENT_SOURCE_DIR}/src/internaltide.F90
    ${CMAKE_CURRENT_SOURCE_DIR}/src/astronomic.F90
    ${CMAKE_CURRENT_SOURCE_DIR}/src/ephemerides.F90
    ${CMAKE_CURRENT_SOURCE_DIR}/src/tidalpotential.F90
    ${CMAKE_CURRENT_SOURCE_DIR}/src/sun.F90
    ${CMAKE_CURRENT_SOURCE_DIR}/src/moon.F90
    ${CMAKE_CURRENT_SOURCE_DIR}/src/sun_moon_system.F90
    ${CMAKE_CURRENT_SOURCE_DIR}/src/subgridLookup.F
    ${CMAKE_CURRENT_SOURCE_DIR}/src/dg.F90
    ${CMAKE_CURRENT_SOURCE_DIR}/src/dg_integration.F90
    ${CMAKE_CURRENT_SOURCE_DIR}/src/messenger_elem.F90
    ${CMAKE_CURRENT_SOURCE_DIR}/src/dg_control.F90)

if(NETCDF_WORKING)
  set(PADCIRC_SOURCES
      ${PADCIRC_SOURCES}
      ${CMAKE_CURRENT_SOURCE_DIR}/src/owiwind_netcdf.F
      ${CMAKE_CURRENT_SOURCE_DIR}/src/netcdfio.F90
      ${CMAKE_CURRENT_SOURCE_DIR}/src/netcdf_error.F90)
endif()

if(XDMF_WORKING)
  set(PADCIRC_SOURCES ${PADCIRC_SOURCES} ${CMAKE_CURRENT_SOURCE_DIR}/src/xdmf_api.F90)
  set(PADCIRC_SOURCES ${PADCIRC_SOURCES} ${CMAKE_CURRENT_SOURCE_DIR}/src/xdmfio.F90)
endif()

add_executable(padcirc ${PADCIRC_SOURCES})

# Configure compiler flags and link libraries
adcirc_set_module_directory(padcirc)
target_link_libraries(
  padcirc
  PRIVATE adcirc::compiler_flags
          adcirc::option_flags
          adcirc::link_libraries
          adcirc::mpi)

if(ADDITIONAL_FLAGS_ADCIRC)
  target_compile_options(padcirc PRIVATE ${ADDITIONAL_FLAGS_ADCIRC})
endif()

install(TARGETS padcirc RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})

# Conditionally enable strict compiler flags for developers
enable_developer_mode(${PADCIRC_SOURCES})
