cmake_minimum_required(VERSION 3.16)
# ---------------------------------------------------------------------------
# chaconlib — the shared C/C++ libraries of the chaconlab programs.
#
# Consumed with FetchContent, pinned to a commit or tag:
#
#   include(FetchContent)
#   FetchContent_Declare(chaconlib
#     GIT_REPOSITORY https://github.com/chaconlab/chaconlib.git
#     GIT_TAG        <commit-or-tag>)
#   FetchContent_MakeAvailable(chaconlib)
#
# Local checkout instead of a download:
#   cmake -S . -B build -DFETCHCONTENT_SOURCE_DIR_CHACONLIB=/path/to/chaconlib
#
# Nothing here is compiled unless a consumer asks for it: every library target
# is EXCLUDE_FROM_ALL. See cmake/ChaconLib.cmake for the two ways to use it
# (own flags through chacon_add_library / CHACONLIB_SRC, or the default
# chacon::<component> targets below) and README.md for the component list.
# ---------------------------------------------------------------------------
project(chaconlib VERSION 0.1.0 LANGUAGES CXX)

set(CHACONLIB_SRC      "${CMAKE_CURRENT_SOURCE_DIR}/src"      CACHE INTERNAL "chaconlib source root")
set(CHACONLIB_INCLUDES "${CMAKE_CURRENT_SOURCE_DIR}/includes" CACHE INTERNAL "chaconlib short-form include dir")
# Utility programs that several repositories build, each with its own flags.
set(CHACONLIB_APPS     "${CMAKE_CURRENT_SOURCE_DIR}/apps"     CACHE INTERNAL "chaconlib shared program sources")
include("${CMAKE_CURRENT_SOURCE_DIR}/cmake/Dependencies.cmake")
include("${CMAKE_CURRENT_SOURCE_DIR}/cmake/ChaconLib.cmake")

# ---------------------------------------------------------------------------
# Default targets, for new repositories that have no flags of their own to
# preserve. Existing chaconlab programs keep their historical per-target flags
# and build the components through their own helpers instead.
# ---------------------------------------------------------------------------
set(CHACONLIB_DEFAULT_OPTIONS -O2 CACHE STRING "Compile options of the default chacon::<component> targets")

# Header-only: the command-line parser. TCLAP itself is in third_party/tclap
# (cmake/Dependencies.cmake); src/cli/CmdLine.h adds chacon::CmdLine on top.
add_library(chacon_cli INTERFACE)
target_include_directories(chacon_cli INTERFACE "${CHACONLIB_SRC}" "${CHACONLIB_INCLUDES}")
target_include_directories(chacon_cli SYSTEM INTERFACE "${CHACONLIB_TCLAP_INCLUDE_DIR}")
# TCLAP 1.6 is C++20 (std::format, concepts): every program that parses its command
# line with chacon::cli is compiled as C++20.
target_compile_features(chacon_cli INTERFACE cxx_std_20)
add_library(chacon::cli ALIAS chacon_cli)

# mmCIF and gzip input of libpdb (src/libstructio): the only code that includes
# gemmi. It is compiled here with its own flags, not with those of the program,
# and every libpdb links it (see chacon_add_library in cmake/ChaconLib.cmake; a
# program with its own libpdb helper adds `target_link_libraries(<its libpdb>
# PUBLIC chacon::structio)`). Its header needs nothing beyond C++98.
if(TARGET chacon_gemmi)
  add_library(chacon_structio STATIC EXCLUDE_FROM_ALL "${CHACONLIB_SRC}/libstructio/structio.cpp")
  add_library(chacon::structio ALIAS chacon_structio)
  target_include_directories(chacon_structio PUBLIC "${CHACONLIB_SRC}/libstructio/include" "${CHACONLIB_SRC}")
  target_link_libraries(chacon_structio PRIVATE chacon::gemmi)
  target_compile_features(chacon_structio PRIVATE cxx_std_14)
  target_compile_options(chacon_structio PRIVATE ${CHACONLIB_DEFAULT_OPTIONS})
  set_property(TARGET chacon_structio PROPERTY POSITION_INDEPENDENT_CODE ON)
endif()

# Multi-model PDB files <-> GROMACS .xtc trajectories (src/libxtc), on xdrfile.
if(TARGET chacon_xdrfile)
  add_library(chacon_xtc STATIC EXCLUDE_FROM_ALL "${CHACONLIB_SRC}/libxtc/xtc.cpp")
  add_library(chacon::xtc ALIAS chacon_xtc)
  target_include_directories(chacon_xtc PUBLIC "${CHACONLIB_SRC}")
  target_link_libraries(chacon_xtc PRIVATE chacon::xdrfile)
  target_compile_features(chacon_xtc PRIVATE cxx_std_11)
  target_compile_options(chacon_xtc PRIVATE ${CHACONLIB_DEFAULT_OPTIONS})
  set_property(TARGET chacon_xtc PROPERTY POSITION_INDEPENDENT_CODE ON)
endif()

find_path(CHACONLIB_FFTW3_INCLUDE_DIR fftw3.h)
find_library(CHACONLIB_FFTW3F_LIBRARY fftw3f)

# chacon_default(<component-dir> <short-name> [LINK ...] [DEFINITIONS ...] [PUBLIC_INCLUDES ...])
function(chacon_default component name)
  cmake_parse_arguments(D "" "" "LINK;DEFINITIONS;PUBLIC_INCLUDES" ${ARGN})
  chacon_add_library(chacon_${name} ${component}
    COMPILE_OPTIONS ${CHACONLIB_DEFAULT_OPTIONS}
    COMPILE_DEFINITIONS ${D_DEFINITIONS}
    LINK chacon::cli ${D_LINK})
  if(D_PUBLIC_INCLUDES)
    target_include_directories(chacon_${name} PUBLIC ${D_PUBLIC_INCLUDES})
  endif()
  add_library(chacon::${name} ALIAS chacon_${name})
  set_property(GLOBAL APPEND PROPERTY CHACONLIB_COMPONENTS chacon_${name})
endfunction()

set(_fftw_inc)
set(_fftw_lib)
if(CHACONLIB_FFTW3_INCLUDE_DIR AND CHACONLIB_FFTW3F_LIBRARY)
  set(_fftw_inc ${CHACONLIB_FFTW3_INCLUDE_DIR})
  set(_fftw_lib ${CHACONLIB_FFTW3F_LIBRARY})
endif()

# Defines follow the way FRODOCK and rcd build these components. libpdb comes in
# two flavours, as in those builds: chacon::pdb without volume support and
# chacon::pdb_volume with -DVOLUME_INCLUDED (needs chacon::volume).
chacon_default(libtools          tools)
chacon_default(libvolume         volume         LINK chacon::tools ${_fftw_lib} PUBLIC_INCLUDES ${_fftw_inc})
chacon_default(libpdb            pdb            LINK chacon::tools)
chacon_add_library(chacon_pdb_volume libpdb
  COMPILE_OPTIONS ${CHACONLIB_DEFAULT_OPTIONS} COMPILE_DEFINITIONS VOLUME_INCLUDED
  LINK chacon::volume chacon::tools)
add_library(chacon::pdb_volume ALIAS chacon_pdb_volume)
set_property(GLOBAL APPEND PROPERTY CHACONLIB_COMPONENTS chacon_pdb_volume)
chacon_default(libenergy         energy         LINK chacon::pdb chacon::tools)
chacon_default(libnma            nma            LINK chacon::pdb chacon::tools)
chacon_default(libsas            sas            LINK chacon::pdb)
chacon_default(libbessel         bessel         LINK chacon::pdb)
chacon_default(libfrodockcluster frodockcluster LINK chacon::pdb)
chacon_default(libfrm            frm            DEFINITIONS VOLUME_INCLUDED PDB_INCLUDED
               LINK chacon::pdb_volume chacon::volume chacon::tools)
chacon_default(libnmafit         nmafit         DEFINITIONS VOLUME_INCLUDED
               LINK chacon::nma chacon::pdb_volume chacon::volume chacon::tools)
chacon_default(libga             ga             DEFINITIONS VOLUME_INCLUDED
               LINK chacon::energy chacon::pdb_volume chacon::volume chacon::tools)
chacon_default(libadp            adp            DEFINITIONS VOLUME_INCLUDED
               LINK chacon::pdb_volume chacon::volume chacon::tools)
chacon_default(libprotprot       protprot       DEFINITIONS VOLUME_INCLUDED
               LINK chacon::bessel chacon::frm chacon::pdb_volume chacon::volume)
chacon_default(libfrodock        frodock        DEFINITIONS VOLUME_INCLUDED LINK chacon::protprot)
chacon_default(libkorp           korp           LINK chacon::sas chacon::pdb)

# Top-level only: one target that compiles every component, as a smoke test of
# the tree itself (cmake -S chaconlib -B b && cmake --build b --target chaconlib_check).
# Components whose third-party headers are missing are left out, with a notice.
if(CMAKE_SOURCE_DIR STREQUAL CMAKE_CURRENT_SOURCE_DIR)
  get_property(_all GLOBAL PROPERTY CHACONLIB_COMPONENTS)
  if(NOT _fftw_inc)
    list(REMOVE_ITEM _all chacon_volume chacon_pdb_volume chacon_frm chacon_nmafit chacon_ga chacon_adp chacon_protprot chacon_frodock)
    message(STATUS "chaconlib_check: fftw3.h not found, skipping volume and the components that need it")
  endif()
  if(TARGET chacon_gemmi)
    list(APPEND _all chacon_gemmi)
  endif()
  if(TARGET chacon_xtc)
    list(APPEND _all chacon_xtc)
  endif()
  add_custom_target(chaconlib_check DEPENDS ${_all})
endif()
