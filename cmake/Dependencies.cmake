# ---------------------------------------------------------------------------
# Dependencies.cmake: the third-party libraries chaconlib carries in third_party/.
# Nothing is downloaded at configure time, so a build needs no network.
#
# Each copy is an exact subset of an upstream release tarball, made by
# tools/vendor.py, which pins the version and the SHA256 of the tarball. To
# update one: `python3 tools/check_updates.py` reports a newer release, then
# `python3 tools/vendor.py <name> <version> <sha256>` replaces the copy. Run the
# golden tests of the programs that use it before moving their chaconlib pin.
# ---------------------------------------------------------------------------
set(CHACONLIB_THIRD_PARTY "${CMAKE_CURRENT_LIST_DIR}/../third_party")
get_filename_component(CHACONLIB_THIRD_PARTY "${CHACONLIB_THIRD_PARTY}" ABSOLUTE)

# TCLAP 1.6.0: command-line parser, header only, MIT, C++20. Used through chacon::cli.
set(CHACONLIB_TCLAP_INCLUDE_DIR "${CHACONLIB_THIRD_PARTY}/tclap/include")
if(NOT EXISTS "${CHACONLIB_TCLAP_INCLUDE_DIR}/tclap/CmdLine.h")
  message(FATAL_ERROR "chaconlib: no tclap/CmdLine.h in '${CHACONLIB_TCLAP_INCLUDE_DIR}'")
endif()

# gemmi 0.7.5: macromolecular structure I/O (PDB, mmCIF, gzip), MPL-2.0.
# chacon::gemmi is upstream's gemmi_cpp library built from the same sources. It is
# EXCLUDE_FROM_ALL like every component: it is compiled only by a target that
# links it. Its interface asks for C++14, which a consumer linking it inherits.
#
# gzip reading needs zlib. By default it is the copy gemmi ships, compiled into
# chacon::gemmi (C sources, so a C compiler is enabled for it): no run-time
# dependency is added to the programs, and the ones linked with -static (frodockgrid,
# frodockonstraints) still link. -DCHACONLIB_SYSTEM_ZLIB=ON, or no C compiler,
# uses the system zlib instead. With neither, chacon::gemmi is not defined.
option(CHACONLIB_SYSTEM_ZLIB "gemmi uses the system zlib instead of its bundled copy" OFF)
set(_gemmi "${CHACONLIB_THIRD_PARTY}/gemmi")
set(_gemmi_zlib)
set(ZLIB_FOUND FALSE)
if(NOT CHACONLIB_SYSTEM_ZLIB)
  include(CheckLanguage)
  check_language(C)
  if(CMAKE_C_COMPILER)
    enable_language(C)
    set(_gemmi_zlib adler32 crc32 gzlib gzread inflate inftrees inffast zutil)
    list(TRANSFORM _gemmi_zlib PREPEND "${_gemmi}/third_party/zlib/")
    list(TRANSFORM _gemmi_zlib APPEND ".c")
  endif()
endif()
if(NOT _gemmi_zlib)
  find_package(ZLIB QUIET)
endif()

if(ZLIB_FOUND OR _gemmi_zlib)
  set(_gemmi_src
    ace_cc ace_graph acedrg_tables align assembly calculate ccp4 crd ddl eig3
    flat fprime gz intensit json mmcif mmread_gz monlib mtz mtz2cif pdb polyheur
    read_cif resinfo riding_h select sprintf dssp symmetry to_json to_mmcif
    to_pdb topo xds_ascii)
  list(TRANSFORM _gemmi_src PREPEND "${_gemmi}/src/")
  list(TRANSFORM _gemmi_src APPEND ".cpp")
  add_library(chacon_gemmi STATIC EXCLUDE_FROM_ALL ${_gemmi_src} ${_gemmi_zlib})
  add_library(chacon::gemmi ALIAS chacon_gemmi)
  target_include_directories(chacon_gemmi SYSTEM PUBLIC "${_gemmi}/include")
  target_include_directories(chacon_gemmi PRIVATE "${_gemmi}/third_party")
  target_compile_features(chacon_gemmi PUBLIC cxx_std_14)
  target_compile_definitions(chacon_gemmi PRIVATE GEMMI_BUILD)
  set_property(TARGET chacon_gemmi PROPERTY POSITION_INDEPENDENT_CODE ON)
  if(NOT _gemmi_zlib)
    target_link_libraries(chacon_gemmi PRIVATE ZLIB::ZLIB)
  else()
    # The same definitions upstream uses for its bundled zlib (reading only).
    target_compile_definitions(chacon_gemmi PRIVATE NO_GZCOMPRESS=1 DYNAMIC_CRC_TABLE=1)
    if(UNIX)
      target_compile_definitions(chacon_gemmi PRIVATE Z_HAVE_UNISTD_H=1)
    endif()
    target_include_directories(chacon_gemmi PRIVATE "${_gemmi}/third_party/zlib")
  endif()
  if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    target_compile_options(chacon_gemmi PRIVATE -O2) # upstream defaults to Release
  endif()
else()
  message(STATUS "chaconlib: no zlib and no C compiler, chacon::gemmi not defined")
endif()

# xdrfile 1.1.4: the XDR layer and the coordinate compression of GROMACS .xtc files,
# BSD-2-Clause, C. Compiled through src/libxtc/xdrfile_slack.c, which only enlarges its
# buffers. Used only by chacon::xtc (src/libxtc). Not defined without a C compiler.
include(CheckLanguage)
check_language(C)
if(CMAKE_C_COMPILER)
  enable_language(C)
  set(_xdrfile "${CHACONLIB_THIRD_PARTY}/xdrfile")
  add_library(chacon_xdrfile STATIC EXCLUDE_FROM_ALL "${CMAKE_CURRENT_LIST_DIR}/../src/libxtc/xdrfile_slack.c")
  add_library(chacon::xdrfile ALIAS chacon_xdrfile)
  target_include_directories(chacon_xdrfile SYSTEM PUBLIC "${_xdrfile}/include")
  target_compile_definitions(chacon_xdrfile PRIVATE HAVE_STDINT_H=1)
  target_link_libraries(chacon_xdrfile PRIVATE m)
  # Its search for close atoms relies on integers that wrap around
  target_compile_options(chacon_xdrfile PRIVATE -fwrapv)
  set_property(TARGET chacon_xdrfile PROPERTY POSITION_INDEPENDENT_CODE ON)
  if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    target_compile_options(chacon_xdrfile PRIVATE -O2)
  endif()
else()
  message(STATUS "chaconlib: no C compiler, chacon::xdrfile and chacon::xtc not defined")
endif()
