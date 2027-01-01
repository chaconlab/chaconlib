# ---------------------------------------------------------------------------
# Dependencies.cmake: third-party libraries that chaconlib downloads instead of
# keeping a copy in the repository. One version and one hash per library, here
# and nowhere else.
#
# To update one: change its version and hash, then run the golden tests of the
# programs that use it. `python3 tools/check_updates.py` reports newer releases
# and prints the hash to write.
#
# Without network access (cluster nodes), point CMake to an unpacked copy:
#   cmake ... -DFETCHCONTENT_SOURCE_DIR_TCLAP=/path/to/tclap-<version>
# ---------------------------------------------------------------------------
include(FetchContent)
if(POLICY CMP0135)
  cmake_policy(SET CMP0135 NEW) # timestamps of unpacked files: time of extraction
endif()

# TCLAP: command-line parser, header only, MIT. The first mirror that answers is
# used; the hash is that of the release tarball, the same in all of them.
set(CHACONLIB_TCLAP_VERSION 1.2.5)
set(CHACONLIB_TCLAP_SHA256 bb649f76dae35e8d0dcba4b52acfd4e062d787e6a81b43f7a4b01275153165a6)
FetchContent_Declare(tclap
  URL "https://downloads.sourceforge.net/project/tclap/tclap-${CHACONLIB_TCLAP_VERSION}.tar.gz"
      "https://deb.debian.org/debian/pool/main/t/tclap/tclap_${CHACONLIB_TCLAP_VERSION}.orig.tar.gz"
  URL_HASH SHA256=${CHACONLIB_TCLAP_SHA256})
# The tarball has no CMakeLists.txt, so this only downloads and unpacks it.
FetchContent_MakeAvailable(tclap)
if(NOT EXISTS "${tclap_SOURCE_DIR}/include/tclap/CmdLine.h")
  message(FATAL_ERROR "chaconlib: no include/tclap/CmdLine.h in '${tclap_SOURCE_DIR}'")
endif()
