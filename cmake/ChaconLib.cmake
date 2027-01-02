# ---------------------------------------------------------------------------
# ChaconLib.cmake — how a consumer builds chaconlib components.
#
# chaconlib ships sources, not prebuilt archives. Each consumer compiles the
# components it needs inside its own build, with its own flags and defines,
# because the chaconlab programs were validated with per-program flags (for
# example korpm builds libpdb without -DVOLUME_INCLUDED and with -fpermissive,
# rcd builds it with -DVOLUME_INCLUDED). One shared binary would change that.
#
# Variables (set by chaconlib/CMakeLists.txt):
#   CHACONLIB_SRC        <chaconlib>/src       include root: <libpdb/include/X.h>
#   CHACONLIB_INCLUDES   <chaconlib>/includes  short form:   <libpdb/X.h>
#
# Consumers that already have their own library helper only point it at
# ${CHACONLIB_SRC}/<component> instead of their old src/<component>.
# New repositories can use chacon_add_library() below, or link the default
# chacon::<component> targets defined in CMakeLists.txt.
# ---------------------------------------------------------------------------

# chacon_add_library(<target> <component>
#                    [SOURCES <file>...]            # relative to the component dir;
#                                                   # default: every *.cpp / *.c in it
#                    [COMPILE_OPTIONS <opt>...]
#                    [COMPILE_DEFINITIONS <def>...]
#                    [INCLUDE_DIRECTORIES <dir>...] # extra, PRIVATE
#                    [LINK <target-or-lib>...]      # PUBLIC
#                    [OUTPUT_NAME <name>])
#
# Builds a STATIC library from ${CHACONLIB_SRC}/<component>, EXCLUDE_FROM_ALL so
# that it is only compiled when something links it. The include directories are
# PUBLIC: <component>/include (when present), ${CHACONLIB_SRC} and
# ${CHACONLIB_INCLUDES}, so a program that links the target finds the headers in
# every form the chaconlab sources use.
function(chacon_add_library target component)
  cmake_parse_arguments(A "" "OUTPUT_NAME"
    "SOURCES;COMPILE_OPTIONS;COMPILE_DEFINITIONS;INCLUDE_DIRECTORIES;LINK" ${ARGN})
  set(_dir "${CHACONLIB_SRC}/${component}")
  if(NOT IS_DIRECTORY "${_dir}")
    message(FATAL_ERROR "chacon_add_library: no component '${component}' in ${CHACONLIB_SRC}")
  endif()
  if(A_SOURCES)
    set(_srcs)
    foreach(f ${A_SOURCES})
      list(APPEND _srcs "${_dir}/${f}")
    endforeach()
  else()
    file(GLOB _srcs CONFIGURE_DEPENDS "${_dir}/*.cpp" "${_dir}/*.c")
  endif()
  add_library(${target} STATIC EXCLUDE_FROM_ALL ${_srcs})
  if(IS_DIRECTORY "${_dir}/include")
    target_include_directories(${target} PUBLIC "${_dir}/include")
  endif()
  target_include_directories(${target} PUBLIC "${CHACONLIB_SRC}" "${CHACONLIB_INCLUDES}")
  if(A_INCLUDE_DIRECTORIES)
    target_include_directories(${target} PRIVATE ${A_INCLUDE_DIRECTORIES})
  endif()
  if(A_COMPILE_OPTIONS)
    target_compile_options(${target} PRIVATE ${A_COMPILE_OPTIONS})
  endif()
  if(A_COMPILE_DEFINITIONS)
    target_compile_definitions(${target} PRIVATE ${A_COMPILE_DEFINITIONS})
  endif()
  if(A_LINK)
    target_link_libraries(${target} PUBLIC ${A_LINK})
  endif()
  if(A_OUTPUT_NAME)
    set_target_properties(${target} PROPERTIES OUTPUT_NAME ${A_OUTPUT_NAME})
  endif()
  # libpdb reads mmCIF and gzip files through chacon::structio (gemmi).
  if(component STREQUAL "libpdb")
    if(NOT TARGET chacon_structio)
      message(FATAL_ERROR "chacon_add_library(${target} libpdb): chacon::structio is not defined, "
                          "because gemmi found neither zlib nor a C compiler for its bundled copy. "
                          "Install zlib (e.g. 'sudo apt install zlib1g-dev') or a C compiler.")
    endif()
    target_link_libraries(${target} PUBLIC chacon_structio)
  endif()
endfunction()
