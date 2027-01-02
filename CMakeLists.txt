cmake_minimum_required(VERSION 3.16)
# Ignore compiler/linker flags inherited from the shell (e.g. an active conda
# environment exports CXXFLAGS/LDFLAGS with -march=nocona, -rpath ..., etc.).
# Set -DRCD_USE_ENV_FLAGS=ON to keep them.
option(RCD_USE_ENV_FLAGS "Honour CXXFLAGS/CPPFLAGS/LDFLAGS from the environment" OFF)
if(NOT RCD_USE_ENV_FLAGS)
  foreach(_v CXXFLAGS CFLAGS CPPFLAGS LDFLAGS)
    unset(ENV{${_v}})
  endforeach()
endif()

# ---------------------------------------------------------------------------
# Flavors
#   RCD_MPI    : OFF (default) = single processor, ON = MPI build (defines MPI_RELEASE)
#   RCD_INTEL  : OFF (default) = use the compiler CMake finds (gcc, ...),
#                ON = use Intel oneAPI icpx (+ MKL instead of LAPACK)
#
# Examples:
#   cmake -B build-gcc                          && cmake --build build-gcc -j
#   cmake -B build-mpi   -DRCD_MPI=ON           && cmake --build build-mpi -j
#   cmake -B build-intel -DRCD_INTEL=ON         && cmake --build build-intel -j
#   cmake -B build-impi  -DRCD_INTEL=ON -DRCD_MPI=ON
# ---------------------------------------------------------------------------
option(RCD_MPI   "Build the MPI version of rcd"        OFF)
option(RCD_INTEL "Build with the Intel compiler (icpx)" OFF)

# The compiler must be chosen before project(): CMake freezes CMAKE_CXX_COMPILER
# when the project is declared, so setting it afterwards silently keeps gcc while
# the Intel-only flags (-inline-level, -qmkl) are still added.
if(RCD_INTEL AND NOT CMAKE_CXX_COMPILER)
  find_program(_ICPX icpx)
  if(NOT _ICPX)
    message(FATAL_ERROR "RCD_INTEL=ON needs the Intel oneAPI C++ compiler 'icpx', which was "
                        "not found in PATH. Source the oneAPI environment first "
                        "('source /opt/intel/oneapi/setvars.sh'), or point at it with "
                        "-DCMAKE_CXX_COMPILER=<path-to-icpx>, or drop -DRCD_INTEL=ON.")
  endif()
  set(CMAKE_CXX_COMPILER ${_ICPX})
endif()

project(RCD VERSION 1.06 LANGUAGES CXX)

# RCD_WERROR=ON turns every compiler warning into an error, chaconlib included (it is
# fetched below, so it gets the flag too). The sources build without a warning under
# gcc 13 with the flags of this file; off by default so a newer compiler that adds a
# warning does not break the build. Verification builds should turn it on.
option(RCD_WERROR "Treat compiler warnings as errors" OFF)
if(RCD_WERROR)
  add_compile_options(-Werror)
endif()

# Catch -DRCD_INTEL=ON combined with a non-Intel compiler (e.g. an inherited
# CMAKE_CXX_COMPILER or CC/CXX in the environment) instead of building gcc objects
# with Intel flags and naming the result rcd_intel.
if(RCD_INTEL AND NOT CMAKE_CXX_COMPILER_ID MATCHES "Intel")
  message(FATAL_ERROR "RCD_INTEL=ON but the selected C++ compiler is "
                      "'${CMAKE_CXX_COMPILER}' (id '${CMAKE_CXX_COMPILER_ID}'), not Intel. "
                      "Use -DCMAKE_CXX_COMPILER=<path-to-icpx> or drop -DRCD_INTEL=ON.")
endif()

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "" FORCE)
endif()

# Static libraries stay in the build tree
set(CMAKE_ARCHIVE_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/lib)
set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${CMAKE_SOURCE_DIR}/bin)   # executables go to <rcd home>/bin

# Flavor suffix, as in the old rcd_mpi_gcc / lib*_gcc naming
if(RCD_INTEL)
  set(_toolchain intel)
else()
  set(_toolchain gcc)
endif()

set(SRC ${CMAKE_SOURCE_DIR}/src)

# --- shared libraries: chaconlib ---------------------------------------------
# libtools, libpdb, libvolume, libenergy, libga and the command-line parser (chacon::cli) live in
# chaconlib, the one copy every chaconlab program builds from. It is fetched at
# configure time and compiled here, with the flags below, so the objects are
# the same as when the sources sat in src/.
#   local checkout instead of the download:
#   cmake -B build -DFETCHCONTENT_SOURCE_DIR_CHACONLIB=/path/to/chaconlib
set(RCD_CHACONLIB_TAG "6685764e64546d8c70a6a9acea8588ef53b2ed0f" CACHE STRING "chaconlib commit or tag to build against")
include(FetchContent)
FetchContent_Declare(chaconlib
  GIT_REPOSITORY https://github.com/chaconlab/chaconlib.git
  GIT_TAG        ${RCD_CHACONLIB_TAG})
FetchContent_MakeAvailable(chaconlib)
set(LIBSRC ${CHACONLIB_SRC})

# --- compiler flags ---------------------------------------------------------
# Same flags as the former Eclipse per-library makefiles, stated explicitly so
# they do not depend on what the environment's CXXFLAGS says. Differences from those
# makefiles, and why:
#  - no -DNDEBUG: the old builds never defined it and libpdb/residue.cpp uses assert().
#  - no -fpermissive: the old libvolume/libenergy/libga makefiles passed it, but the
#    whole tree compiles without it (full build re-run, exit 0, zero errors), and it
#    downgrades conformance errors to warnings, so keeping it would silently swallow
#    real errors added later.
#  - the optimisation level is given per target only (rcd_lib below, and the rcd
#    target). CMAKE_CXX_FLAGS_RELEASE is deliberately empty: an "-O3 ... -O2" pair
#    would rely on last-flag-wins and could be silently flipped by a reordering.
#    Levels as before: -O2 for libtools and libpdb, -O3 for the rest (with the Intel
#    compiler everything is -O3).
set(CMAKE_CXX_FLAGS_RELEASE "")
if(RCD_INTEL)
  set(RCD_OPT     -g)
  set(RCD_LIB_OPT ${RCD_OPT} -inline-level=2)   # the old rcd (executable) build did not use -inline-level
  set(RCD_O2      -O3)
else()
  set(RCD_OPT     -g -Wall -Wextra -fmessage-length=0)
  set(RCD_LIB_OPT ${RCD_OPT})
  set(RCD_O2      -O2)
endif()

# --- helper to define a static library --------------------------------------
# rcd_lib(<name> <chaconlib component> <optlevel> [SOURCES <files>...])
# Without SOURCES every *.cpp of the component is compiled.
function(rcd_lib name dir optlevel)
  cmake_parse_arguments(L "" "" "SOURCES" ${ARGN})
  if(L_SOURCES)
    list(TRANSFORM L_SOURCES PREPEND ${LIBSRC}/${dir}/ OUTPUT_VARIABLE srcs)
  else()
    file(GLOB srcs CONFIGURE_DEPENDS ${LIBSRC}/${dir}/*.cpp)
  endif()
  add_library(${name} STATIC ${srcs})
  target_include_directories(${name} PUBLIC ${LIBSRC}/${dir}/include)
  target_include_directories(${name} PRIVATE ${LIBSRC})
  target_compile_options(${name} PRIVATE ${RCD_LIB_OPT} ${optlevel})
  # -fPIC on every static library. The old makefiles passed -fPIC only for libvolume;
  # it is applied to all of them so the archives also link on toolchains that default
  # to PIE and reject non-PIC objects. Verified byte-identical scientific output
  # against the old non-PIC objects (see README, "How equivalence was verified").
  set_target_properties(${name} PROPERTIES POSITION_INDEPENDENT_CODE ON)
endfunction()

rcd_lib(tools  libtools  ${RCD_O2})
# The old build also archived a second libpdb from these same sources (libpdb2_gcc.a,
# the "icpx without Volume support" flavour: no -DVOLUME_INCLUDED, plus
# -Wno-maybe-uninitialized -Wno-unused-but-set-variable, in its own pair of generated
# build directories). Nothing ever linked -lpdb2, so that variant is intentionally not
# reproduced here; the single pdb target below is the one rcd links.
rcd_lib(pdb    libpdb    ${RCD_O2})
# The old libvolume makefiles also passed -I/opt/local/include (a macOS MacPorts path
# that does not exist on Linux); it is dropped.
# rcd uses six of the libvolume sources; the others need FFTW and are not part of rcd.
rcd_lib(volume libvolume -O3
        SOURCES fkernel.cpp fmat.cpp fpad.cpp fwr.cpp vlvoldata.cpp vlvolume.cpp)
rcd_lib(energy libenergy -O3)
rcd_lib(ga     libga     -O3)

# The former libtools makefile (GCC) also compiled libtools with
# -fno-omit-frame-pointer (no other module did); kept to reproduce the old objects.
if(NOT RCD_INTEL)
  target_compile_options(tools PRIVATE -fno-omit-frame-pointer)
endif()

# Sources include headers as <libpdb/...> style via src/ and includes/
foreach(t tools pdb volume energy ga)
  target_include_directories(${t} PRIVATE ${CHACONLIB_INCLUDES})
endforeach()


target_compile_definitions(pdb PRIVATE VOLUME_INCLUDED)
target_compile_definitions(ga  PRIVATE VOLUME_INCLUDED)

# --- linear algebra ---------------------------------------------------------
if(RCD_INTEL)
  target_compile_options(volume PRIVATE -qmkl=sequential)
  set(RCD_LAPACK -qmkl=sequential)
else()
  find_package(LAPACK)
  if(NOT LAPACK_FOUND)
    message(FATAL_ERROR "LAPACK (dgelsd) is required for --linear. Install it, e.g. "
                        "'sudo apt install liblapack-dev' (or use -DRCD_INTEL=ON for MKL), "
                        "or point CMake to it with -DCMAKE_PREFIX_PATH=<dir>.")
  endif()
  message(STATUS "RCD: using LAPACK ${LAPACK_LIBRARIES}")
  set(RCD_LAPACK ${LAPACK_LIBRARIES})
endif()

# --- executable -------------------------------------------------------------
add_executable(rcd ${SRC}/rcd/rcd.cpp ${SRC}/rcd/rcd_globals.cpp ${SRC}/rcd/parameters.cpp ${SRC}/rcd/loop_input.cpp ${SRC}/rcd/energy_setup.cpp ${SRC}/rcd/summary_stats.cpp ${SRC}/rcd/bump_filter.cpp ${SRC}/rcd/rt_timer.cpp)
target_include_directories(rcd PRIVATE ${SRC}/rcd/include ${SRC} ${LIBSRC} ${CHACONLIB_INCLUDES})
target_compile_options(rcd PRIVATE ${RCD_OPT} -O3)
target_compile_definitions(rcd PRIVATE VOLUME_INCLUDED)
target_link_libraries(rcd PRIVATE ga energy pdb volume tools chacon::xtc chacon::cli ${RCD_LAPACK} rt)

# No -U_FORTIFY_SOURCE anywhere. The former build carried it on the tools, pdb and
# volume targets because the static element table in libpdb/Atomo.cpp copies
# 2-character symbols ("C ", "CA", ...) into Element::sym with strcpy, and that member
# used to be char sym[2]: the terminating NUL wrote one byte past the array, which
# g++'s default -D_FORTIFY_SOURCE=3 turns into a "*** buffer overflow detected ***"
# abort in the global constructors, i.e. rcd died before main(). The overflow is fixed
# in source as of this change (Element::sym is char sym[3], src/libpdb/include/Atomo.h),
# which also makes the strcmp() in getElement(char sym[3]) (same header) read a properly
# terminated array instead of overrunning a 2-byte one. The flag is therefore gone from
# every target, fortify stays on tree-wide, and scientific output is unchanged (see
# README, "How equivalence was verified").

if(RCD_MPI)
  find_package(MPI COMPONENTS CXX)
  if(NOT MPI_FOUND)
    message(FATAL_ERROR "RCD_MPI=ON needs an MPI C++ toolchain (mpicxx) and its headers. "
                        "Install one, e.g. 'sudo apt install libopenmpi-dev' or "
                        "'sudo apt install libmpich-dev' (or load the cluster's OpenMPI "
                        "module), or configure without -DRCD_MPI=ON for the single-"
                        "processor build.")
  endif()
  target_compile_definitions(rcd PRIVATE MPI_RELEASE)
  target_link_libraries(rcd PRIVATE MPI::MPI_CXX)
  set(_exe rcd_mpi_${_toolchain})
else()
  set(_exe rcd_${_toolchain})
endif()
set_target_properties(rcd PROPERTIES OUTPUT_NAME ${_exe})

# No install() rules: the old Eclipse build had none (it left the executable in bin/
# and the data files in src/, and rcd is pointed at them at run time with -x /
# --energy_file rather than looking next to the sources or in an install prefix).

# --- optional extras from the sbg tree: rasp and rang -------------------------
# rasp: RASP side-chain repacking (self-contained: its own headers in
#   src/rasp/include, data RASP.ini and bbdep11.bin next to it). rasp finds the
#   data at run time: $RASP_DATA, then the directory of the executable, then
#   ../src/rasp from it (bin/ of this repository). RCD_RASP_DATA, empty by default,
#   adds a compiled-in directory as a last resort; no path is compiled in otherwise.
# rang: random phi/psi generation, writing the Dunbrack PDFs that
#   libenergy/rama.cpp reads.
# Only Intel makefiles existed for them (rasp: -g -O3; rang: -O3 -inline-level=2,
# -static, links pdb2). The GCC flags below are those of rcd: new, not inherited.
option(RCD_BUILD_EXTRA_TOOLS "Also build rasp and rang (from the sbg tree)" OFF)
if(RCD_BUILD_EXTRA_TOOLS)
  add_executable(rasp ${SRC}/rasp/rasp.cpp)
  target_include_directories(rasp PRIVATE ${SRC}/rasp)
  set(RCD_RASP_DATA "" CACHE PATH "Last-resort directory of RASP.ini and bbdep11.bin, compiled into rasp (empty: none)")
  if(RCD_RASP_DATA)
    target_compile_definitions(rasp PRIVATE "RASP_DATA_PATH=\"${RCD_RASP_DATA}\"")
  endif()
  add_executable(rang ${SRC}/rang/rang.cpp)
  target_include_directories(rang PRIVATE ${LIBSRC} ${CHACONLIB_INCLUDES})
  target_link_libraries(rang PRIVATE pdb tools chacon::cli)
  if(RCD_INTEL)
    target_compile_options(rasp PRIVATE -g -O3)
    target_link_options(rasp PRIVATE -O3)
    target_compile_options(rang PRIVATE -O3 -inline-level=2)
    target_link_options(rang PRIVATE -static -O3)
  else()
    target_compile_options(rasp PRIVATE ${RCD_OPT} -O3)
    target_compile_options(rang PRIVATE ${RCD_OPT} -O3)
  endif()
  set_target_properties(rasp PROPERTIES OUTPUT_NAME rasp_${_toolchain})
  set_target_properties(rang PROPERTIES OUTPUT_NAME rang_${_toolchain})
endif()

# libpdb reads mmCIF and gzip files through chaconlib's libstructio (gemmi);
# every libpdb target this build defines links it (chaconlib REFACTOR.md).
foreach(_t pdb pdb2)
  if(TARGET ${_t})
    target_link_libraries(${_t} PUBLIC chacon::structio)
  endif()
endforeach()
