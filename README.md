# chaconlib

The shared C/C++ libraries of the chaconlab programs, in one place.

Every library a chaconlab program family uses lives here, once. The programs
(iMOD, iMODFIT, NMA, FRODOCK, KORPM, KORP, RCD, ADP_EM, ...) keep their own `main()`
sources, docs and tests in their own repositories and fetch this one at
configure time. A fix made here reaches every program that moves its pin.

## Quick start

chaconlib is a library: it builds no executable. The quick start compiles every component once,
as a check of the tree.

```bash
git clone https://github.com/chaconlab/chaconlib.git
cd chaconlib
cmake -S . -B build
cmake --build build --target chaconlib_check -j
```

The result is a set of static archives at the top of the build tree (`build/libchacon_<name>.a`);
nothing is installed and no program is produced. `chaconlib_check` compiles every component with
the default flags, and leaves out with a notice the ones whose third-party headers are missing, so
read its configure output for which components it actually built.

The third-party libraries chaconlib uses (TCLAP and gemmi) are in `third_party/`, so building this
tree needs no network.

Programs do not build chaconlib on their own: they fetch it inside their own configure. That
download needs network the first time, and an existing checkout replaces it
with `-DFETCHCONTENT_SOURCE_DIR_CHACONLIB=<path>`.

## Requirements

| Dependency | Needed for | Notes |
|---|---|---|
| CMake 3.16 or later | the whole tree | `cmake_minimum_required(VERSION 3.16)` |
| A C++ compiler | the whole tree | `project(chaconlib LANGUAGES CXX)` |
| TCLAP 1.2.5 | `chacon::cli`, and every program that links it | header only, in `third_party/tclap` |
| gemmi 0.7.5 | `chacon::gemmi` (PDB, mmCIF and gzip reading and writing) | in `third_party/gemmi`, built from source. Its interface asks for C++14. gzip needs zlib: by default the copy in `third_party/gemmi/third_party/zlib`, compiled in (a C compiler is enabled for it), so the programs gain no run-time dependency and `-static` links still work; `-DCHACONLIB_SYSTEM_ZLIB=ON`, or no C compiler, uses the system zlib. With neither, `chacon::gemmi` is not defined |
| FFTW3 single precision (`fftw3.h`, `libfftw3f`) | `chacon::volume`, and `chacon::pdb_volume`, `frm`, `nmafit`, `ga`, `adp`, `protprot` and `frodock`, which link it | found by `find_path`/`find_library`; when either is missing those components are dropped from `chaconlib_check` with a notice |
| LAPACK/BLAS, ARPACK, NLopt | not needed to build this tree | `libnma` declares the ARPACK entry points by hand in `libnma/include/nma.h` and `libadp` only names NLopt in a comment, so neither header is required here. The consumer that links `chacon::nma` or `chacon::adp` finds and links them |

## Build options

| Option | Default | Effect |
|---|---|---|
| `CHACONLIB_DEFAULT_OPTIONS` | `-O2` | compile options of the default `chacon::<component>` targets |

There is no `CHACONLIB_INTEL`, no `CHACONLIB_USE_ENV_FLAGS` and no `CHACONLIB_BIN_DIR`. chaconlib
owns no program and no flags of its own to protect: every existing consumer compiles the
components it links with its own flags, and the rules that keep the numbers (the env-flag guard,
the Intel flavor with `-fp-model=precise`, the compiler identity check after `project()`, the
redirectable output directory) live in that consumer's `CMakeLists.txt`.

## Other flavors

FFTW3 outside the default prefixes:

```bash
cmake -S . -B build -DCMAKE_PREFIX_PATH=<prefix with fftw3>
```

A consumer built against this checkout instead of a download:

```bash
cmake -S <consumer> -B <consumer>/build -DFETCHCONTENT_SOURCE_DIR_CHACONLIB=/path/to/chaconlib
```

## Tests

There is no `ctest` wiring and no golden harness in this repository: chaconlib has no program to
run, so its behaviour is proven by the consumers. The check of the tree is the compile of every
component:

```bash
cmake --build build --target chaconlib_check -j
```

and the check that the tree is not drifting apart from the consumers is run from the directory
that holds the repositories:

```bash
python3 chaconlib/tools/drift_report.py
```

It prints one line per C/C++ file that exists in two or more repositories and exits non-zero while
any of them has copies that differ.

The reference for every change made here is the consumers' golden runs: FRODOCK 246 lines, IMOD 47
hashes, IMODFIT 10, NMA 4, rcd 406, ADP_EM 522, Korp 12, korpm 26, clust 6.

## Components

| Directory | Default target | What it is | Used by |
|---|---|---|---|
| `src/cli` | `chacon::cli` | command line: `chacon::CmdLine` on top of TCLAP (`third_party/tclap`, header only) | all |
| `src/libtools` | `chacon::tools` | I/O, memory helpers, timers, Mersenne Twister | all |
| `third_party/gemmi` | `chacon::gemmi` | gemmi 0.7.5: PDB, mmCIF and gzip reading and writing (upstream's `gemmi_cpp`) | through `chacon::structio` |
| `src/libstructio` | `chacon::structio` | mmCIF and gzip input of libpdb, on gemmi; the only code that includes gemmi | every libpdb |
| `third_party/xdrfile` | `chacon::xdrfile` | xdrfile 1.1.4: XDR and coordinate compression of GROMACS | through `chacon::xtc` |
| `src/libxtc` | `chacon::xtc` | multi-model PDB files to GROMACS `.xtc` and back: `pack()`, `unpack()` | `xtctool` |
| `src/libpdb` | `chacon::pdb`, `chacon::pdb_volume` | PDB and mmCIF parser and macromolecule model: `readPDB()` reads `.pdb`, `.ent`, `.pqr`, `.cif`, `.mmcif` (each also as `.gz`), `.mol2` and `.sdf` | all |
| `src/libvolume` | `chacon::volume` | density maps (needs FFTW3F) | FRODOCK, IMOD, IMODFIT, rcd, ADP_EM |
| `src/libenergy` | `chacon::energy` | KORP and other energy models | korpm, rcd, IMOD |
| `src/libnma` | `chacon::nma` | normal modes in internal coordinates | IMOD, IMODFIT, NMA |
| `src/libnmafit` | `chacon::nmafit` | NMA flexible fitting / morphing | IMOD, IMODFIT |
| `src/libfrm` | `chacon::frm` | fast rotational matching (needs FFTW3F) | FRODOCK, ADP_EM |
| `src/libadp` | `chacon::adp` | ADP_EM core: off-lattice refinement scores (CC, Laplacian CC) and solution lists | ADP_EM |
| `src/libfrodock` | `chacon::frodock` | docking core | FRODOCK |
| `src/libfrodockcluster` | `chacon::frodockcluster` | docking solution clustering | FRODOCK |
| `src/libprotprot` | `chacon::protprot` | protein-protein docking terms | FRODOCK |
| `src/libsas` | `chacon::sas` | solvent accessible surface | FRODOCK, Korp |
| `src/libbessel` | `chacon::bessel` | Bessel functions | FRODOCK |
| `src/libga` | `chacon::ga` | loop closure / sampling | rcd |
| `src/librasp`, `src/librasp2` | `chacon::rasp`, `chacon::rasp2` | RASP side-chain repacking (third party, IBP CAS) | rcd |
| `src/libkorp` | `chacon::korp` | KORP potential core | Korp |

Small header-only helpers in `src/libtools/include`: `split.h` (string splitting; ADP_EM,
FRODOCK, IMODFIT) and `indicator.h` (text progress bar; ADP_EM, `libkorp`).

`src/libtools/include/real_timer.h` is the wall-clock timer (`timerReal`) that `korpm` and
`korpe` share. It defines its methods in the header, so include it from one source file per
program only.

Programs that more than one repository builds are in `apps/` (`CHACONLIB_APPS`), as sources
only; each repository compiles them with its own flags:

| Source | Program | Used by |
|---|---|---|
| `apps/nmafit/nmafit.cpp` | `imorph`; `imodfit` with `-DFITTING` | IMOD (`imorph`), IMODFIT (`imodfit`) |
| `apps/pdb/pdb.cpp` | `pdbtool` | korpm, Korp, IMOD, IMODFIT, ADP_EM |
| `apps/pdb2vol/pdb2vol.cpp` | `pdb2vol` | FRODOCK, IMODFIT, ADP_EM |
| `apps/rmsd/rmsd.cpp` | `rmsd` | korpm, IMOD, IMODFIT, ADP_EM |
| `apps/voltool/voltool.cpp` | `voltool` | IMODFIT, ADP_EM |
| `apps/xtctool/xtctool.cpp` | `xtctool` | IMOD |

FRODOCK keeps its own `pdb.cpp` and `rmsd.cpp`, which are different versions.

Headers are reached as `<libpdb/include/Macromolecule.h>` (root `src/`) or in the
short form `<libpdb/Macromolecule.h>` (root `includes/`, symlinks).

## Using it from a program repository

```cmake
include(FetchContent)
FetchContent_Declare(chaconlib
  GIT_REPOSITORY https://github.com/chaconlab/chaconlib.git
  GIT_TAG        <commit-or-tag>)      # always a fixed pin, never a branch
FetchContent_MakeAvailable(chaconlib)

add_executable(mytool mytool.cpp)
target_link_libraries(mytool PRIVATE chacon::pdb chacon::cli)
```

`cmake -S . -B build` then downloads chaconlib on its own; nothing has to be
installed. To build against a local checkout instead:

```bash
cmake -S . -B build -DFETCHCONTENT_SOURCE_DIR_CHACONLIB=/path/to/chaconlib
```

Nothing is compiled unless it is linked: every target is `EXCLUDE_FROM_ALL`.

### Keeping a program's own flags

The existing programs were validated with their own per-library flags (korpm
builds libpdb without `-DVOLUME_INCLUDED` and with `-fpermissive`, rcd with
`-DVOLUME_INCLUDED`, ...). They do not link the default targets. They compile the
components themselves from `${CHACONLIB_SRC}/<component>`, either with their own
helper or with:

```cmake
chacon_add_library(pdb2 libpdb
  COMPILE_OPTIONS -O2 -g -fpermissive
  COMPILE_DEFINITIONS VOLUME_INCLUDED
  LINK tools)
```

See `cmake/ChaconLib.cmake`.

## Third-party code

How each third-party library arrives:

| Library | How | Where the version is fixed |
|---|---|---|
| TCLAP 1.2.5, gemmi 0.7.5, xdrfile 1.1.4 | copied into `third_party/<name>/`: an exact subset of the upstream release tarball | `tools/vendor.py` (version and SHA256 of the tarball) |
| FFTW3, LAPACK/BLAS, ARPACK, NLopt | installed package (`apt`, conda-forge, MKL), found by CMake | the environment you build in |

`cmake/Dependencies.cmake` turns the copies into targets. Do not edit files under `third_party/`
by hand: `tools/vendor.py` re-creates each directory from the tarball, so a local change would be
lost at the next update. To update one:

```bash
python3 tools/check_updates.py                  # newer stable release? prints the command to run
python3 tools/vendor.py <name> <version> <sha256>
```

Then write the new version and hash in `VENDORED` in `tools/vendor.py` (the script prints them),
run the golden tests of the programs, and move the chaconlib pin of each program repository. A
tarball whose SHA256 does not match stops `vendor.py` before anything is replaced.

Programs fetch chaconlib itself at configure time; with no network on the machine that builds,
point them at a checkout with `-DFETCHCONTENT_SOURCE_DIR_CHACONLIB=...`.

These stay in the tree because no maintained package gives the same code, and replacing them
could change results: RASP (`librasp`, `librasp2`), the spherical-harmonics code in `libfrm`,
and Agner Fog's Mersenne Twister (`libtools`, `libsas`).

## Records

- `docs/REFACTOR.md` — what the refactor of this repository changed, and what was verified.
- `REPO_DESIGN.md` — which code lives in which repository, and why.
- `DIVERGENCES.md` — how the copies that had drifted apart were reconciled.
- `SHARED_CODE_SURVEY.md` — the measurement that started this repository.
- `tools/drift_report.py` — reports any C/C++ file that exists in more than one repository.
