# Refactor record: chaconlib

chaconlib did not exist when the refactor started. It was created on 2026-12-18 as the written
case for a shared base (`SHARED_CODE_SURVEY.md`: 137 C/C++ file names carried by two or more of
rcd, FRODOCK, IMODFIT and korpm, 97 still byte-identical, 40 drifted, and no build or test that
says so), and on 2026-12-21 it took the libraries themselves. It is the software factory of the
family: every `lib*` component and the command-line parser now live here once, plus the sources of
the programs that more than one repository builds (`apps/`), and nothing else. The programs keep
their own `main()`, docs, golden tests and CMake in their own repositories and fetch this one with
CMake `FetchContent` pinned to a commit. Every step was gated on the same rule as the rest of the
family: no change may alter functionality, so a move is accepted only when the consumers' golden
runs come out unchanged.

## Baseline

| | |
|---|---|
| Original state | the first commit (2026-12-18): `SHARED_CODE_SURVEY.md`, its HTML form and `tools/drift_report.py`. No library code. There is no upstream import and no pre-refactor commit: the repository is new. |
| Build before | none. The code this repository now holds was compiled inside each consumer's own build, from the Eclipse-generated makefiles those repositories used until CMake replaced them on 2026-12-04. |
| Version now | `main`. On 2027-01-01 the history was squashed into one commit, `b50a8ba`, so the commits this record describes are no longer in git; they are identified below by date and content. The code of `b50a8ba` is that of the last fix of 2026-12-30 (the revert of the HIS atom table change); the commits after it changed only documentation and removed the dangling `includes/libgausscorr` link. |
| chaconlib pin | this repository is the pin. Every consumer pins `b50a8ba`; it is the value of `*_CHACONLIB_TAG` in IMOD, IMODFIT, NMA, FRODOCK, FRODOCK_tools, Korp, korpm, rcd, clust and ADP_EM, re-pinned to it from the last pre-squash commit with the same code when their histories were squashed on 2027-01-01. |

## What moved in

chaconlib is the receiving end of the family's moves, so this section is the inverse of the one in
the program repositories. Nothing left chaconlib for another repository; `pcatool` and `voltool`
appear below only as decisions recorded here.

### Libraries and program sources

| What | From | When |
|---|---|---|
| `src/libtools`, `src/libpdb`, `src/libvolume`, `src/libenergy`, `src/libgausscorr`, `src/libnma`, `src/libnmafit`, `src/libfrm`, `src/libfrodock`, `src/libfrodockcluster`, `src/libprotprot`, `src/libsas`, `src/libbessel`, `src/libga`, `src/librasp`, `src/librasp2` (the last two deleted 2027-01-02) | the copies the four active consumers each carried (FRODOCK, IMODFIT, korpm, rcd). Single-consumer libraries were taken as they were; where copies had drifted, the chaconlib file is the union of the memory fixes, one written verdict per file in `DIVERGENCES.md`. | 2026-12-21 |
| `src/libkorp` | the frozen `sbg/src/korp`, without `korp.cpp` and `korp_fram.h`, which form the `korp` program and went to Korp | 2026-12-21 |
| `apps/pdb/pdb.cpp` | korpm's copy, byte-identical to Korp's; Korp had reached it through korpm, so neither repository now depends on the other | 2026-12-22 |
| `src/libtools/include/real_timer.h` | korpm's `time.h`, byte-identical | 2026-12-22 |
| `apps/nmafit/nmafit.cpp` | IMOD, unchanged. IMOD compiles it as `imorph`, IMODFIT as `imodfit` with `-DFITTING` | 2026-12-22 |
| `apps/rmsd/rmsd.cpp` | IMOD, unchanged; korpm's copy was already the same file | 2026-12-22 |
| `src/libadp` | ADP_EM: `adpem`'s `opt.h` joined with the scoring functions of `adpem_opt`. `adpem_opt`'s per-evaluation rotation leak became a local variable | 2026-12-23 |
| `src/libtools/include/split.h` | four identical copies (`adpem_opt`, `voltool`, `frodockcheck`, `frodockonstraints`) | 2026-12-23 |
| `src/libtools/include/indicator.h` | `adpem`'s copy, identical to the two in `libkorp` | 2026-12-23 |
| `apps/pdb2vol/pdb2vol.cpp` | FRODOCK and IMODFIT, which kept byte-identical copies | 2026-12-23 |
| `apps/voltool/voltool.cpp` | IMODFIT, source unchanged; IMODFIT and ADP_EM both build it | 2026-12-28 |

FRODOCK keeps its own `pdb.cpp` and `rmsd.cpp`: different versions, so they stayed there.
`pcatool` went from IMOD to NMA (2026-12-28, recorded in `REPO_DESIGN.md` the same day); only NMA
builds it, so it never came here.

### Third-party code deleted

| What | What it was | When |
|---|---|---|
| `src/cmdl/` | the lab's long-standing TCLAP 1.0.5 fork, with the patch that `src/cli/CmdLine.h` now carries as a derived class | 2026-12-29 |
| `src/tclap/` | a copy of the upstream TCLAP 1.2.5 release (it was 1.2.5, not the 1.4 the tree claimed) | 2026-12-29 |

Both had come in with the libraries on 2026-12-21 as two components. They were replaced by one
download declared in `cmake/Dependencies.cmake`: TCLAP 1.2.5, version and SHA256 pinned, fetched
at configure time.

### Third-party code vendored (2027-01-02)

The download was replaced by copies in `third_party/`, so a build needs no network:

| What | Used by | Contents |
|---|---|---|
| `third_party/tclap` | `chacon::cli` | TCLAP 1.2.5: `include/tclap` and the licence files of the release tarball, identical to the headers the download gave |
| `third_party/gemmi` | `chacon::gemmi` (no consumer yet) | gemmi 0.7.5: `include/`, `src/`, the licence, and the three pieces of its `third_party/` the library uses (`sajson.h`, `stb_sprintf.h`, `zlib/`) |

`tools/vendor.py` makes each directory from the release tarball after checking its SHA256, and
holds the pinned versions; `tools/check_updates.py` reads them from there and prints the
`vendor.py` command for a newer release. gemmi is there for mmCIF and gzip support in `libpdb`;
the 2027-01-01 profile showed PDB reading and writing at 3% or less of every program's run, so it
is not a speed change. FFTW3, LAPACK/BLAS, ARPACK and NLopt stay installed packages
that the CMake of the repository which needs them finds.

### GMM code removed from libkorp (2027-01-02)

`korp_gmm.cpp`, `korp_gmm.h`, the GMM read and write functions of `korp_io`, and `subtractMap` and
`obs2logP` of `korp_mem`, which only the GMM code used. libkorp no longer needs Armadillo.
`writeMapHeader` and `readMapHeader` lost their `ngauss` and `fullgauss` arguments; the two header
fields are still in the file, written as 0, and `readMapHeader` stops on a GMM map.

### Dead sources removed (2026-12-30)

Sources and headers that no program linked or included, 4106 lines:

| Removed | Note |
|---|---|
| `src/libga/coutsias.cpp`, `src/libga/include/coutsias.h` | 2495 lines, no caller |
| `src/libgausscorr/` (`libgausscorr.cpp`, `libgaussio.cpp`, `include/gausscorr.h`) | the `chacon::gausscorr` target went with it |
| `src/libvolume/vlkernel.cpp`, `src/libvolume/include/vlkernel.h` | |
| `src/libfrm/include/sh_makeweights.h`, `sh_tbl_cospmls.h` | unused headers |
| `src/libpdb/include/MacroH.h`, `src/libpdb/include/geometric.h` | unused headers |
| `src/libvolume/include/vlcolor.h`, `vlipolator_nneighbor.h`, `vlvoxelop_centraldiff.h` | unused headers |

The consumers' executables are byte-identical with and without the change. Consumers that listed
these sources (IMOD, IMODFIT, FRODOCK) had their CMake lists updated with the same pin. One
leftover: the short-form include symlink `includes/libgausscorr` still points at the deleted
directory.

### RASP libraries removed (2027-01-02)

`src/librasp` and `src/librasp2` (targets `chacon::rasp`, `chacon::rasp2`, and their `includes/`
links) were built but linked by no program: rcd's and korpe's `--rasp` options no longer call RASP
(the call went in 2024), and rcd's standalone `rasp` program, run by nothing, was deleted with them.

## Build system

chaconlib ships sources, not archives, and it builds no executable. `CMakeLists.txt` defines one
INTERFACE target and a set of `STATIC` libraries, every one of them `EXCLUDE_FROM_ALL`, so a
consumer compiles only what it links:

- `chacon::cli` (`chacon_cli`, INTERFACE): header only. Adds `src/cli/CmdLine.h` over the
  TCLAP headers in `third_party/tclap`.
- `chacon::gemmi` (`chacon_gemmi`, static): upstream's `gemmi_cpp` built from
  `third_party/gemmi`, with gemmi's bundled zlib compiled in (the system zlib with
  `-DCHACONLIB_SYSTEM_ZLIB=ON`). Its interface asks for C++14.
- `chacon::<name>` for each component, made by the `chacon_default()` helper out of
  `${CHACONLIB_SRC}/<component>` with `CHACONLIB_DEFAULT_OPTIONS` (default `-O2`).
- `chacon::pdb_volume`: `libpdb` a second time with `-DVOLUME_INCLUDED`, because the family has
  always built that component both ways.
- `chaconlib_check`: a custom target that compiles every component, defined only when chaconlib is
  the top-level project. Components whose third-party headers are missing are dropped from it with
  a `STATUS` notice, not an error.

Two include roots are exported as `CACHE INTERNAL`: `CHACONLIB_SRC` (`<libpdb/include/X.h>`) and
`CHACONLIB_INCLUDES` (`includes/`, symlinks, for the short form `<libpdb/X.h>`), plus
`CHACONLIB_APPS` for the program sources.

`cmake/ChaconLib.cmake` exports `chacon_add_library(<target> <component> ...)`, which builds a
component with the caller's own `COMPILE_OPTIONS`, `COMPILE_DEFINITIONS`, includes and links. This
is the path the existing programs take: korpm builds `libpdb` without `-DVOLUME_INCLUDED` and with
`-fpermissive`, rcd builds it with `-DVOLUME_INCLUDED`, and one shared binary would have changed
that. Repositories with a library helper of their own only point it at `${CHACONLIB_SRC}/<name>`.

What does not exist here, and why: there is no `CHACONLIB_INTEL`, no `CHACONLIB_USE_ENV_FLAGS`, no
`CHACONLIB_BIN_DIR`, no `-fp-model=precise` and no compiler identity guard after `project()`.
chaconlib owns no program and no flags of its own to protect, so the rules that keep the numbers
(the env-flag guard, the Intel flavor, the compiler identity assertion, the redirectable output
directory) live in each consumer's `CMakeLists.txt`, where the flags are actually set. The
consumer's flags are also what decides whether a component is compiled by gcc or icpx; chaconlib
itself only ever applies `CHACONLIB_DEFAULT_OPTIONS`.

## Code changes

Only what this repository's own history shows.

### Compiler warnings removed (2027-01-02)

Every component builds without a warning under gcc 13 with `-O2 -Wall -Wextra`, and so do the programs in `apps/`
and the library under the flags of each consumer (`-O3`, other defines). `tools/check_warnings.sh`
builds the components with `-Werror` and fails on a warning; the consumers have the same gate as an
option, `<PROJ>_WERROR=ON`. Most fixes leave the object code
as it was, checked per object file (disassembly and read-only data compared, symbol names
demangled and `const` ignored): unused parameters named in comments, misleading indentation,
`const char *` for the string parameters that are only read (`Macromolecule(const Tname)`,
`Condition::add`, `check_pointer`, libga's `message`/`show1`/`show3`, libnma's `show_matrix`,
the LAPACK and ARPACK prototypes), explicit `(int)` on `char` subscripts, braces on ambiguous
`else`, variables that were never read, zero initializers on variables gcc could not prove set.

Changes to the code, all with the golden hashes of every consumer unchanged:

- Reads of binary and fixed-format files go through `libtools/include/checked_io.h`:
  a short `fread()` or a failed `fscanf()` stops with a message naming the reader, instead of
  going on with uninitialised or stale values. The lists that end at the end of the file
  (libnma's fixed-residue files) keep doing so; a MOL2 atom needs x, y, z and type only.
- Defects fixed: `Macromolecule::get_ss()` deleted its `Conditions` twice; `FOPS::GaussFilter()`
  called the destructor of a local iterator (run twice); `vlDCoef::writef/readf` returned no value
  (`readf` also compared a count with `NULL` and leaked the file on errors); `sig_frame()` summed
  onto an uninitialised `sigma`; contactPDB's average N and C local coordinates and
  `getMapICOSA`'s map size started from garbage; `createMapNA` tested `*p_ntot` for the pointer;
  `ResIni` fell through from the IUPAC names of CYM and CYX into the PDB ones (missing `break`);
  `select_mode_WOR` bound its `else` to the wrong `if`; printf formats that printed pointers,
  a `FILE *` or an `int` as `%f`, or took their arguments in the wrong order; `sscanf("%s")` into
  a 10-byte buffer without a width; `sprintf` buffers that could overflow.
- `sas.h` defined `static int ns` in every file that included it; it lives in `sas.cpp` now.
- String parameters that are only read became `const char *` (`writePDB`, `rmsd_file`,
  `indicator`, `Stat::print2`, `FOPS::write`, libga's `multiPDB_cg`, `dump_dihedrals`,
  `paint_maps_points`); `korp.h` declares the program's `temp` buffer without a size.
- `vlVolIterConst` left its voxel pointers unset for a volume of another layout; they start NULL.
- `apps/`: `nmafit` writes its output names into buffers 64 bytes longer than the base name;
  `voltool` returned `NULL` (exit status 0) for an unknown extension, now 1; `rmsd` and `pdb`
  computed a first convergence step from an unset score and cut ".pdb" off names shorter than 4.
- Third pass, for the consumers not built before (IMOD, NMA and their optional tools): libnma's
  `allocate`, `reallocate`, `save_ptraj_modes`, `show_matrix_standard` and libpdb's `writeMloop`
  take `const char *`; `ludcmp()` (libnma_def) picks the pivot row `j` when no row of a column
  passes the test (it was unset, possible only with NaN); `compute_deformability` writes
  "mod<N>" into 16 bytes (it was 8, 5 of them for the number).

Bugs found and kept, because the fix changes results (see "Bugs left in place").

### Hot spots optimised (2027-01-02)

Every golden case was timed, the slow programs profiled with callgrind (OpenBLAS on one
thread), and the hot spots rewritten only where the result is the same bit for bit. Every
consumer's golden suite gives the same hashes before and after. Instructions per run (callgrind):

| Case | Before | After | Change |
|---|---|---|---|
| `frodockgrid 1MLC_l_u.pdb -m 3` (desolvation) | 480.1 G | 48.3 G | -90% |
| `korpm` README case | 15.6 G | 2.0 G | -87% |
| `rcd` seok12, 2 loops, `-n 30` | 36.4 G | 28.6 G | -21% |
| `imode 1oel.pdb` | 1.95 G | 1.55 G | -20% |
| `imodfit` 1sx4A into 1oel, 150 iterations | 24.7 G | 22.3 G | -10% |
| `adpem` multi-body, `--nrm 40` | 30.3 G | 27.7 G | -8% |
| `ilmode` 3hsz morph (**) | 36.8 G | 25.1 G | -32% |
| `imorph` 1oel to 1aon, CA, 300 iterations (*) | 33.9 G | 22.3 G | -34% |

- `libsas` `ASA::new_arcs()` / `new_arcs_3()`: the arc midpoint's `sin`/`cos` were computed
  inside the loop over the other circles; now once per arc. The containment counts stop as soon
  as the required `nls-2` passes are out of reach (each test adds 0 or 1).
- `libkorp`, `libenergy`: a potential map is read and written one row at a time instead of one
  float at a time, and the rows of each `(r,a)` slab are one block (`initMap`, `getMap`;
  `freeMap` and `freeKORP` free `map[r][a][0]`).
- `libga` (rcd): `iround_f()` replaces `(int)roundf()` in the clash scans and the in-place
  `matrixXvector()` is inline in `own_math.h`. `iround_f` was checked against `roundf` on every
  float below 2e9 in magnitude.
- `libvolume`: `getVoxel()`/`incVoxel()` use `vl_floor_int()` instead of `floor()` (checked the
  same way against `floorf`).
- `libpdb`: `pdbIter::add()` copies the child lists with `memcpy`, and the fragment and atom
  accessors are inline in `pdbIter.h`.
- `libpdb`: the four RMSD superposition fits (`minRmsd()`, `minWRmsd()`, with and without masks)
  keep both coordinate lists in one block per call instead of two `malloc`s per atom (imodfit
  -1.9%). `libga`: `clash_cg_atom()` tests each grid axis as soon as it is computed.
- `libnma`: `make_ipas_new0()` reads the positions once and grows the contact list
  geometrically (it was one `realloc` per contact).

(*) The one change that is not bit for bit, approved by the author: iMORPH (`apps/nmafit`)
spent 78% of its time in LAPACK's packed generalized eigensolver (`DSPGVX`, `diag_xspgvx()`).
`diag_xsygvx()` solves the same problem with the blocked full-storage `DSYGVX` (wall time of
that case: 3.0 s to 1.7 s). The modes agree to rounding, but the Monte Carlo morph amplifies
rounding, so trajectories differ; over six seeds the mean final RMSD is unchanged (IMOD's
golden README has the numbers, and its six `imorph` hashes were re-recorded). iMODFIT, built
from the same source, does not reach that call in its golden cases; `imode` keeps
`diag_xspgvx()`.

(**) ilmode's own `hessianC5x()` (in ilmode's and IMOD's `ilmode.cpp`) spent 64% of the run in
the rank-1 update of the bordered Hessian. The entries start at `+0.0` and adding `+-0` never
changes them, so the update now covers only the span of non-zero `rdr` (the contact's
derivatives over the dihedrals): the same sums in the same order, the same bits.
`hessianC5x()` went from 22.0 G to 12.6 G instructions.

#### Where the time goes, by library

All eight cases above, callgrind self cost (the instructions spent in each function, not in
the ones it calls), grouped by the library the function comes from (186.7 G instructions in
total, measured before the `hessianC5x()` change):

| Component | Instructions | Share | Where it comes from |
|---|---|---|---|
| `libsas` | 31.3 G | 16.8% | frodockgrid's desolvation map (`ASA::new_arcs()`, 64% of that run) |
| ilmode's own code | 28.4 G | 15.2% | `hessianC5x()`, then `main` (the contact scan) |
| OpenBLAS / LAPACK | 27.6 G | 14.8% | eigensolvers of imorph (69% of its run), imodfit (35%), imode (31%), ilmode's `DGGEV` |
| `libga` | 23.6 G | 12.6% | rcd (83% of its run): loop closure, clash tests, tree rotations |
| frodockgrid's binary | 16.8 G | 9.0% | the `sin`, `cos` and `atan` of `libsas`'s arc integration, which callgrind finds in the program binary |
| libc | 11.2 G | 6.0% | korpm's map reads (`fread`, 83% of its run), malloc/memset in imorph and imodfit |
| `libvolume` | 10.4 G | 5.6% | adpem (33%) and imodfit map sampling |
| `libfrm` | 9.9 G | 5.3% | adpem's rotational search (35%) |
| FFTW | 9.8 G | 5.3% | adpem and imodfit (20% each) |
| `libnma` | 5.9 G | 3.1% | imode (`hessianMFAx()` 19%, `kineticMFAx()` 10%, `make_ipas_new0()` 10%), imodfit |
| `libpdb` | 5.6 G | 3.0% | iterators and atom accessors, spread over every program |
| libm | 2.3 G | 1.2% | `pow` and friends |
| everything else | 4.0 G | 2.2% | `libtools`, the other programs' own code, libstdc++ |

What is left is mostly numerical libraries (LAPACK, FFTW) and the arithmetic of the
algorithms themselves (`libsas` arc integration, `libga` closure, `libfrm` rotations). None
of it can be made faster without changing the numbers, except by work on the algorithms.
`libnma`'s `hessianMFAx()` was not changed: it is a fifth of a run under one second.

#### Every program under callgrind (2027-01-02, second pass)

All 37 programs were run under callgrind: every invocation of every golden suite (the binaries
replaced by wrappers that run the real one under valgrind), plus one or more cases for the
programs no golden suite runs. Self cost, summed over the runs; the last column is the change
from this pass, measured on the same invocations (identical output in every case).

| Program | Case | Instructions | Top functions | By library | This pass |
|---|---|---|---|---|---|
| adpem | golden suite (56 runs) | 424.7 G | FOPS::convoluteK_nopad 35%; vlVolDataLayout<float, 14%; FOPS::volumetric_sampling_fast 5% | libvolume 57%, libfrm 18%, FFTW 9% | -11.7% |
| adpem_opt | golden suite (8 runs) | 6.7 G | FOPS::convoluteK_nopad 75%; vlVolDataLayout<float, 5%; __memset_avx2_unaligned_erms 4% | libvolume 81%, libadp 9%, libc 8% | -20.8% |
| clust | golden suite (2 runs) | 5 M | _dl_lookup_symbol_x 31%; do_lookup_x 24%; _dl_relocate_object 18% | ld.so 53%, own code 38%, libc 8% |  |
| diag | 1oel Hessian, 10 modes (1 run) | 2.0 G | daxpy_kernel_8 35%; ddot_kernel_8.constprop.0 27%; dot_compute 9% | BLAS/LAPACK 88%, libc 9%, own code 2% |  |
| frodock | golden suite (5 runs) | 183.5 G | volumetric_samplingN2 40%; createIntegral 13%; vlVolDataLayout<float, 6% | libprotprot 43%, libvolume 16%, FFTW 10% | -20.4% |
| frodock_opt | 1WEJ, 3 solutions (1 run) | 2.1 G | pp_score_data 80%; main 14%; fread 1% | own code 94%, libc 5%, libpdb 1% |  |
| frodock_sco | 1WEJ, SOAP, clustered solutions (1 run) | 4.7 G | main 97%; fread 0%; _IO_file_xsgetn 0% | own code 98%, libc 2%, libpdb 0% | -55% |
| frodockcheck | golden suite (4 runs) | 4.3 G | PDB_Container::initAll 16%; _int_free 9%; pdbIter::pdbIter 9% | libpdb 60%, libc 37%, own code 2% |  |
| frodockcluster | golden suite (3 runs) | 734 M | PDB_Container::initAll 20%; PDB_Container::getCurrent 15%; Macromolecule::nextAtom 14% | libpdb 95%, libc 4%, own code 1% |  |
| frodockgrid | golden suite (21 runs) | 504.3 G | Macromolecule::createVDW 18%; ASA::new_arcs 16%; vlVolume::units 13% | own code 36%, libvolume 26%, libpdb 21% | -18.8% (the 13 runs compared) |
| frodockonstraints | golden suite (2 runs) | 261 M | PDB_Container::initAll 12%; __vfscanf_internal 10%; PDB_Container::getCurrent 10% | libpdb 50%, own code 50%, third_party 0% |  |
| frodockview | golden suite (6 runs) | 221 M | __printf_fp_buffer_1.isra.0 17%; __vfscanf_internal 11%; __printf_buffer 9% | libc 78%, own code 10%, libpdb 9% |  |
| ilmode | golden suite (10 runs) | 63.0 G | hessianC5x 50%; main 22%; dhgeqz_ 7% | own code 76%, BLAS/LAPACK 15%, libpdb 5% |  |
| imc | golden suite (7 runs) | 1.7 G | dydqMFAx 17%; main 16%; __printf_fp_buffer_1.isra.0 9% | libc 40%, libnma 21%, own code 20% |  |
| imode | golden suite (9 runs) | 4.1 G | hess_naive0 45%; __printf_fp_buffer_1.isra.0 5%; kinetic_naive 4% | libnma 58%, libc 21%, BLAS/LAPACK 8% | -32.8% |
| imodfit | golden suite (2 runs) | 477.3 G | FOPS::convoluteK_nopad 16%; dlasr_ 8%; ddot_kernel_8.constprop.0 8% | BLAS/LAPACK 33%, libvolume 19%, libnma 15% | -5.7% |
| imodview | golden suite (1 run) | 146 M | __vfscanf_internal 44%; ____strtof_l_internal 16%; str_to_mpn.isra.0 6% | libc 87%, ld.so 6%, own code 5% |  |
| imorph | golden plus `-m 2 -i 100` (3 runs) | 378.1 G | dgemm_kernel_HASWELL 32%; dsymv_kernel_4x4.constprop.0 10%; hessianMFAx 5% | BLAS/LAPACK 60%, libnma 15%, libc 12% |  |
| imove | golden suite (7 runs) | 961 M | dydqMFAx 12%; __printf_fp_buffer_1.isra.0 10%; move_VWthread 9% | libc 51%, libnma 24%, libpdb 15% |  |
| inma | 1ab3, 10 modes (1 run) | 113 M | hessianMFAx 9%; make_ipas_new0 7%; calcTij 6% | libc 26%, libnma 25%, BLAS/LAPACK 21% |  |
| korp | 5 PDBs, `--disk --notest` (1 run) | 1.8 G | PDB_Container::initAll 16%; pdbIter::pdbIter 12%; _int_free 9% | libpdb 56%, libc 40%, own code 4% | -85% |
| korpe | golden suite (6 runs) | 18.8 G | __fread_chk 22%; _IO_file_xsgetn 13%; getMap 9% | libc 65%, own code 27%, libpdb 5% |  |
| korpm | golden suite (14 runs) | 30.3 G | __fread_chk 32%; _IO_file_xsgetn 19%; getMap 12% | libc 71%, own code 27%, libpdb 2% |  |
| korpm_opt | `-r 5 -k 5` (1 run) | 10.4 G | bobyqa 55%; trsbox_ 22%; update_.isra.0 13% | nlopt 91%, own code 9%, libc 0% |  |
| montool | `--segment` (1 run) | 116 M | FOPS::convoluteK_nopad 31%; __vfscanf_internal 11%; ____strtod_l_internal 7% | libvolume 54%, libc 36%, own code 6% |  |
| nmacm | golden suite (1 run) | 85 M | daxpy_kernel_8 12%; daxpy_k_HASWELL 11%; do_lookup_x 7% | BLAS/LAPACK 45%, libc 29%, ld.so 11% |  |
| nmadl0 | 3hsz loop (1 run) | 1.9 G | printf_positional 18%; __printf_fp_buffer_1.isra.0 16%; __parse_one_specmb 8% | libc 81%, own code 15%, BLAS/LAPACK 2% |  |
| nmadl | 3hsz loop (1 run) | 289 M | lnomad 16%; __printf_fp_buffer_1.isra.0 9%; printf_positional 8% | libc 54%, own code 25%, BLAS/LAPACK 18% |  |
| nmatool | `--3BB2R` (1 run) | 87 M | __vfscanf_internal 14%; __printf_fp_buffer_1.isra.0 9%; ____strtod_l_internal 9% | libc 74%, libpdb 18%, own code 7% |  |
| pcatool | `--pca --align -p` (1 run) | 8.2 G | daxpy_kernel_8 64%; ddot_kernel_8.constprop.0 16%; daxpy_k_HASWELL 7% | BLAS/LAPACK 94%, own code 3%, libc 2% |  |
| pdb2vol | golden suite (15 runs) | 7.3 G | Macromolecule::pdb2map_real 36%; vlVolDataLayout<float, 24%; __expf_fma 18% | libvolume 46%, libm 19%, own code 18% | -0.2% |
| pdbtool | golden suite (10 runs) | 239 M | __vfscanf_internal 15%; __printf_fp_buffer_1.isra.0 12%; ____strtod_l_internal 9% | libc 72%, own code 18%, ld.so 5% |  |
| rang | `-p 1oel.pdb` (1 run) | 692 M | accunorm 36%; _int_malloc 12%; MatrixDivision 6% | own code 57%, libc 43%, ld.so 0% |  |
| rcd | bench (seok12, `-n 30`) (1 run) | 28.5 G | clash_cg_atom 22%; rotatetree_cg 18%; clash_cg_scan 8% | libga 83%, libc 6%, own code 5% |  |
| rmsd | golden suite (9 runs) | 286 M | __vfscanf_internal 22%; ____strtod_l_internal 14%; str_to_mpn.isra.0 4% | libc 70%, libpdb 18%, own code 8% |  |
| voltool | `-r 10` (1 run) | 181 M | apply'2 23%; FOPS::GaussFilter 9%; fftwf_cpy2d 9% | FFTW 62%, libvolume 20%, libc 8% |  |
| xtctool | PDB to xtc (1 run) | 21 M | ____strtod_l_internal 20%; __printf_fp_buffer_1.isra.0 10%; str_to_mpn.isra.0 6% | libc 72%, own code 21%, ld.so 6% |  |

Changes of this pass (all bit for bit, the goldens and the old-vs-new comparisons unchanged):

- `libvolume` `convoluteK()` / `convoluteK_nopad()`: the kernel is stored once with x innermost
  and each input voxel is added to contiguous x-rows. Each output voxel still receives one
  product per input voxel, in the same input order. Used when the volume's x step is 1 and the
  kernel size is odd (always, in practice); otherwise the old loops run.
- `libnma` `hess_naive0()`: the packed upper triangle is filled column by column, so the
  entries of a column are contiguous; same single product per entry and contact.
- `libprotprot` `volumetric_samplingN2()` (frodock's spherical sampling): voxels are read
  straight from the data array instead of one virtual call each, and the bounds are fetched
  once.
- `libpdb` `createVDW()` (frodockgrid's van der Waals map): the unit factor is computed once
  per atom and the voxel position is a stack object instead of a `new`/`delete` per voxel.
- `libkorp` `contactPDB()`, `contactPDB_ADC()`, `contactPDB_OA()` (korp): one atom iterator
  per residue and one residue iterator per chain are built once, instead of one for every
  residue pair (korp -85%). The selected-chain `break` also frees its residue iterator.
- frodock_sco: receptor atoms more than 16 A outside the box of the moved ligand are skipped;
  they cannot pass the 15 A cut (frodock_sco -55%).
- ilmode `hessianC5x()`: see (**) above.

The same runs under AddressSanitizer found three bugs that the earlier sweep had not reached.
All three are fixed:
- iMODFIT/iMORPH (`apps/nmafit`, `libnmafit`): an accepted pose refinement replaces the
  moving model, and the final cleanup then deleted a stale pointer (double delete, and
  `moltini` was freed twice with the HA model). The ownership records now follow the
  replacement.
- `rotrans()` leaked its Euler operator and, when it rotated the whole molecule, the empty
  selection it had built.
- korpe printed two anchor dihedrals it never set. They are now zeroed; the normal build
  printed 0 there, so the output does not change.

Left as they are: the numerical libraries (OpenBLAS, FFTW, nlopt: korpm_opt is 91% nlopt),
printf/scanf in the small tools (PDB text I/O), rcd's own clash and rotation arithmetic
(`libga`), `ASA::new_arcs()`, frodock_opt (already uses a neighbour list) and rang's
`accunorm()` (a serial running sum).

### Memory leaks removed (2027-01-02)

Every consumer's golden suite was run under AddressSanitizer with leak detection (gcc 13,
`-fsanitize=address`), and every allocation the reports traced into these sources is now freed;
the golden outputs are unchanged. The ownership rules the fixes follow:

- `select()`, `cg_CA()` and `select_cg_CA()` return trees that share their atoms with the source.
  `delete_selection()` (new, `Macromolecule.h`) deletes such a tree and keeps the atoms; it must
  run before the source is deleted. `select_cpy()` and `new Macromolecule(Macromolecule *)` own
  their atoms and are freed with `delete`.
- `delete` on a `Conditions` also deletes its `Condition` objects (`Conditions::clear()`).
- `padVolume`, `crop`, `resize`, `interpolate_map` and `convoluteK_nopad` take a `self` flag:
  with `true` the input map is deleted.
- A `pdbIter` built with `special_iter` owns the virtual segments it makes for small molecules:
  its destructor calls `clean_virtual()`.
- `cg_3BBR2()` deletes the side-chain atoms it merges into the fifth pseudo-atom (every caller
  passes a tree that owns its atoms), and the atoms it drops from Gly and Ala (iMORPH `-m 1`
  leaked 121 of them on 1OEL). `reducedmodel_3BBR2()` (only `nmatool --3BB2R` calls it) does the
  same and deletes the two `pdbIter` it made for those residues.
- `nmafit` (iMORPH/iMODFIT): with `--filter 1` or `2` the cropped map that sizes the target was
  never freed, nor the `project_map2pdb()` profile or the last CA copy (`molt_CA`, now also
  freed before the copy kept for delta-RMSD movie saving replaces it). `volT` and `molt_CA` start NULL.
- `libenergy` `read_h3()` (rcd's `--ABmap` antibody maps) closes its lists with a NULL pointer
  so that the new `free_h3()` can release them; it also reads a map row at a time.
- Readers close what they open: `read_TSfunc()` (and frees its `getline` buffer), both
  `read_ptraj()`, `read_wmap()`, and `kineticMCAxHD()` for the matrix it writes to disk.

One real bug turned up on the way and was fixed: `vlSphericalHarmonics::preComputation()`
(libfrm) cleared `idata[0]` on every pass of the loop instead of `idata[i]`, and recomputing the
tables leaked the previous ones. The Gaussian kernel `nmafit`'s convolution threads hold is kept
until exit, because `--filter 2` recomputes the kernel while the threads still point at the old
one.

### Coverage of the leak and profile passes (2027-01-02)

Every executable of the ten consumers and ilmode ran under AddressSanitizer with leak detection,
and finished with no report once the fixes above (and the ones in each repo's history) were in.
"golden" means the repo's golden suite ran on the ASan build; the other programs ran on the option
sets listed, with outputs compared byte for byte against the normal build. Times are for the
representative case (gcc 13 -O3, one thread); "callgrind" marks the programs whose hot spots were
measured and optimised above (instruction counts after the pass, reduction in brackets).

| Program | Repo | ASan check | Cost of the case | Profile |
|---|---|---|---|---|
| adpem, adpem_opt, pdb2vol | ADP_EM | golden | adpem 27.7 G Ir | callgrind (-8%) |
| frodock, frodockgrid, frodockcluster, frodockview, frodockcheck, frodockonstraints, pdbtool, rmsd | FRODOCK | golden (built without `-static`) | grid -m 3 48 G Ir | callgrind (-90%) |
| frodock_sco, frodock_opt | FRODOCK_tools | 3 and 2 option sets, synthetic soap2.bin | 0.35 s; 1.9 s | callgrind: 83% in the neighbour loop, which already exits early; left as is |
| imode, imorph, imc, imove, imodview | IMOD | golden; imorph -m 0/1/2 | imorph 1.7 s | callgrind (imode -20%, imorph -34%) |
| inma, xtctool | IMOD | 3 cases; both directions | 0.02 s; <0.01 s | too short to matter |
| imodfit | IMODFIT | --filter 0/1/2 at -i 150 | 21.9 G Ir | callgrind (-10%) |
| voltool, montool | IMODFIT | 6 and 4 option sets | 0.01 s each | too short to matter |
| diag, nmacm | NMA | golden; diag eigensolvers 0-4, --single, --recast | diag 0.19 s | too short to matter |
| nmadl, nmadl0, nmatool, pcatool | NMA | 3, 2, 3 and 6 option sets | 0.02, 0.15, <0.01, 0.9 s | too short to matter |
| rcd | rcd | golden, --ABmap | 28.5 G Ir | callgrind (-21%) |
| rang | rcd | -p, -c/-l/-r, residue list | 0.05 s | too short to matter |
| korpm | korpm | golden | 2.0 G Ir | callgrind (-87%) |
| korpm_opt | korpm | -r 3/4/5/6/21/22/40/56 | 0.5 s (-r 5) | too short to matter |
| korpe | Korp | golden | 0.25 s (reading the 0.4 GB map) | I/O bound |
| korp | Korp | one PDB and a list, --disk | <0.1 s | too short to matter |
| clust | clust | golden | | too short to matter |
| ilmode | ilmode, IMOD | golden (20 outputs) | 34.4 G Ir | callgrind (-6%) |

### mmCIF and gzip input in libpdb (2027-01-02)

`Macromolecule::readPDB()` also reads `.cif` and `.mmcif` files, and every PDB or mmCIF name
ending in `.gz`. Before, those names stopped the program with "Unknown atomic structure
datatype"; nothing that worked before behaves differently.

- `readPDB_pdb()` was split, with no change to any statement of its logic, into the fixed-column
  parser of PDB text and the rules that turn atoms into molecules, chains, segments and residues
  (`PdbBuilder::feed()`, the body of the old read loop with its locals as members). A plain `.pdb`
  goes through the same code as before; a `.pdb.gz` is uncompressed in memory and fed to the same
  parser, line by line with `fgets()` semantics.
- `readPDB_cif()` feeds those same rules with the rows of `_atom_site`, in file order, as the
  fields of a PDB line: author fields, atom names aligned as the PDB format aligns them, residue
  names right-justified, TER after the polymer part of each chain and MODEL records when there
  are several models, as the wwPDB writes them. Serial numbers follow the PDB convention too
  (from 1 in each model, one number taken by each TER), because `writePDB()` writes them back.
- The mmCIF reading is in `src/libstructio` (`chacon::structio`), the only code that includes
  gemmi; it is compiled with its own flags and C++14, and its header needs nothing beyond C++98,
  so libpdb keeps the flags of each program. `chacon_add_library()` links it into every libpdb; a
  program with its own libpdb helper adds `target_link_libraries(<its libpdb> PUBLIC
  chacon::structio)`.
- Limits, reported instead of guessed: a chain ID of more than one character is an error (libpdb
  stores one character; cutting could merge chains), and residue names over 3 characters or atom
  names over 4 are cut with a warning.

Verified: for eleven wwPDB entries (4AKE, 3HSZ, 1N18, 1OEL, 1MLC, 1KX5, 1D3Z, 1CWP, 1AB3, 2LZM,
1EHZ: ligands, 30 chains, DNA, RNA, NMR ensembles of 10 and more models, alternate locations) the
whole libpdb tree read from the `.cif` (and `.cif.gz`, `.pdb.gz`) equals the one read from the
`.pdb`, floats bit for bit; `imode` gives byte-identical modes and models from the `.pdb`, `.cif`
and `.cif.gz` of 4AKE, 1N18 and 1D3Z. With the PDB path, the golden suites of ADP_EM (518 files),
FRODOCK, rcd, NMA, IMOD, IMODFIT and korpm give the same hashes as the previous chaconlib. 3J3Q
(2.4 million atoms, two-character chains) stops with the chain-ID message. PDB files with
non-standard columns (residue or atom names left-aligned, serial numbers not in the wwPDB
pattern) keep those only in PDB form: mmCIF has no columns, so a conversion gives what a standard
PDB file would.

| Kind | Date | What |
|---|---|---|
| Wording renamed | 2026-12-28 (two commits) | obscene and rude wording in identifiers, comments, debug file names and one help string. The renamed identifiers are new names; the code is otherwise unchanged |
| Commented-out code removed | 2026-12-29 | every file token-identical once comments are stripped |
| Unused variables removed | 2026-12-29 | declarations and dead assignments gcc reports |
| Type-only twins templated | 2026-12-29 | 13 pairs that differed only in an element type (and one message) became one forced-inline template each; public signatures unchanged |
| Long functions split | 2026-12-29 | `libga`: `pose()`, `standic()`, `randomizeIC()`, `quatrotate_cg()`, `clash_cg()`, `clash_cg_ibond()` into named helpers; `standic()` uses per-residue tables of the same constants |
| Long functions split | 2026-12-29 (four commits) | `libpdb`: `select_Box(Tcoor, float)` delegates to `select_Box(float*, float*)`; `getPtrAtomPropertyBFS` gives up `fill_bfs_table` and `protein_atom_factor`; `seg_props` gives up `count_mobile_dof()` and loses debug prints behind a constant-false flag; `apps/nmafit`: `main()` gives up `computeFinalCaRmsd()` and `reportFinalScore()` |
| Duplicated constant | 2026-12-29 | `fill_bfs_table` takes `BFS_VL` instead of defining its own copy of `0.02` |
| One command-line parser | 2026-12-29 | `cmdl/` and `tclap/` deleted, TCLAP 1.2.5 downloaded, `chacon::CmdLine` keeps the usage format, `-v` and the fixed program name |
| Fewer allocations in `hessianMFAx` | 2027-01-02 | `libnma`: each 6x6 `Uab` element is one block from a pool instead of 7 `malloc` calls, and a deleted column's blocks are reused. On imode with 1N18 the ~73M `malloc`/`free` calls it made (27% of the callgrind instructions) are gone, and the run is 8% faster (12% on 1oel); IMOD and IMODFIT goldens byte-identical |
| Third-party code vendored | 2027-01-02 | TCLAP and gemmi in `third_party/`, see above; TCLAP headers unchanged |
| Dead sources deleted | 2026-12-30 | see the table above |
| Accessor added | 2026-12-28 | `libfrm`: `vlDCoef::data()` returns the coefficient buffer, which `frodrug` needs to upload it. Additive |
| Compile fix, same behaviour | 2026-12-21 | `libkorp`: `icont <= 0` on a pointer became `icont == NULL`, the same test, so the file compiles with GCC 11 and later |

## Behaviour changes

These are the fixes of crashes, hangs and uninitialised memory that the owner accepted from
2026-12-23 on. chaconlib keeps no golden of its own: the new reference for each one is the
consumer's golden run, and where a fix changed an output the consumer regenerated it.

| Date | Change | Effect on output |
|---|---|---|
| 2026-12-23 | `libpdb`: `all_dihedrals()` zeroed only the chi angles each residue has in a `malloc`'ed table | `pdb --dihedral` printed heap garbage in the columns it did not fill. Defined angles unchanged |
| 2026-12-30 | `libnma`: `mb1` accumulated without being zeroed in `dydqMFAx` and `vwMFAx` | g++ started from zero by chance, icpx did not, so the Intel `imode --save_cart` wrote wrong Cartesian modes. gcc and icpx now agree to 1e-12 |
| 2026-12-30 | `libnma`: `cg_3BBR2` now stops on residues too short for the model | `imove`/`imc -m 1` crashed, `imode -m 1` wrote NaN with exit 0. Complete residues unchanged |
| 2026-12-30 | `libpdb`: names truncated to the 20-character id, `FILE_NAME` 300 to 4352; `libnma`: new `check_ncac`, called by `nmafit` with `-m 0` | long paths corrupted the heap; a ligand with atoms named N, CA or C made `cg_CA` add an empty protein that `writeMPDB` crashed on |
| 2026-12-30 | `libenergy`: `allmaps` sized by `NAAS` in `gen_allrama` | the cis-Pro slot was written past the end of a 20-entry array |
| 2026-12-30 (two commits) | `libpdb`: name ids truncated to `Tname`; the extension copy in `readPDB` bounded | stack and heap overflows on long names and on extensions of 10 characters or more |
| 2026-12-30 | `libpdb`: debug print in `pdbmatrices` removed | it read `resi` before it was assigned. Output unchanged |
| 2026-12-30 | `apps/nmafit`: the pair list is built before the Hinsen contacts loop (case 2) | the loop ran over an uninitialised count on a 1-element allocation |
| 2026-12-30 | `libpdb`: `ppimatrices` takes an optional `natoms_out` | additive; existing callers unchanged |
| 2026-12-30 | `libsas`: `index_start` allocated with `ns+1` entries | `preSAS` wrote `index_start[ns]` past a `malloc(sizeof(int)*ns+1)` |
| 2026-12-30 | `apps/` tools and `libkorp` take paths of any length; `libpdb`/`libvolume` extension copies bounded; `voltool` reads the output extension after the last dot, not the first | paths longer than the 50 to 500 character buffers overflowed them |
| 2026-12-30 | `libga`: interior Ile and Val use the Ile/Val valence angles instead of the generic CNA/NAC ones | changes the numerical output of the loop builders. rcd's golden was regenerated for it |
| 2026-12-30 | `libnma`: `hessianMCAxHD_par` fixed (box limits clamped, `isipas` reset per box, the right column loaded into `Uij[0]`, the last computed row saved, workers joined, at least one thread) | `imode --hessian 22` segfaulted, then hung and disagreed with the serial Hessian. It now matches `--hessian 2` |
| 2026-12-30 | `libvolume`: `crop()` stops with an error when no voxel is above the threshold | the corners kept their start values, dimensions went negative and clearing the volume crashed. Non-empty selections unchanged |
| 2026-12-30 | the review of the tools and file formats: `pdbtool`/`pdb2vol`/`voltool` took file names from fixed positions, so an option before them could overwrite the input; `rmsd` `-b` selected different atoms in the two structures of a Multi-PDB, `--chain` did nothing, `-r -a` printed the wrong mobile residue; `pdbtool --ms` lost its decimals and `--nma` erased the wrong segments; `pdb2vol` now reports a file it could not write; `imorph` deletes the hetero-atoms of the target. Maps larger than 2 GiB, zero start indices in CCP4, per-axis voxel sizes (CCP4, MRC, BRIX), start indices of MRC maps off the grid, long names and `uint32` data in MAT; PQR, SDF and names without extension in `libpdb`; secondary structure files read one residue late. Allocations one element short in `rama` and `sas`, the hydrogens of HIP written over HIS in `ResIni`, a long path in `swapSPmatrix`. FRODOCK clustering always sorted by correlation unless told the data were sorted | the widest single change of the period. MRC maps off the grid change their start indices. Each consumer regenerated the cases its own golden covers |
| 2026-12-30 | `libnma`: `--hessian 22 --just_matrices` wrote through an unassigned `hess_matrix` from the threads | segfault. Output now identical to `--hessian 2 --just_matrices` |
| 2026-12-30 | `libnma`: ARPACK `ncv` clamped to `N`, `exit(1)` on a negative `dsaupd` info | for `N < 100` `dsdrv1_AP_BP_W_mon` and `dsdrv1_A_B_W_mon` (`diag --eigensolver 3` and `4`) ran `dseupd` on garbage, printed inf eigenvalues and exited 0 |
| 2026-12-30 (two commits) | `libpdb`: `writeCharge`, `writeVDW` and `writeELE` delete their volume with `delete`, not `free` | alloc-dealloc mismatch (ASan, `frodockgrid -m 2`). The map written is unchanged; `writeVDW` and `writeELE` have no caller and were only compile-checked |
| 2026-12-30 | `libnma`: `vwMCA3x` gives body 1 the same atom boundary as `dydqMCA3x` | under `di2cartVW` the NH atom (PHI) and the NH,CA atoms (PSI) landed in body 2, so the V/W Cartesian modes of the N,CA,C model differed from the K-matrix path |

Two fixes were merged and then reverted, both on 2026-12-30:

| Reverted change | Why |
|---|---|
| seed the SAS rotation generator with a fixed value | no bug was ever reproduced and the change altered behaviour. `frodockgrid -m 3` run at three different seconds gives byte-identical maps and `_ASA.pdb` files with the `time(0)` seed, so there was no nondeterminism to fix |
| allocate the HIS atom table with one slot more | the overflow was real, but its cause was a typo fixed by the review fixes (`AA[HIS].atom[20]` should have been `AA[HIP]`). With that corrected, `natoms+3` is enough and the extra slot and its comment are stale. Verified clean and map-identical under AddressSanitizer |

## Bugs left in place

chaconlib has no `ISSUES.md`: a bug belongs to the program that reaches it, so it is recorded in
the `ISSUES.md` of the consumer that owns that program, and `DIVERGENCES.md` names the consumer
whenever a library file carries a known defect. Two that a reader of this tree should know are
deliberate. `libkorp/korp_io.cpp` tests `icont == NULL`, which is the test the original
`icont <= 0` actually performed; the check it was meant to be, `*icont <= 0` for an empty or
corrupt contacts file, is left unmade and recorded in Korp's `ISSUES.md` (compile fix of 2026-12-21).
`libvolume/fmod.cpp`'s `norm_threshold()` compares against `sum` where `sum0` was meant, and has
no live caller in any repository (one commented-out call in IMODFIT's `voltool`), so the verdict
in `DIVERGENCES.md` took IMODFIT's form without resolving it.

Found while removing warnings (2027-01-02) and kept, because fixing them changes results; the
code now says what it does. `libga/rcd_stuff.cpp`: a backbone clash loop has the condition
`(j = 0)`, so it never runs (`j >= 0` was probably meant). `librasp2/ec.cpp`: `(rad[i][k],
Frm[i].vdw[0])` is a comma expression, so the divisor is `Frm[i].vdw[0]` and `rad[i][k]` is
dropped (a sum, and `Frm[l]`, were probably meant; `librasp2` was deleted later the same day). `libkorp/korp_core.cpp`: the solvent
accessible surface stored in a contact passes through a `char`, so the clamp at 255 never
applied.
`libnma/libnma_move.cpp`: a fixed translational degree of freedom leaves `Ti2[axis]` as the
previous segment set it, so that segment's step is applied again (it is 0 for the first segment,
which was uninitialised before).

## How the refactor was verified

chaconlib has no `VERIFICATION.md` and no test directory: it has no program to run, so behaviour
is proven by the consumers. Three things carry it.

1. `cmake --build build --target chaconlib_check` compiles every component with the default flags.
2. The consumers' golden runs are the reference for every change here. The 2026-12-21 move was
   accepted because the FRODOCK (246 lines), IMODFIT (41 hashes), korpm (38 hashes) and rcd
   (406 hashes) runs came out unchanged when built against chaconlib instead of their own copies.
   The pin table in `REPO_DESIGN.md` records the revalidation of 2026-12-28, each repository built
   through its real pin: IMOD 47, IMODFIT 10, NMA 4, rcd 406, ADP_EM 522, Korp 12, korpm 26,
   clust 6, FRODOCK 246. All of them were rerun on 2026-12-29 from clean clones built through
   the parser change of that day and match; in IMOD the two `imorph*/run.out` match once the width of the printed times
   is normalised, since steps of 10 s or more widen that column.
3. `tools/drift_report.py` is the gate that stops the tree drifting again: run from the directory
   that holds the repositories, it exits non-zero while any C/C++ file name has copies that differ.

Not covered: a component no consumer links is only compile-checked, which is the state of
`writeVDW` and `writeELE` (fixed 2026-12-30), and the nucleotide and hetero branches of
`getPtrAtomPropertyBFS` are not reached by any golden (split 2026-12-29).

## Records elsewhere

- `REPO_DESIGN.md`: the repository layout, the placement rules, the pin table.
- `DIVERGENCES.md`: the verdict for every shared file whose copies had diverged.
- `SHARED_CODE_SURVEY.md`: the measurement that started this repository.
- `tools/drift_report.py`, `tools/check_updates.py`.
- The consumers' `ISSUES.md` and `VERIFICATION.md` hold the bug records and the golden harnesses
  that prove every change made here.

## Fresh clone check (2026-12-30)

Checked on a machine that had never held this code: a login node of the Ladon cluster,
AlmaLinux 9.9, CMake 3.31.8, g++ 11.5.0. Cloned from the public remote after the last fix of 2026-12-30, then the
quick start as this README writes it, and then the quick-start example with the binary that build
produced. Configure was given `-DCMAKE_PREFIX_PATH=<prefix>` because the node ships no development
packages for FFTW3, LAPACK/BLAS, ARPACK or NLopt; that prefix came from conda-forge, and running
the programs needed its `lib` on `LD_LIBRARY_PATH`. Result: configure and `cmake --build build --target chaconlib_check` exit 0 and compile 18 component archives. TCLAP 1.2.5 was downloaded and unpacked by `cmake/Dependencies.cmake` as documented. No program to run, so nothing beyond the compile was checked.
