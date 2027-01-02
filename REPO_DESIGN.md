# chaconlab repository design

Decided with the owner on 2026-12-21. This file records the target layout of the chaconlab
repositories and the order in which the code gets there. It is the design that
`SHARED_CODE_SURVEY.md` argued for, now with the owner's answers filled in.

## Rule that overrides everything else

This is a refactoring project. **No change may alter functionality.** Every step must leave
every program's output byte-identical on its golden harness. A step that cannot prove that
is not done. Code is moved, deduplicated and simplified; it is never "fixed" in passing.
Bugs found along the way are written down (ISSUES.md in the owning repo), not corrected.

## Placement rule (software factory)

Every library (`lib*`, plus the CLI parser) that at least one repo family uses lives in
`chaconlib`, even when only one family uses it today: it is the core that future repos of
that family are built from (owner decision, 2026-12-21). Product repos keep only their
programs (`main` and program-local code), docs, golden tests and the CMake that assembles
them. Families: NMA (IMOD, IMODFIT, NMA), FRODOCK (FRODOCK), KORP (korpm,
Korp), rcd, ADP (ADP_EM).

What makes this work:
- every chaconlib library is declared `EXCLUDE_FROM_ALL`, so a consumer builds only the
  components it links, with its own flags;
- each consumer pins its own chaconlib tag, so a change in `chacon::nma` forces no
  revalidation of FRODOCK until FRODOCK moves its pin;
- the chaconlib golden harness is split per component (ctest labels), so each component is
  proven by the programs that use it;
- chaconlib is public: it holds only libraries that a public repository uses. A future
  library used only by a private repo stays private.

## Target layout

| Repo | Role | Contents |
|---|---|---|
| `chaconlib` | software factory: every library any family uses | cross-family: `chacon::cli` (`src/cli` on top of upstream TCLAP, in `third_party/tclap`; replaces every `cmdl/` and `tclap/` copy), `chacon::tools`, `chacon::pdb`, `chacon::volume`, `chacon::energy`; NMA family: `chacon::nma`, `chacon::nmafit`; FRODOCK family: `chacon::frm`, `chacon::frodock`, `chacon::frodockcluster`, `chacon::protprot`, `chacon::sas`, `chacon::bessel`; ADP: `chacon::adp`; rcd: `chacon::ga`, `chacon::rasp`, `chacon::rasp2`; sources of the programs several repos build (`apps/`): `nmafit`, `pdb`, `rmsd`, `pdb2vol`, `voltool` |
| `IMOD` | NMA in internal coordinates (core) | `imode`, `imc`, `imove`, `imodview`, `defprot`, `ilmode`, `inma`, `confsearch` (`isearch`), and iMORPH (`imorph`, from chaconlib's `apps/nmafit`) |
| `IMODFIT` | IMOD plus volume fitting | builds `imodfit` from chaconlib's `apps/nmafit/nmafit.cpp` with `-DFITTING`; `pdb2vol` and `voltool` (`apps/`); `montool` |
| `NMA` | NMA in Cartesian coordinates, kept apart from IMOD | `nmacm`, `nmatool`, `pcatool`, `nmadl`, `nmadl0`, `diag` |
| `FRODOCK` | docking core | `frodock`, `frodockgrid`, `frodockcluster`, `frodockcheck`, `frodockview`, `frodockonstraint`, `frodrugview` |
| `korpm` | KORPM | `korpm`, `korpm_opt` |
| `Korp` | KORP | `korpe` (the energy scorer, from `sbg/src/energy`) and `korp` (the map builder, `sbg/src/korp/korp.cpp`); the rest of `sbg/src/korp` is chaconlib's `chacon::korp` |
| `rcd` | loop closure | `rcd`, `rasp` (program), `rang`. Already clean: only strictly needed changes |
| `clust` | own repo | `clust` (`EM_clust`) |
| `ADP_EM` | ADP (called `adp_lib` in the first design) | `adpem`, `adpem_opt`; `pdb2vol`, `voltool`, `pdbtool`, `rmsd` from `apps/` |
| `sbg` | removed | deleted from the workspace on 2026-12-22 after every file was found in another repo or its history (see Status); the full history stays at gitlab.com/chaconlab/sbg (c0441c1) |

Not touched: `PiFold2`, `KORP-PL`.

### Dependency direction

```mermaid
flowchart LR
  CL["chaconlib"]
  IMOD --> CL
  IMODFIT --> CL
  NMA --> CL
  FRODOCK --> CL
  korpm --> CL
  Korp --> CL
  rcd --> CL
  clust --> CL
  ADP_EM --> CL
```

Every edge is CMake `FetchContent` pinned to a tag or commit, for
example `Korp` pulling `chaconlib`. No submodules. Shared sources compile inside each consumer
with the consumer's flags, so a bad pin shows up as a failing golden run.

`libnma` and `libnmafit` live in chaconlib (`chacon::nma`, `chacon::nmafit`), and so does the
`nmafit.cpp` program source (`apps/nmafit`): IMOD compiles it as iMORPH and IMODFIT compiles it
with `-DFITTING`. No program repository fetches another one.

`nmafit.cpp` always includes `libvolume/include/floatops.h` and links `libvolume`, also in
iMORPH (morphing) mode. So IMOD links `chacon::volume` from chaconlib. It does not own any
volume code.

## Placement of the sbg-only directories

17 directories exist only in `excluded/sbg/src`. Owner-assigned:

| Directory | Destination | Reason |
|---|---|---|
| `adpem`, `adpem_opt` | `ADP_EM` (programs) + chaconlib (`chacon::adp`) | owner decision |
| `nmadl` | `NMA` | owner decision |
| `inma` | `IMOD` | header: "NMA computations in Internal Coordinates (IC)"; owner's list puts it with the internal-coordinate tools (verified 2026-12-21) |
| `korp` | `Korp` (program) + chaconlib (`chacon::korp`) | owner decision |

Evaluated by content (headers, CLI description, includes, references from other repos):

| Directory | Proposed destination | Evidence | Confidence |
|---|---|---|---|
| `nmadl0` | `NMA` | older variant of `nmadl`: same `nma.h` + `lib_pio` layout, Numerical Recipes `nrutil`, no chaconlab library deps | high |
| `diag` | `NMA` | "Generalized Eigenproblem tool", header "part of the ADP package" like `nmadl`; uses `libnma` diag/io. Includes use the pre-`include/` paths (`libnma/libnma_diag.h`), so it does not build against the current `libnma` as is | high (destination), build unverified |
| `confsearch` | `IMOD` | `isearch`, "Internal coordinates Conformational Search tool"; header copied from iMOVE; uses `libnma` (6 headers) and `libenergy` | high |
| `montool` | `IMODFIT` | takes a PDB model and a map target; uses `libnma` (Cartesian+dihedral) and `libvolume`; a `libnmadock` include is commented out | medium |
| `rasp` (program) | `rcd`; `librasp`, `librasp2` go to chaconlib ("when in doubt" rule for the program) | RASP side-chain repacking (third-party, Miao Zhichao, IBP CAS 2011; `librasp*` wrapped by Mon 2014/2018). Referenced from `rcd/src/libga/include/rcd_stuff.h` and `rcd/src/rcd/rcd.cpp`; `korpe.cpp` has the `librasp2` include commented out | medium |
| `rang` | `rcd` | "Random Angles generation": writes the Dunbrack phi/psi PDFs that `libenergy/rama.cpp` reads (comment at line 10). Kept in rcd under the "when in doubt, keep it in its repo" rule | medium |
| `clust` | own repo (owner decision) | `EM_clust`: clusters a triangular similarity matrix; depends only on `cmdl`. No repo references it | low |

## Migration order

Cheapest and least risky first. Each step is a local branch in the consumer, and the
consumer's copy is deleted in the same commit that starts linking the shared target.

0. `chaconlib/tools/drift_report.py` as the gate that stops new divergence.
1. chaconlib skeleton (CMake, exported targets) plus its own golden harness, seeded from
   FRODOCK's (301 rows) and rcd's (406 + 72 hashes).
2. `chacon::cli`: one TCLAP. Acceptance: `--help` and parse-error transcripts byte-identical
   in every consumer.
3. `chacon::tools` (libtools).
4. `chacon::volume` (libvolume) and `chacon::gausscorr` (taken in 2026-12-21 and deleted
   on 2026-12-30: no program linked it).
5. `chacon::energy` (libenergy); `korpe` into Korp.
5b. Family libraries: `chacon::nma`/`nmafit`, the FRODOCK libraries, `chacon::ga`/`rasp*`.
6. `chacon::pdb` (libpdb), file by file. Every divergence gets a written verdict and, if
   resolved rather than picked, a generated equivalence proof.
7. Split the IMOD family: IMOD gets iMORPH and its own CMake; IMODFIT becomes a thin repo
   on chaconlib. The current merged branch `IMODFIT/monorepo` is the starting material.
8. `NMA` repo from IMOD's `nmacm`/`nmatool` plus the sbg directories.
9. `Korp` (`korp` program + `chacon::korp`), rcd additions (`rasp`, `rang`), `clust` repo.
10. `ADP_EM` (done 2026-12-23).

## Settled points (2026-12-21)

- Doubt rule: when a placement is unclear, the code stays in its own repo, not in chaconlib.
- KORP: `libenergy` (with the energy model `libenergy/korpe.cpp`) and the `sbg/src/korp`
  sources except `korp.cpp` go to chaconlib. The `korpe` CLI (`sbg/src/energy`, renamed
  `korpe`) is a KORP program. It was in korpm until 2026-12-22; the owner then decided that
  korpm and Korp are sibling applications on chaconlib: any code both need goes to chaconlib
  and neither repository imports the other.
- Programs that several repositories build go to chaconlib `apps/` as sources :
  `apps/pdb` and `apps/rmsd` (korpm, IMOD, IMODFIT; Korp only `pdb`) and `apps/nmafit` (IMOD,
  IMODFIT); ADP_EM builds `pdb` and `rmsd` too. `apps/pdb2vol` is built by FRODOCK, IMODFIT
  and ADP_EM; `apps/voltool` by IMODFIT and ADP_EM. FRODOCK keeps its own, different `pdb.cpp` and `rmsd.cpp`.
- IMOD and IMODFIT are siblings on chaconlib too (owner decision, 2026-12-22). This replaces
  the earlier arrangement in which `nmafit.cpp` lived in IMOD and IMODFIT fetched IMOD.
- `inma` goes to IMOD (internal coordinates, verified from its header).
- `pcatool` goes to NMA (owner decision, 2026-12-28; it was in IMOD). Only NMA builds it, so it
  is not in chaconlib's `apps/`.
- `rasp` program and `rang` stay in rcd (doubt rule); `librasp*` go to chaconlib. (All three were
  deleted on 2027-01-02: no program ran `rasp` or linked `librasp*`.)
- `clust` gets its own repo.
- `frodrugview` stays in FRODOCK (doubt rule).
- `libfrm` goes to chaconlib (factory rule).
- IMOD is its own repo again, at the top level of chaconlab/ (moved out of `excluded/`
  with sbg, Korp, IMORPH and ilmode; `excluded/` is empty).
- `sbg/src/korp` split: `korp.cpp` and `korp_fram.h` (only the program includes it) form
  the `korp` program in Korp; `korp.h` and the rest are `chacon::korp`.

## Status (2026-12-30): published

Every consumer pins the same chaconlib commit, and each repository's `docs/REFACTOR.md` records
what that repository went through to get here.

| Pin | Consumers |
|---|---|
| `b50a8ba` | ADP_EM, clust, FRODOCK, FRODOCK_tools, IMOD, IMODFIT, Korp, korpm, NMA, rcd |

`b50a8ba` is the single commit left by the history squash of 2027-01-01, so the pins described
below are no longer in git and are identified by content. The code of `b50a8ba` is that of the last
pin before the squash; the commits after that pin changed only documentation and removed the
dangling `includes/libgausscorr` link.

The pins before it, oldest first, all on 2026-12-30:
the first initialises a mass in `dydqMFAx` and `vwMFAx`; only IMOD programs call them.
The next makes `cg_3BBR2` stop on residues too short for the C5 model; only IMOD, IMODFIT and NMA call it.
The next fixes a heap overflow in libpdb with long file paths and two crashes of the CA model (`cg_CA`).
The next removes the path length limits of the tools in `apps/` and of libkorp, and an overflow with file extensions of 10 characters or more.
The next removes sources and headers that no program links or includes, among them `libgausscorr`.
The next fixes the errors found in the review of the tools and file formats (listed in
`docs/REFACTOR.md`); MRC maps off the grid change their start indices.
The last pins fix the `--hessian 22 --just_matrices` segfault and the threaded CA Hessian, make
`crop()` stop when no voxel is above the threshold, clamp ARPACK's `ncv` to N and stop on `dsaupd`
errors, free the volumes of `writeCharge`, `writeVDW` and `writeELE` with `delete`, match the
`vwMCA3x` body boundary to `dydqMCA3x`, and use the Ile/Val valence angles for interior Ile and Val
residues. Two reverts close the series (the fixed SAS seed and the HIS atom table), after the
regenerated references showed no nondeterminism to fix and the typo was already gone.

Every golden was rerun on 2026-12-29 from clean clones built through the pin and matches; in IMOD
the two `imorph*/run.out` match once the width of the printed times is normalised (steps of 10 s or
more widen that column). The previous common pin was the wording cleanup of 2026-12-28.

On 2026-12-30 the nine public repositories were cloned fresh on a machine that had never held them
(AlmaLinux 9.9, CMake 3.31.8, g++ 11.5) and built with the quick start of their README, and the
quick-start example of each ran against the freshly built binary. The first check found the two
programs of FRODOCK that linked `-static` failing without `glibc-static`; after the `libc.a`
detection landed in FRODOCK (2026-12-31) the check was repeated and every public
repository builds and runs its example on that node. The result per repository is in each
repository's `docs/REFACTOR.md`.

All consumers share one pin since the cleanup of obscene wording in names and comments (the
identifiers renamed there are new names, the code is otherwise unchanged). Before that the consumers had four different pins: the `libkorp` compile fix of 2026-12-21
(NMA, rcd, clust), the `all_dihedrals` fix of 2026-12-23 (FRODOCK, Korp, korpm), the `voltool` move
of 2026-12-28 (ADP_EM, IMODFIT) and the `apps/` sources of 2026-12-22 (IMOD). Each added to the
one before it: `apps/`, `libadp` and small headers, and `libkorp`'s progress bar moved to
`libtools`; the `all_dihedrals` fix zeroes the chi columns of `pdb --dihedral` that were
uninitialised; the `voltool` move adds `apps/voltool`; and a commit of 2026-12-28 adds
`vlDCoef::data()` to libfrm.

| Repo | Branch | Golden now | Verification |
|---|---|---|---|
| chaconlib | `main` | - | `chaconlib_check` compiles every component |
| rcd | `main` | 406, plus 72 with the KORP potential | `rasp`, `rang` optional (`RCD_BUILD_EXTRA_TOOLS`) |
| korpm | `main` | 28 hashes, 13 cases | `korpe` and its data moved to Korp (2026-12-22); the maps are git-LFS objects |
| FRODOCK | `main` (`cleanup` was force-pushed onto it 2026-12-31) | 246 compared of 301 recorded | `frodockgrid` and `frodockonstraints` link `-static` only when `libc.a` is present (since 2026-12-31); install `glibc-static` (RHEL-family) to keep the old static link |
| IMOD | `main` (ilmode merged in) | 103 outputs (`imod` 19, `imodVW` 56, `imorphCA` 4, `imorphHA` 4, `ilmode` 20) | `inma`, `isearch` build |
| IMODFIT | `main` | 10 hashes (imodfit from `apps/nmafit`) | `voltool` from `apps/voltool`, identical to the previous binary; `montool` builds |
| NMA | `main` (private repo, remote since 2026-12-31) | 4 hashes (`nmacm`) | `nmatool`, `pcatool` (moved from IMOD 2026-12-28), `diag`, `nmadl`, `nmadl0` build |
| Korp | `main` | 12 hashes (`korpe`, moved from korpm unchanged) | `korp` builds, matches an sbg-source build up to a pre-existing crash (ISSUES.md) |
| clust | `main` (public repo, remote since 2026-12-31) | 6 hashes, from a build of the sbg source | `tests/check.sh` |
| ADP_EM | `main` (`cleanup` was force-pushed onto it 2026-12-31) | 518 with gcc and 518 with icpx | `adpem`, `adpem_opt`, `pdb2vol`; 360 recorded from the sbg sources, the rest added or unmasked with the fixes of 2026-12-23; `voltool` (GCC only) builds, not covered by the golden |
| DALAI-GA | `main` | 100 files, 7 cases | no chaconlib: its own `src/` modules and CMake; bugs fixed on 2026-12-28, references renewed |

The 61 hashes of the former merged IMOD/IMODFIT suite are split 47 + 10 + 4 across IMOD,
IMODFIT and NMA, each unchanged.

Not done, by the doubt rule or pending:
- sbg removed (2026-12-22). Every sbg file is in another repo or in its history, except:
  the `*.mon` driver scripts for the Eclipse makefiles (replaced by CMake), `nmadl/lib_pio.c`
  (all 7 functions are inside `nmadl.cpp`), and the 2020 `libfrodockcluster/frodockcluster.cpp`,
  an older ramp-clustering variant that FRODOCK's 2024 version supersedes.
- FRODOCK's `pdb.cpp` and `rmsd.cpp` differ from chaconlib's `apps/`, so they stay in FRODOCK.
- `IMORPH/` was deleted on 2026-12-22 (owner decision; its 29 commits were in IMOD's history until the squash of 2027-01-01).
  `ilmode/` (old standalone repo, integrated into IMOD) is kept, also by owner decision.
