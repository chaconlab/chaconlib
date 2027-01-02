# Verdicts on the copies that had diverged

When the shared sources moved into chaconlib (2026-12-21), every file whose copies
differed between the active consumers (FRODOCK, IMODFIT, korpm, rcd) got one verdict.
The rule: no consumer's output may change. Each verdict is backed by the consumers'
golden runs (FRODOCK 246 lines, IMODFIT 41 hashes, korpm 38 hashes, rcd 406 hashes),
built against chaconlib and compared with the same build of the pre-migration tree.

Copies in IMORPH, ilmode and sbg were not candidates: IMORPH and ilmode were already
merged into IMODFIT, and sbg is a frozen reference.

## libtools

| File | Copies | Chosen | Why |
|---|---|---|---|
| `Io.cpp` | FRODOCK / all others | all others | `%lu` for `strlen()` instead of `%d` (undefined behaviour); only in a debug `printf` |
| `Memstuff.cpp` | FRODOCK / all others | all others | `fprintf(stderr,"%s\n",info)` instead of `fprintf(stderr,info)` (format-string bug). Only reached when an allocation fails; the message gains a trailing newline in FRODOCK |
| `include/Memstuff.h` | FRODOCK / all others | all others | `(char *)"No info"` cast; no behaviour change |

## libpdb

Every difference was one repo's memory fix missing from another. The chaconlib copy is
the union of the fixes.

| File | Copies | Chosen | Why |
|---|---|---|---|
| `Condition.cpp` | FRODOCK+rcd / IMODFIT / korpm | FRODOCK+rcd plus IMODFIT's destructor | FRODOCK/rcd: the five `isValid*` interval tests in one `in_interval()` (proven equivalent on 10600 triples, see FRODOCK history). IMODFIT: `delete list[i]` instead of `free()` on objects made with `new` |
| `MacroInfo.cpp` | IMODFIT / others | others | others free `conds` (`delete(conds)`), IMODFIT leaked it |
| `MacroV.cpp` | IMODFIT / others | IMODFIT | `delete pdb2` instead of `free()` on an object made with `new` |
| `residue.cpp` | IMODFIT / others | IMODFIT | returns heap arrays instead of pointers to stack arrays that died on return |
| `ResIni.cpp`, `include/ResIni.h` | IMODFIT / others | others (rcd) | two fixes of one overflow: 5-character hydrogen names (`" H2  "`) in a 5-byte `atom_name`. rcd/korpm/FRODOCK widened `atom_name` to 6 bytes and kept the names; IMODFIT truncated the names to 4 characters. Widening keeps the strings the code always compared against; IMODFIT's golden is unchanged with it |
| `include/Atomo.h` | four variants | IMODFIT | comments only, plus `const char s2[3]` in a constructor parameter (an array parameter is a pointer either way) |

## libvolume

| File | Copies | Chosen | Why |
|---|---|---|---|
| `fkernel.cpp` | IMODFIT / others | IMODFIT | `%lu` for `voxelCount()` in three error messages |
| `fmod.cpp` | IMODFIT / others | IMODFIT | `norm_threshold()` compared with `sum` before it was set; IMODFIT uses `sum0`. The function has no live caller in any repo (one commented-out call in IMODFIT's voltool) |

## Command-line parsers

**Since 2026-12-29 there is one parser.** `cmdl/` turned out to be TCLAP 1.0.5 (2005) with a
small patch, and `tclap/` was identical to the 1.2.5 release, not 1.4. Both copies were removed:
TCLAP is used unmodified (in `third_party/tclap` since 2027-01-02, downloaded at configure
time before that) and `src/cli/CmdLine.h` keeps the patch
as a derived class. It was 1.2.5 until 2027-01-02 and is 1.6.0 (the newest release, C++20) since
then; every program is compiled as C++20 because of it. The wrapper rebuilds the 1.2.5 usage
layout (brackets around optional arguments, `<type>` for positional ones, the old line
wrapping), so `--help`, `-v` and exit statuses are unchanged apart from what follows.

- Every program prints a fixed name, not `argv[0]`: `frodockgrid  version: 2.1` instead of
  `/path/to/bin/frodockgrid_gcc  version: 2.1`, and every one has a description and a version
  (`chacon::CmdLine(name, description, version)`; an empty name or version stops the program).
- A missing argument gives "Required argument missing: pdb" instead of "One or more required
  arguments missing!".
- Programs that used plain TCLAP (`adpem_opt`, `frodock_opt`, `frodock_sco`, `korpm`, `rmsd`)
  now have the common layout: required arguments first, `-v` as well as `--version`.
- `inma`, `nmadl` and `nmadl0` read their positional arguments with TCLAP (same order, same
  meaning) and so have `--help` and `--version` too.

The rest of this section is the earlier state.


Two different parsers, kept as two components, each with one copy:

- `cmdl/` — the lab's long-standing TCLAP fork. Identical in all four repos except
  `Visitor.h` and `CmdLineOutput.h`, where IMODFIT added virtual destructors (`CmdLine`
  deletes through base pointers). Chosen: IMODFIT.
- `tclap/` — upstream TCLAP 1.4 (used by korpm, and by IMODFIT's rmsd). IMODFIT and korpm
  had the same copy; chosen. FRODOCK carried an older TCLAP 1.2 under `src/tclap/` that no
  FRODOCK source includes; it was dropped.

## Single-consumer libraries

`libenergy` (korpm = rcd, byte-identical), `libgausscorr` (FRODOCK = IMODFIT),
`libnma`, `libnmafit` (IMODFIT), `libfrm`, `libfrodock`, `libfrodockcluster`, `libprotprot`,
`libsas`, `libbessel` (FRODOCK), `libga` (rcd) were taken from that consumer as they were.
`librasp`, `librasp2` (deleted 2027-01-02, unused) and `libkorp` came from the frozen sbg tree; `libkorp` is
`sbg/src/korp` without `korp.cpp` and `korp_fram.h`, which form the `korp` program.

`libgausscorr` is on that list because it was taken in on 2026-12-21 as the verdicts above were
written. No program linked it, and a commit of 2026-12-30 deleted it along with the
`chacon::gausscorr` target.

## libkorp: one build fix, behaviour unchanged

`korp_io.cpp` (`readContactsHeader`, twice) tested `if(icont <= 0)`, where `icont` is
the `long *` the count is read into: an ordered comparison of a pointer with zero, which
the old compilers accepted (with `-fpermissive`) and GCC 11 and later reject even then.
For a pointer, `p <= 0` holds only for a null pointer, so it is now written
`if(icont == NULL)`, the same test. The intended check (`*icont <= 0`, an empty or
corrupt contacts file) is a bug recorded in Korp's ISSUES.md, not fixed here.

The Gaussian mixture (GMM) code of libkorp, and the Armadillo dependency with it, was removed on
2027-01-02.

## Code found again when ADP_EM joined (2026-12-23)

Copies that a token comparison of every function showed to be the same:

- `split()`: four identical copies (`adpem_opt`, `voltool`, `frodockcheck`,
  `frodockonstraints`), now `libtools/include/split.h`.
- `indicator()`: `adpem`'s copy was identical to the two of `libkorp` (`int` and `long`), now
  `libtools/include/indicator.h`. The `int` version calls the `long` one; both convert to
  `float` first, so the text is the same. `libenergy/korpe.cpp` keeps its own: it has three
  arguments and prints "Finished!" instead of "Finish!".
- `pdb2vol.cpp`: byte-identical in FRODOCK and IMODFIT, now `apps/pdb2vol`.

`libadp` joins `adpem`'s `opt.h` with the scoring functions of `adpem_opt`. Both programs used
the names `fdata`, `CC` and `LCC` for different things, so they are now `adp_fit`/`fit_CC`/
`fit_LCC` (one structure, maximised) and `adp_multifit`/`multifit_CC`/`multifit_LCC` (several,
minimised). They are not merged: the shift is in voxels in the first and in Angstrom in the
second, and the fixed structures enter at different steps. The part that was the same, the
correlation over the occupied voxels, is written once. The rotation object that `adpem_opt`
allocated and never freed on every evaluation is now a local variable.
