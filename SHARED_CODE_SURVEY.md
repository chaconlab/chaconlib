# Shared code across the chaconlab repositories

Four programs — rcd, FRODOCK, IMODFIT and korpm — each carry a copy of the same code base.
137 C/C++ source files exist in two or more of them under the same file name. 97 are still
byte-identical in every copy. 40 have copies that differ, and no build, test or review step says
so. 19 of those 40 are names a single repo uses for two *different* files, so their line counts mix
cross-repo drift with same-repo variants; `korpe.cpp` is the extreme case, where the entire
difference is a filename collision (see section 3).

This document records the measurement, the drift, and a proposal for a shared base that would
end it. It is the written form of the argument, not a decision: nothing here has been agreed
with the other repo owners.

Measured 2026-12-17 over the five CMake C/C++ trees under `chaconlab/` (641 source files), on
the refactor branches `refactor/rcd-solid` and `refactor/frodock-function` where those exist.
Both branches are local and unmerged.

---

## 1. What was measured

Every `.cpp`, `.h`, `.c`, `.hpp` and `.cc` file in each repo was hashed (SHA-256) and grouped
two ways: by content, and by file name. Grouping by name matters because korpm keeps the same
libraries under `sbg/src/…` while the others use `src/…`, so a path-level comparison
understates the overlap by most of korpm.

| Repo | C/C++ files | shared with another repo | of those, diverged |
|---|---|---|---|
| korpm | 114 | 92 (81%) | 38 |
| IMODFIT | 178 | 124 (70%) | 39 |
| FRODOCK | 188 | 126 (67%) | 39 |
| rcd | 149 | 112 (75%) | 30 |
| DALAI-GA | 12 | 0 | 0 |

DALAI-GA's C sources share nothing with the others and are excluded from the rest of this
document.

Two numbers to hold onto:

- **1.77 MB** — one copy of `libpdb`, which four programs each ship.
- **67–81%** — the share of each repo that is code another repo also has.

## 2. Where the copies live

Grouped by logical library rather than by path. `Diverged` counts files whose copies differ
between at least two repos.

| Library | Files | Diverged | Size of one copy | Consumers |
|---|---|---|---|---|
| libpdb | 44 | 7 | 40.3 KB | FRODOCK, IMODFIT, korpm, rcd |
| libvolume | 41 | 2 | 15.9 KB | FRODOCK, IMODFIT, rcd |
| cmdl (TCLAP) | 17 | 17 | 7.7 KB | FRODOCK, IMODFIT, korpm, rcd |
| tclap | 8 | 7 | 3.8 KB | FRODOCK, IMODFIT, korpm |
| libenergy | 11 | 0 | 28.1 KB | korpm, rcd |
| libtools | 8 | 4 | 12.6 KB | FRODOCK, IMODFIT, korpm, rcd |
| libgausscorr | 3 | 0 | 11.2 KB | FRODOCK, IMODFIT |
| pdb | 1 | 1 | 14.2 KB | FRODOCK, IMODFIT, korpm |
| rmsd | 1 | 1 | 26.1 KB | FRODOCK, IMODFIT, korpm |
| pdb2vol | 1 | 0 | 7.9 KB | FRODOCK, IMODFIT |
| (headers) | 2 | 0 | 17.1 KB | FRODOCK, korpm |

Read it as a migration map:

- **libpdb** is the prize and the risk: 44 files, 1.77 MB, four consumers, 7 files that already
  disagree.
- **tclap** is 25 files of third-party code counted as ours, 24 of them diverged because each
  repo patched its own copy.
- **libenergy** is 11 files, two consumers, all of them identical: the easiest real win. The
  `korpe.cpp` name collision in korpm (library vs CLI tool) is a documentation case, not a
  divergence.

## 3. The drift list

Every name whose copies differ, worst first, excluding `korpe.cpp` — the one name whose whole
difference is a collision, described after the table. `Max diff` is the number of added or
removed lines between the two most different copies, and `Worst pair` names them. A non-zero
difference means two programs run different code under one name, with nothing recording which
copy is correct.

| File | Library | Max diff | Worst pair | Consumers |
|---|---|---|---|---|
| `ValueArg.h` | cmdl (TCLAP) | 764 lines | FRODOCK/src/cmdl/ValueArg.h vs IMODFIT/src/tclap/ValueArg.h | FRODOCK, IMODFIT, korpm, rcd |

| `MultiArg.h` | cmdl (TCLAP) | 615 lines | FRODOCK/src/cmdl/MultiArg.h vs IMODFIT/src/tclap/MultiArg.h | FRODOCK, IMODFIT, korpm, rcd |
| `rmsd.cpp` | rmsd | 509 lines | FRODOCK/src/rmsd/rmsd.cpp vs IMODFIT/src/rmsd/rmsd.cpp | FRODOCK, IMODFIT, korpm |
| `CmdLine.h` | cmdl (TCLAP) | 458 lines | FRODOCK/src/cmdl/CmdLine.h vs IMODFIT/src/tclap/CmdLine.h | FRODOCK, IMODFIT, korpm, rcd |
| `SwitchArg.h` | cmdl (TCLAP) | 395 lines | FRODOCK/src/tclap/SwitchArg.h vs IMODFIT/src/tclap/SwitchArg.h | FRODOCK, IMODFIT, korpm, rcd |
| `StdOutput.h` | cmdl (TCLAP) | 367 lines | FRODOCK/src/cmdl/StdOutput.h vs IMODFIT/src/tclap/StdOutput.h | FRODOCK, IMODFIT, korpm, rcd |
| `Arg.h` | cmdl (TCLAP) | 238 lines | FRODOCK/src/tclap/Arg.h vs IMODFIT/src/cmdl/Arg.h | FRODOCK, IMODFIT, korpm, rcd |
| `DocBookOutput.h` | cmdl (TCLAP) | 203 lines | FRODOCK/src/cmdl/DocBookOutput.h vs IMODFIT/src/tclap/DocBookOutput.h | FRODOCK, IMODFIT, korpm, rcd |
| `timer.h` | libtools | 165 lines | FRODOCK/src/libsas/include/timer.h vs rcd/src/libga/include/timer.h | FRODOCK, IMODFIT, korpm, rcd |
| `Condition.cpp` | libpdb | 161 lines | FRODOCK/src/libpdb/Condition.cpp vs IMODFIT/src/libpdb/Condition.cpp | FRODOCK, IMODFIT, korpm, rcd |
| `StandardTraits.h` | tclap | 153 lines | FRODOCK/src/tclap/StandardTraits.h vs IMODFIT/src/tclap/StandardTraits.h | FRODOCK, IMODFIT, korpm |
| `UnlabeledValueArg.h` | cmdl (TCLAP) | 126 lines | FRODOCK/src/cmdl/UnlabeledValueArg.h vs IMODFIT/src/tclap/UnlabeledValueArg.h | FRODOCK, IMODFIT, korpm, rcd |
| `UnlabeledMultiArg.h` | cmdl (TCLAP) | 125 lines | IMODFIT/src/tclap/UnlabeledMultiArg.h vs korpm/sbg/src/cmdl/UnlabeledMultiArg.h | FRODOCK, IMODFIT, korpm, rcd |
| `XorHandler.h` | cmdl (TCLAP) | 83 lines | FRODOCK/src/cmdl/XorHandler.h vs IMODFIT/src/tclap/XorHandler.h | FRODOCK, IMODFIT, korpm, rcd |
| `ArgTraits.h` | tclap | 44 lines | FRODOCK/src/tclap/ArgTraits.h vs IMODFIT/src/tclap/ArgTraits.h | FRODOCK, IMODFIT, korpm |
| `pdb.cpp` | pdb | 43 lines | FRODOCK/src/pdb/pdb.cpp vs IMODFIT/src/pdb/pdb.cpp | FRODOCK, IMODFIT, korpm |
| `ArgException.h` | cmdl (TCLAP) | 29 lines | FRODOCK/src/cmdl/ArgException.h vs IMODFIT/src/tclap/ArgException.h | FRODOCK, IMODFIT, korpm, rcd |
| `CmdLineInterface.h` | cmdl (TCLAP) | 28 lines | FRODOCK/src/cmdl/CmdLineInterface.h vs IMODFIT/src/tclap/CmdLineInterface.h | FRODOCK, IMODFIT, korpm, rcd |
| `VersionVisitor.h` | cmdl (TCLAP) | 23 lines | FRODOCK/src/tclap/VersionVisitor.h vs IMODFIT/src/cmdl/VersionVisitor.h | FRODOCK, IMODFIT, korpm, rcd |
| `HelpVisitor.h` | cmdl (TCLAP) | 19 lines | FRODOCK/src/cmdl/HelpVisitor.h vs IMODFIT/src/tclap/HelpVisitor.h | FRODOCK, IMODFIT, korpm, rcd |
| `ValuesConstraint.h` | tclap | 15 lines | FRODOCK/src/tclap/ValuesConstraint.h vs IMODFIT/src/tclap/ValuesConstraint.h | FRODOCK, IMODFIT, korpm |
| `Visitor.h` | cmdl (TCLAP) | 15 lines | FRODOCK/src/cmdl/Visitor.h vs IMODFIT/src/tclap/Visitor.h | FRODOCK, IMODFIT, korpm, rcd |
| `CmdLineOutput.h` | cmdl (TCLAP) | 11 lines | FRODOCK/src/cmdl/CmdLineOutput.h vs IMODFIT/src/tclap/CmdLineOutput.h | FRODOCK, IMODFIT, korpm, rcd |
| `Constraint.h` | tclap | 10 lines | FRODOCK/src/tclap/Constraint.h vs IMODFIT/src/tclap/Constraint.h | FRODOCK, IMODFIT, korpm |
| `IgnoreRestVisitor.h` | cmdl (TCLAP) | 10 lines | FRODOCK/src/cmdl/IgnoreRestVisitor.h vs IMODFIT/src/tclap/IgnoreRestVisitor.h | FRODOCK, IMODFIT, korpm, rcd |
| `ResIni.cpp` | libpdb | 10 lines | FRODOCK/src/libpdb/ResIni.cpp vs IMODFIT/src/libpdb/ResIni.cpp | FRODOCK, IMODFIT, korpm, rcd |
| `MultiSwitchArg.h` | tclap | 9 lines | FRODOCK/src/tclap/MultiSwitchArg.h vs IMODFIT/src/tclap/MultiSwitchArg.h | FRODOCK, IMODFIT, korpm |
| `fkernel.cpp` | libvolume | 6 lines | FRODOCK/src/libvolume/fkernel.cpp vs IMODFIT/src/libvolume/fkernel.cpp | FRODOCK, IMODFIT, rcd |
| `ZshCompletionOutput.h` | tclap | 5 lines | FRODOCK/src/tclap/ZshCompletionOutput.h vs IMODFIT/src/tclap/ZshCompletionOutput.h | FRODOCK, IMODFIT, korpm |
| `Atomo.h` | libpdb | 4 lines | FRODOCK/src/libpdb/include/Atomo.h vs IMODFIT/src/libpdb/include/Atomo.h | FRODOCK, IMODFIT, korpm, rcd |
| `Io.cpp` | libtools | 4 lines | FRODOCK/src/libtools/Io.cpp vs IMODFIT/src/libtools/Io.cpp | FRODOCK, IMODFIT, korpm, rcd |
| `residue.cpp` | libpdb | 3 lines | FRODOCK/src/libpdb/residue.cpp vs IMODFIT/src/libpdb/residue.cpp | FRODOCK, IMODFIT, korpm, rcd |
| `MacroV.cpp` | libpdb | 2 lines | FRODOCK/src/libpdb/MacroV.cpp vs IMODFIT/src/libpdb/MacroV.cpp | FRODOCK, IMODFIT, korpm, rcd |
| `Memstuff.cpp` | libtools | 2 lines | FRODOCK/src/libtools/Memstuff.cpp vs IMODFIT/src/libtools/Memstuff.cpp | FRODOCK, IMODFIT, korpm, rcd |
| `Memstuff.h` | libtools | 2 lines | FRODOCK/src/libtools/include/Memstuff.h vs IMODFIT/src/libtools/include/Memstuff.h | FRODOCK, IMODFIT, korpm, rcd |
| `OptionalUnlabeledTracker.h` | tclap | 2 lines | FRODOCK/src/tclap/OptionalUnlabeledTracker.h vs IMODFIT/src/tclap/OptionalUnlabeledTracker.h | FRODOCK, IMODFIT, korpm |
| `ResIni.h` | libpdb | 2 lines | FRODOCK/src/libpdb/include/ResIni.h vs IMODFIT/src/libpdb/include/ResIni.h | FRODOCK, IMODFIT, korpm, rcd |
| `fmod.cpp` | libvolume | 2 lines | FRODOCK/src/libvolume/fmod.cpp vs IMODFIT/src/libvolume/fmod.cpp | FRODOCK, IMODFIT |
| `MacroInfo.cpp` | libpdb | 1 line | FRODOCK/src/libpdb/MacroInfo.cpp vs IMODFIT/src/libpdb/MacroInfo.cpp | FRODOCK, IMODFIT, korpm, rcd |

The worst case is in a file nobody owns: `ValueArg.h`, 764 differing lines of TCLAP between
IMODFIT and rcd. The second-worst surprise is also a measurement trap, not a divergence:
`korpe.cpp` appears three times in two repos with a maximum difference of 6922 lines, but korpm
carries two *different* programs under that name. `sbg/src/libenergy/korpe.cpp` is the library, and it is
byte-identical to rcd's copy. `sbg/src/energy/korpe.cpp` is a standalone CLI tool with its own
`main()`, built as the `korpe` executable behind `KORPM_BUILD_KORPE`; 205 of its 3364 lines match
either library file and it shares no function name with them (20 top-level definitions against 51). The drift report flags the name, which is
the right behaviour for a CI check, but a comparison of the same role — the two library files, both
sha256 `53d6888f…` — agrees to the byte.

The same trap recurs, more mildly, in 18 other names: FRODOCK, IMODFIT and korpm each carry two
TCLAP trees (`src/cmdl/` and `src/tclap/`) whose copies differ from one another, and rcd keeps both
`libtools/include/timer.h` and `libga/include/timer.h` while FRODOCK keeps `libtools/` and `libsas/`
versions. Those 19 names in total are cases where one repo uses one basename for two files, so
`Max diff` there mixes cross-repo drift with same-repo variants. The remaining 21 names are plain
drift. Picking one copy of a name per repo hides both traps, which is why the
drift report compares every copy of every path and this document records what each hit is.

One divergence is already resolved and is the model for the rest. FRODOCK collapsed the five
`Condition::isValid*` tests into one `in_interval()` helper; rcd ported the same change to its
own copy, restoring byte identity between the two trees. Equivalence was proven by a generated
harness that read the five original bodies out of the pre-change file and the new body out of
the post-change file and compared them over 10600 `(low, high, pos)` triples: zero mismatches.
That is the standard for each of the remaining divergences — prove it, do not pick a winner.

## 4. What a shared base looks like

One repository, `chaconlib`, exporting namespaced CMake targets. Only code that is genuinely
shared moves; each program keeps its own logic at home.

```mermaid
flowchart LR
  subgraph shared["chaconlib (tagged, one golden harness)"]
    P["chacon::pdb"]
    V["chacon::volume"]
    T["chacon::tools"]
    E["chacon::energy"]
    C["chacon::cli (vendored TCLAP)"]
  end
  R["rcd"] --> E
  R --> P
  F["FRODOCK"] --> P
  F --> V
  I["IMODFIT"] --> P
  I --> V
  K["korpm"] --> E
  K --> P
  R --> T
  F --> T
  I --> T
  K --> T
  R --> C
  F --> C
  I --> C
  K --> C
```

**Consumed by `FetchContent`, pinned to a tag.** All five trees are CMake already, so no new
build system enters the picture. Building the shared sources inside each consumer keeps
compiler flags, sanitiser settings and defines such as `-DVOLUME_INCLUDED` per consumer, which
matters because FRODOCK already carries address-sanitiser mismatches across its shared
libraries. The Korp carve-out under `chaconlab/excluded/` already pulls korpm through
`FetchContent`, so the pattern exists in the family.

**Not submodules.** A submodule lets a consumer sit on a stale pin and still build. A pinned
`FetchContent` build recompiles the shared sources against that consumer's own flags every
time, so a bad pin surfaces as a failing golden run in that consumer instead of as a silent
difference between two programs.

**What stays home.** `libga` (rcd); `libfrm`, `libprotprot`, `libsas` (FRODOCK); `libnma`,
`libnmafit` (IMODFIT); the `korpm` and `korpm_opt` programs; every program directory. They are
not shared, and moving them buys a dependency and nothing else.

## 5. Migration order

Cheapest and least dangerous first. Each step is one pull request per consumer, and the
consumer's copy is deleted in the same commit that starts linking the shared target.

1. **Stop calling TCLAP ours.** 25 distinct files across `cmdl/` and `tclap/`, third-party, 24
   of them diverged by local patches. Vendor one copy at a stated upstream version, re-apply the patches as a
   named series, drop the per-repo directories.
   *Acceptance:* every consumer's `--help` and parse-error transcripts byte-identical. FRODOCK's
   gate already pins `argv[0]`-sensitive transcripts, so it catches a rewrap.
2. **`libtools` — 8 files, 99 KB, 4 diverged.** Small enough to settle in one sitting; the four
   (`Io.cpp`, `Memstuff.cpp`, `include/Memstuff.h`, and `timer.h` once its two rcd copies are reconciled)
   each need a one-line verdict.
   *Acceptance:* FRODOCK 301 rows, rcd 406 + 72 hashes, IMODFIT and korpm gates green.
3. **`libvolume` — 41 files, 650 KB, 2 diverged.** 39 of 41 already identical. The two that
   differ (`fkernel.cpp`, `fmod.cpp`) decide whether the shared target needs a compile-time
   option or a superset.
   *Acceptance:* FRODOCK's `grid_modes` and `pdb2vol` cases, plus rcd's map-dump cases.
4. **`libenergy` — 11 files, 309 KB, zero divergence, two consumers.** The easiest real win:
   every file is already byte-identical between rcd and korpm, including the 147 KB energy model
   `korpe.cpp` itself. The `korpe` CLI tool in korpm's `energy/` directory is a separate program
   that shares the library's filename; it stays home.
   *Acceptance:* rcd's `-e 1` and `-e 5` cases, korpm's own golden set.
5. **`libpdb` — 44 files, 1.77 MB, 7 diverged, four consumers.** Last, and file by file rather
   than directory by directory.
   *Acceptance:* every consumer's gate green on the same commit, plus a generated equivalence
   proof for any divergence resolved rather than picked.

## 6. Three conditions, or it drifts again

1. **The shared repo owns a golden harness.** Without one, a change there is unprovable and
   every consumer re-verifies by hand, which is exactly how the copies drifted. Seed it from
   FRODOCK's gate (301 rows across five programs, with negative controls proving that a
   one-byte output change fails) and rcd's (406 + 72 hashes, MPI and Intel flavours, the clock
   pinned by a `time()` shim).
2. **Delete the copy in the same commit.** A leftover copy is a fork with a countdown on it.
   The consumer links `chacon::pdb` or it links nothing.
3. **Every divergence gets a written verdict** — superset, fork with a stated reason, or stays
   local. IMODFIT's `Condition.cpp` had already diverged before either refactor touched it, and
   nobody recorded whether that was a fix or an accident. That is the failure mode this whole
   exercise exists to end.

## 7. Step 0, if the base is not happening yet

`tools/drift_report.py` in this repository prints one line per shared file whose copies differ,
and exits non-zero when there is at least one. It changes no build, stops new divergence from
appearing silently, and produces the list of which of the 40 flagged names are deliberate before
anyone designs an API.

```console
$ python3 tools/drift_report.py
DRIFT Arg.h                      7 copies  FRODOCK, IMODFIT, korpm, rcd
...
137 shared names, 40 with at least two copies
```

Today it reports 40 names: 21 of them are unambiguous drift, and 19 share a basename between two
different files inside one repo, so those 19 mean "look here", not "reconcile this". The 21 going to
zero is the migration's real progress bar, and the check keeps working after the shared base
exists.

## Appendix: reproducing the numbers

Run from `chaconlab/`:

```console
$ python3 tools/drift_report.py --all      # every shared file, identical and diverged
```

or inline, to see the grouping the tables above use:

```python
# every copy of every path: several repos keep the same base name twice, so a dict that
# keeps one hash per (name, repo) would depend on walk order
import hashlib, os, collections
REPOS = ['FRODOCK', 'IMODFIT', 'rcd', 'korpm']
EXT = ('.cpp', '.h', '.c', '.hpp', '.cc')
by = collections.defaultdict(lambda: collections.defaultdict(list))
for r in REPOS:
    for dp, dn, fn in os.walk(r):
        if '.git' in dp:
            continue
        for f in fn:
            if f.endswith(EXT):
                b = open(os.path.join(dp, f), 'rb').read()
                by[f][r].append(hashlib.sha256(b).hexdigest())
shared = {f: v for f, v in by.items() if len(v) > 1}
diverged = {f for f, v in shared.items() if len({h for hs in v.values() for h in hs}) > 1}
print(len(shared), 'shared,', len(diverged), 'diverged')
```

The interactive version of this document, with the full 137-row table and the per-library
chart, is `SHARED_CODE_SURVEY.html` in the same directory.
