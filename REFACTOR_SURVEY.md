# RCD refactor survey (2026-12-10)

Survey only. No source was changed. Baseline: branch `cmake`, as of 2026-12-04.

Methods:

* Warnings: every TU of `src/rcd`, `src/libga` and `src/libenergy` compiled out of tree from
  `compile_commands.json` with `-Wall -Wextra` (minus unused-parameter, sign-compare, write-strings,
  misleading-indentation, unused-variable).
* Reachability: every TU compiled at `-O0 -ffunction-sections`, linked with
  `-Wl,--gc-sections,--print-gc-sections`. A function listed as unreachable is never referenced from
  `main()` in the **serial gcc** build. MPI and Intel builds were not analysed this way.
* Manual reading of `main()` in `src/rcd/rcd.cpp`.

## 1. Size and shape

| Item | Value |
|------|-------|
| `src/rcd/rcd.cpp` | 7560 lines; `main()` spans 173-7206 (about 7030 lines) |
| Locals declared at the top of `main()` (180-318) | about 118 statements |
| File-scope globals before `main()` | about 61 |
| TCLAP arguments | 92 declared, about 106 `getValue()`/`isSet()` reads |
| `exit()` calls inside `main()` | 47 |
| `new`/alloc sites vs `delete`/free sites in `main()` | about 300 vs 190 |
| Deepest nesting | 10 tabs (line 4283); 170 lines at depth 8 or more |
| Comment-only lines | about 1120 (much of it commented-out code) |
| `#ifdef MPI_RELEASE` blocks | 10 |
| `src/libga/chain_manip.cpp` | 8063 lines |

## 2. Stages of `main()` (proposed extraction units)

Line ranges come from the banner comments in `main()`. Each row is one candidate function or module.

| Lines | Stage | Candidate |
|-------|-------|-----------|
| 180-317 | Program variables and defaults | `RcdOptions` struct with defaults |
| 294-317 | Valid phi/psi arrays | `build_rama_tables()` |
| 318-1019 | TCLAP declaration, parsing, settings printout | `parse_options(argc, argv) -> RcdOptions`, `print_settings()` |
| 1020-1160 | Output folder, input file scan, multi-loop input | `read_loop_list()`, `make_output_dir()` |
| 1161-1306 | Global object allocation, MPI setup | `RunContext` (owns buffers, RNG, maps) |
| 1307-2330 | Per-PDB setup: read PDB, IC arrays, forward/reverse arrays | `load_case()`, `build_ic_arrays(dir)` |
| 2334-2907 | Anchors, spinors, pose spinor, native loop rebuild | `build_anchors()`, `build_pose_spinor()` |
| 2908-3169 | Native energy (ICOSA / KORP), map index | `native_energy()` |
| 3170-4092 | Map / pocket / CDR setup | `setup_maps()` |
| 4093-4456 | Per-sample init: randomise IC, omega, dihedrals (3 sampling modes) | `init_dihedrals_uniform()`, `init_dihedrals_rama()`, `init_dihedrals_dunbrack()` |
| 4457-5386 | RCD kernel: bond selection, Rama filters, closure step, `--linear` (LAPACK) | `rcd_close_loop()`, `linear_closure_step()` |
| 5387-5638 | Intra-clash post check, counters, MPI reduction | `post_check()` |
| 5639-6391 | Per-PDB statistics, IC dumps, clustering, similarity files | `write_case_outputs()` |
| 6395-7085 | Timing, results.txt, logs, cleanup of per-PDB buffers | `write_case_summary()`, `CaseBuffers` destructor |
| 7086-7206 | MPI finalise, run summary, global cleanup | `write_run_summary()` |

Forward and backward variants are written out twice in many places (21 `if (reverse == 0)` branches).
The rebuild block at 4325-4456 and the one at 5276-5386 are about 48% line-identical
(`difflib` ratio 0.48); `isafrotatetreef_cg(` is called from 5 sites.

## 3. Bugs found

Severity legend: **R** = can change results; **E** = error path or debug output only, fixing it is
output-neutral for the golden cases; **L** = latent (code is dead or input-dependent).

| # | Sev | Location | Finding |
|---|-----|----------|---------|
| 1 | R | `rcd.cpp:4276-4303` | Dunbrack dihedral init (`ramachandran_check_aux == 2`) guards on the *partner* angle's marker and then writes `dihedral_angle[i+1]` unconditionally. Reachable for a proline PHI under `-b 2 -i 0/1`: the PHI is drawn from the Dunbrack maps despite being marked non-mobile, and the following PSI takes the previous iteration's `angle_r`. Not reachable with the default `-b 2 -i 2`. Reproduced and written up as issue 1 in `ISSUES.md`; the GCC `angle_r may be used uninitialized` warning at 4302 is a false positive. |
| 2 | L | `libga/rcd_stuff.cpp:1008` | `for (int j = i - atomshift; j = 0; j--)`: the condition assigns 0, so the BB-BB clash loop never runs. The function, `intra_clash_cg_ibond`, has no callers (its only call is commented out at `rcd.cpp:4654`). |
| 3 | L | `rcd.cpp:1502-1505` | `lon = strlen(name) - 4; strncpy(current_pdb_name, name, lon)`: a PDB file name shorter than 4 characters gives a negative `lon`, i.e. a huge `size_t` bound. |
| 4 | E | `libga/rcd_stuff.cpp:1894, 2016, 2339` | On `fopen` failure, `printf("... %s", f_file)` prints the NULL `FILE*` instead of the file name. |
| 5 | E | `libga/chain_manip.cpp:6195-6196` | NaN diagnostic prints `double*` arrays with `%f`. |
| 6 | E | `rcd.cpp:5253, 5363` | `[%]` in a `debug_linear` format string (needs `%%`). |
| 7 | E | `rcd.cpp:6584` | `summary_file = summary_file = fopen(...)` (harmless double assignment; GCC `-Wsequence-point`). |
| 8 | E | `rcd.cpp` (11 sites, e.g. 6150, 6184, 6218, 6280-6335, 6487, 6637, 6765, 6844, 7109) | `fopen` result used without a NULL check; an unwritable output dir crashes instead of reporting. |
| 9 | R? | `rcd.cpp` 2455, 2982-3107, 4452, 5563, 6069, 7227 | `-Wmaybe-uninitialized` on `box2`, `seq_nt1ID`, `seq_ct1ID`, `allmaps`, `npocket`, `anchorNt/Ct`, `loco`, `korpmap`, `nseqe`, `rmsdprofile`, `counterprofile`, `frames`, `ccorrs`, `der`. Most are probably guarded by the same option flag at allocation and use, but each needs checking when the stage is extracted. Same in `rcd_stuff.cpp:1123-1718` (`value`, `i_max`, `j_max`, `d_max`, `probthr`) and `libenergy/pd2.cpp`, `rama.cpp`. |
| 10 | E | `rcd.cpp:7093-7094` | `rmsd_pdbs_gen / total_gen` and `rmsd_pdbs_sol / total_sols` divide by zero when nothing was generated or solved. |
| 11 | L | `src/cmdl/CmdLine.h:300-303` (vendored TCLAP) | `delete` of polymorphic types without virtual destructors; same issue already noted in FRODOCK. Shared copy, leave as is. |

Misleading layout, not a bug: in `rcd_stuff.cpp` (around 960-995) `ISNEAR` expands to a braced
block with no trailing semicolon, and the following `for` loops are indented as if nested inside it.
They are sequential.

## 4. Dead code (serial gcc build)

Unreachable from `main()`, by `--print-gc-sections`. Library modules other than `libga` are shared
copies with other chaconlab repos, so "dead for rcd" is not "dead everywhere".

* `libga/coutsias.cpp`: whole module (`LoopClosure`, `solve_3pep_poly`, Sturm solver, ...). The
  Coutsias analytic closure is compiled but never called.
* `libga/chain_manip.cpp`: about 69 functions, e.g. every `bestangle*`, `bond_select3..7`,
  `rotate_angles*`, `rotatetree*`, `isafrotate*` except the `_cg` variants, `spinorrotate`,
  `standic_old`.
* `libga/rcd_stuff.cpp`: `intra_clash_cg_ibond`, `clash`, `clash2`, `clash_co`, `co2map_real`,
  `map_bin`, `map_bin3`, `map_copyh3`, `multiPDB`, `quicksort`, `check_angles_final`,
  `bond_length2`, `index2angle_beta`, `roundFloat_`, `show_points_angle`.
* `libga/ga.cpp`, `own_math.cpp`, `statistics.cpp`, `own_io.cpp`: 13, 16, 14 and 7 functions.
* `src/rcd/rcd.cpp`: `compare`, `getmax`, `variance`; `Timer::fadd`, `Timer::print`.
* Shared libs: `libenergy/korpe.cpp` 31 (all `korp3D*`, `korp4D`, most `korp6D*` variants),
  `libvolume` about 190 across `fpad`/`fmat`/`fwr`, `libpdb` about 130.
* Commented-out code: about 1120 comment-only lines in `rcd.cpp`, including blocks such as
  "MON: REMOVE THIS! TESTING SOMETHING" (4317-4326) and the "EXPERIMENTAL CODE" banner at 7062
  (which now only labels plain `delete[]` cleanup).

## 4b. Duplicate code in the header directories (2026-12-10)

Scope: `includes/` and every `include/` folder (`src/{libenergy,libtools,libpdb,libga,libvolume,rcd}/include`)
plus `src/cmdl` (TCLAP headers, reached through `includes/cmdl`). 90 headers, 1.1 MB. Method: md5 of
every file; same basename in two folders; windows of 6 consecutive code lines with comments and
whitespace stripped, merged into maximal runs; `#define` names defined twice; free-function
signatures declared in two headers.

**`includes/` holds no code.** It is six symlinks (`cmdl`, `libenergy`, `libga`, `libpdb`,
`libtools`, `libvolume`) into `src/`. Every cross-library `#include` (75 of them) is spelled
`lib*/include/...` or `cmdl/...`, which `${SRC}` already resolves, and `${SRC}` comes before
`includes/` on every target's include path. A copy of the tree with `includes/` deleted builds
and links to the same `.text` as the same copy with it, so the directory and the 50
`-I.../includes` flags are inert. Removing them is safe, but not needed for the refactor.

No two header files are identical. Findings, worst first:

| # | Where | What | Action |
|---|-------|------|--------|
| D1 | `libga/include/timer.h` vs `libtools/include/timer.h` | Same file name, same guard `TIMER_H`. The `timer` and `Htimer` classes (libga 170-347, libtools 23-200) are identical apart from one `#include <stdio.h>`. libga adds an older `Timer` class whose member functions are defined out of class without `inline` (libga 71-165), so the header can only be included by one translation unit: that is the "multi-declaration errors" comment at `rcd.cpp:36`. Nothing includes the libtools copy. rcd uses only `Timer` (`timer1`, `rcd.cpp`); `timer`/`Htimer` are unused. | Step 3/4: mark the `Timer` members `inline`, or move them to a `.cpp`, before any `rcd.cpp` code that touches `timer1` moves to another file. Only timing output changes, and the golden check masks it. The libtools copy is shared with other chaconlab repos: leave it alone. |
| D2 | `libga/include/geometry.h:141-149` | `COSvalNCACB` and `SINvalNCACB` are each defined twice, identically. All of these macros end in `;`, so they only work as whole statements: `x = COSvalNCACB` is fine, but `f(COSvalNCACB)` does not compile. | Delete the second definitions (output-neutral). Leave the trailing `;` alone until the call sites are checked. |
| D3 | `libga/include/rcd_stuff.h:78` and `libenergy/include/rama.h:18` | `NAAS 21` defined in both. `rcd_stuff.h` includes `rama.h`, so the second copy is a redundant redefinition. | Drop the copy in `rcd_stuff.h` (rcd-owned). |
| D4 | `libga/include/chain_manip.h` 60-86 vs 155-181, 119-133 vs 139-153, 231-292 | Prototype families (`isafrotatetree`, `isafrotatetreefs`, ...) with 20-27 near-identical parameters each: a data clump, matching the copy-paste bodies in `chain_manip.cpp`. `isafrotatetree` and `isafrotatetreefs` have no callers (see section 4). | With the section 4 dead code: mark `DEAD CODE`, do not merge. |
| D5 | `libvolume/include/vlvoliter_linear_const.h` vs `vlvoliterbase.h` (19-line runs), `vlvolume.h` vs `vlvoldata.h` | Const and non-const iterator, and volume/data facades, repeating accessor bodies. This is the library's design. | Shared library: leave. |
| D6 | `src/cmdl/MultiArg.h` vs `ValueArg.h` (14-line runs), `StdOutput.h` vs `DocBookOutput.h` | Upstream TCLAP structure. | Third-party: leave. |
| D7 | `libpdb/include/Macromolecule.h:69-74` vs `libvolume/include/floatops.h` | `FOPS::writeFile` and `padVolume` are redeclared under `#ifndef _floatops_hpp`, default arguments included. That is a deliberate forward declaration, but a translation unit that includes `Macromolecule.h` and then `floatops.h` gives the default arguments twice and fails to compile. The current build compiles, so no translation unit uses that order today (`rcd_stuff.h` includes `floatops.h` first). | Shared library: note only. |
| D8 | `rcd/include/rcd_globals.h` (step 3a draft) | Repeated the nine `extern` declarations (`rg`, `unitsx`, ...) from `rcd_stuff.h`. | Fixed before commit; object code byte-identical. |

Not duplicates, though the scan flags them: one member name across a class hierarchy (`getClass`,
`getMolType` in libpdb, `processArg`/`shortID` in TCLAP, the volume iterator methods) and the
`SS_DISICL.h` lookup table, whose rows repeat by nature. `M_PI` is defined in both `floatops.h` and
`vldefine.h`, but each definition is under `#ifndef M_PI`, so that is fine. The two `MERS_*` sets in
`Mersenne.h` are not duplicates either: the first sits under `#if 0`, so only the second is compiled.

## 5. Proposed plan (not started)

Policy agreed: same as DALAI-GA. Pure refactor, golden output byte-identical, dead code kept but
marked `DEAD CODE`, result-changing bugs (rows R/R? above) documented in `ISSUES.md` only.

1. **Done (2026-12-10).** Golden harness `tests/golden/check.sh`, `LD_PRELOAD` `time()` stub as in
   the README, 15 cases in `tests/golden/cases.sh`, reference hashes in
   `tests/golden/reference/hashes.txt`. Covers README seok12 (`1a8dA`, `1arbA`) and seok8 (`135l`,
   `1btl`) with `-e 1 --linear`, plus runs that reach other branches of `main()`: no `--linear`,
   `-s 0/1/2` switching, free vs Dunbrack starting angles via `-b`/`-i`, `-e 0`, `-f`, clustering,
   IC/CC similarity switches, `--bench` off, `--output_debug`/`--save_initial`, `--flat_rand`. All
   406 hashed artifacts reproduce across independent runs; `s12_linear` reproduces the md5s the
   README records for the CMake migration. Not covered: the `-O0`/`-O3` question (flags are
   hard-coded per target in `CMakeLists.txt`, so a build-type override is not available without
   editing it) and `s12_korp`, which only runs once `download_korp.sh` has been run.
2. **Done (2026-12-10).** `RcdOptions` struct + `parse_options()` + `print_settings()`. `main()`
   loses the TCLAP block and the settings dump (about 640 lines) and 48 option locals; it binds the
   old local names to `opt` by reference, so the rest of `main()` is untouched. The functions stay
   in `rcd.cpp`: `parameters.h` *defines* the libga globals (`int cycles;`, not `extern`), so a
   second translation unit would duplicate them. Moving options out of the file, and the globals
   parse_options() still writes, needs an extern header first (do it at the start of step 3).
   Golden: 406/406 hashes match; the committed source compiles to the same `.text` and `.rodata`
   as the binary that ran the golden suite.
3. Extract the setup stages into `src/rcd/setup.cpp`.
   - **3a done (2026-12-10).** Globals get one definition each: `parameters.h` now only declares
     its 68 globals (`extern`) and `src/rcd/parameters.cpp` defines them. rcd.cpp's file-scope
     globals moved verbatim, in order, to `src/rcd/rcd_globals.cpp`, declared in
     `include/rcd_globals.h`, which also carries `LENGTH_LINE`/`LENGTH_SEQ`/`LENGTH_FILE`.
     `compare()` stays in rcd.cpp. Golden: 406/406.
   - **3b-1 done (2026-12-10).** Pre-loop setup out of `main()`: `read_loop_list()`,
     `make_output_dir()`, `write_results_header()` (`src/rcd/loop_input.cpp`, which also holds the
     `filedata` type) and `load_icosa()`, `load_korp()` (`src/rcd/energy_setup.cpp`). Golden:
     406/406. `load_korp()` is compile-checked only: the golden cases have no KORP map.
   - Next, 3b-2: the per-PDB loop body (about 5000 lines) declares about 150 locals per iteration.
     Extracting from it needs a `CaseState` struct, bound by reference the way `RcdOptions` is, so
     the stages can move one at a time.
   - Before moving any code that uses `timer1`: make libga's `Timer` usable from two translation
     units (see D1 in section 4b).
4. Extract the three dihedral-init modes and the kernel into `src/rcd/sampling.cpp`, sharing one
   forward/backward rebuild helper.
5. Extract outputs into `src/rcd/output.cpp`; replace unchecked `fopen` with a helper that reports
   and exits (output-neutral).
6. Mark dead functions in `libga` with `DEAD CODE` comments; leave shared libs untouched.
7. One commit per step on a local branch off `cmake`; nothing pushed.

Not verified: MPI build (no `mpicxx` on this machine) and the KORP energy path (`korp6Dv1.bin` not
downloaded). The `--print-gc-sections` list may miss code reached only under `MPI_RELEASE`.

---

## 6. The extraction pass (2026-12-16)

Goal for this pass: keep going until no extraction is left that leaves golden output intact.
Every step is one commit, verified by `tests/golden/check.sh` before the commit, on the local
branch `refactor/rcd-solid`. Nothing is pushed and nothing is merged.

### What the gate has to say

A step passes when `check.sh` prints `PASS 406 main hashes` and `PASS 72 korp hashes`: the sha256
of every file a case produces plus its normalised stdout, with the clock pinned by an `LD_PRELOAD`
`time()` shim. The gate now also builds and checks the MPI and Intel flavours (`--variant` selects
the matching reference file), including the `-DRCD_MPI=ON -DRCD_INTEL=ON` combination that had never
been built before. Builds run against a copy of the tree outside the repo, because rcd writes its
executable into the tracked `bin/`, and the step rig refuses to run the check unless `rcd.cpp.o` is
newer than the source it just synced.

Two things the gate caught during this pass, both worth remembering: a splice that left a duplicate
`fclose` (it failed a case whose output should not even depend on that code path), and a splice that
left six stray `}` (it still compiled far enough to produce a numerical diff). A brace-balance check
against `HEAD` now runs before the ten-minute golden run.

### What moved out of `main()`

| date | unit | what it took over |
|---|---|---|
| 2026-12-10 | `parse_options()` | the whole TCLAP block and the option globals |
| 2026-12-10 and 2026-12-14 (five commits) | input/energy loading, potential maps, flanking anchors, clash box, angle grid | the setup stages |
| 2026-12-16 (three commits) | anchor-backbone presence, chain selection, native-backbone presence | repeated presence tests |
| 2026-12-16 | `SummaryStats` | the 19 per-PDB columns of `results.txt` |
| 2026-12-16 | `BumpFilter` | the five-variable pocket clump behind `pd2_extrabump` |
| 2026-12-16 | `find_anchor_indices()` | the anchor-index walk |
| 2026-12-16 (two commits) | `alloc_or_die()` | 16 allocate-or-say-which-failed blocks |
| 2026-12-16 | `show_maps()` | the map-dump loop main() had twice |
| 2026-12-16 | `write_logbootstrap()` | the `--logbootstrap` curve |
| 2026-12-16 | `pdb_output_path()` | the per-PDB output path, spelled two ways at 12 sites |
| 2026-12-16 | `map_index_h3/h1/h2/l1/l2/l3()` | the six per-energy-model map-index tables |
| 2026-12-16 | `in_interval()` (ported from FRODOCK, where it was written the same day) | the five interval tests in `libpdb/Condition.cpp` |

`main()` went from 7028 lines to 5292. The file grew slightly (7561 to 7385) because the extracted
units carry their own signatures and comments.

### What was examined and rejected, with the number that ended it

An extraction is only worth doing if the block hands back few enough names to be worth naming.

| block | size | why not |
|---|---|---|
| `.log` report writer (`switch_file == 1`) | 132 lines | touches ~90 of `main()`'s variables and writes nothing back. A function for it takes ~50 parameters; the alternative is a `RunStats` struct, which is a redesign of the statistics bookkeeping, not a move. |
| solution store (`else // Solution is OK !!!`) | 96 lines | writes 14 names out (`co_sol`, `dihedrals_sol`, `stat_n`, `fails`, `totalk`, `anchor_rmsd_avg`, ...). Needs a `SolutionStore` object; that is the sampling loop's data model, and it is where numerical output is decided. |
| LOOP rest of AAs | 81 lines | writes only `imyphi` but reads ~30 names (`maps`, `binmaps`, `accs`, four `rama_thr*`, ...). |
| similarity matrices | 170 lines | writes 9 arrays plus `cycles`. |
| anchors-only load | 109 lines | writes 9 scalars (`nr_atoms_loop`, `range`, `range_mod`, `size_path`, ...) that the rest of the iteration reads. Out-parameters for nine scalars is worse than the block. |
| MPI reduce block | 93 lines | writes 9 counters, and the `MPI_RELEASE` paths have never been executed by any test until this pass built one. |
| angle markers | 62 lines | nine arrays read again throughout the sampling loop. |
| `_rmsd.txt` header and rows | 51 lines | 15 inputs, four of them option flags. |
| internal-coordinate recompute + anchor pin | 8 lines x2 | two sites, eight parameters, and the destination arrays differ. Rule of two. |
| sort energies and take the cutoff | 13 lines | four statements. Extraction would be the ceremony, not the clarity. |

So: the remaining large blocks in `main()` are not extractions waiting to be done. They are one
data model -- the sampling loop's per-solution state -- written in the order it happens. Splitting
them means designing that model, which changes more than the golden gate can see.

### Still open after this pass

- **Shared libraries.** `src/libpdb`, `src/libenergy`, `src/libga` are byte-copies of the same files
  in FRODOCK and other chaconlab repos. Only `Condition.cpp` was touched, and only because the change
  could be ported and re-proven on both sides; rcd's copy is byte-identical to FRODOCK's again.
  `IMODFIT`'s copy had already diverged on its own before either change. Any other change here needs
  a coordinated cross-repo decision.
- **`libtools/include/timer.h`** is a stale copy with no includer in this repo (D1 in section 4b), and
  libga's `Timer` can only be included by one translation unit, which is what the comment at
  `rcd.cpp:36` is about.
- **`--presampling` without `--bump_filter` hangs under MPI.** Documented in `ISSUES.md` with a fix
  that is deliberately not applied, because it turns a hang into a different behaviour.
- **`np > 2` is untested.** The MPI gate runs the combinations that were built and recorded.
- Dead code and result-changing bugs are listed in `DEAD_CODE.md` and `ISSUES.md`, not deleted and
  not fixed, per the policy used for DALAI-GA.
