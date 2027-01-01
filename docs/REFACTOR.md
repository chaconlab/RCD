# Refactor record: rcd

rcd started as the upstream import of the loop-closure program: `6381544` (2026-11-05, "Version 0.0")
put the tree as received under git, with one Eclipse CDT generated makefile per module
(`src/<module>/Release_gcc/`, `Release_intel/`, `Release_MPI_gcc/`), a vendored command-line parser
(`src/cmdl/`), its own copies of the five shared libraries (`libtools`, `libpdb`, `libvolume`,
`libenergy`, `libga`), and the program itself in `src/rcd/`, where `rcd.cpp` runs to 7643 lines and
`main()` spans roughly 7000 of them, as the survey of 2026-12-10 measured it. It is now the same
program built by one `CMakeLists.txt`, on top of `chaconlib`, which carries the shared libraries and
the command-line parser; the repository keeps `src/rcd/`, the energy data files, the two optional
extras and a golden-output gate that hashes every file a run produces. The rule through the whole
period was that no change may alter functionality, so almost every step is a move that leaves the
hashes alone. rcd is the repository that was changed least: its own refactor is the move of the
libraries to chaconlib plus the clean-code phases, and `main()` is still over 4700 lines (`d79ded2`
records 4764 after its extraction).

## Baseline

| | |
|---|---|
| Original state | `fcdb729` (2024-06-20, empty repository) with its content in `6381544` (2026-11-05, "Version 0.0", the upstream import) |
| Build before | Eclipse CDT generated makefiles per module and configuration (`Release_gcc`, `Release_intel`, `Release_MPI_gcc`), driven by hand; `compile_rcd.sh` wrapped them until `451bb06` |
| Version now | `main` `a1e251e` |
| chaconlib pin | `b50a8ba` (`RCD_CHACONLIB_TAG`, full `b50a8bac5407b0b7f906e366947ad6c8595aa363`) |

The last commit of the imported state is `ba4e8d7` (2026-11-05). Everything below it in the history is
refactor work.

## What moved out

| What | Where it went | Why |
|---|---|---|
| `src/libtools`, `src/libpdb`, `src/libvolume`, `src/libenergy`, `src/libga` | chaconlib `src/`, fetched by CMake (`391d48d`, 2026-12-21) | one copy for every chaconlab program; rcd's copies were byte-identical to korpm's, FRODOCK's and IMODFIT's, so a fix had to be applied four times |
| `src/cmdl/` (vendored command-line parser) | deleted in `391d48d`; replaced by chaconlib `chacon::cli` on upstream TCLAP 1.2.5 (`fb9fcbf`, 2026-12-29) | one parser for the family, downloaded at configure time with a pinned hash |
| `includes/` (symlinks to the library headers) | deleted in `391d48d` | the headers now come from the fetched chaconlib |
| `src/libvolume/` sources needing FFTW (`MarchingCubes.cpp`, `ffourier.cpp`, `fmask.cpp`, `fmod.cpp`, `frotate.cpp`, `fsurface.cpp`, `ftransform.cpp`, `vlkernel.cpp`, `vlmrot.cpp`) | deleted in `451bb06` (2026-11-05) | rcd uses six libvolume sources; the rest were never linked and dragged an FFTW dependency |
| `rasp2`, the EM fitting code, `compile_rcd.sh` | deleted in `451bb06` | not part of rcd |
| `src/libenergy/loco.score`, `src/libenergy/dunbrack.bin` | kept, in place | they are data, and they are the paths users pass to `-x` and `--energy_file` |

Two things moved *in*: `rasp` and `rang`, recovered from the frozen sbg tree in `a44d27e` (2026-12-21)
and built only with `-DRCD_BUILD_EXTRA_TOOLS=ON`.

## Build system

One `CMakeLists.txt`, `cmake_minimum_required(VERSION 3.16)`, no `install()` rules (the Eclipse build
had none; rcd is pointed at its data files at run time).

* The libraries are static, built from the chaconlib components, and stay in `<build dir>/lib`.
* Executables go to `${CMAKE_SOURCE_DIR}/bin`, named after the flavour: `rcd_gcc`, `rcd_mpi_gcc`,
  `rcd_intel`, `rcd_mpi_intel`, plus `rasp_<flavour>` and `rang_<flavour>` for the extras. There is no
  `RCD_BIN_DIR` option, so every build tree against one checkout writes the same files.
* Options: `RCD_MPI`, `RCD_INTEL`, `RCD_USE_ENV_FLAGS`, `RCD_BUILD_EXTRA_TOOLS`, `RCD_CHACONLIB_TAG`,
  and `RCD_RASP_DATA` when the extras are on.
* Flags are stated per target, from the old `subdir.mk` files: `-O2` for `tools` and `pdb`, `-O3` for
  the rest, `-g -Wall -fmessage-length=0` on GCC, and `-fno-omit-frame-pointer` on `tools` alone
  because its old makefile had it. `CMAKE_CXX_FLAGS_RELEASE` is deliberately empty, so CMake adds no
  `-DNDEBUG` (the old builds never defined it and `libpdb/residue.cpp` uses `assert()`).
* No `-U_FORTIFY_SOURCE` anywhere. The old build carried it on `tools`, `pdb` and `volume` to hide two
  one-byte overflows in `libpdb`; `cd4b112` fixed them in the source instead (`Element::sym` is
  `char sym[3]` in chaconlib `src/libpdb/include/Atomo.h`) and fortify stays on tree-wide.

Rules that exist to protect the numbers:

* `RCD_USE_ENV_FLAGS` is `OFF` and clears `CXXFLAGS`, `CFLAGS`, `CPPFLAGS` and `LDFLAGS` *before*
  `project()`, because `project()` reads the environment during compiler detection and an `unset`
  below it would be inert. An active conda environment otherwise injects `-march=nocona` and changes
  the results.
* `RCD_INTEL` selects `icpx` before `project()` and then asserts `CMAKE_CXX_COMPILER_ID MATCHES
  "Intel"` after it, because the compiler is frozen at `project()`.
* The Intel flavour does **not** add `-fp-model=precise`; icpx keeps its default `-fp-model=fast`.
  That is a real difference, not an oversight: the reference headers record that with
  `-fp-model=precise` the code before and after `5f97749` gives identical hashes in all 478 rows,
  while with the default the same move reorders arithmetic enough to move values by 1e-12 to 1e-9 and
  change some accept/reject decisions.

## Code changes

Only what rcd's own history shows. `REFACTOR_SURVEY.md` is the survey that planned most of it, and
`DEAD_CODE.md` lists the functions with no call site; neither is repeated here.

**`main()` decomposition (2026-12-10 to 2026-12-16).** Each step is one commit, checked against the
golden gate before it lands. `299dff0` took out option parsing; `0daedfe`, `b517669`, `35af42d`,
`d771682` and `b317d7f` the setup stages; `d2f0ac5`, `40bb95c` and `51005b1` the repeated presence
tests; `4bcfe43` the `SummaryStats` struct behind the 19 columns of `results.txt`; `efad6e9` the
`BumpFilter` pocket; `509e72d` `find_anchor_indices()`; `0c0c7b6` and `20fd2ce` one `alloc_or_die()`
for 16 allocate-or-say-which-failed blocks; `f9acece`, `b25a687`, `22cf8d3` and `c881e55` the map
dump, the logbootstrap curve, the output-path helper and the per-energy-model index tables.
`c055cfd` gave the file-scope globals one definition translation unit. `5f97749` split `der_anchor`,
and `d79ded2` took out the statistics printout, the run summary and `energy_model_selected()`, which
replaces 13 copies of `emodel == 1 || 5 || 56 || 6`.

**Shared-library cleanups (2026-12-16).** `7682b68` collapsed the five interval tests in
`libpdb`'s `Condition`. These edits went into the copies before they moved to chaconlib.

**Clean-code phases (2026-12-28 to 2026-12-30).** `966f30e` and `eeda2d1` renamed rude and obscene
identifiers, comments and debug file names. `b372559` removed commented-out code, `a96d83a` the
variables GCC reports as unused. `fb9fcbf` moved the command line to `chacon::cli`.

**Build and test work.** `451bb06` added the first CMake build, `cd4b112` and `d465fa5` retired the
Eclipse files on 2026-12-04. `9dd44f2` added the golden harness; `a7731b0` and `526987b` made it
independent of where the tree is checked out; `0ca6b45` added the `-e 5` (KORP) cases; `4f6366b`,
`a196db2` and `5afd208` added the MPI, Intel and Intel+MPI references.

## Behaviour changes

Four things can change an output. Everything else in the history is a move.

| Change | Commit | New reference |
|---|---|---|
| MPI hang: `--presampling` without `--bump_filter` deadlocked, because the workers and the master guarded the same `MPI_Bcast` with different conditions. Both now test `presampling_switch && bump_filter`. | `26385ea` (2026-12-23) | none needed; the serial, np=1 and np=2 references are unchanged |
| Three allocation-failure messages named a different array from the one being allocated. | `26385ea` | only an out-of-memory run prints them |
| `rasp` read `RASP.ini` and `bbdep11.bin` from `/home/mon/git/sbg/src/rasp`. CMake now compiles in `src/rasp` of the repository. | `26385ea` | none; `rasp` is not in the golden suite |
| Interior Ile/Val residues take the Ile/Val valence angles, and the libpdb/libfrm/libvolume fixes around it, from chaconlib `3d6bd68` and `a152fa3`. | pins `00961b7`, `3e9b8d1` (2026-12-30) | `75bebdf` regenerated the gcc reference, `b6709a8` the MPI ones, `5efc84a` the Intel and Intel+MPI ones |

The pins `3ebae3b` (heap overflow with long file paths), `71f2790`, `3304876` and `a77bb4f` moved the
shared code without regenerating any reference, which is the check that they changed no output.

## Bugs left in place

`ISSUES.md` holds the defects that were deliberately not fixed, because fixing them would change what
the program does. The one that matters is item 1: the Dunbrack starting-angle initialisation guards on
the *partner* angle's marker and then writes the angle unconditionally, so under `-b 2 -i 0` a proline
PHI is drawn although it is marked non-mobile and the following PSI takes the previous iteration's
value. It is not reachable with the defaults (`-b 2 -i 2`) and no example in this repository uses that
combination, so it is recorded rather than patched; the decision belongs to the authors.
`REFACTOR_SURVEY.md` section 3 lists eleven findings with their severity, and `DEAD_CODE.md` lists ten
functions with no call site that were left in place rather than deleted. Item 2 of `ISSUES.md` is a
warning to read before trusting a green serial run as evidence about MPI.

## How the refactor was verified

`VERIFICATION.md` is the record; this is the shape of it. "Original" means rcd built from the pre-
refactor commit `ba4e8d7` with `RCD_MPI=ON` and the same flags. Three checks were run on 2026-12-28 and
2026-12-29 and the owner accepted rcd as correct: the Park 8- and 12-residue benchmarks (20 cases each,
5000 loops, thresholds 0.98 and 0.90, all 80 runs exit 0) land on the published table; one real job
from rcd.chaconlab.org was reproduced through Ladon, where the native bump energy matches exactly and
the residual gap to the server was shown to be a different potential file or build, not the refactor;
and against `ba4e8d7` over seven seeds the native energy is identical (`-387.249`) and the mean RMSD
and convergence ranges overlap. Not covered: rcd's energy refinement with Rosetta, and loops other
than those tested.

Separately, the CMake migration itself was checked against a build of the deleted Eclipse makefiles
with `time()` pinned by an `LD_PRELOAD` stub: 20 of 23 outputs byte-identical, the other three
differing only in elapsed-time columns. That is written up in `README.md`, "How equivalence was
verified", and the same stub drives `tests/golden/check.sh`.

## Records elsewhere

* `chaconlib/REPO_DESIGN.md`: the repository layout, the placement rules and the pin table.
* `chaconlib/DIVERGENCES.md`: the verdict for every shared file whose copies had diverged.
* `ISSUES.md`: defects found and deliberately left unfixed.
* `VERIFICATION.md`: the equivalence record summarised above.
* `REFACTOR_SURVEY.md` (2026-12-10): the survey, the proposed plan, and the extraction pass of
  2026-12-16 with what was examined and rejected.
* `DEAD_CODE.md` (2026-12-14): functions with no call site, and why they were not deleted.
* `tests/golden/README.md`: how the gate works, what it normalises, and how each flavour is built.

## Fresh clone check (2026-12-30)

Checked on a machine that had never held this code: a login node of the Ladon cluster,
AlmaLinux 9.9, CMake 3.31.8, g++ 11.5.0. Cloned from the public remote at `a1e251e`, then the
quick start as this README writes it, and then the quick-start example with the binary that build
produced. Configure was given `-DCMAKE_PREFIX_PATH=<prefix>` because the node ships no development
packages for FFTW3, LAPACK/BLAS, ARPACK or NLopt; that prefix came from conda-forge, and running
the programs needed its `lib` on `LD_LIBRARY_PATH`. Result: the default build exits 0 and produces 36 executables. The quick-start smoke run on the first two cases of `rcd_seok12/seok12.txt` at `-n 50` exits 0 and writes `smoke/results.txt` with one `_closed.pdb` per case.
