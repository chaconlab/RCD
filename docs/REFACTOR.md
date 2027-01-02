# Refactor record: rcd

rcd started as the upstream import of the loop-closure program: the "Version 0.0" commit (2026-11-05)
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
libraries to chaconlib plus the clean-code phases, and `main()` is still over 4700 lines (the last
extraction, on 2026-12-30, recorded 4764).

## Baseline

| | |
|---|---|
| Original state | an empty repository (2024-06-20) with its content in the "Version 0.0" commit (2026-11-05, the upstream import) |
| Build before | Eclipse CDT generated makefiles per module and configuration (`Release_gcc`, `Release_intel`, `Release_MPI_gcc`), driven by hand; `compile_rcd.sh` wrapped them until the first CMake build (2026-11-05) |
| Version now | `main`. On 2027-01-01 the history was squashed into a single commit, so the commits this record describes are no longer in git; they are identified below by date and content. |
| chaconlib pin | `6685764` (`RCD_CHACONLIB_TAG`, full `6685764e64546d8c70a6a9acea8588ef53b2ed0f`) |

The last commit of the imported state was "README: add MPI quick test" (2026-11-05). Everything after it
was refactor work.

## What moved out

| What | Where it went | Why |
|---|---|---|
| `src/libtools`, `src/libpdb`, `src/libvolume`, `src/libenergy`, `src/libga` | chaconlib `src/`, fetched by CMake (2026-12-21) | one copy for every chaconlab program; rcd's copies were byte-identical to korpm's, FRODOCK's and IMODFIT's, so a fix had to be applied four times |
| `src/cmdl/` (vendored command-line parser) | deleted on 2026-12-21; replaced by chaconlib `chacon::cli` on upstream TCLAP 1.2.5 (2026-12-29) | one parser for the family, downloaded at configure time with a pinned hash |
| `includes/` (symlinks to the library headers) | deleted on 2026-12-21 | the headers now come from the fetched chaconlib |
| `src/libvolume/` sources needing FFTW (`MarchingCubes.cpp`, `ffourier.cpp`, `fmask.cpp`, `fmod.cpp`, `frotate.cpp`, `fsurface.cpp`, `ftransform.cpp`, `vlkernel.cpp`, `vlmrot.cpp`) | deleted with the first CMake build (2026-11-05) | rcd uses six libvolume sources; the rest were never linked and dragged an FFTW dependency |
| `rasp2`, the EM fitting code, `compile_rcd.sh` | deleted with the first CMake build (2026-11-05) | not part of rcd |
| `src/libenergy/loco.score`, `src/libenergy/dunbrack.bin` | kept, in place | they are data, and they are the paths users pass to `-x` and `--energy_file` |

Two things moved *in*: `rasp` and `rang`, recovered from the frozen sbg tree on 2026-12-21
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
  one-byte overflows in `libpdb`; a commit of 2026-12-04 fixed them in the source instead (`Element::sym` is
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
  `-fp-model=precise` the code before and after the `der_anchor` split of 2026-12-29 gives identical hashes in all 478 rows,
  while with the default the same move reorders arithmetic enough to move values by 1e-12 to 1e-9 and
  change some accept/reject decisions.

## Code changes

Only what rcd's own history shows. `REFACTOR_SURVEY.md` is the survey that planned most of it, and
`DEAD_CODE.md` lists the functions with no call site; neither is repeated here.

**`main()` decomposition (2026-12-10 to 2026-12-16).** Each step is one commit, checked against the
golden gate before it landed. In order: option parsing; the setup stages (five commits); the
repeated presence tests (three); the `SummaryStats` struct behind the 19 columns of `results.txt`;
the `BumpFilter` pocket; `find_anchor_indices()`; one `alloc_or_die()` for 16
allocate-or-say-which-failed blocks (two); the map dump, the logbootstrap curve, the output-path
helper and the per-energy-model index tables. On 2026-12-10 the file-scope globals were given one
definition translation unit. On 2026-12-29 `der_anchor` was split, and on 2026-12-30 a last commit
took out the statistics printout, the run summary and `energy_model_selected()`, which
replaces 13 copies of `emodel == 1 || 5 || 56 || 6`.

**Shared-library cleanups (2026-12-16).** One commit collapsed the five interval tests in
`libpdb`'s `Condition`. These edits went into the copies before they moved to chaconlib.

**Clean-code phases (2026-12-28 to 2026-12-30).** Two commits of 2026-12-28 renamed rude and obscene
identifiers, comments and debug file names. On 2026-12-29 commented-out code was removed, then the
variables GCC reports as unused, and the command line moved to `chacon::cli`.

**Compiler warnings (2027-01-02).** rcd, `rasp` and `rang` build without a warning under gcc 13 with
`-Wall -Wextra` (`-fpermissive` and the `-Wno-*` flags are gone); `RCD_WERROR=ON` makes one an error.
`rang` checks its `/dev/urandom` and Dunbrack-map reads; `rasp`'s `ec.h` keeps, with a comment, the
comma expression chaconlib's `librasp2` also keeps (it drops `rad[i][k]`).

**`rasp` data lookup (2027-01-02).** `rasp` found `RASP.ini` and `bbdep11.bin` through a path compiled
in, so a binary built in one place failed anywhere else (the shipped one pointed at a temporary
directory of another machine). It now looks, in order, in `$RASP_DATA`, in the directory of the
executable and in `../src/rasp` from it; `RCD_RASP_DATA` only adds a last-resort directory. A
missing `RASP.ini` stops with the list of places searched and exit status 1 (it was 0).

**Build and test work.** The first CMake build came on 2026-11-05, and the Eclipse files were
retired on 2026-12-04. The golden harness was added on 2026-12-10 and made independent of where the
tree is checked out on 2026-12-10 and 2026-12-14; the `-e 5` (KORP) cases came on 2026-12-15, and the
MPI, Intel and Intel+MPI references on 2026-12-16.

## Behaviour changes

Five things can change an output. Everything else in the history is a move.

| Change | Date | New reference |
|---|---|---|
| MPI hang: `--presampling` without `--bump_filter` deadlocked, because the workers and the master guarded the same `MPI_Bcast` with different conditions. Both now test `presampling_switch && bump_filter`. | 2026-12-23 | none needed; the serial, np=1 and np=2 references are unchanged |
| Three allocation-failure messages named a different array from the one being allocated. | 2026-12-23 (same commit) | only an out-of-memory run prints them |
| `rasp` read `RASP.ini` and `bbdep11.bin` from `/home/mon/git/sbg/src/rasp`. CMake now compiles in `src/rasp` of the repository. | 2026-12-23 (same commit) | none; `rasp` is not in the golden suite |
| Interior Ile/Val residues take the Ile/Val valence angles, and the libpdb/libfrm/libvolume fixes around it, from two chaconlib pin updates. | 2026-12-30 | the gcc, MPI, Intel and Intel+MPI references were regenerated the same day, in three commits |
| `main()` read `reverse` unset into the "Reverse loop closure" line of `results.txt` (it is set per loop later, by the switching protocol); it starts at 0 now, so the line reads 0. Found when the build moved to `-Wall -Wextra` without `-Wno-maybe-uninitialized`. | 2027-01-02 | `results.txt` rows of `reference/hashes.txt`, `hashes_mpi.txt`, `hashes_korp.txt`, `hashes_korp_mpi.txt`, each checked to differ by that line alone; the Intel and np2 references still need `--update` on those toolchains |

The other four chaconlib pin updates of 2026-12-30 (the first for the heap overflow with long file
paths) moved the shared code without regenerating any reference, which is the check that they changed no output.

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
refactor commit "README: add MPI quick test" (2026-11-05) with `RCD_MPI=ON` and the same flags. Three checks were run on 2026-12-28 and
2026-12-29 and the owner accepted rcd as correct: the Park 8- and 12-residue benchmarks (20 cases each,
5000 loops, thresholds 0.98 and 0.90, all 80 runs exit 0) land on the published table; one real job
from rcd.chaconlab.org was reproduced through Ladon, where the native bump energy matches exactly and
the residual gap to the server was shown to be a different potential file or build, not the refactor;
and against that original over seven seeds the native energy is identical (`-387.249`) and the mean RMSD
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
AlmaLinux 9.9, CMake 3.31.8, g++ 11.5.0. Cloned from the public remote after the last binary rebuild of 2026-12-30, then the
quick start as this README writes it, and then the quick-start example with the binary that build
produced. Configure was given `-DCMAKE_PREFIX_PATH=<prefix>` because the node ships no development
packages for FFTW3, LAPACK/BLAS, ARPACK or NLopt; that prefix came from conda-forge, and running
the programs needed its `lib` on `LD_LIBRARY_PATH`. Result: the default build exits 0 and produces 36 executables. The quick-start smoke run on the first two cases of `rcd_seok12/seok12.txt` at `-n 50` exits 0 and writes `smoke/results.txt` with one `_closed.pdb` per case.
