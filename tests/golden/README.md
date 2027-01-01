# Golden output check

Byte-level equivalence gate for refactoring. It runs a fixed set of loop-closure cases with the
clock pinned and hashes every file the run produces, so a refactor step that silently changes the
sampling or the closure shows up as a hash difference instead of a subtle drift in published numbers.

```bash
cmake -B build && cmake --build build -j     # produces bin/rcd_gcc
tests/golden/check.sh                        # compare against reference/hashes.txt
```

Exit status is 0 only when every hash matches.

## Options

| flag | meaning |
|---|---|
| `-b, --bin PATH` | binary to check (default `bin/rcd_gcc`) |
| `--case NAME` | run only this case, repeatable (names from `--list`) |
| `--list` | print the case table and exit |
| `--update` | rewrite `reference/hashes.txt` from the current binary |
| `-n, --loops N` | override `-n`; the reference is built at 300, so any other value is a smoke run |
| `-o, --out DIR` | scratch directory (default under `$TMPDIR`) |
| `--keep` | keep the run directories and print the path, for diffing failures by hand |
| `--variant NAME` | build flavour: `gcc` (default), `mpi`, `intel`; selects the reference file |
| `--np N` | ranks for `--variant mpi` (default 1); needs `MPIRUN` if `mpirun` is not on `PATH` |

`--case` compares only the cases that ran, so one case is a quick check of one branch. `--loops`
demotes the run to a smoke run: hashes are printed but not judged, because the reference records
`-n 300`. `--update` refuses a subset or a changed loop count, which would write a partial reference.

A failing run prints the hash diff, then `--keep` plus the case name is enough to diff the actual
files:

```bash
tests/golden/check.sh --case s12_linear --keep
diff -u <kept-dir>/s12_linear/out/1a8dA_closed.pdb <expected>/1a8dA_closed.pdb
```

## Why the clock has to be pinned

rcd has no seed option: `seed = time(0) + pid` plus `srand(time(NULL))`. `faketime.c` is an
`LD_PRELOAD` stub that returns a fixed value from `time()`, which makes the whole 300-path sampling
sequence deterministic.

The pinned value `1700000000` is a sensitivity control, not a way to make the output trivially
constant: moving it one second forward changes `1a8dA_closed.pdb` entirely. An identical hash
therefore means the sampling and closure agreed step for step, not that a rounded summary happened
to land on the same digits.

With the stub loaded, `s12_linear` reproduces the md5s recorded in the top-level README
(`1a8dA_closed.pdb` = `6c7f0774d1aa9f0f4884a25fb142ece3`, `1arbA_closed.pdb` =
`6f4f7fb11d7dd6c830f27d894f899b84`), which ties this harness to the equivalence check that was done
for the CMake migration.

## What is normalised

Three places carry wall-clock instrumentation and nothing else, and one carries the binary's path.
`normalize.awk` masks them and passes every other byte through:

| file | field | mask |
|---|---|---|
| `*.log` | the six lines of the `FAST TIMER STATISTICS` block | each number to `#`, padding squeezed |
| `results.txt` | the `Time [s]` column of the per-case, Average and Sigma rows | `#`, padding squeezed |
| `_stdout` | the `rcd> Timings avg` lines | each number to `#` |
| `_stdout` | `argv[0]` on the `COMMAND-LINE:` line of the settings dump | `<rcd>` |

Everything else, including the `COUNTER STATISTICS` block that sits next to the timing one, is
hashed verbatim. Both masked columns are right-aligned and their digit count does change between
runs (`9.62` to `10.84`, and the skewness of the timing block flips sign), so the mask is a fixed
`#` plus a whitespace squeeze rather than a width-preserving fill. A width-preserving fill turned
each of those into a false alarm.

`argv[0]` is masked because it is the path the binary ran from. Without the mask every `-b` run
failed on all 15 `_stdout` files while every other artifact matched, and so did any clone of the
repository in a different directory. The arguments after it are still hashed.

## Cases

`cases.sh` holds the table. The cases are picked to reach different branches of `main()`, not
different amounts of the same work: analytic (`--linear`) vs iterative closure, the switching
protocol of the forward/backward rebuild (`-s 0/1/2`, default 3), free vs Dunbrack starting angles
(`-b`/`-i`), energy on and off, clustering and similarity output, the extra output writers, and both
benchmarks. `-e` is always explicit because the default (5, KORP) needs a file that is not in the
repository.

### The `-e 5` cases and `hashes_korp.txt`

`s12_korp_linear` and `s12_korp_iterative` are the only coverage of KORP, the default energy model.
They need `src/libenergy/korp6Dv1.bin` (317 MB), which is not in the repository, so `check.sh` puts
their hashes in a second reference, `reference/hashes_korp.txt`, and behaves as follows:

| map present | `hashes_korp.txt` | result |
|---|---|---|
| no | — | the two cases are skipped and reported; `hashes.txt` alone decides the verdict |
| yes | yes | both references must match, and the map's own sha256 is checked against the one recorded in the reference header first |
| yes | no | hard failure telling you to run `--update` where the map is present, so the `-e 5` cases cannot silently drop out of a run that could have covered them |

A map whose sha256 differs from the recorded one fails before any output is compared: hashes
recorded against a different potential say nothing about this one. Where the map lives elsewhere,
`korpm/pot/korp6Dv1.bin` is the same file; copy or symlink it to `src/libenergy/` in a build tree
outside the repo.

`--update` rewrites both references when the map is present, and only `hashes.txt` when it is not.

## Build flavours: `--variant`

A different build flavour is a different program, so it gets its own reference. Comparing an MPI or
Intel build against `reference/hashes.txt` is meaningless: the numbers may legitimately differ, so a
mismatch there proves nothing and a match would prove even less.

`gcc` keeps the historical file name; every other `--variant` is a free-form label that names its own
reference, `reference/hashes_<label>.txt`, with `_np<N>` appended when `--np` is above 1. A new build
combination therefore needs a reference file and no change to `check.sh`.

| invocation | reference |
|---|---|
| `check.sh` | `reference/hashes.txt` |
| `check.sh --variant mpi` | `reference/hashes_mpi.txt` |
| `check.sh --variant mpi --np 2` | `reference/hashes_mpi_np2.txt` |
| `check.sh --variant intel` | `reference/hashes_intel.txt` |
| `check.sh --variant intelmpi` | `reference/hashes_intelmpi.txt` |
| `check.sh --variant intelmpi --np 2` | `reference/hashes_intelmpi_np2.txt` |

The KORP reference follows the same rule: `hashes_korp.txt` for the default flavour,
`hashes_korp_<label>[_npN].txt` for the others.

MPI needs a toolchain that is not part of the build defaults. Locally it came from a build-only conda
env, which changes no repository file:

```bash
conda create -n rcdmpi -c conda-forge openmpi -y           # mpirun 5.0.11
cmake -S . -B build-mpi -DRCD_MPI=ON                       # mpicxx found on PATH
cmake --build build-mpi -j                                 # -> bin/rcd_mpi_gcc
MPIRUN=$HOME/.conda/envs/rcdmpi/bin/mpirun \
  tests/golden/check.sh --variant mpi --np 2 -b bin/rcd_mpi_gcc
```

Two properties of the MPI runs, both deliberate:

* **One reference per rank count.** The work split is part of what determines the output, so np=1 and
  np=2 are different programs to compare against, not two ways of running the same one.
* **The transcript is hashed as a sorted set of lines when np>1.** Which rank reaches the pipe first
  is not reproducible; the lines themselves are. Every produced file keeps its order, and the files
  are the primary signal because rcd writes them from the master rank only.

The Intel flavour needs `icpx`, which is not on any ordinary channel: the `intel` conda channel is
retired and answers `HTTP 403 FORBIDDEN`, and the replacement is the full index URL.

```bash
conda create -n rcdintel \
  -c https://software.repos.intel.com/python/conda -c conda-forge \
  dpcpp_linux-64 mkl -y                                   # icpx 2026.2.1, mkl 2026.2.2
export PATH=$HOME/.conda/envs/rcdintel/bin:$PATH MKLROOT=$HOME/.conda/envs/rcdintel
cmake -S . -B build-intel -DRCD_INTEL=ON && cmake --build build-intel -j   # -> bin/rcd_intel
LD_LIBRARY_PATH=$HOME/.conda/envs/rcdintel/lib \
  tests/golden/check.sh --variant intel -b bin/rcd_intel
```

Record a flavour reference with `GOLDEN_COMPILER` set, so the file says which toolchain produced it;
for any label containing `intel`, an `icpx` on `PATH` is filled in automatically. A per-toolchain
reference without its toolchain is just a number.

### The Intel + MPI combination

`-DRCD_INTEL=ON -DRCD_MPI=ON` is documented in `CMakeLists.txt` and had never been built until
2026-12-16. It needs one hint that the plain MPI build does not: with `icpx` as the C++ compiler,
`find_package(MPI)` locates `mpicxx` and reports version 3.1 but cannot derive the header directory
from it, and fails with `Could NOT find MPI_CXX (missing: MPI_CXX_HEADER_DIR)`. Point it there:

```bash
conda create -n rcdmpi -c conda-forge openmpi -y
cmake -S . -B build-intelmpi -DRCD_INTEL=ON -DRCD_MPI=ON \
      -DCMAKE_CXX_COMPILER=$HOME/.conda/envs/rcdintel/bin/icpx \
      -DMPI_CXX_COMPILER=$HOME/.conda/envs/rcdmpi/bin/mpicxx \
      -DMPI_CXX_HEADER_DIR=$HOME/.conda/envs/rcdmpi/include \
      -DMPI_CXX_LIB_NAMES=mpi \
      -DMPI_mpi_LIBRARY=$HOME/.conda/envs/rcdmpi/lib/libmpi.so
cmake --build build-intelmpi -j            # -> bin/rcd_mpi_intel
LD_LIBRARY_PATH=$HOME/.conda/envs/rcdintel/lib:$HOME/.conda/envs/rcdmpi/lib \
MPIRUN=$HOME/.conda/envs/rcdmpi/bin/mpirun \
  tests/golden/check.sh --variant intelmpi --np 2 -b bin/rcd_mpi_intel
```

Do not set `-DCMAKE_CXX_COMPILER` to `mpicxx` to get MPI in. The wrapper resolves to `g++`, the
compiler id becomes `GNU`, and the identity guard after `project()` stops the configure, which is
exactly what it is for.

How far apart the four recorded flavours are, in differing hash rows out of 478 (2026-12-30, chaconlib with the `writeVDW`/`writeELE` fix):

| comparison | differing rows |
|---|---|
| gcc np=1 vs mpi np=1 | 18, and all 18 are `_stdout` |
| intel np=1 vs intelmpi np=1 | 18, all `_stdout` |
| gcc np=1 vs intel np=1 | 270 |
| gcc np=1 vs intelmpi np=1 | 273 |
| mpi np=2 vs intelmpi np=2 | 267 |

The two 18s are the rank banner in the transcript: at one rank, adding MPI changes no byte of any
produced file, in either compiler's build. Every large number traces to the Intel toolchain, not to
MPI.

### Two ways a flavour reference goes stale without a code bug

* **The BLAS the binary loads.** `--linear` calls `dgelsd`. A build configured with
  `-DCMAKE_PREFIX_PATH=<conda env>` links that env's `libopenblas` through a RUNPATH instead of the
  system one, and the last digits of `*_dh.txt`, `*_len.txt` and `*_val.txt` change (1e-12), which
  moves 50 hashes. Configure the MPI flavour as documented above, without a prefix path, and check
  with `ldd` that `libopenblas.so.0` is the system one.
* **Refactors under `icpx`.** The default `-fp-model=fast` lets the compiler reorder arithmetic, so
  moving the same expressions into a helper (the `der_anchor` split of 2026-12-29) changes the Intel output by
  1e-12 to 1e-9 although gcc, and `-fp-model=precise`, give identical bytes. After a refactor the Intel
  references may need regenerating even when nothing changed numerically.
  Control: the builds just before and just after that split, both built with
  `-DCMAKE_CXX_FLAGS=-fp-model=precise` against the same chaconlib (its wording cleanup of 2026-12-28), give identical hashes in all 478 rows (every case of the non-MPI Intel flavour at
  np=1: 406 rows plus 72 KORP rows). The MPI Intel flavours were not rebuilt for this control.

### Header fields

The `# bin=` line of a reference is informational and is not compared. It now records the binary with
its `bin/` prefix (`bin/rcd_gcc` in `hashes.txt`, `bin/rcd_mpi_gcc` in the MPI references; the Intel ones
already had it). Before the gcc and MPI references were regenerated on 2026-12-30 it was a free-text note (`hashes.txt`) or the bare name
(`rcd_mpi_gcc`).

## Regenerating the reference

Only after a change that is *supposed* to alter output, and with the diff read first:

```bash
tests/golden/check.sh --update
tests/golden/check.sh            # confirm it is reproducible, not just self-consistent
```

The second run matters: `--update` is self-consistent by construction, so only a fresh
`check.sh` proves the new hashes are reproducible.

## Limits

* **A default `check.sh` says nothing about MPI.** `bin/rcd_gcc` is built without `MPI_RELEASE`, so
  every MPI statement is compiled out of that binary. The MPI flavour is covered, but only when you
  run `--variant mpi` explicitly, and only on a machine with an MPI toolchain installed. A PASS from
  the default invocation is not evidence about MPI; see the section above.
* **The Intel reference is not portable, and the difference is not cosmetic.** With `icpx` 2026.2.1
  and `-qmkl=sequential`, 270 of 478 rows differ from the gcc reference, and `1a8dA_closed.pdb`
  differs in several cases. Same seed, same input, same case: the floating-point
  drift moves accept/reject decisions, so an Intel run is a different sample, not the same sample
  printed differently. `hashes_intel.txt` therefore locks in this machine's `icpx` + MKL + CPU;
  `-qmkl` and `-xHost`-class dispatch pick kernels by microarchitecture, so agreement with cluster
  numerics needs the reference recorded on the cluster.
* **`--presampling` without `--bump_filter` has no case.** It hung with MPI until 2026-12-23;
  `ISSUES.md` section 2 has the commands and the fix.
* Hashes are tied to the build flags in `CMakeLists.txt`. A rebuild with the same flags reproduces
  them; changing optimisation levels has not been checked and may not.
* Cases use the first two lines of each benchmark. Widening coverage means adding a row to
  `cases.sh` and regenerating, which costs about a minute per case.
