# RCD
Random Coordinate Descent (RCD) is a versatile loop closure tool to efficiently generate loop ensembles. The algorithm solves the loop closure problem by optimizing randomly selected bonds and updating loop conformations using spinor matrices (Geometric Algebra). There is a complete 
an online protein loop prediction server is available at <a href="http://rcd.chaconlab.org/">rcd.chaconlab.org</a>

## References

<b>Original method (loop sampling)</b>
<p>Chys P and Chacón P (2013). Random coordinate descent with spinor-matrices and geometric filters for efficient loop closure. J. Chem. Theory Comput. 9:1821-1829. <a href="http://pubs.acs.org/doi/abs/10.1021/ct300977f"><img src="https://chaconlab.org/images/publications/pubmed.jpg" alt="" align="top" border="0" /> </a><a href="https://chaconlab.org/PDF/jctc2013.pdf"><img src="https://chaconlab.org/images/publications/acrobaticon4.gif" alt="" width="16" border="0" /></a></p>
<p><b>Server method (include refinement)</b></p>
<p>López-Blanco JR, Canosa-Valls AJ, Li Y, and Chacón P (2016). RCD+: Fast loop modeling server. Nucl. Acids Res. 44 (W1): W395-W400. <a href="http://nar.oxfordjournals.org/content/44/W1/W395"> <img src="https://chaconlab.org/images/publications/pubmed.jpg" alt="" align="top" border="0" /></a> <a href="https://chaconlab.org/PDF/NARS2016.pdf"><img src="https://chaconlab.org/images/publications/acrobaticon4.gif" alt="" width="16" border="0" /></a></p>

## Quick start

```bash
git clone https://github.com/chaconlab/rcd.git
cd rcd
cmake -S . -B build
cmake --build build -j
```

The program is `rcd`, and the GCC build writes it to `bin/rcd_gcc`. The static libraries
(`tools`, `pdb`, `volume`, `energy`, `ga`) are intermediate and stay in `build/lib`. There is no
`install` step, as the old Eclipse build had none: run `bin/rcd_gcc` from the repository and point it
at the data files (`dunbrack.bin`, `loco.score`, and `CDRS.bin`, `dunbrackTCB.bin`,
`dunbrackTCBIG.bin` under `src/rcd/`) with `-x` / `--energy_file`.

```bash
cd rcd_seok12
head -2 seok12.txt > test2.txt
../bin/rcd_gcc test2.txt -e 1 --energy_file ../src/libenergy/loco.score \
  -x ../src/libenergy/dunbrack.bin -n 50 -r -t 0.90 -d 0.5 --linear --bench -o smoke
```

It writes a `smoke/` directory in `rcd_seok12/`, with `results.txt` and one `<case>_closed.pdb` per
case, in a few seconds. `-n 50` is a smoke run: the golden reference is recorded at `-n 300` (Tests).

chaconlib, which carries the shared libraries and the command-line parser, is fetched at configure
time at the commit in `RCD_CHACONLIB_TAG`, so the first configure needs network. An existing checkout
can be used with `-DFETCHCONTENT_SOURCE_DIR_CHACONLIB=<path>`.

`bin/` holds the binaries this repository ships, and they are tracked. There is no `RCD_BIN_DIR`
option: every build tree against one checkout overwrites them, so run a verification build from a copy
of the tree if the shipped binaries must stay untouched. `build*/` is git-ignored.

## Requirements

| Dependency | Needed for | Notes |
|---|---|---|
| CMake 3.16 or newer | configure | `cmake_minimum_required(VERSION 3.16)` |
| A C++ compiler | everything | GCC `g++` by default; Intel oneAPI `icpx` with `-DRCD_INTEL=ON` |
| chaconlib | `tools`, `pdb`, `volume`, `energy`, `ga` and `chacon::cli` | fetched by CMake `FetchContent` at `RCD_CHACONLIB_TAG`; override the source with `-DFETCHCONTENT_SOURCE_DIR_CHACONLIB=<path>` |
| LAPACK | `rcd`, for the `--linear` closure (`dgelsd`) | `find_package(LAPACK)`. On Debian/Ubuntu `sudo apt install liblapack-dev`; otherwise `-DCMAKE_PREFIX_PATH=<dir>`. Not used by the Intel flavour, which takes MKL (`-qmkl=sequential`) |
| An MPI C++ toolchain | `rcd_mpi_*` only | `find_package(MPI COMPONENTS CXX)`, required with `-DRCD_MPI=ON`; e.g. `libopenmpi-dev` or `libmpich-dev`, or the cluster's OpenMPI module |
| `librt` | `rcd` | linked directly; part of glibc on Linux |

## Build options

| Option | Default | Effect |
|---|---|---|
| `RCD_MPI` | `OFF` | Build the MPI version: defines `MPI_RELEASE` and links `MPI::MPI_CXX`. The executable becomes `rcd_mpi_<flavour>`. |
| `RCD_INTEL` | `OFF` | Use Intel `icpx` and MKL instead of the compiler CMake finds and LAPACK. Every target is `-O3`; libraries add `-inline-level=2`. |
| `RCD_USE_ENV_FLAGS` | `OFF` | Keep `CXXFLAGS`/`CFLAGS`/`CPPFLAGS`/`LDFLAGS` from the environment. By default they are cleared before `project()`, so an active conda environment cannot change the build flags and the numbers with them. |
| `RCD_BUILD_EXTRA_TOOLS` | `OFF` | Also build `rasp` (RASP side-chain repacking) and `rang` (random phi/psi generation). |
| `RCD_CHACONLIB_TAG` | `6685764` | chaconlib commit to build against. |
| `RCD_RASP_DATA` | empty | Last-resort directory of `RASP.ini` and `bbdep11.bin`, compiled into `rasp`. `rasp` looks first in `$RASP_DATA`, next to its executable and in `../src/rasp` from it, so the repository's `bin/rasp_gcc` needs nothing. Only with `RCD_BUILD_EXTRA_TOOLS=ON`. |
| `CMAKE_BUILD_TYPE` | `Release` | Keep the default; the optimisation flags of every target are set explicitly in `CMakeLists.txt`, and `CMAKE_CXX_FLAGS_RELEASE` is left empty so no `-DNDEBUG` is added. |

No target is built with `-U_FORTIFY_SOURCE`, so glibc's `_FORTIFY_SOURCE` stays on tree-wide. The old
build carried that flag on `tools`, `pdb` and `volume` because the static element table of `libpdb`
copied 2-character symbols into `Element::sym`, then declared `char sym[2]`, and the terminating NUL
wrote one byte past it: with `-D_FORTIFY_SOURCE=3` that aborted in the global constructors, before
`main()`. It is fixed in the source instead, in chaconlib's `src/libpdb/include/Atomo.h`, where
`Element::sym` is `char sym[3]`. The extra byte comes out of padding that was already there, so
`sizeof(Element)` (60) and every field offset are unchanged, and the scientific output is
byte-identical to the pre-fix build (see below).

## Other flavors

MPI:

```bash
cmake -S . -B build-mpi -DRCD_MPI=ON && cmake --build build-mpi -j     # -> bin/rcd_mpi_gcc
```

Intel oneAPI (source `setvars.sh` first, so `icpx` and MKL are on the path):

```bash
cmake -S . -B build-intel -DRCD_INTEL=ON && cmake --build build-intel -j   # -> bin/rcd_intel
```

Intel and MPI together. With `icpx` as the C++ compiler `find_package(MPI)` locates `mpicxx` but
cannot derive the header directory from it, so point it there:

```bash
cmake -S . -B build-impi -DRCD_INTEL=ON -DRCD_MPI=ON \
      -DMPI_CXX_HEADER_DIR=<mpi prefix>/include -DMPI_CXX_LIB_NAMES=mpi \
      -DMPI_mpi_LIBRARY=<mpi prefix>/lib/libmpi.so \
  && cmake --build build-impi -j                                        # -> bin/rcd_mpi_intel
```

Do not set `-DCMAKE_CXX_COMPILER` to `mpicxx` to get MPI in: the wrapper resolves to `g++`, the
compiler id becomes `GNU`, and the identity check after `project()` stops the configure.

The optional extras:

```bash
cmake -S . -B build-extra -DRCD_BUILD_EXTRA_TOOLS=ON && cmake --build build-extra -j   # -> bin/rasp_gcc, bin/rang_gcc
```

## Tests

There is no `ctest` wiring. The gate is the golden harness:

```bash
tests/golden/check.sh
```

It runs 15 fixed loop-closure cases, with the clock pinned by an `LD_PRELOAD` stub because rcd has no
seed option, and compares the sha256 of every file each case produces plus its normalised transcript
against `tests/golden/reference/hashes.txt`: 406 hashes. Two further cases cover `-e 5`, rcd's default
KORP energy model, and are skipped with a report unless `src/libenergy/korp6Dv1.bin` is present (see
`./download_korp.sh`); where it is, their 72 hashes are checked against `reference/hashes_korp.txt`
too. Exit status is 0 only when every hash matches.
`--variant mpi`, `intel` and `intelmpi` compare against their own reference, because a different build
flavour is a different program. `tests/golden/README.md` documents the flags, what is normalised and
why, and how to build each flavour.

## How equivalence was verified

The CMake build was checked against the deleted Eclipse makefiles by building both from the same
commit with the same `g++` and diffing their outputs. rcd has no seed option (`seed = time(0) + pid`,
`pid == 0` in the serial build, plus `srand(time(NULL))`), so `time()` is pinned with an `LD_PRELOAD`
stub to make runs reproducible:

```c
/* faketime.c: gcc -O2 -fPIC -shared -o faketime.so faketime.c */
#include <time.h>
#define FIXED 1700000000
time_t time(time_t *t) { if (t) *t = (time_t) FIXED; return (time_t) FIXED; }
```

```bash
# old build (from a worktree of the pre-migration commit): run `make -j4 all` in each
# module's generated GCC build directory under src/<module>/, for libtools, libpdb,
# libvolume, libenergy and libga (each archives lib/<module>_gcc.a), and then in the
# generated build directory under src/rcd/, which links bin/rcd_gcc.
# new build
cmake -B build && cmake --build build -j         # -> bin/rcd_gcc

# run both, from a scratch directory holding the inputs
for BIN in /path/old/bin/rcd_gcc /path/new/bin/rcd_gcc; do
  LD_PRELOAD=/path/faketime.so $BIN test2.txt -e 1 \
    --energy_file /path/src/libenergy/loco.score -x /path/src/libenergy/dunbrack.bin \
    -n 300 -r -t 0.90 -d 0.5 --linear --loco_best 50 --bench -o out_$(basename $(dirname $BIN))
done
diff out_old out_new
```

`test2.txt` is the first two lines of `rcd_seok12/seok12.txt` with those two PDBs alongside it. With
the stub at `1700000000` both binaries produce `1a8dA_closed.pdb` with md5
`6c7f0774d1aa9f0f4884a25fb142ece3` and `1arbA_closed.pdb` with md5 `6f4f7fb11d7dd6c830f27d894f899b84`;
20 of the 23 output files are byte-identical and the 3 that differ (`*.log`, `results.txt`) differ only
in their wall-clock timing columns. The same holds for a `rcd_seok8` case (`135l`, `1btl`).

The stub value is a sensitivity control, not a way to make the outputs trivially constant: moving it to
`1700000001` changes `1a8dA_closed.pdb` to md5 `7c90dad72f3ba0002f44a1fa44d5e79a`. Every sample is
seed-determined, so an identical hash across the two build systems means the whole 300-path sampling
and closure sequence agreed, not just a rounded summary.

`korp6Dv1.bin` is not fetched here, so the comparison uses the bundled ICOSA table (`-e 1` +
`loco.score`) rather than the KORP default.

## Downloading the KORP energy file

The KORP energy file `korp6Dv1.bin` (~316 MB) is not included in the repository.
Download it with:

```
./download_korp.sh            # saves it as src/libenergy/korp6Dv1.bin
./download_korp.sh /some/dir  # or to another directory
```
(it is fetched from https://chaconlab.org/downloads/korp6Dv1.bin and its size is checked).

## RCD EXAMPLES


In the sub-directories rcd_seok8/ and rcd_seok12/ we have included the 8 and 12
residues long benchmarks (20 cases each) used in the RCD+ paper. 

We strongly recommend to run RCD in parallel. To perform the loop closure in 
parallel (with MPI) just copy and paste the following commands:

Go to the test directory:

```bash
cd rcd_seok12
```
  
And model the 100 lowest energy candidates from a total sampling of 1000 decoys for
20 12-residues long cases:

```bash
mpirun -np 6 ../bin/rcd_mpi_gcc seok12.txt -n 1000 -r -t 0.90 -d 0.5 --linear -x ../src/libenergy/dunbrack.bin --energy_file ../src/libenergy/korp6Dv1.bin --loco_best 100 --bench -o mybasename
```


Despite we strongly recommend running RCD in parallel, you can also use the 
sequential version of RCD (same options, without mpirun):

```bash
../bin/rcd_gcc seok12.txt -n 1000 -r -t 0.90 -d 0.5 --linear -x ../src/libenergy/dunbrack.bin --energy_file ../src/libenergy/korp6Dv1.bin --loco_best 100 --bench -o mybasename
```

The input file (seok12.txt) is a plain text input file. That uses the
following simple format, one loop per line:

  <PDB_file> [Start_index] [End_index] [Chain_ID] [Loop_sequence]

 For example:
 
  1a8dA.pdb    155  166  A DLPDKFNAYLAN
  1arbA.pdb    182  193  A WQPSGGVTEPGS
  [and so on...]

 The other options were those used in the recent RCD+ server paper:
 
   -n <int>,  --nloops <int>
      Number of loops sampled. 

   -r,  --randomize
      Randomize bond lengths and valence angles (small perturbation).

   -t <float>,  --threshold <float>
      Threshold for neighbor-dependent Ramachandran filter. Using 0.90 
     accounts for the 90% of probability. (default=0.98)
      
   -x <string>,  --rama_file <string>
      Dunbrack's Probability Density Function.

   --energy_file <string>
      Introducing a ICOSA energy data file (loco.score) enables
     ICOSA energy calculations. 

   -o <string>,  --name <string>
      Output directory basename. By default, current date will be used as
     basename (e.g. run__11_May_2016__13h_23_06).

   --linear
      Enable the analytic linear closure method. (default= disabled) 

   -d <float>,  --rmsd <float>
      Minimum anchor RMSD distance in Angstroms (default=0.1) 

   --xtc
     Saves the Multi-PDB outputs (*_closed, *_initial and *_traj) as GROMACS
     .xtc files, each plus a one-model PDB with the atom names (*_top.pdb).
     (default=disabled)

   --bench
      Considers non-native workflow but just using native-coordinates for
     RMSD benchmarking. (default = disabled)

Note that both dunbrack.bin and korp6Dv1.bin files are required to use the
neighbor-dependant Ramachandran sampling and the KORP energy filtration,
respectively. Please, provide their absolute or relative path in the command.

You can check the closed loops (*_closed.pdb file) with your favourite 
molecular visualization program (e.g. VMD).

RCD outputs the following files by default:

  <loop_PDB_name>_closed.pdb --> All closed loop models produced by RCD at
  selected Coarse-Graining level (a single Multi-PDB file).

  results.txt --> RCD's summary results file (plain text).

  <loop_PDB_name>_dh/val/len.pdb --> Text files with dihedral (dh), valence 
  angles (val), and bond lengths (len) of all closed loops.

  <loop_PDB_name>_rmsd.txt --> Text file with loop RMSD vs. native and ICOSA or
  Bumps energies.
  
  <loop_PDB_name>.log --> Log file with detailed run options data.
  
In case you need more help to use RCD, please, feel free to contact us!


## Quick test (MPI)

A short check that the MPI build works, using the first two cases of the 12-residue benchmark
(build with `-DRCD_MPI=ON` and run `./download_korp.sh` first):

```bash
cd rcd_seok12
head -2 seok12.txt > test2.txt
mpirun -np 6 ../bin/rcd_mpi_gcc test2.txt -n 1000 -r -t 0.90 -d 0.5 --linear -x ../src/libenergy/dunbrack.bin --energy_file ../src/libenergy/korp6Dv1.bin --loco_best 100 --bench -o mytest
```

It takes about 45 s with 6 processes. `mytest/results.txt` should contain one line per case, with
results close to these (runs are random, so small differences are normal):

| PDB   | Avg RMSD [A] | Min RMSD [A] | Closed [%] |
|-------|--------------|--------------|------------|
| 1a8dA | ~5.4         | ~2.5         | ~43        |
| 1arbA | ~4.0         | ~1.2         | ~7         |
