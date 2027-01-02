# RCD issues found during the refactor

Item 1 is open: it changes numerical output and needs the authors' intent, so it is recorded instead
of patched. The MPI hang of item 2 and items 3 and 4 were fixed on 2026-12-23. Line numbers are for branch `cmake` as of
2026-12-04. Reproduce the golden runs with `tests/golden/check.sh` (see `tests/golden/README.md`).

---

## 1. Dunbrack initialisation guards the wrong marker (`rcd.cpp:4276-4303`)

**Severity: changes results, but not on the default option set.**

### The code

Inside the `ramachandran_check_aux == 2` branch (the Dunbrack starting-angle initialisation), each
non-omega dihedral of the initial loop is written unconditionally:

```cpp
if(psimarker[i] == 0) // PHI
{
    if(reverse == 0)
        if(marker[i+1] == 1)      // <-- tests the *partner* PSI, not this angle
            angle_r = (double)phi;
    else
        if(marker[i-1] == 1)      // <-- same here
            angle_r = (double)phi;
}
else // PSI
{
    ...
}

dihedral_angle[i+1] = angle_r + 0.087*(rg->Random() - 0.5);   // 4302: no marker test
```

Two things follow from testing the partner's marker instead of the angle's own `marker[i]`:

1. When the guard passes, the angle is drawn from the Dunbrack maps even if `marker[i] == 0` says
   it is not mobile.
2. When the guard fails, `angle_r` is not assigned at all, so line 4302 writes the value left over
   from the previous iteration of this loop.

Both `marker[i] == 1` guards of the neighbouring branches (`ramachandran_check_aux == 0` at 4183,
`== 1` at 4199) test the angle's own marker, so the convention elsewhere is the opposite of this
one.

### When a marker is actually 0

`marker` is built at 2253-2307. Inside the index range of this loop (`3 <= i < nr_atoms_loop-3`)
the only angle that can be marked non-mobile is a proline's PHI:

```cpp
else if (residuemarker[i]==2) // proline
{
    if(ramachandran_inside == 2 && ramachandran_check == 2)
        marker[3*i + 1] = 1;   // Dunbrack maps do carry proline PHI
    else
        marker[3*i + 1] = 0;   // "PRO has no PHI... (without Dunbrack)"
}
```

`ramachandran_check` is `-b` and `ramachandran_check_aux` is a copy of it (1316), so the branch is
entered exactly when `-b 2`. The proline PHI is therefore only frozen when `-b 2` is combined with
`-i 0` or `-i 1`, which is not the default (`-i` defaults to 2 as well).

Consequences for a loop containing a proline, under `-b 2 -i 0`:

* the proline PHI is drawn from the Dunbrack maps although it is marked non-mobile (its partner PSI
  is mobile, so the guard passes);
* the proline PSI takes the `angle_r` left over from the preceding PHI instead of its own draw
  (the guard for that PSI reads `marker[i-1]`, i.e. the frozen proline PHI, and fails).

### Evidence

`1a8dA` (loop `DLPDKFNAYLAN`, proline at 157), 60 sampled loops, `--save_initial`, everything else
as the README case. Angles recomputed from the saved initial coordinates.

Proline PHI across the initial ensemble:

| flags | PHI(157) over 50 initial loops |
|---|---|
| `-b 0 -i 0` (free init, PHI stays native) | `71.45 +/- 0.05` deg, i.e. pinned |
| `-b 2 -i 0` | spread over `50.8 - 81.8` deg, i.e. drawn from the Dunbrack proline basin |

Proline PSI taking the previous angle, counted as models with `|PSI(157) - PHI(157)| < 3 deg`:

| flags | initial loops with PSI(157) == PHI(157) |
|---|---|
| `-b 2 -i 0` | 21 / 50 |
| `-b 2 -i 2` (default) | 0 / 50 |

The 21/50 is the share of loops initialised in the forward direction; the reverse direction reaches
a different pair of markers and does not show the copy.

### Not a problem

* **Default runs are unaffected.** With `-b 2 -i 2` the proline PHI marker is 1 by design, so the
  guard and the intent agree. The README, the server workflow and every `rcd_seok*` example use the
  defaults.
* **The GCC `-Wmaybe-uninitialized` warning at 4302 is a false positive.** `angle_r` is read at the
  first non-omega index `i = 4`, which is PHI of the first loop residue, and that guard reads
  `marker[5]` (PSI of the same residue), which is set to 1 for every residue at 2271 and never
  cleared. The stale-value path only opens for a PSI whose preceding residue is a proline, which is
  never the first iteration.

### What a fix would need

Whether `-b 2 -i 0` is a supported configuration at all. If it is, the guard should read the
angle's own marker and the write at 4302 should be skipped when that marker is 0, which changes
output for that flag combination. If it is not supported, the cheaper fix is to reject `-b 2` with
`-i != 2` at option parsing. Either decision belongs to the authors.

---

## 2. No MPI code path has ever been executed by a test (`rcd.cpp`, `MPI_RELEASE` regions)

**Severity: a green serial run proves nothing about the code below. Read this before touching any
`#ifdef MPI_RELEASE` block, and before trusting a green golden run as evidence about MPI.**

### Status update, 2026-12-16: MPI is now built and run locally

An OpenMPI 5.0.11 toolchain was installed in a build-only conda env
(`~/.conda/envs/rcdmpi`), `-DRCD_MPI=ON` compiles, and `tests/golden/check.sh` gained
`--variant mpi [--np N]`, which compares against `reference/hashes_mpi.txt` (np=1) or
`reference/hashes_mpi_np2.txt` (np=2) rather than against the gcc reference. Everything below still
holds for anyone working on a machine without that env: the default `check.sh` covers only the serial
binary, and an MPI or Intel build is a different program with its own reference.

### What the gcc gate does and does not cover

`tests/golden/check.sh` with no `--variant` runs `bin/rcd_gcc`, built without `MPI_RELEASE`, so every
MPI statement is compiled out of that binary. A refactor that passes it has proved nothing about MPI
behaviour; run the `mpi` variant for that.

The rule used during the `main()` decomposition was that no MPI call may move across a
`pid == 0` / `pid != 0` guard, because the two halves of a hand-shake are matched by call count
rather than by call site, and nothing in the build would notice if they stopped matching. That rule
protects against making things worse; it cannot protect against what is already there.

### `--presampling` without `--bump_filter` hung (FIXED 2026-12-23)

Two `MPI_Bcast` calls exchange `bump_cutoff`, one per rank, in different branches with different
guards (line numbers for the `refactor/rcd-solid` branch of the refactor, which no longer exists):

| rank | site | guard |
|---|---|---|
| worker | `rcd.cpp:3937` | `pid!=0 && presampling_switch` |
| master | `rcd.cpp:5530` | `pid==0 && bump_filter && presampling_switch && !presampling_continue` |

`--presampling N` sets `presampling_switch` on its own (`rcd.cpp:515`); `bump_filter` is set only by
`--bump_filter` (`rcd.cpp:524-527`). So with `--presampling` and without `--bump_filter`, every
worker blocks in `MPI_Bcast` and rank 0 never calls it. The run hangs.

### Fix

Both ranks now test one value, `presampling_bcast = presampling_switch && bump_filter`: the worker
before its `MPI_Bcast`, and the master when it reduces its share of cycles to `cycles/np` at the
start. The master's broadcast already sat behind the same condition. Without the bump filter there is
nothing to pre-sample, so the run does the standard iterations, as the serial program does.

**Reproduced 2026-12-16**, with the OpenMPI 5.0.11 env and a build of this branch. It reproduces
identically on `rcd_mpi_gcc` and on `rcd_mpi_intel` (icpx 2026.2.1), so it is a rank-handshake
property, not a toolchain artefact:

```bash
cd /tmp/rcd-mpi-hang                       # loops.txt = first two lines of rcd_seok12/seok12.txt
mpirun -n 2 rcd_mpi_gcc loops.txt -e 1 --energy_file .../loco.score -x .../dunbrack.bin \
       -n 60 --presampling 50                      > A2.log 2>&1; echo $?
mpirun -n 2 rcd_mpi_gcc loops.txt -e 1 --energy_file .../loco.score -x .../dunbrack.bin \
       -n 60 --presampling 50 --bump_filter        > B2.log 2>&1; echo $?
```

| run | result |
|---|---|
| `--presampling 50`, no `--bump_filter` | exit **124**, killed by a 240 s timeout |
| same plus `--bump_filter` | exit **0**, completes |

`-n` must be at least `--presampling`: rcd rejects `n < presampling` up front ("The total number of
loops (20) is lower than presampling steps (50)"), which is what makes an under-sized first attempt
look like an instant failure rather than a hang.

With the fix, 1, 2 and 3 ranks finish in 3 s and write the 60 loops of each protein, while the previous
build is still stopped after 90 s. The golden references (serial, and 1 and 2 ranks) do not change.

---

## 3. Allocation failure messages named the wrong array (FIXED 2026-12-23)

Three of the allocate-or-die blocks report a different array from the one they were
allocating:

| allocated | message says |
|---|---|
| `ramaps` | `Sorry, unable to allocate maps memory!!!` |
| `binmaps` | `Sorry, unable to allocate maps memory!!!` |
| `accs_psi[j]`, `accs_psi[j][i]` | `Sorry, unable to allocate accs_phi memory!!!` |

The blocks are otherwise identical to their correctly-labelled neighbours, so this is a
copy-paste in the message string, not a swapped allocation: the pointer that is tested and
assigned is the right one in every case.

The three messages now name the array that failed. Only a run out of memory prints them.

## 4. rasp looked for its data in a fixed path (FIXED 2026-12-23)

`rasp` (optional, `-DRCD_BUILD_EXTRA_TOOLS=ON`) read `RASP.ini` and `bbdep11.bin` from
`/home/mon/git/sbg/src/rasp`, so it only worked on that machine. CMake now compiles in the path of
`src/rasp`; `-DRCD_RASP_DATA=<dir>` sets another one. It still seeds `rand()` with the time, so two
runs need not give the same output.

On 2027-01-02 `rasp` was deleted, with its data: nothing ran it. rcd's `--rasp`, parsed and never
read, was removed, and chaconlib's `librasp` and `librasp2` went the same day.
