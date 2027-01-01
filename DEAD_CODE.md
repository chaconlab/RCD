# rcd: functions with no call site

Found 2026-12-14 by enumerating every function name lizard reports for `src/` and counting
word-boundary references to each across `src/**.{c,cpp,h}`. Listed here instead of being
deleted, and instead of being annotated in place, for one reason: most of these files are
byte-identical copies shared with korpm, FRODOCK and IMODFIT, and an in-place comment would
break that equality, which is the thing that lets a fix be diffed across the four trees.

Nothing here was removed. `tests/golden/check.sh` is the gate if that changes.

| function | definition | refs in rcd/src | also in korpm / FRODOCK / IMODFIT |
|---|---|---|---|
| `checkbb` | `src/libga/chain_manip.cpp:759` | 1 (definition only) | 0 / 0 / 0 |
| `checkoxyg` | `src/libga/chain_manip.cpp:718` | 1 | 0 / 0 / 0 |
| `standic_old` | `src/libga/chain_manip.cpp:404` | 1 | 0 / 0 / 0 |
| `isafrotatetreef2` | `src/libga/chain_manip.cpp:4668` | 1 | 0 / 0 / 0 |
| `isafrotatetreef_cg_old` | `src/libga/chain_manip.cpp:4242` | 2 (definition + `include/chain_manip.h:138`) | 0 / 0 / 0 |
| `clash2` | `src/libga/rcd_stuff.cpp:868` | 1 | 0 / 0 / 0 |
| `index2angle_beta` | `src/libga/rcd_stuff.cpp:2243` | 1 | 0 / 0 / 0 |
| `loco_energy2` | `src/libenergy/icosa.cpp:371` | 1 | 1 / 0 / 0 |
| `periodic_range2` | `src/libpdb/residue.cpp:897` | 1 | 1 / 1 / 1 |
| `reschar_from_resname` | `src/libpdb/residue.cpp:391` | 1 | 1 / 1 / 1 |

"1" means the only occurrence is the definition itself. For every row except
`isafrotatetreef_cg_old` there is also no declaration in any header, so the function is
unreachable from other translation units as well as uncalled within its own.

The `1` in the other-repo columns is that repo's own definition of the same copied file, not
a call. So `periodic_range2` and `reschar_from_resname` are dead in all four trees, and
`loco_energy2` is dead in rcd and in korpm.

## The one that matters

`loco_energy2` is 119 nloc with cyclomatic complexity 29 -- it is listed in the smell sweep as
a compound hot spot worth its own session, under the assumption that compound functions in
library code are on the critical path. It is not on any path. Before spending a verification
run splitting it, confirm whether it should simply go.

## What this list does not claim

- It is a name-based scan. A function reached through a function pointer, a macro that
  synthesises the call, or a linker script would still show 1 reference. None was found in
  these ten, but the scan cannot rule it out in general.
- It says nothing about the other three repos' copies beyond the reference counts in the
  table. Those trees have their own entry points.
- `isafrotatetreef_cg_old` differs from the rest: it is declared in
  `src/libga/include/chain_manip.h:138`, so a future caller could be added without touching
  the header. The others would need a declaration first.
