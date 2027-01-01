#!/usr/bin/env bash
#
# Golden-output check for rcd.
#
# Runs a fixed set of loop-closure cases with the clock pinned and prints one
# hash per output file.  Two builds that produce the same hashes are
# output-identical on those cases; that is the gate every refactor step of
# REFACTOR_SURVEY.md has to clear.  See tests/golden/README.md.
#
#   tests/golden/check.sh                      # bin/rcd_gcc, all cases, compare
#   tests/golden/check.sh -b /path/to/rcd      # check another binary
#   tests/golden/check.sh --case s12_linear    # one case (repeatable)
#   tests/golden/check.sh --update             # rewrite reference/hashes.txt
#   tests/golden/check.sh --loops 30           # quick smoke run, not for reference
#   tests/golden/check.sh --variant mpi --np 2 -b .../rcd_mpi   # MPI build, 2 ranks
#
# A build flavour is a different program, so it gets its own reference.
# --variant gcc (the default) compares reference/hashes.txt; any other label
# compares reference/hashes_<label>.txt, plus _np<N> when --np is above 1. So
# --variant mpi --np 2 uses hashes_mpi_np2.txt and --variant intelmpi uses
# hashes_intelmpi.txt. Never compare a non-gcc build against hashes.txt: the
# numbers can differ legitimately, and a mismatch there says nothing about
# whether a refactor changed anything.
#
set -uo pipefail

RCD_ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)
GOLDEN="$RCD_ROOT/tests/golden"

BIN="$RCD_ROOT/bin/rcd_gcc"
WORK="${TMPDIR:-/tmp}/rcd_golden.$$"
NLOOPS=300
VARIANT=gcc
NP=1
UPDATE=0
LIST=0
KEEP=0
SELECTED=()

usage() { sed -n '3,24p' "${BASH_SOURCE[0]}" | sed 's/^# \{0,1\}//'; }

while [ $# -gt 0 ]; do
  case "$1" in
    -b|--bin)     BIN=$2; shift 2 ;;
    -o|--out)     WORK=$2; shift 2 ;;
    -n|--loops)   NLOOPS=$2; shift 2 ;;
    --variant)    VARIANT=$2; shift 2 ;;
    --np)         NP=$2; shift 2 ;;
    --case)       SELECTED+=("$2"); shift 2 ;;
    --update)     UPDATE=1; shift ;;
    --list)       LIST=1; shift ;;
    --keep)       KEEP=1; shift ;;
    -h|--help)    usage; exit 0 ;;
    *) printf 'unknown argument: %s\n\n' "$1" >&2; usage >&2; exit 2 ;;
  esac
done

# One reference per build flavour, and for MPI one per rank count as well: the
# work split is part of what determines the output, so np=2 and np=1 are
# different programs to compare against, not two ways of running the same one.
# Each case runs in its own directory, so a relative -b resolves against the
# last case dir, not the one the caller typed it in: the run would record every
# output as absent and look like a diff rather than a mistake. Resolve it here.
case "$BIN" in
  /*) ;;
  *)  found=$(command -v "$BIN" || true)
      [ -n "$found" ] || found="$PWD/$BIN"
      BIN=$found ;;
esac

# gcc keeps the historical file name. Any other flavour is a free-form label that
# names its own reference, so a new build combination (intelmpi, say) needs a
# reference file and no change here.
case "$VARIANT" in
  gcc)             REF="$GOLDEN/reference/hashes.txt" ;;
  *[!A-Za-z0-9_]*) printf 'invalid --variant %s: letters, digits and underscore only\n' "$VARIANT" >&2
                   exit 2 ;;
  *)               suffix=""
                   [ "$NP" != 1 ] && suffix="_np$NP"
                   REF="$GOLDEN/reference/hashes_${VARIANT}${suffix}.txt" ;;
esac
case "$VARIANT" in
  *mpi*) ;;
  *) if [ "$NP" != 1 ]; then
       printf '%s\n' '--np greater than 1 only means something for an MPI flavour' >&2
       exit 2
     fi ;;
esac

LOCO="$RCD_ROOT/src/libenergy/loco.score"
RAMA="$RCD_ROOT/src/libenergy/dunbrack.bin"
KORP="$RCD_ROOT/src/libenergy/korp6Dv1.bin"

source "$GOLDEN/cases.sh"

if [ "$LIST" = 1 ]; then
  for c in "${GOLDEN_CASES[@]}"; do IFS='|' read -r name list n _ <<< "$c"
    printf '%-20s %-24s %s loops\n' "$name" "$list" "$n"; done
  exit 0
fi

if [ ${#SELECTED[@]} -gt 0 ]; then
  for s in "${SELECTED[@]}"; do
    hit=0
    for c in "${GOLDEN_CASES[@]}"; do [ "${c%%|*}" = "$s" ] && hit=1; done
    [ "$hit" = 1 ] || { printf 'no such case: %s (--list shows the names)\n' "$s" >&2; exit 2; }
  done
fi

# Only a changed loop count demotes this to a smoke run; a --case subset is
# still comparable, against just those cases.
full_run=1
[ "$NLOOPS" = 300 ] || full_run=0
if [ "$UPDATE" = 1 ] && { [ "$full_run" != 1 ] || [ ${#SELECTED[@]} -gt 0 ]; }; then
  printf '%s\n' '--update needs every case at -n 300, otherwise it writes a partial reference' >&2
  exit 2
fi

[ -x "$BIN" ] || { printf 'no executable at %s (build it: cmake -B build && cmake --build build -j)\n' "$BIN" >&2; exit 2; }
[ -f "$LOCO" ] && [ -f "$RAMA" ] || { printf 'missing energy data: %s / %s\n' "$LOCO" "$RAMA" >&2; exit 2; }

# ---- time() stub ----------------------------------------------------------
# rcd seeds its RNG from time() (seed = time(0) + pid, plus srand(time(NULL))),
# so pinning time() makes every sample deterministic.  The value is a
# sensitivity control, not a constant-output trick: shifting it by one second
# changes every closed loop.
STUB="$WORK/faketime.so"
mkdir -p "$WORK" || exit 2
if [ ! -f "$STUB" ] || [ "$GOLDEN/faketime.c" -nt "$STUB" ]; then
  gcc -O2 -fPIC -shared -DFIXED="$GOLDEN_SEED" -o "$STUB" "$GOLDEN/faketime.c" || exit 2
fi

# loco_best must stay below -n, so scale it down for quick smoke runs.
loco_best=$(( NLOOPS / 6 )); [ "$loco_best" -lt 1 ] && loco_best=1
[ "$loco_best" -gt 50 ] && loco_best=50

hash_stream() { sha256sum | cut -d' ' -f1; }

# normalised hash of one produced file
hash_file() { # $1 = kind, $2 = path
  # A multi-rank transcript is hashed as a sorted set of lines: which rank got
  # to the pipe first is not reproducible, the lines themselves are.  Everything
  # else, including every produced file, keeps its order.
  if [ "$1" = stdout ] && [ "$NP" != 1 ]; then
    awk -v kind="$1" -v ROOT="$RCD_ROOT" -f "$GOLDEN/normalize.awk" "$2" | LC_ALL=C sort | hash_stream
  else
    awk -v kind="$1" -v ROOT="$RCD_ROOT" -f "$GOLDEN/normalize.awk" "$2" | hash_stream
  fi
}

run_case() { # $1 = "name|list|n|flags"
  IFS='|' read -r name list nlines flags <<< "$1"
  local dir="$WORK/$name" src="$RCD_ROOT/$list"

  rm -rf "$dir"; mkdir -p "$dir" || return 1
  head -n "$nlines" "$src" > "$dir/loops.txt"
  # the input list references its PDBs by bare name, so stage them beside it
  while read -r pdb _; do
    [ -f "$RCD_ROOT/$(dirname "$list")/$pdb" ] || { printf '%s: missing input %s\n' "$name" "$pdb" >&2; return 1; }
    cp "$RCD_ROOT/$(dirname "$list")/$pdb" "$dir/"
  done < "$dir/loops.txt"

  local expanded=${flags//@N@/$NLOOPS}
  expanded=${expanded//@LOCO_BEST@/--loco_best $loco_best}
  expanded=${expanded//@LOCO@/$LOCO}
  expanded=${expanded//@RAMA@/$RAMA}
  expanded=${expanded//@KORP@/$KORP}

  # With more than one rank all ranks share one stdout and their interleaving is
  # not deterministic, so the transcript is hashed as a sorted set of lines (see
  # hash_file).  The produced files are the primary signal: rcd writes them from
  # the master rank only.
  if [ "$NP" != 1 ]; then
    ( cd "$dir" && LD_PRELOAD="$STUB" "${MPIRUN:-mpirun}" -n "$NP" \
        "$BIN" loops.txt $expanded -o out ) > "$dir/_stdout" 2>&1
  else
    ( cd "$dir" && LD_PRELOAD="$STUB" "$BIN" loops.txt $expanded -o out ) \
        > "$dir/_stdout" 2>&1
  fi
  local rc=$?

  printf '%s\t%s\t_stdout\t%s\n' "$name" "$rc" "$(hash_file stdout "$dir/_stdout")"
  if [ -d "$dir/out" ]; then
    while IFS= read -r f; do
      local rel=${f#"$dir"/out/} kind=raw
      case "$rel" in
        *.log)       kind=log ;;
        results.txt) kind=results ;;
      esac
      printf '%s\t%s\t%s\t%s\n' "$name" "$rc" "$rel" "$(hash_file "$kind" "$f")"
    done < <(find "$dir/out" -type f | sort)
  else
    printf '%s\t%s\t_NO_OUTPUT_DIRECTORY_\t%s\n' "$name" "$rc" absent
  fi
  return 0
}

CURRENT="$WORK/hashes.txt"
CURRENT_KORP="$WORK/hashes_korp.txt"
# The KORP reference is per build flavour too: it is the same two cases, but an
# MPI or Intel build is a different program and its hashes are not comparable.
if [ "$VARIANT" = gcc ] && [ "$NP" = 1 ]; then
  REF_KORP="$GOLDEN/reference/hashes_korp.txt"
else
  REF_KORP="$GOLDEN/reference/hashes_korp_${VARIANT}$([ "$NP" = 1 ] || echo "_np$NP").txt"
fi
{
  printf '# rcd golden output hashes\n'
  # Record the path relative to the repo root when the binary is under it, so a
  # reference recorded from an out-of-tree copy stays readable in the repository.
  # bin_sha256 is what actually pins the binary.
  bin_field=${BIN#"$RCD_ROOT"/}
  printf '# bin=%s\n' "$bin_field"
  printf '# bin_sha256=%s\n' "$(hash_stream < "$BIN")"
  printf '# seed=%s loops=%s loco_best=%s\n' "$GOLDEN_SEED" "$NLOOPS" "$loco_best"
  printf '# variant=%s np=%s\n' "$VARIANT" "$NP"
  # A per-toolchain reference is meaningless without the toolchain. GOLDEN_COMPILER
  # records it; for the Intel flavour icpx on PATH is enough of a default.
  cc_line=${GOLDEN_COMPILER:-}
  if [ -z "$cc_line" ]; then
    case "$VARIANT" in
      *intel*) command -v icpx >/dev/null && cc_line=$(icpx --version | head -1) ;;
    esac
  fi
  [ -n "$cc_line" ] && printf '# compiler=%s\n' "$cc_line"
  [ "$NP" != 1 ] && printf '# mpirun=%s\n' "$("${MPIRUN:-mpirun}" --version | head -1)"
  printf '# generated=%s (informational, not compared)\n' "$(date -u +%FT%TZ)"
} > "$CURRENT"
: > "$CURRENT_KORP"

# Cases whose flags name @KORP@ need src/libenergy/korp6Dv1.bin, which is 317 MB
# and not in the repository.  They are the only coverage of -e 5, rcd's default
# energy model, so they run whenever the map is present and are reported as
# skipped when it is not.  Their hashes go to a separate reference so a clone
# without the map still has an exact, complete reference to match.
korp_present=0
[ -f "$KORP" ] && korp_present=1
if [ "$korp_present" = 1 ]; then
  printf '# korp=%s\n' "${KORP#"$RCD_ROOT"/}" >> "$CURRENT_KORP"
  printf '# korp_sha256=%s\n' "$(hash_stream < "$KORP")" >> "$CURRENT_KORP"
fi

failed=0
skipped_korp=0
for c in "${GOLDEN_CASES[@]}"; do
  name=${c%%|*}
  if [ ${#SELECTED[@]} -gt 0 ]; then
    hit=0; for s in "${SELECTED[@]}"; do [ "$s" = "$name" ] && hit=1; done
    [ "$hit" = 1 ] || continue
  fi
  flags=${c##*|}
  out="$CURRENT"
  case "$flags" in *@KORP@*) out="$CURRENT_KORP" ;; esac
  if [ "$out" = "$CURRENT_KORP" ] && [ "$korp_present" != 1 ]; then
    printf 'skipping %-20s needs %s (absent)\n' "$name" "$KORP" >&2
    skipped_korp=$(( skipped_korp + 1 ))
    continue
  fi
  printf 'running %-20s ' "$name" >&2
  run_case "$c" >> "$out" || { printf 'STAGED_FAILED\n' >&2; failed=1; continue; }
  printf 'done\n' >&2
done
if [ "$skipped_korp" != 0 ]; then
  printf '\n%s -e 5 case(s) skipped: %s is not present.  Without it this run does not\ncover rcd'\''s default energy model.\n' \
    "$skipped_korp" "$KORP" >&2
elif [ "$korp_present" = 1 ]; then
  printf '\n-e 5 cases ran against %s\n' "$KORP" >&2
fi

compare_against() { # $1 = reference, $2 = current, $3 = label
  local ref=$1 cur=$2 label=$3
  if [ ! -f "$ref" ]; then
    printf 'no reference at %s; run with --update\n' "$ref" >&2; return 1
  fi
  local rb="$WORK/ref.$label.body" cb="$WORK/cur.$label.body"
  grep "^[^#]" "$ref" | sort > "$rb"
  grep "^[^#]" "$cur" | sort > "$cb"
  if [ ${#SELECTED[@]} -gt 0 ]; then        # compare only the cases that ran
    awk -F'\t' -v names="${SELECTED[*]}" 'BEGIN{split(names,a," "); for(i in a) keep[a[i]]=1} keep[$1]' \
      "$rb" > "$rb.tmp" && mv "$rb.tmp" "$rb"
  fi
  # sorted on both sides: the reference is kept alphabetical, the run emits
  # case-table order, and a hash line is independent of the others
  if diff -u "$rb" "$cb" > "$WORK/diff.$label.txt"; then
    printf 'PASS  %s %s hashes match %s\n' "$(wc -l < "$cb")" "$label" "$ref"
    return 0
  fi
  printf 'FAIL  %s output differs from %s\n\n' "$label" "$ref" >&2
  sed -n '1,200p' "$WORK/diff.$label.txt" >&2
  return 1
}

status=0
if [ "$UPDATE" = 1 ]; then
  mkdir -p "$(dirname "$REF")"
  { grep "^#" "$CURRENT"; grep "^[^#]" "$CURRENT" | sort; } > "$REF"
  printf 'reference updated: %s\n' "$REF" >&2
  if [ "$korp_present" = 1 ]; then
    { grep "^#" "$CURRENT_KORP"; grep "^[^#]" "$CURRENT_KORP" | sort; } > "$REF_KORP"
    printf 'reference updated: %s\n' "$REF_KORP" >&2
  fi
elif [ "$full_run" != 1 ]; then
  # a subset or a shortened run is a smoke run: hashes are printed, not judged
  printf '\nSMOKE RUN (loops=%s, cases=%s): hashes printed above are not compared against the reference,\nwhich is built from every case at -n 300.\n' \
    "$NLOOPS" "$([ ${#SELECTED[@]} -eq 0 ] && echo all || echo "${#SELECTED[@]} selected")" >&2
else
  compare_against "$REF" "$CURRENT" main || status=1
  if [ "$korp_present" = 1 ]; then
    if [ ! -f "$REF_KORP" ]; then
      printf 'no reference at %s for the KORP cases; run with --update where the map is present\n' "$REF_KORP" >&2
      status=1
    else
      # The hashes only mean something for the map they were recorded from.
      ref_ksum=$(grep '^# korp_sha256=' "$REF_KORP" | cut -d= -f2)
      cur_ksum=$(grep '^# korp_sha256=' "$CURRENT_KORP" | cut -d= -f2)
      if [ -n "$ref_ksum" ] && [ "$ref_ksum" != "$cur_ksum" ]; then
        printf 'FAIL  %s is not the map %s was recorded from\n' "$KORP" "$REF_KORP" >&2
        printf '      reference %s\n      present   %s\n' "$ref_ksum" "$cur_ksum" >&2
        status=1
      else
        compare_against "$REF_KORP" "$CURRENT_KORP" korp || status=1
      fi
    fi
  fi
fi

printf '\n-- %s hash lines' "$(grep -c "^[^#]" "$CURRENT")"
[ -s "$CURRENT_KORP" ] && printf ', %s KORP hash lines' "$(grep -c "^[^#]" "$CURRENT_KORP")"
printf ' --\n'
grep '^[^#]' "$CURRENT"
[ -s "$CURRENT_KORP" ] && grep '^[^#]' "$CURRENT_KORP"

[ "$KEEP" = 1 ] && printf '\nrun directories kept in %s\n' "$WORK"
[ "$KEEP" = 1 ] || rm -rf "$WORK"
exit $status
