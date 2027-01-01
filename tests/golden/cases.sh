# Case table for check.sh.  Sourced, not executed.
#
# Each entry is  "name|input_list|first_n|flags".
#   input_list : file under the repo to copy into the run directory (together
#                with every PDB its lines reference)
#   first_n    : how many leading lines of that list to use
#   flags      : rcd arguments; @IN@ is the input list, @OUT@ the -o basename,
#                @LOCO@ the ICOSA table, @RAMA@ the Dunbrack maps,
#                @KORP@ the KORP table (only present if it was downloaded)
#
# The cases are chosen to reach different branches of main(), not just
# different amounts of the same work: analytic vs iterative closure, the
# switching protocol of the forward/backward rebuild, the free vs Dunbrack
# starting-angle initialisation (-b/-i), energy on vs off, the clustering and
# similarity outputs, and the extra output writers.
#
# -e is always explicit: the default is 5 (KORP) and korp6Dv1.bin is not in
# the repository.

GOLDEN_SEED=1700000000

# README reference case: same flags, same -n 300, same two cases as the
# "How equivalence was verified" section, which records the md5 of the closed
# PDBs.  Keep this one first so a failure here is immediately recognisable.
GOLDEN_ICOSA='-e 1 --energy_file @LOCO@ -x @RAMA@ -n @N@ -r -t 0.90 -d 0.5 --linear @LOCO_BEST@ --bench'

GOLDEN_CASES=(
  "s12_linear|rcd_seok12/seok12.txt|2|$GOLDEN_ICOSA"
  "s12_nolinear|rcd_seok12/seok12.txt|2|-e 1 --energy_file @LOCO@ -x @RAMA@ -n @N@ -r -t 0.90 -d 0.5 @LOCO_BEST@ --bench"
  "s12_free|rcd_seok12/seok12.txt|2|$GOLDEN_ICOSA -b 0 -i 0"
  "s12_forward|rcd_seok12/seok12.txt|2|$GOLDEN_ICOSA -s 0"
  "s12_reverse|rcd_seok12/seok12.txt|2|$GOLDEN_ICOSA -s 1"
  "s12_random_switch|rcd_seok12/seok12.txt|2|$GOLDEN_ICOSA -s 2"
  "s12_native|rcd_seok12/seok12.txt|2|$GOLDEN_ICOSA -f"
  "s12_nobench|rcd_seok12/seok12.txt|2|-e 1 --energy_file @LOCO@ -x @RAMA@ -n @N@ -r -t 0.90 -d 0.5 --linear @LOCO_BEST@"
  "s12_cluster|rcd_seok12/seok12.txt|2|$GOLDEN_ICOSA --simic --simcc --sim_text --clst_dis 1.0"
  "s12_noenergy|rcd_seok12/seok12.txt|2|-e 0 -x @RAMA@ -n @N@ -r -t 0.90 -d 0.5 --linear --bench"
  "s12_extra_output|rcd_seok12/seok12.txt|2|$GOLDEN_ICOSA --output_debug --save_initial --sim_text"
  "s12_flat_rand|rcd_seok12/seok12.txt|2|$GOLDEN_ICOSA --flat_rand"
  "s8_linear|rcd_seok8/seok8.txt|2|-e 1 --energy_file @LOCO@ -x @RAMA@ -n @N@ -r -t 0.90 -d 0.5 --linear @LOCO_BEST@ --bench"
  "s8_nolinear|rcd_seok8/seok8.txt|2|-e 1 --energy_file @LOCO@ -x @RAMA@ -n @N@ -r -t 0.90 -d 0.5 @LOCO_BEST@ --bench"
  "s8_free|rcd_seok8/seok8.txt|2|-e 1 --energy_file @LOCO@ -x @RAMA@ -n @N@ -r -t 0.90 -d 0.5 --linear @LOCO_BEST@ --bench -b 0 -i 0"

  # -e 5 is rcd's default energy model and until now had no case at all, because
  # korp6Dv1.bin (317 MB) is not in the repository.  These two are skipped, with
  # a report, wherever the map is absent; where it is present their hashes go to
  # reference/hashes_korp.txt and the map's own sha256 is checked first.
  # KORP reaches the closure through different map dimensions than ICOSA, so
  # both the analytic and the iterative path are covered here.
  "s12_korp_linear|rcd_seok12/seok12.txt|2|-e 5 --energy_file @KORP@ -x @RAMA@ -n @N@ -r -t 0.90 -d 0.5 --linear @LOCO_BEST@ --bench"
  "s12_korp_iterative|rcd_seok12/seok12.txt|2|-e 5 --energy_file @KORP@ -x @RAMA@ -n @N@ -r -t 0.90 -d 0.5 @LOCO_BEST@ --bench -s 1"
)

# Only run when the ~316 MB KORP table has been fetched by download_korp.sh;
# it is the default energy model and otherwise completely uncovered.
if [ -f "$RCD_ROOT/src/libenergy/korp6Dv1.bin" ]; then
  GOLDEN_CASES+=(
    "s12_korp|rcd_seok12/seok12.txt|2|-e 5 --energy_file @KORP@ -x @RAMA@ -n @N@ -r -t 0.90 -d 0.5 --linear @LOCO_BEST@ --bench"
  )
fi
