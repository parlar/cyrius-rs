#!/bin/bash
# Six trust items, step 2: the runs that show the comparison works (plan section 6).
#
#   bash step2.sh common    # OLD twice on B and S, control 1 (one binary run twice), the two self-checks of the script
#   bash step2.sh rest      # control 2 (second build), control 3 (changed comment), the 12 builds broken on purpose,
#                           # the rules for the hashes, and the deletion of the OLD output
#
# WORKERS     how many caller runs at once (default 36)
# S_PART      empty: all of S, as the plan is locked. A list file: only with an amendment commit of the plan.
#             With S_PART, EXPECT_REST must be given too: the number of runs the amendment gives for one comparison.
# REHEARSAL=1 a rehearsal of this script on a few simulated files: setting 1 only, the files of
#             $ROOT/smoke/part.txt, outputs in $ROOT/out_rehearsal, reports in $ROOT/rehearsal (not in the repository)
#
# A control that differs stops everything: nothing further is run, nothing is deleted, and it goes to the owner.
# An error of this script or of the machine (a crash, a killed run) also stops everything, and is named as such:
# it is not the result of a control. Both stages can be started again: a finished part is not run again.
set -u
E=/home/parlar_ai/dev/cyrius-rs-trust/experiments/six-trust
ROOT=/home/parlar_ai/cyrius-research/six-trust
OUT=$ROOT/out
REP=$E/results/step2
STATE=$ROOT/step2_state
W=${WORKERS:-36}
PART=${S_PART:-}
PLAN_RUNS=10952            # the plan: 117 benchmark files in 6 settings, 2,050 simulated files in 5
EXPECT_COMMON=$PLAN_RUNS
SETS=B,S
SETTINGS=1,2,3,4,5,6
COMMON_EXTRA=()
BASE=ecbba88
BROKEN="b01_key_dropped b02_key_added_at_end b03_key_added_before_flags b04_two_keys_swapped b05_tsv_column_changed
b06_confidence_3_decimals b07_flag_value_changed b08_posterior_cutoff_0_9 b09_retry_off b10_retry_keeps_last
b11_filter_forced_pass b12_haplotypes_reversed"
py() { python3 -P -B "$@"; }
if [ "${REHEARSAL:-}" = 1 ]; then
  OUT=$ROOT/out_rehearsal; REP=$ROOT/rehearsal; STATE=$ROOT/rehearsal/state; SETS=S; SETTINGS=1; PART=$ROOT/smoke/part.txt
  COMMON_EXTRA=(--s-part "$PART")
  EXPECT_COMMON=$(py "$E/compare.py" grid --sets "$SETS" --settings "$SETTINGS" --s-part "$PART") || exit 1
  EXPECT_REST=$EXPECT_COMMON
elif [ -n "$PART" ]; then
  : "${EXPECT_REST:?S_PART is set, so EXPECT_REST must be given: the number of runs the amendment of the plan gives}"
else
  EXPECT_REST=$PLAN_RUNS
fi
mkdir -p "$OUT" "$REP" "$STATE"
LOG=$ROOT/step2.log
say() { echo "$(date '+%F %T') $*" | tee -a "$LOG"; }
note() { echo "$*" >> "$REP/SUMMARY.txt"; say "$*"; }
stop_control() { note "STOPPED: $*. Nothing further is run and nothing is deleted. This goes to the owner."; exit 1; }
stop_error() { note "STOPPED, an error of the script or the machine, not a result: $*. Nothing is deleted. See $LOG"; exit 1; }
is_done() { [ -f "$STATE/$1" ]; }
set_done() { date '+%F %T' > "$STATE/$1"; }

run_build() {   # run_build LABEL OUTNAME [extra arguments of `run`]
  local label=$1 out=$2; shift 2
  say "run $label -> $OUT/$out"
  py "$E/compare.py" run --bin "$ROOT/bin/$label" --label "$out" --out "$OUT/$out" --sets "$SETS" \
      --settings "$SETTINGS" --s-dir "$ROOT/S" --workers "$W" "$@" >> "$LOG" 2>&1
  local rc=$?
  [ "$rc" = 0 ] || stop_error "the run of $label ended with exit status $rc"
}

# compare OLD's first output with another output. Sets RC and VERDICT:
#   same    exit status 0 and the report ends in "RESULT: no difference"
#   failed  exit status 1 and the report ends in "RESULT: FAILED"
#   error   anything else (a crash, no report): never read as a result
do_compare() {  # do_compare OUTNAME NEW_STAMP NEW_KEYS EXPECT REPORT [extra arguments of `compare`]
  local out=$1 stamp=$2 keys=$3 expect=$4 report=$REP/$5; shift 5
  rm -f "$report"
  py "$E/compare.py" compare --old "$OUT/old" --new "$OUT/$out" --old-stamp "$BASE" --new-stamp "$stamp" \
      --new-keys "$keys" --expect "$expect" --sets "$SETS" --settings "$SETTINGS" --report "$report" "$@" > /dev/null 2>> "$LOG"
  RC=$?
  if [ "$RC" = 0 ] && grep -q '^RESULT: no difference' "$report" 2>/dev/null; then VERDICT=same
  elif [ "$RC" = 1 ] && grep -q '^RESULT: FAILED' "$report" 2>/dev/null; then VERDICT=failed
  else VERDICT=error; fi
}

# Every one of the N runs differs, for this one reason and no other, and nothing else failed.
only_reason() {  # only_reason REPORT N TEXT
  local report=$REP/$1 n=$2 text=$3
  grep -q "identical: 0; differing: $n\$" "$report" || return 1
  [ "$(grep -cE '^ +[0-9]+ x ' "$report")" = 1 ] || return 1
  grep -qE "^ +$n x $text\$" "$report" || return 1
  grep -qx "RESULT: FAILED: $n runs differ" "$report"
}

both_fail_line() { grep -m1 '^runs where both builds end' "$REP/$1"; }

clean_out() {   # delete one output folder; say so if it could not be deleted
  py "$E/compare.py" clean --out "$OUT/$1" >> "$LOG" 2>&1 || note "NOT deleted: $OUT/$1 (see $LOG)"
}

preflight() {   # preflight EXPECT LABEL... : the binaries are there, the files are there, the grid is the plan's
  local expect=$1; shift
  local extra=(); [ -n "$PART" ] && extra=(--s-part "$PART")
  local label
  for label in "$@"; do
    [ -x "$ROOT/bin/$label" ] && [ -f "$ROOT/bin/$label.json" ] || stop_error "the build $label is missing in $ROOT/bin"
  done
  local n
  n=$(py "$E/compare.py" grid --sets "$SETS" --settings "$SETTINGS" --s-dir "$ROOT/S" --must-exist "${extra[@]}" 2>> "$LOG") \
      || stop_error "an alignment file or an index is missing, or the list of files cannot be read"
  [ "$n" = "$expect" ] || stop_error "the grid has $n runs, expected $expect"
}

control() {     # control NAME LABEL STAMP EXPECT REPORT TEXT [extra arguments of run and compare]
  local name=$1 label=$2 stamp=$3 expect=$4 report=$5 text=$6; shift 6
  is_done "$name" && return 0
  run_build "$label" "$label" "$@"
  do_compare "$label" "$stamp" "" "$expect" "$report" "$@"
  [ "$VERDICT" = error ] && stop_error "the comparison of $text ended with exit status $RC and no usable report"
  note "$text: exit status $RC (must be 0). $(grep -m1 '^runs compared' "$REP/$report"). $(both_fail_line "$report")"
  [ "$VERDICT" = same ] || stop_control "$text differs"
  clean_out "$label"
  set_done "$name"
}

case "${1:-}" in
common)
  preflight "$EXPECT_COMMON" old
  is_done common_started || note "step 2, common part, started $(date '+%F %T'); workers $W"
  set_done common_started
  if ! is_done control1; then
    run_build old old "${COMMON_EXTRA[@]}"
    run_build old old_again "${COMMON_EXTRA[@]}"
    do_compare old_again "$BASE" "" "$EXPECT_COMMON" control1_one_binary_twice.txt --same-binary "${COMMON_EXTRA[@]}"
    [ "$VERDICT" = error ] && stop_error "the comparison of control 1 ended with exit status $RC and no usable report"
    note "control 1, one binary run twice: exit status $RC (must be 0). $(grep -m1 '^runs compared' "$REP/control1_one_binary_twice.txt"). $(both_fail_line control1_one_binary_twice.txt)"
    [ "$VERDICT" = same ] || stop_control "control 1 differs"
    set_done control1
  fi
  if ! is_done selfchecks; then
    do_compare old_again fffffff "" "$EXPECT_COMMON" selfcheck_wrong_stamp.txt --same-binary "${COMMON_EXTRA[@]}"
    [ "$VERDICT" = error ] && stop_error "the self-check with a wrong stamp ended with exit status $RC and no usable report"
    note "self-check, a wrong expected stamp: exit status $RC (must be 1)"
    [ "$VERDICT" = failed ] && only_reason selfcheck_wrong_stamp.txt "$EXPECT_COMMON" "Tool_commit of the new build" \
        || stop_control "the script did not reject a wrong expected stamp in every run, for that reason alone"
    do_compare old_again "$BASE" CN_evidence "$EXPECT_COMMON" selfcheck_wrong_keys.txt --same-binary "${COMMON_EXTRA[@]}"
    [ "$VERDICT" = error ] && stop_error "the self-check with a wrong key list ended with exit status $RC and no usable report"
    note "self-check, a wrong list of expected keys: exit status $RC (must be 1)"
    [ "$VERDICT" = failed ] && only_reason selfcheck_wrong_keys.txt "$EXPECT_COMMON" "key list" \
        || stop_control "the script did not reject a wrong list of expected keys in every run, for that reason alone"
    set_done selfchecks
  fi
  if ! is_done common; then
    clean_out old_again
    set_done common
    note "common part done $(date '+%F %T')"
  fi
  ;;
rest)
  is_done common || { say "STOPPED: the common part is not done"; exit 1; }
  extra=(); [ -n "$PART" ] && extra=(--s-part "$PART")
  # shellcheck disable=SC2086
  preflight "$EXPECT_REST" old old2 c_comment $BROKEN
  # shellcheck disable=SC2086
  py "$E/build.py" hashes old old2 c_comment $BROKEN > "$REP/hashes.txt" 2>&1 \
      || stop_error "the rules for the hashes of the builds do not hold (see $REP/hashes.txt)"
  is_done rest_started || note "rest started $(date '+%F %T'); workers $W; part of S: ${PART:-none, all of S}; runs in one comparison: $EXPECT_REST; the rules for the hashes of the 15 builds hold"
  set_done rest_started
  # how many files one comparison holds: every file is run in setting 1
  n_files=$(py "$E/compare.py" grid --sets "$SETS" --settings 1 --s-dir "$ROOT/S" "${extra[@]}") || stop_error "the number of files cannot be counted"
  control control2 old2 "$BASE" "$EXPECT_REST" control2_second_build.txt "control 2, a second build of the base commit" "${extra[@]}"
  control control3 c_comment "$BASE-dirty" "$EXPECT_REST" control3_changed_comment.txt "control 3, a build with a changed comment" "${extra[@]}"
  for b in $BROKEN; do
    is_done "$b" && continue
    run_build "$b" "$b" "${extra[@]}"
    do_compare "$b" "$BASE-dirty" "" "$EXPECT_REST" "broken_$b.txt" "${extra[@]}"
    [ "$VERDICT" = error ] && stop_error "the comparison of the broken build $b ended with exit status $RC and no usable report"
    if [ "$VERDICT" = same ]; then
      note "broken build $b: NOT CAUGHT, no file differs. $(grep -m1 '^runs compared' "$REP/broken_$b.txt")"
    else
      files=$(sed -n 's/^ *distinct files that differ: \([0-9][0-9]*\) .*/\1/p' "$REP/broken_$b.txt" | head -1)
      [ -n "$files" ] && [ "$files" -gt 0 ] || stop_error "the comparison of $b failed, but not because a file differs: $(grep -m1 '^RESULT' "$REP/broken_$b.txt")"
      every=no; [ "$files" = "$n_files" ] && every=yes
      note "broken build $b: caught by $files of $n_files files (every file: $every). $(grep -m1 '^runs compared' "$REP/broken_$b.txt"). $(grep -m1 '^RESULT' "$REP/broken_$b.txt" | cut -c1-200)"
    fi
    clean_out "$b"
    set_done "$b"
  done
  if ! is_done rest; then
    # shellcheck disable=SC2086
    py "$E/build.py" hashes old old2 c_comment $BROKEN > "$REP/hashes.txt" 2>&1; rc=$?
    note "the rules for the hashes of the builds, checked again at the end: exit status $rc (must be 0)"
    [ "$rc" = 0 ] || stop_error "the rules for the hashes of the builds do not hold at the end (see $REP/hashes.txt)"
    clean_out old
    set_done rest
    note "rest done $(date '+%F %T'); the output folders of step 2 are deleted unless a line above says NOT deleted"
  fi
  ;;
*)
  sed -n '2,16p' "$0"; exit 2 ;;
esac
