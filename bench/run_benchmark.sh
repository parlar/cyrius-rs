#!/usr/bin/env bash
# Run cyrius-rs on every GeT-RM sample in the truth file and score the calls.
#
# Usage:
#   bash bench/run_benchmark.sh [FLAGS...]
#
# Environment:
#   BENCH_BAM_DIR  directory with {sample}_pgx_regions.bam (default: <repo>/benchmark)
#   BENCH_JOBS     parallel jobs (default: nproc)
#   BENCH_KEEP=1   keep the per-sample JSON/logs and print where they are
#   BENCH_TRUTH    another truth file (default: bench/getrm_cyp2d6_truth.tsv)
#
# Each sample is scored as one of:
#   EXACT      a single genotype that matches the truth
#   AMBIGUOUS  several ';' genotypes, one of which matches the truth
#   WRONG      no reported genotype matches the truth
#   NO_CALL    the tool ran but reported no genotype
#   ERROR      the tool exited non-zero or wrote no readable JSON
#   NO_BAM     no BAM for this truth sample in BENCH_BAM_DIR
# EXACT is the headline number; AMBIGUOUS is reported separately.
#
# Before comparing, both sides are normalized: haplotypes are sorted,
# "*A(*B)" parent notation becomes "*B" (truth for NA19143 is written as
# *2(*45)), and "*AxN" becomes N copies joined by "+".
# Exit status is 1 if any sample is ERROR, else 0.
#
# The scoring is done by bench/score_benchmark.py. After the summary it also
# prints the outcomes by Filter value, the wrong calls among PASS calls, the
# repaired calls, and the builds and flags seen in the records.

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
PROJECT_ROOT="$(cd "$SCRIPT_DIR/.." && pwd)"
BINARY="$PROJECT_ROOT/cyrius-rs/target/release/cyrius-rs"
TRUTH_FILE="${BENCH_TRUTH:-$SCRIPT_DIR/getrm_cyp2d6_truth.tsv}"
BAM_DIR="${BENCH_BAM_DIR:-$PROJECT_ROOT/benchmark}"
JOBS="${BENCH_JOBS:-$(nproc)}"
RESULTS_DIR=$(mktemp -d "${TMPDIR:-/tmp}/bench_XXXXXX")
if [ "${BENCH_KEEP:-0}" != "1" ]; then
    trap 'rm -rf "$RESULTS_DIR"' EXIT
fi

if [ ! -f "$BINARY" ]; then
    echo "Binary not found. Building..."
    (cd "$PROJECT_ROOT/cyrius-rs" && cargo build --release 2>&1 | tail -1)
fi

mapfile -t SAMPLES < <(grep -v '^#' "$TRUTH_FILE" | cut -f1 | grep -v '^$')
echo "Truth samples: ${#SAMPLES[@]}   BAM dir: $BAM_DIR   jobs: $JOBS"
if [ $# -gt 0 ]; then
    echo "Flags: $*"
fi
echo ""

printf '%s\n' "${SAMPLES[@]}" | xargs -P "$JOBS" -I{} bash -c '
    sample="$1"; shift
    binary="$1"; shift
    bam_dir="$1"; shift
    outdir="$1"; shift
    bam="$bam_dir/${sample}_pgx_regions.bam"
    if [ ! -f "$bam" ]; then
        echo "NO_BAM" > "$outdir/$sample.status"
        exit 0
    fi
    "$binary" -i "$bam" -o "$outdir" --id "$sample" "$@" 2> "$outdir/$sample.log"
    echo "$?" > "$outdir/$sample.status"
' _ {} "$BINARY" "$BAM_DIR" "$RESULTS_DIR" "$@" || true

status=0
python3 "$SCRIPT_DIR/score_benchmark.py" "$RESULTS_DIR" "$TRUTH_FILE" || status=$?

if [ "${BENCH_KEEP:-0}" = "1" ]; then
    echo "Results kept in $RESULTS_DIR"
fi
exit $status
