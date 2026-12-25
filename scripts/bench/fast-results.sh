#!/usr/bin/env bash
# The campaign behind "FastAssociation's scaling and agreement" in docs/poc/benchmarks.md (tassel-6#288): TASSEL 5,
# TASSEL 6 before epic #274 (base), today's scan held to the scalar kernel (reference), and as shipped (selected), with the
# additive GLM as a control where no call is missing. Each step is one association-ab.sh campaign or a few, in OUT/STEP.
#
# Usage: scripts/bench/fast-results.sh --data DIR --out OUT --tassel5 DIR --base INSTALL --reference INSTALL
#          --selected INSTALL [STEP...]
#
#   control     three traits x 1,000,000 markers (large) and x 100,000 (medium), 64 workers and, at once, 1 and 4
#   missing     medium-missing, unfiltered, 64 workers
#   check       traits-check (200 traits x 10,000 markers), unfiltered, 64 workers
#   many        traits100k (2,000 traits x 100,000 markers), 64 workers, maxP 1e-5
#   sweep       its first 16,384 markers, 1 to 64 workers, maxP 1e-5, compute only
#   permissive  traits100k once at maxP 0.01, for the thresholds at 1e-5 and 1e-3; the GLM too
#   dominance   the additive plus dominance model: the sweep's markers, and traits-check unfiltered
#   million     traits1m (2,000 traits x 1,000,000 markers), 64 workers
#
# DIR holds the inputs scripts/bench/association.sh writes (data/ in its scratch directory), and traits100k-first16384,
# which scripts/bench/fast-scaling.sh cuts. JAVA_HOME names a JDK 25. For a 64-CPU machine with nothing else running:
# cells of 1 to 8 workers share it, each arm on NUMA nodes of its own, and the others run alone. Without STEPs it runs them
# all, in about three hours on the Opteron of docs/poc/benchmarks.md, a quarter of it million.
set -euo pipefail

HERE="$(cd "$(dirname "$0")" && pwd)"
DATA="" OUT="" T5="" BASE="" REFERENCE="" SELECTED="" STEPS=()
while [[ $# -gt 0 ]]; do
  case "$1" in
    --data) DATA="$(cd "$2" && pwd)"; shift 2 ;;
    --out) mkdir -p "$2"; OUT="$(cd "$2" && pwd)"; shift 2 ;;
    --tassel5) T5="$(cd "$2" && pwd)"; shift 2 ;;
    --base) BASE="$(cd "$2" && pwd)"; shift 2 ;;
    --reference) REFERENCE="$(cd "$2" && pwd)"; shift 2 ;;
    --selected) SELECTED="$(cd "$2" && pwd)"; shift 2 ;;
    -*) echo "fast-results.sh: unknown option $1" >&2; exit 1 ;;
    *) STEPS+=("$1"); shift ;;
  esac
done
[[ -n "$DATA" && -n "$OUT" && -n "$T5" && -n "$BASE" && -n "$REFERENCE" && -n "$SELECTED" ]] ||
  { echo "fast-results.sh: --data, --out, --tassel5, --base, --reference, and --selected are required" >&2; exit 1; }
[[ ${#STEPS[@]} -gt 0 ]] || STEPS=(control missing check many sweep permissive dominance million)

ALL=(--tassel5 "$T5" --arm base="$BASE" --arm reference="$REFERENCE" --arm selected="$SELECTED")
KERNELS=(--arm base="$BASE" --arm reference="$REFERENCE" --arm selected="$SELECTED")
ENDS=(--tassel5 "$T5" --arm selected="$SELECTED")

# ab CELL DATASET THREADS HEAP ARMS-ARRAY OPTIONS...: one campaign in OUT/STEP/CELL.
ab() {
  local cell="$1" data="$2" threads="$3" heap="$4" arms="$5[@]"
  shift 5
  echo "$(date +%T) $step/$cell"
  "$HERE/association-ab.sh" "${!arms}" --data "$DATA/$data" --out "$OUT/$step/$cell" --threads "$threads" \
    --heap "$heap" --pin --timeout 5400 "$@"
}

for step in "${STEPS[@]}"; do
  case "$step" in
    control)
      ab large-compute large 64 32g ALL --mode compute --methods fast --rounds 3 --warmup 0 --runs 2
      ab large-e2e large 64 32g ALL --mode e2e --methods fast --rounds 3
      ab medium-compute medium 64 16g KERNELS --mode compute --methods fast --rounds 8 --warmup 0 --runs 9
      ab large-glm-compute large 64 32g ENDS --mode compute --methods glm-add --rounds 1 --warmup 0 --runs 3
      ab large-glm-e2e large 64 32g ENDS --mode e2e --methods glm-add --rounds 3 --warmup 0
      ab large-compute-1 large 1 24g ALL --mode compute --methods fast --rounds 1 --warmup 0 --runs 3 \
        --at-once --cpus 0-31 &
      ab large-compute-4 large 4 24g ALL --mode compute --methods fast --rounds 3 --warmup 0 --runs 1 \
        --at-once --cpus 32-63 &
      wait ;;
    missing)
      ab compute medium-missing 64 16g ALL --mode compute --methods fast --rounds 3 --warmup 0 --runs 3
      ab e2e medium-missing 64 16g ALL --mode e2e --methods fast --rounds 3 ;;
    check)
      ab compute traits-check 64 16g ALL --mode compute --methods fast --rounds 3 --warmup 0 --runs 3
      ab e2e traits-check 64 16g ALL --mode e2e --methods fast --rounds 3
      ab glm-compute traits-check 64 16g ENDS --mode compute --methods glm-add --rounds 1 --warmup 0 --runs 3
      ab glm-e2e traits-check 64 16g ENDS --mode e2e --methods glm-add --rounds 3 --warmup 0 ;;
    many)
      ab compute traits100k 64 32g ALL --mode compute --methods fast --max-p 1e-5 --rounds 3 --warmup 0 --runs 1
      ab e2e traits100k 64 32g ALL --mode e2e --methods fast --max-p 1e-5 --rounds 3 --warmup 0 ;;
    sweep)
      panel=traits100k-first16384 options=(--mode compute --methods fast --max-p 1e-5 --warmup 0)
      ab compute-1 $panel 1 16g ALL "${options[@]}" --rounds 1 --runs 3 --at-once --cpus 0-31 &
      { ab compute-2 $panel 2 16g ALL "${options[@]}" --rounds 1 --runs 3 --at-once --cpus 32-63
        ab compute-4 $panel 4 16g ALL "${options[@]}" --rounds 1 --runs 3 --at-once --cpus 32-63; } &
      wait
      ab compute-8 $panel 8 16g ALL "${options[@]}" --rounds 3 --runs 1 --at-once
      for threads in 16 32 64; do ab compute-$threads $panel $threads 16g ALL "${options[@]}" --rounds 3 --runs 1; done ;;
    permissive)
      ab e2e traits100k 64 32g ALL --mode e2e --methods fast --max-p 0.01 --rounds 1 --warmup 0
      ab glm-e2e traits100k 64 32g ENDS --mode e2e --methods glm-add --max-p 0.01 --rounds 1 --warmup 0 ;;
    dominance)
      ab e2e-1 traits100k-first16384 1 16g ALL --mode e2e --methods fast-dominance --max-p 1e-5 --rounds 3 --warmup 0 \
        --at-once
      ab e2e-64 traits100k-first16384 64 16g KERNELS --mode e2e --methods fast-dominance --max-p 1e-5 --rounds 3
      ab check-8 traits-check 8 16g ALL --mode e2e --methods fast-dominance --rounds 1 --warmup 0 --at-once ;;
    million)
      ab e2e traits1m 64 64g ALL --mode e2e --methods fast --max-p 1e-5 --rounds 1 --warmup 0
      ab e2e-more traits1m 64 64g ENDS --mode e2e --methods fast --max-p 1e-5 --rounds 2 --warmup 0
      ab permissive traits1m 64 64g ENDS --mode e2e --methods fast --max-p 0.01 --rounds 1 --warmup 0 ;;
    *) echo "fast-results.sh: unknown step '$step'" >&2; exit 1 ;;
  esac
done
echo "$(date +%T) done"
