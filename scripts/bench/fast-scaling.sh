#!/usr/bin/env bash
# Where FastAssociation's time goes as traits and workers grow (tassel-6#282): the shipped scan with its scan profile, and
# controlled variants of it that change one thing at a time (spikes/glm-bench, FastScaling.kt).
#
# Usage: scripts/bench/fast-scaling.sh --data DIR --out DIR [--workers 1,4,64] [--runs 3] [--heap 16g] SUITE...
#
#   sweep     3, 30, 200, 1,000, and 2,000 traits, sparse (maxP 1e-5) and complete (maxP 1), profiled
#   variants  2,000 traits, sparse: the variants and longer runs of markers, at each worker count
#   placement 2,000 traits, sparse, the most workers: memory on the default, every, or one NUMA node (numactl)
#   rounds    2,000 traits, sparse, the most workers: run length against memory placement, each cell a process of its own
#             in each of three rounds that start one cell later, because one process's runs say little about the next's
#   overhead  the shipped scan with and without the profile
#   extra     missing calls and the dominance model, profiled
#
# DIR holds the traits100k and medium-missing directories scripts/bench/association.sh generates. The panels here are
# their first markers, so a run takes seconds: sums over markers grow with the panel, shares and rates do not. Each cell is
# a process of its own: one warm-up, then RUNS runs, pinned to WORKERS CPUs, one core of each Bulldozer module first, as
# association.sh pins. OUT gets runs.tsv, profile.tsv (long form), and counters.tsv (perf-counters.py).
# scripts/bench/fast-scaling-report.py OUT summarizes them. Nothing else should run on the machine.
set -euo pipefail
trap 'echo "fast-scaling.sh: failed at line $LINENO" >&2' ERR

ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
DATA="" OUT="" WORKERS=1,4,64 RUNS=3 HEAP=16g SUITES=()
while [[ $# -gt 0 ]]; do
  case "$1" in
    --data) DATA="$2"; shift 2 ;;
    --out) OUT="$2"; shift 2 ;;
    --workers) WORKERS="$2"; shift 2 ;;
    --runs) RUNS="$2"; shift 2 ;;
    --heap) HEAP="$2"; shift 2 ;;
    -*) echo "fast-scaling.sh: unknown option $1" >&2; exit 1 ;;
    *) SUITES+=("$1"); shift ;;
  esac
done
[[ -n "$DATA" && -n "$OUT" && ${#SUITES[@]} -gt 0 && -n "${JAVA_HOME:-}" ]] ||
  { echo "fast-scaling.sh: --data, --out, a suite, and JAVA_HOME (a JDK 25) are required" >&2; exit 1; }
mkdir -p "$OUT"
CP="$(cat "$ROOT/spikes/glm-bench/build/glm-bench/classpath.txt")"
MOST="${WORKERS##*,}"
LIST="${WORKERS//,/ }"

# The first MARKERS markers of PANEL, with the phenotypes of traits100k, whose genotypes medium-missing masks.
panel() {
  local dir="$DATA/$1-first$2"
  if [[ ! -f "$dir/checksums.sha256" ]]; then
    mkdir -p "$dir"
    head -n $(($2 + 1)) "$DATA/$1/geno.hmp.txt" >"$dir/geno.hmp.txt"
    cp "$DATA/traits100k/pheno.txt" "$dir/pheno.txt"
    (cd "$dir" && sha256sum geno.hmp.txt pheno.txt >checksums.sha256)
  fi
  echo "$dir"
}

# CPU list for N workers: the even CPUs, then the odd ones. Not a pipe into head, whose early exit pipefail makes fatal.
cpu_list() {
  local cpus=() c count
  count=$(nproc --all)
  for ((c = 0; c < count; c += 2)); do cpus+=("$c"); done
  for ((c = 1; c < count; c += 2)); do cpus+=("$c"); done
  local IFS=,
  echo "${cpus[*]:0:$1}"
}

# cell SUITE DATASET WORKERS PLACEMENT [fast-scaling options...]
cell() {
  local suite="$1" data="$2" workers="$3" placement="$4" cpus prefix=()
  shift 4
  cpus=$(cpu_list "$workers")
  case "$placement" in
    interleave) prefix=(numactl --interleave=all) ;;
    one-node) prefix=(numactl --membind=0) ;;
  esac
  echo "$suite workers=$workers $placement $*"
  python3 -I "$ROOT/scripts/bench/perf-counters.py" "$OUT/counters.tsv" "$suite|$(basename "$data")|$workers|$placement|$*" \
    taskset -c "$cpus" ${prefix[@]+"${prefix[@]}"} "$JAVA_HOME/bin/java" "-Xms$HEAP" "-Xmx$HEAP" \
    "-XX:ActiveProcessorCount=$workers" -cp "$CP" net.maizegenetics.tassel.association.bench.MainKt fast-scaling \
    --data "$data" --out "$OUT/runs.tsv" --suite "$suite" --workers "$workers" --placement "$placement" \
    --iterations "$RUNS" "$@"
}

profiled=(--scan-profile "$OUT/profile.tsv")
whole=$((4096 * 2000)) # chunkRecords for a run of a whole block at 2,000 traits
long64=$((8 * MOST * 2000)) # and for eight markers per worker
for suite in "${SUITES[@]}"; do
  case "$suite" in
    sweep)
      for maxp in 1e-5 1; do
        for spec in 3:100000 30:100000 200:16384 1000:4096 2000:4096; do
          data=$(panel traits100k "${spec#*:}")
          for w in $LIST; do cell sweep "$data" "$w" default --traits "${spec%:*}" --max-p "$maxp" "${profiled[@]}"; done
        done
      done ;;
    variants)
      data=$(panel traits100k 4096)
      for w in $LIST; do
        for kernel in shipped scalar cached none unroll; do cell variants "$data" "$w" default --kernel "$kernel"; done
        # Eight markers per worker and run, so a tile of eight is full; then the same runs without tiles.
        long=$((8 * w * 2000))
        ((long >= 65536)) || long=65536
        for kernel in shipped cached; do cell variants "$data" "$w" default --kernel $kernel --chunk-records $long; done
        cell variants "$data" "$w" default --kernel shipped --chunk-records $whole
        for kernel in scalar unroll; do
          cell variants "$data" "$w" default --kernel $kernel --chunk-records $long --tile 8
        done
      done ;;
    placement)
      data=$(panel traits100k 4096)
      for placement in default interleave one-node; do
        cell placement "$data" "$MOST" $placement --kernel shipped
        cell placement "$data" "$MOST" $placement --kernel shipped --chunk-records $long64
        cell placement "$data" "$MOST" $placement --kernel scalar --chunk-records $long64 --tile 8
      done ;;
    rounds)
      data=$(panel traits100k 4096)
      cells=()
      for placement in default one-node interleave; do
        for options in "" "--chunk-records $long64" "--chunk-records $whole" "--kernel cached" \
          "--kernel scalar --chunk-records $long64 --tile 8"; do cells+=("$placement $options"); done
      done
      for round in 0 1 2; do
        for ((i = 0; i < ${#cells[@]}; i++)); do
          read -r -a words <<<"${cells[(i + round * 4) % ${#cells[@]}]}"
          cell rounds "$data" "$MOST" "${words[@]}"
        done
      done ;;
    overhead)
      for spec in 3:100000:1e-5 3:100000:1 2000:4096:1e-5 2000:4096:1; do
        IFS=: read -r traits markers maxp <<<"$spec"
        data=$(panel traits100k "$markers")
        for w in 1 "$MOST"; do
          cell overhead "$data" "$w" default --traits "$traits" --max-p "$maxp"
          cell overhead "$data" "$w" default --traits "$traits" --max-p "$maxp" --scan-profile "$OUT/profile.tsv"
        done
      done ;;
    extra)
      for w in $LIST; do
        cell extra "$(panel medium-missing 100000)" "$w" default --traits 3 "${profiled[@]}"
        cell extra "$(panel medium-missing 4096)" "$w" default "${profiled[@]}"
        cell extra "$(panel traits100k 4096)" "$w" default --encoding additiveDominance "${profiled[@]}"
      done ;;
    *) echo "fast-scaling.sh: unknown suite '$suite'" >&2; exit 1 ;;
  esac
done
