#!/usr/bin/env bash
# Interleaved A/B timings of two TASSEL 6 CLI builds on the same association inputs (tassel-6#278): a pinned baseline
# and a candidate, alternating which build runs first in each round, so a fanless machine's thermal drift falls on
# both. Round 0 is a discarded warm-up pair.
#
#   e2e     the CLI from input files to finished reports, at maxP 1 (every row written)
#   writer  tassel dev association-report-bench --runs 3: the writer-only replay of the same reports (tassel-6#276)
#
# Methods: fast (FastAssociation writeToFile), glm (TASSEL 5's saveToFile reports), glm-bh (the modern reports with
# BH), mlm (TASSEL 5's mlmOutputFile reports), mlm-bh (the modern reports with BH). DATA holds the generated
# geno.hmp.txt and pheno.txt of scripts/bench/association.sh (seed 2026), and kinship.txt for the MLM methods.
# Outputs are written with relative paths in OUT/runs/MODE/METHOD/BUILD, so both builds' report bytes compare
# directly; every run is one row of OUT/results.MODE.tsv with a hash of its report files, and each run's standard
# output is kept under OUT/logs. scripts/bench/association-ab-report.py OUT summarizes them.
#
# --base-opts and --candidate-opts give each build root options of its own, before the subcommand, such as
# "--report-writer sync" against "--report-writer overlapped", so one install can be both builds (tassel-6#280). With
# --profile, every e2e run also writes a --stage-profile, kept as OUT/logs/e2e/METHOD/BUILD.ROUND.stages.tsv.
#
# Usage: scripts/bench/association-ab.sh --base INSTALL --candidate INSTALL --data DIR --out DIR
#          [--mode e2e|writer] [--rounds N] [--methods fast,glm,glm-bh,mlm,mlm-bh] [--heap 16g] [--threads 10]
#          [--base-opts "OPTIONS"] [--candidate-opts "OPTIONS"] [--profile]
# INSTALL is a :tassel-cli:installDist directory. JAVA_HOME must name a JDK 25. Requires /usr/bin/time and shasum.
set -euo pipefail

die() {
  echo "association-ab.sh: $*" >&2
  exit 1
}

BASE="" CAND="" DATA="" OUT="" MODE=e2e ROUNDS=5 METHODS=fast,glm,glm-bh HEAP=16g THREADS=10
BASE_OPTS="" CAND_OPTS="" PROFILE=0
while [[ $# -gt 0 ]]; do
  case "$1" in
    --profile) PROFILE=1; shift; continue ;;
    --base-opts) BASE_OPTS="$2" ;;
    --candidate-opts) CAND_OPTS="$2" ;;
    --base) BASE="$2" ;;
    --candidate) CAND="$2" ;;
    --data) DATA="$2" ;;
    --out) OUT="$2" ;;
    --mode) MODE="$2" ;;
    --rounds) ROUNDS="$2" ;;
    --methods) METHODS="$2" ;;
    --heap) HEAP="$2" ;;
    --threads) THREADS="$2" ;;
    *) die "unknown option '$1'" ;;
  esac
  shift 2
done
[[ -x "$BASE/bin/tassel" && -x "$CAND/bin/tassel" ]] || die "--base and --candidate must be installDist directories"
[[ -f "$DATA/geno.hmp.txt" && -f "$DATA/pheno.txt" ]] || die "--data must hold geno.hmp.txt and pheno.txt"
[[ -n "$OUT" ]] || die "--out is required"
[[ "$MODE" == e2e || "$MODE" == writer ]] || die "--mode is e2e or writer"
mkdir -p "$OUT"
OUT="$(cd "$OUT" && pwd)"
G="$DATA/geno.hmp.txt" P="$DATA/pheno.txt" K="$DATA/kinship.txt"
IFS=, read -r -a METHOD_LIST <<<"$METHODS"
RESULTS="$OUT/results.$MODE.tsv"
[[ -f "$RESULTS" ]] || printf 'build\tmethod\tmode\tround\tfirst\treal_s\trss_bytes\texit\tbytes\tfiles_sha\n' >"$RESULTS"
case "$(uname -s)" in Darwin) TIME=(/usr/bin/time -l) SIZE=(stat -f %z) ;; *) TIME=(/usr/bin/time -v) SIZE=(stat -c %s) ;; esac

# Runs one build's METHOD in MODE and appends its row.
run() {
  local build="$1" install="$2" method="$3" round="$4" first="$5"
  local dir="$OUT/runs/$MODE/$method/$build" cmd root=()
  if [[ "$build" == base ]]; then read -r -a root <<<"$BASE_OPTS"; else read -r -a root <<<"$CAND_OPTS"; fi
  ((PROFILE)) && [[ "$MODE" == e2e ]] && root+=(--stage-profile profile/stages.tsv)
  rm -rf "$dir"
  mkdir -p "$dir" "$OUT/logs/$MODE/$method"
  local replay=(dev association-report-bench --runs 3 --replay-dir replay -i "$G" -i "$P")
  local glm_files=(--save-to-file --site-file stats.txt --allele-file genotypes.txt)
  case "$method:$MODE" in
    fast:e2e) cmd=(fast-association -i "$G" -i "$P" --max-p 1 --max-threads "$THREADS" --write-to-file
      --output-file fast.txt) ;;
    glm:e2e) cmd=(glm -i "$G" -i "$P" --max-p 1 "${glm_files[@]}") ;;
    glm-bh:e2e) cmd=(glm -i "$G" -i "$P" --max-p 1 "${glm_files[@]}" --report modern --correction bh) ;;
    mlm:e2e) cmd=(mlm -i "$G" -i "$P" -i "$K" --max-p 1 --output-file mlm) ;;
    mlm-bh:e2e) cmd=(mlm -i "$G" -i "$P" -i "$K" --max-p 1 --output-file mlm --report modern --correction bh) ;;
    fast:writer) cmd=("${replay[@]}" --operation fast-association --set maxP=1 --set "maxThreads=$THREADS"
      --set writeToFile=true --set outputFile=fast.txt) ;;
    glm:writer | glm-bh:writer)
      cmd=("${replay[@]}" --operation glm --set maxP=1 --set saveToFile=true --set siteFile=stats.txt
        --set alleleFile=genotypes.txt)
      [[ "$method" == glm-bh ]] && cmd+=(--set report=modern --set correction=bh) ;;
    mlm:writer | mlm-bh:writer)
      cmd=("${replay[@]}" -i "$K" --operation mlm --set maxP=1 --set outputFile=mlm)
      [[ "$method" == mlm-bh ]] && cmd+=(--set report=modern --set correction=bh) ;;
    *) die "unknown method '$method'" ;;
  esac
  local code=0
  (cd "$dir" && JAVA_OPTS="-Xms$HEAP -Xmx$HEAP -XX:ActiveProcessorCount=$THREADS" \
    "${TIME[@]}" "$install/bin/tassel" --quiet ${root[@]+"${root[@]}"} "${cmd[@]}" >stdout 2>stderr) || code=$?
  local real rss bytes sha
  real=$(awk '/ real / { print $1 } /Elapsed \(wall clock\)/ { n = split($NF, t, ":"); s = 0;
    for (i = 1; i <= n; i++) s = s * 60 + t[i]; print s }' "$dir/stderr" | tail -1)
  rss=$(awk '/maximum resident set size/ { print $1 } /Maximum resident set size/ { print $NF * 1024 }' \
    "$dir/stderr" | tail -1)
  bytes=$(cd "$dir" && find . -maxdepth 1 -type f ! -name stdout ! -name stderr -exec "${SIZE[@]}" {} + |
    awk '{ s += $1 } END { print s + 0 }')
  sha=$(cd "$dir" && find . -maxdepth 1 -type f ! -name stdout ! -name stderr | sort | xargs shasum -a 256 |
    shasum -a 256 | cut -c1-16)
  printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$build" "$method" "$MODE" "$round" "$first" "$real" "$rss" \
    "$code" "$bytes" "$sha" >>"$RESULTS"
  cp "$dir/stdout" "$OUT/logs/$MODE/$method/$build.$round.stdout"
  [[ -f "$dir/profile/stages.tsv" ]] && cp "$dir/profile/stages.tsv" "$OUT/logs/$MODE/$method/$build.$round.stages.tsv"
  rm -rf "$dir/replay"
  echo "$(date +%T) $MODE $method round $round $build ${real}s exit=$code"
}

for ((round = 0; round <= ROUNDS; round++)); do
  for method in "${METHOD_LIST[@]}"; do
    if ((round % 2 == 0)); then
      run base "$BASE" "$method" "$round" base
      run cand "$CAND" "$method" "$round" base
    else
      run cand "$CAND" "$method" "$round" cand
      run base "$BASE" "$method" "$round" cand
    fi
  done
done
