#!/usr/bin/env bash
# Interleaved timings of TASSEL 6 CLI builds ("arms") on the same association inputs (tassel-6#278, tassel-6#281): a
# pinned baseline and one or more candidates. Each round runs every arm once per method, starting one arm later than
# the round before, so a machine's drift falls on every arm and each arm takes each place in turn. With two arms that
# is the old alternation: base first, then cand first. With --warmup 1 (the default) round 0 is a discarded warm-up
# round and rounds 1 to ROUNDS are measured; with --warmup 0 there is no round 0.
#
#   e2e      the CLI from input files to finished reports
#   writer   tassel dev association-report-bench --runs RUNS: the writer-only replay of the same reports (tassel-6#276)
#   compute  tassel dev association-bench --runs RUNS: the analysis on inputs read once, with no reports (tassel-6#206)
#
# Methods: fast (FastAssociation writeToFile), fast-dominance (the same under the additive plus dominance model), glm
# (TASSEL 5's saveToFile reports), glm-bh (the modern reports with BH), mlm (TASSEL 5's mlmOutputFile reports), mlm-bh
# (the modern reports with BH). DATA holds the generated
# geno.hmp.txt and pheno.txt of scripts/bench/association.sh (seed 2026), and kinship.txt for the MLM methods.
# Outputs are written with relative paths in OUT/runs/MODE/METHOD/ARM, so every arm's report bytes compare directly.
# Every run is one row of OUT/results.MODE.tsv, with its wall time, peak RSS, exit code, report bytes, and a hash of
# its report files; every report file of every run is one row of OUT/files.MODE.tsv, with its bytes and SHA-256. Each
# run's standard output is kept under OUT/logs, and OUT/arms.tsv and OUT/environment.MODE.tsv record the arms (with
# their commits), the inputs' hashes, the machine, and the settings. scripts/bench/association-ab-report.py OUT
# summarizes them.
#
# Arms: --arm NAME=INSTALL, repeated, in order. The first is the reference the others are compared with, and each is
# also compared with the arm before it, so a chain of builds attributes a change to each step. --base INSTALL and
# --candidate INSTALL are the two-arm form, named base and cand. --arm-opts NAME=OPTIONS (or --base-opts and
# --candidate-opts) gives an arm root options of its own, before the subcommand, such as "--report-writer sync"
# against "--report-writer overlapped", so one install can be several arms (tassel-6#280). With --profile, every e2e
# run also writes a --stage-profile, kept as OUT/logs/e2e/METHOD/ARM.ROUND.stages.tsv.
#
# --pin runs each process under taskset on THREADS CPUs, one core of each Bulldozer module first (even CPUs, then
# odd), as scripts/bench/association.sh pins; without it runs are unpinned. Every JVM gets -Xms and -Xmx HEAP and
# -XX:ActiveProcessorCount=THREADS, and FastAssociation --max-threads THREADS.
#
# Usage: scripts/bench/association-ab.sh (--arm NAME=INSTALL ... | --base INSTALL --candidate INSTALL) --data DIR
#          --out DIR [--mode e2e|writer|compute] [--rounds N] [--methods fast,fast-dominance,glm,glm-bh,mlm,mlm-bh]
#          [--max-p 1] [--heap 16g] [--threads 10] [--runs 3] [--warmup 1|0] [--pin] [--profile]
#          [--arm-opts NAME="OPTIONS" ... | --base-opts "OPTIONS" --candidate-opts "OPTIONS"]
# INSTALL is a :tassel-cli:installDist directory. JAVA_HOME must name a JDK 25. Requires /usr/bin/time and sha256sum
# or shasum.
set -euo pipefail

die() {
  echo "association-ab.sh: $*" >&2
  exit 1
}

DATA="" OUT="" MODE=e2e ROUNDS=5 METHODS=fast,glm,glm-bh HEAP=16g THREADS=10 MAXP=1 RUNS=3 WARMUP=1 PIN=0 PROFILE=0
# Parallel arrays, not associative ones: macOS still ships bash 3.2.
ARM_NAMES=() ARM_INSTALLS=() ARM_OPTS=() OPT_NAMES=() OPT_VALUES=()
while [[ $# -gt 0 ]]; do
  case "$1" in
    --profile) PROFILE=1; shift; continue ;;
    --pin) PIN=1; shift; continue ;;
    --base) ARM_NAMES+=(base) ARM_INSTALLS+=("$2") ;;
    --candidate) ARM_NAMES+=(cand) ARM_INSTALLS+=("$2") ;;
    --arm) [[ "$2" == *=* ]] || die "--arm takes NAME=INSTALL"; ARM_NAMES+=("${2%%=*}") ARM_INSTALLS+=("${2#*=}") ;;
    --base-opts) OPT_NAMES+=(base) OPT_VALUES+=("$2") ;;
    --candidate-opts) OPT_NAMES+=(cand) OPT_VALUES+=("$2") ;;
    --arm-opts) [[ "$2" == *=* ]] || die "--arm-opts takes NAME=OPTIONS"; OPT_NAMES+=("${2%%=*}") OPT_VALUES+=("${2#*=}") ;;
    --data) DATA="$2" ;;
    --out) OUT="$2" ;;
    --mode) MODE="$2" ;;
    --rounds) ROUNDS="$2" ;;
    --methods) METHODS="$2" ;;
    --max-p) MAXP="$2" ;;
    --heap) HEAP="$2" ;;
    --threads) THREADS="$2" ;;
    --runs) RUNS="$2" ;;
    --warmup) WARMUP="$2" ;;
    *) die "unknown option '$1'" ;;
  esac
  shift 2
done
ARMS=${#ARM_NAMES[@]}
((ARMS >= 2)) || die "give at least two arms: --arm NAME=INSTALL, or --base and --candidate"
for ((i = 0; i < ARMS; i++)); do
  [[ "${ARM_NAMES[i]}" =~ ^[A-Za-z0-9_-]+$ ]] || die "arm name '${ARM_NAMES[i]}': use letters, digits, - and _"
  [[ -x "${ARM_INSTALLS[i]}/bin/tassel" ]] || die "arm ${ARM_NAMES[i]}: ${ARM_INSTALLS[i]} is not an installDist directory"
  for ((j = 0; j < i; j++)); do [[ "${ARM_NAMES[i]}" != "${ARM_NAMES[j]}" ]] || die "arm ${ARM_NAMES[i]} is named twice"; done
  ARM_OPTS[i]=""
done
for ((j = 0; j < ${#OPT_NAMES[@]}; j++)); do
  found=0
  for ((i = 0; i < ARMS; i++)); do
    if [[ "${OPT_NAMES[j]}" == "${ARM_NAMES[i]}" ]]; then ARM_OPTS[i]="${OPT_VALUES[j]}" found=1; fi
  done
  ((found)) || die "options for '${OPT_NAMES[j]}', which is not an arm"
done
[[ -f "$DATA/geno.hmp.txt" && -f "$DATA/pheno.txt" ]] || die "--data must hold geno.hmp.txt and pheno.txt"
[[ -n "$OUT" ]] || die "--out is required"
[[ "$MODE" == e2e || "$MODE" == writer || "$MODE" == compute ]] || die "--mode is e2e, writer, or compute"
[[ "$WARMUP" == 0 || "$WARMUP" == 1 ]] || die "--warmup is 0 or 1"
[[ "$ROUNDS" =~ ^[0-9]+$ && "$RUNS" =~ ^[1-9][0-9]*$ && "$THREADS" =~ ^[1-9][0-9]*$ ]] ||
  die "--rounds, --runs, and --threads take whole numbers"
mkdir -p "$OUT"
OUT="$(cd "$OUT" && pwd)"
G="$DATA/geno.hmp.txt" P="$DATA/pheno.txt" K="$DATA/kinship.txt"
IFS=, read -r -a METHOD_LIST <<<"$METHODS"
case "$(uname -s)" in Darwin) TIME=(/usr/bin/time -l) SIZE=(stat -f %z) ;; *) TIME=(/usr/bin/time -v) SIZE=(stat -c %s) ;; esac
if command -v sha256sum >/dev/null; then SHA=(sha256sum); else SHA=(shasum -a 256); fi

PIN_PREFIX=() PIN_LIST="not pinned"
if ((PIN)); then
  command -v taskset >/dev/null || die "--pin needs taskset (Linux)"
  host_cpus=$(nproc --all)
  ((THREADS <= host_cpus)) || die "--threads $THREADS: this host has $host_cpus CPUs"
  cpus=()
  for ((c = 0; c < host_cpus; c += 2)); do cpus+=("$c"); done
  for ((c = 1; c < host_cpus; c += 2)); do cpus+=("$c"); done
  PIN_LIST=$(IFS=,; echo "${cpus[*]:0:THREADS}")
  PIN_PREFIX=(taskset -c "$PIN_LIST")
fi

RESULTS="$OUT/results.$MODE.tsv" FILES="$OUT/files.$MODE.tsv"
[[ -f "$RESULTS" ]] ||
  printf 'build\tmethod\tmode\tround\tfirst\treal_s\trss_bytes\texit\tbytes\tfiles_sha\tmax_p\tthreads\theap\n' >"$RESULTS"
[[ -f "$FILES" ]] || printf 'build\tmethod\tmode\tround\tfile\tbytes\tsha256\n' >"$FILES"

# The arms, in order, with the commit each install was built from when it lies in a git checkout.
{
  printf 'index\tarm\tinstall\tcommit\toptions\n'
  for ((i = 0; i < ARMS; i++)); do
    commit=$(git -C "${ARM_INSTALLS[i]}" rev-parse --short=7 HEAD 2>/dev/null || echo NA)
    [[ "$commit" == NA ]] || git -C "${ARM_INSTALLS[i]}" diff --quiet HEAD -- 2>/dev/null || commit+=" (with local changes)"
    printf '%s\t%s\t%s\t%s\t%s\n' "$i" "${ARM_NAMES[i]}" "${ARM_INSTALLS[i]}" "$commit" "${ARM_OPTS[i]}"
  done
} >"$OUT/arms.tsv"

# The machine, the JDK, the settings, and the inputs' hashes, once per mode (the last invocation's).
{
  printf 'key\tvalue\n'
  printf 'date\t%s\n' "$(date -u +%Y-%m-%dT%H:%M:%SZ)"
  if [[ "$(uname -s)" == Linux ]]; then
    printf 'cpu\t%s\n' "$(awk -F': ' '/model name/ { print $2; exit }' /proc/cpuinfo)"
    printf 'cpus\t%s\n' "$(nproc --all) ($(lscpu | awk -F': +' '/^Socket|^Core|^Thread|^NUMA node\(s\)/ { printf "%s=%s; ", $1, $2 }'))"
    printf 'affinity\t%s\n' "$(taskset -pc $$ 2>/dev/null | awk -F': ' '{ print $2 }')"
    printf 'memory\t%s\n' "$(awk '/MemTotal/ { printf "%.1f GiB", $2 / 1048576 }' /proc/meminfo)"
    printf 'os\t%s\n' "$(. /etc/os-release && echo "$PRETTY_NAME") ($(uname -r))"
  else
    printf 'cpu\t%s\n' "$(sysctl -n machdep.cpu.brand_string)"
    printf 'memory\t%s\n' "$(sysctl -n hw.memsize | awk '{ printf "%.1f GiB", $1 / 1073741824 }')"
    printf 'os\t%s\n' "$(sw_vers -productName) $(sw_vers -productVersion) ($(uname -r))"
  fi
  printf 'jdk\t%s\n' "$("${JAVA_HOME:+$JAVA_HOME/bin/}java" -version 2>&1 | head -1)"
  printf 'mode\t%s\nmethods\t%s\nmax_p\t%s\nrounds\t%s\nwarmup\t%s\n' "$MODE" "$METHODS" "$MAXP" "$ROUNDS" "$WARMUP"
  # Timed runs per process: only the replay and compute modes repeat inside one process.
  [[ "$MODE" == e2e ]] || printf 'runs\t%s\n' "$RUNS"
  printf 'heap\t-Xms%s -Xmx%s\nthreads\t%s (-XX:ActiveProcessorCount)\npinning\t%s\n' "$HEAP" "$HEAP" "$THREADS" "$PIN_LIST"
  for input in "$G" "$P" "$K"; do
    if [[ -f "$input" ]]; then printf 'sha256.%s\t%s\n' "$(basename "$input")" "$("${SHA[@]}" "$input" | cut -d' ' -f1)"; fi
  done
} >"$OUT/environment.$MODE.tsv"

# Runs arm ARM (an index) on METHOD in MODE, and appends its rows.
run() {
  local arm="$1" method="$2" round="$3" first="$4"
  local name="${ARM_NAMES[arm]}" install="${ARM_INSTALLS[arm]}" cmd root=()
  local dir="$OUT/runs/$MODE/$method/$name"
  read -r -a root <<<"${ARM_OPTS[arm]}"
  ((PROFILE)) && [[ "$MODE" == e2e ]] && root+=(--stage-profile profile/stages.tsv)
  rm -rf "$dir"
  mkdir -p "$dir" "$OUT/logs/$MODE/$method"
  local replay=(dev association-report-bench --runs "$RUNS" --replay-dir replay -i "$G" -i "$P")
  local bench=(dev association-bench --runs "$RUNS" -i "$G" -i "$P")
  local glm_files=(--save-to-file --site-file stats.txt --allele-file genotypes.txt)
  case "$method:$MODE" in
    fast:e2e | fast-dominance:e2e)
      cmd=(fast-association -i "$G" -i "$P" --max-p "$MAXP" --max-threads "$THREADS" --write-to-file
        --output-file fast.txt)
      [[ "$method" == fast-dominance ]] && cmd+=(--encoding additive-dominance) ;;
    glm:e2e) cmd=(glm -i "$G" -i "$P" --max-p "$MAXP" "${glm_files[@]}") ;;
    glm-bh:e2e) cmd=(glm -i "$G" -i "$P" --max-p "$MAXP" "${glm_files[@]}" --report modern --correction bh) ;;
    mlm:e2e) cmd=(mlm -i "$G" -i "$P" -i "$K" --max-p "$MAXP" --output-file mlm) ;;
    mlm-bh:e2e) cmd=(mlm -i "$G" -i "$P" -i "$K" --max-p "$MAXP" --output-file mlm --report modern --correction bh) ;;
    fast:writer | fast-dominance:writer)
      cmd=("${replay[@]}" --operation fast-association --set "maxP=$MAXP" --set "maxThreads=$THREADS"
        --set writeToFile=true --set outputFile=fast.txt)
      [[ "$method" == fast-dominance ]] && cmd+=(--set encoding=additiveDominance) ;;
    glm:writer | glm-bh:writer)
      cmd=("${replay[@]}" --operation glm --set "maxP=$MAXP" --set saveToFile=true --set siteFile=stats.txt
        --set alleleFile=genotypes.txt)
      [[ "$method" == glm-bh ]] && cmd+=(--set report=modern --set correction=bh) ;;
    mlm:writer | mlm-bh:writer)
      cmd=("${replay[@]}" -i "$K" --operation mlm --set "maxP=$MAXP" --set outputFile=mlm)
      [[ "$method" == mlm-bh ]] && cmd+=(--set report=modern --set correction=bh) ;;
    # The in-memory table, as scripts/bench/association.sh's compute mode times it; -bh adds BH's adjustment.
    fast:compute | fast-dominance:compute)
      cmd=("${bench[@]}" --operation fast-association --set "maxP=$MAXP" --set "maxThreads=$THREADS")
      [[ "$method" == fast-dominance ]] && cmd+=(--set encoding=additiveDominance) ;;
    glm:compute | glm-bh:compute)
      cmd=("${bench[@]}" --operation glm --set "maxP=$MAXP")
      [[ "$method" == glm-bh ]] && cmd+=(--set correction=bh) ;;
    mlm:compute | mlm-bh:compute)
      cmd=("${bench[@]}" -i "$K" --operation mlm --set "maxP=$MAXP")
      [[ "$method" == mlm-bh ]] && cmd+=(--set correction=bh) ;;
    *) die "unknown method '$method'" ;;
  esac
  local code=0
  (cd "$dir" && JAVA_OPTS="-Xms$HEAP -Xmx$HEAP -XX:ActiveProcessorCount=$THREADS" \
    ${PIN_PREFIX[@]+"${PIN_PREFIX[@]}"} "${TIME[@]}" "$install/bin/tassel" --quiet ${root[@]+"${root[@]}"} "${cmd[@]}" \
    >stdout 2>stderr) || code=$?
  local real rss bytes sha file
  real=$(awk '/ real / { print $1 } /Elapsed \(wall clock\)/ { n = split($NF, t, ":"); s = 0;
    for (i = 1; i <= n; i++) s = s * 60 + t[i]; print s }' "$dir/stderr" | tail -1)
  rss=$(awk '/maximum resident set size/ { print $1 } /Maximum resident set size/ { print $NF * 1024 }' \
    "$dir/stderr" | tail -1)
  bytes=0
  : >"$dir/.hashes"
  while IFS= read -r file; do
    local size hash
    size=$("${SIZE[@]}" "$dir/$file")
    hash=$("${SHA[@]}" "$dir/$file" | cut -d' ' -f1)
    bytes=$((bytes + size))
    printf '%s  ./%s\n' "$hash" "$file" >>"$dir/.hashes"
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$name" "$method" "$MODE" "$round" "$file" "$size" "$hash" >>"$FILES"
  done < <(cd "$dir" && find . -maxdepth 1 -type f ! -name stdout ! -name stderr ! -name .hashes | sed 's|^\./||' |
    LC_ALL=C sort)
  # One hash for the run's report files: the SHA-256 of their sorted "HASH  ./FILE" lines, cut to 16 digits.
  sha=$("${SHA[@]}" <"$dir/.hashes" | cut -c1-16)
  printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$name" "$method" "$MODE" "$round" "$first" "$real" \
    "$rss" "$code" "$bytes" "$sha" "$MAXP" "$THREADS" "$HEAP" >>"$RESULTS"
  cp "$dir/stdout" "$OUT/logs/$MODE/$method/$name.$round.stdout"
  [[ -f "$dir/profile/stages.tsv" ]] && cp "$dir/profile/stages.tsv" "$OUT/logs/$MODE/$method/$name.$round.stages.tsv"
  rm -rf "$dir/replay"
  echo "$(date +%T) $MODE $method round $round $name ${real}s exit=$code"
}

for ((round = 1 - WARMUP; round <= ROUNDS; round++)); do
  start=$((round % ARMS))
  for method in "${METHOD_LIST[@]}"; do
    for ((k = 0; k < ARMS; k++)); do
      run $(((start + k) % ARMS)) "$method" "$round" "${ARM_NAMES[start]}"
    done
  done
done
