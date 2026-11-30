#!/usr/bin/env bash
# TASSEL 5 vs TASSEL 6 GLM benchmark (spikes/glm-bench, docs/poc/glm-benchmark.md).
#
# Generates the synthetic datasets, then runs each suite sequentially, one JVM per measurement, every JVM on the same
# JDK 25 with the same heap flags. Results are TSVs under spikes/glm-bench/results/ (committed); datasets, compiled
# harnesses, and scratch output live under build/glm-bench/ (git-ignored).
#
# Requires: the TASSEL 5.2.98 standalone release (scripts/generate-goldens.sh downloads it into build/goldens/, or this
# script does), the Gradle toolchain JDK 25, /usr/bin/time, and R with ggplot2 for the accuracy and plot steps.
#
# Usage: scripts/bench/glm/run-glm-benchmarks.sh SUITE [SUITE ...]
#   setup          build the spike, compile the TASSEL 5 harness, record versions in results/environment.tsv
#   generate       write every dataset (skips existing ones)
#   size           kernel timings across the size ladder (small, medium; one-shot runs for the 1M-marker tiers)
#   sizechunked    the 1M-marker tiers past TASSEL 6's reader cap, read in chunks (part of size)
#   scaling        kernel timings for the taxa and marker sweeps
#   traits covariates genomissing structured phenomissing collinearity
#                  one-factor-at-a-time sweeps around the baseline (1,000 x 20,000)
#   ablation       cumulative and leave-one-out TASSEL 6 ablations
#   workers        TASSEL 6 (and Fast Association) worker scaling
#   fastassoc      TASSEL 5 Fast Association vs TASSEL 6 additive, complete and incomplete genotypes
#   e2e            files to reports in one process each, under /usr/bin/time -l (peak RSS)
#   sink           TASSEL 6 kernels with and without the AssociationTable that glmTable builds
#   minheap        the smallest heap with which each files-to-reports run completes (bisection)
#   qrnorms        the HouseholderQr column-norm ablation (two temporary worktrees)
#   accuracy       full-precision dumps, the high-precision refit, and R lm()
#   tutorial       the TASSEL tutorial panel (testdata/tutorial): kernel timings and accuracy
#   all            every suite above, in order
set -euo pipefail

ROOT="$(cd "$(dirname "$0")/../../.." && pwd)"
WORK="$ROOT/build/glm-bench"
DATA="$WORK/data"
RESULTS="${GLM_BENCH_RESULTS:-$ROOT/spikes/glm-bench/results}"
T5_DIR="$ROOT/build/goldens/tassel-5-standalone-v5.2.98"
T5_URL="https://github.com/maize-genetics/tassel/releases/download/v5.2.98/tassel-5-standalone-v5.2.98.tar.gz"
T5_SHA256="52e7675aec4c7ab34bb6e0cfe94b26709f8fd8dd761b4d7892b3aa0e38df3c6e"
RUNS="${GLM_BENCH_RUNS:-5}"
MAX_WORKERS="$(sysctl -n hw.ncpu 2>/dev/null || nproc)"

die() { echo "run-glm-benchmarks: $*" >&2; exit 1; }
log() { echo "[$(date +%H:%M:%S)] $*" >&2; }

find_jdk25() {
  if [[ -n "${GLM_BENCH_JAVA_HOME:-}" ]]; then echo "$GLM_BENCH_JAVA_HOME"; return; fi
  local c
  for c in "$HOME"/.gradle/jdks/*25*/jdk-25*/Contents/Home "$HOME"/.gradle/jdks/*25*; do
    [[ -x "$c/bin/java" ]] && { echo "$c"; return; }
  done
  die "no JDK 25 under ~/.gradle/jdks; run ./gradlew once or set GLM_BENCH_JAVA_HOME"
}
JDK="$(find_jdk25)"
JAVA="$JDK/bin/java"

classpath() { cat "$ROOT/spikes/glm-bench/build/glm-bench/classpath.txt"; }

# heap SIZE: the same -Xms/-Xmx for both tools; G1 (the JDK default) for both.
jvm_flags() { echo "-Xms$1 -Xmx$1 -XX:+UseG1GC --enable-native-access=ALL-UNNAMED"; }

t6() { local heap="$1"; shift; "$JAVA" $(jvm_flags "$heap") -cp "$(classpath)" net.maizegenetics.tassel.association.bench.MainKt "$@"; }
t5() { local heap="$1"; shift; "$JAVA" $(jvm_flags "$heap") -cp "$T5_DIR/sTASSEL.jar:$WORK/t5classes" Tassel5Bench "$@"; }

# --- setup -------------------------------------------------------------------------------------------------------

setup() {
  if [[ ! -f "$T5_DIR/sTASSEL.jar" ]]; then
    mkdir -p "$ROOT/build/goldens"
    curl -fsSL -o "$ROOT/build/goldens/tassel5.tar.gz" "$T5_URL"
    [[ "$(shasum -a 256 "$ROOT/build/goldens/tassel5.tar.gz" | cut -d' ' -f1)" == "$T5_SHA256" ]] || die "TASSEL 5 checksum"
    tar -xzf "$ROOT/build/goldens/tassel5.tar.gz" -C "$ROOT/build/goldens"
  fi
  (cd "$ROOT" && ./gradlew -q -Ptassel.spikes=true :spikes:glm-bench:writeClasspath)
  mkdir -p "$WORK/t5classes" "$RESULTS"
  "$JDK/bin/javac" --release 21 -nowarn -cp "$T5_DIR/sTASSEL.jar" -d "$WORK/t5classes" \
    "$ROOT/spikes/glm-bench/tassel5/Tassel5Bench.java"
  {
    echo -e "key\tvalue"
    echo -e "date\t$(date -u +%Y-%m-%dT%H:%M:%SZ)"
    echo -e "host.cpu\t$(sysctl -n machdep.cpu.brand_string 2>/dev/null || grep -m1 'model name' /proc/cpuinfo | cut -d: -f2)"
    echo -e "host.cores\t$MAX_WORKERS"
    echo -e "host.perf_cores\t$(sysctl -n hw.perflevel0.physicalcpu 2>/dev/null || echo NA)"
    echo -e "host.eff_cores\t$(sysctl -n hw.perflevel1.physicalcpu 2>/dev/null || echo NA)"
    echo -e "host.memory_bytes\t$(sysctl -n hw.memsize 2>/dev/null || echo NA)"
    echo -e "os\t$(sw_vers -productName 2>/dev/null) $(sw_vers -productVersion 2>/dev/null) ($(uname -sr))"
    echo -e "jdk\t$("$JAVA" -version 2>&1 | head -1)"
    echo -e "tassel6.commit\t$(git -C "$ROOT" rev-parse HEAD)"
    echo -e "tassel6.branch\t$(git -C "$ROOT" rev-parse --abbrev-ref HEAD)"
    echo -e "tassel6.develop\t$(git -C "$ROOT" rev-parse develop 2>/dev/null || echo NA)"
    echo -e "tassel5.release\tv5.2.98 standalone ($T5_SHA256)"
    echo -e "R\t$(R --version 2>/dev/null | head -1)"
    t6 1g env | sed 's/^/t6.jvm./'
  } >"$RESULTS/environment.tsv"
  log "setup done: $(head -1 <(git -C "$ROOT" rev-parse --short HEAD))"
}

# --- datasets ----------------------------------------------------------------------------------------------------

# gen NAME HEAP ARGS...: generate once.
gen() {
  local name="$1" heap="$2"
  shift 2
  if [[ -f "$DATA/$name/dataset.tsv" ]]; then return; fi
  log "generate $name $*"
  t6 "$heap" generate --out "$DATA/$name" "$@"
}

generate() {
  # Size ladder (baseline settings: 3 traits, 3 covariates, 2% random missing calls).
  gen small 4g --taxa 300 --markers 10000
  gen medium 4g --taxa 1000 --markers 100000
  gen large 4g --taxa 1000 --markers 1000000
  gen diversity 4g --taxa 3000 --markers 1000000
  gen stress 4g --taxa 5000 --markers 1000000
  # Taxa sweep at 100,000 markers; marker sweep at 1,000 taxa.
  gen taxa300 4g --taxa 300 --markers 100000
  gen taxa3000 4g --taxa 3000 --markers 100000
  gen taxa5000 4g --taxa 5000 --markers 100000
  gen markers10k 4g --taxa 1000 --markers 10000
  # One-factor sweeps around the baseline at 1,000 x 20,000.
  gen base 4g --taxa 1000 --markers 20000
  gen traits50 4g --taxa 1000 --markers 20000 --traits 50
  gen covariates25 4g --taxa 1000 --markers 20000 --covariates 25
  for m in 0 0.01 0.05 0.1 0.2; do gen "gmiss$m" 4g --taxa 1000 --markers 20000 --geno-missing "$m"; done
  for m in 0.02 0.05 0.2; do
    for p in 16 256; do
      gen "struct$m-p$p" 4g --taxa 1000 --markers 20000 --geno-missing "$m" --missing-mode structured --patterns "$p"
    done
  done
  for m in 0.05 0.1; do
    for s in shared distinct; do gen "pmiss$m-$s" 4g --taxa 1000 --markers 20000 --pheno-missing "$m" --pheno-sets "$s"; done
  done
  gen pmiss0.05-distinct-t25 4g --taxa 1000 --markers 20000 --traits 25 --pheno-missing 0.05 --pheno-sets distinct
  gen pmiss0.05-shared-t25 4g --taxa 1000 --markers 20000 --traits 25 --pheno-missing 0.05 --pheno-sets shared
  for r in 0.9 0.99 0.9999; do gen "collin$r" 4g --taxa 1000 --markers 20000 --covariates 10 --collinearity "$r"; done
  # Complete genotypes, for the Fast Association comparison.
  gen complete-medium 4g --taxa 1000 --markers 100000 --geno-missing 0
  gen complete-large 4g --taxa 1000 --markers 1000000 --geno-missing 0
  # Accuracy panels (300 x 2,000, the first 40 markers monomorphic or rare).
  gen acc-base 2g --taxa 300 --markers 2000 --special
  gen acc-complete 2g --taxa 300 --markers 2000 --special --geno-missing 0
  gen acc-collinear 2g --taxa 300 --markers 2000 --special --covariates 6 --collinearity 0.999999
  gen acc-illcond 2g --taxa 300 --markers 2000 --special --covariates 6 --collinearity 0.9999999999
  gen acc-aliased 2g --taxa 300 --markers 2000 --special --duplicates
  gen acc-largemean 2g --taxa 300 --markers 2000 --special --mean 100000 --noise 0.05 --effect-scale 0.05
  gen acc-tinyp 2g --taxa 300 --markers 2000 --special --traits 10 --noise 0.001 --qtl 1
  gen acc-struct 2g --taxa 300 --markers 2000 --special --geno-missing 0.1 --missing-mode structured --patterns 4
}

# --- kernel suites -----------------------------------------------------------------------------------------------

# kernel SUITE DATASET HEAP T5VARIANTS T6VARIANTS [extra args...]: one TASSEL 5 process, one TASSEL 6 process.
kernel() {
  local suite="$1" dataset="$2" heap="$3" t5v="$4" t6v="$5"
  shift 5
  local out="$RESULTS/kernel.tsv"
  log "kernel $suite $dataset t5[$t5v] t6[$t6v] $*"
  if [[ -n "$t5v" ]]; then
    t5 "$heap" --mode kernel --data "$DATA/$dataset" --dataset "$dataset" --suite "$suite" --variants "$t5v" \
      --iterations "$RUNS" --out "$out" "$@" 2> >(grep -v "INFO\|invariant\|WARNING" >&2) >/dev/null
  fi
  if [[ -n "$t6v" ]]; then
    t6 "$heap" t6-kernel --data "$DATA/$dataset" --dataset "$dataset" --suite "$suite" --variants "$t6v" \
      --iterations "$RUNS" --out "$out" "$@"
  fi
}

GLM5="t5-glm"
GLM6="t6-ref,t6-fast,t6-fast@$MAX_WORKERS"

size() {
  kernel size small 4g "$GLM5" "$GLM6"
  kernel size medium 8g "$GLM5" "$GLM6" --budget 300
  # 1M markers. TASSEL 5 GLM at this size is timed once, by the e2e suite (its analysis stage, one cold run of
  # minutes, where JIT warm-up is noise), not again here. The TASSEL 6 reference is one run at 1,000 taxa and is not
  # run above that (an estimated 20 to 35 minutes a run; not measured). The fast kernel gets warm-up and repeats.
  kernel size large 16g "" "t6-ref" --warmup 0 --iterations 1
  kernel size large 16g "" "t6-fast,t6-fast@$MAX_WORKERS" --warmup 1 --iterations 3 --budget 240
  sizechunked
}

# 3,000 and 5,000 x 1M hold more genotypes than TASSEL 6's in-memory readers accept (Int.MAX_VALUE), so the kernel reads
# them with the spike's chunked reader (Chunked.kt: HapMap.read on 65,536 sites at a time). The first line runs the
# same reader on 1,000 x 1M, which the production reader can hold, to show what the chunking costs. PR #224 has since
# lifted the reader cap; this suite still runs as the recorded results did.
sizechunked() {
  kernel size-chunked large 16g "" "t6-fast,t6-fast@$MAX_WORKERS" --warmup 1 --iterations 3 --budget 240 --reader chunked
  kernel size-chunked diversity 40g "" "t6-fast,t6-fast@$MAX_WORKERS" --warmup 0 --iterations 3 --budget 600 --reader chunked
  kernel size-chunked stress 48g "" "t6-fast,t6-fast@$MAX_WORKERS" --warmup 0 --iterations 3 --budget 900 --reader chunked
}

scaling() {
  kernel scaling taxa300 4g "$GLM5" "$GLM6" --budget 200
  kernel scaling taxa3000 16g "$GLM5" "$GLM6" --budget 200
  kernel scaling taxa5000 16g "$GLM5" "$GLM6" --budget 200
  kernel scaling markers10k 4g "$GLM5" "$GLM6"
}

traits() {
  for t in 1 3 10 25 50; do
    kernel traits traits50 8g "$GLM5" "t6-ref,t6-fwl-closed,t6-fast,t6-fast@$MAX_WORKERS" --traits "$t" --budget 240
  done
  # Distinct observation sets (5% phenotype missing per trait, independently) vs one shared set.
  for s in shared distinct; do
    for t in 3 10 25; do
      kernel traits "pmiss0.05-$s-t25" 8g "" "t6-fwl-closed,t6-fast,t6-fast@$MAX_WORKERS" --traits "$t" --budget 240
    done
  done
}

covariates() {
  for c in 0 3 10 25; do
    kernel covariates covariates25 8g "$GLM5" "$GLM6" --covariates "$c" --budget 240
  done
}

genomissing() {
  for m in 0 0.01 0.02 0.05 0.1 0.2; do
    local d="gmiss$m"
    [[ "$m" == 0.02 ]] && d=base
    kernel genomissing "$d" 4g "$GLM5" "$GLM6,t6-fwl,t6-fwl-cache,t6-fwl-closed,t6-fast-pattern" --budget 200
  done
}

structured() {
  for m in 0.02 0.05 0.2; do
    for p in 16 256; do
      kernel structured "struct$m-p$p" 4g "$GLM5" \
        "$GLM6,t6-fwl,t6-fwl-cache,t6-fwl-closed,t6-fast-pattern,t6-fast-nocache,t6-fast-pattern@$MAX_WORKERS" --budget 200
    done
  done
}

phenomissing() {
  for m in 0.05 0.1; do
    for s in shared distinct; do
      kernel phenomissing "pmiss$m-$s" 4g "$GLM5" "$GLM6,t6-fwl-closed" --budget 200
    done
  done
}

collinearity() {
  for r in 0.9 0.99 0.9999; do kernel collinearity "collin$r" 4g "$GLM5" "$GLM6" --covariates 10 --budget 200; done
}

ablation() {
  local ladder="t6-ref,t6-fwl,t6-fwl-cache,t6-fwl-closed,t6-fast,t6-fast@$MAX_WORKERS"
  local leave="t6-fast-pattern,t6-fast-nocache,t6-encode"
  kernel ablation medium 8g "$GLM5" "$ladder,$leave" --budget 300
  kernel ablation struct0.05-p16 4g "" "$ladder,$leave"
  kernel ablation gmiss0 4g "" "$ladder,$leave"
}

workers() {
  local list="" w
  for w in 1 2 4 8 "$MAX_WORKERS"; do list="$list,t6-fast@$w"; done
  kernel workers medium 8g "" "${list#,}" --budget 200
  kernel workers large 16g "" "${list#,}" --warmup 1 --iterations 3 --budget 300
  local fast=""
  for w in 1 2 4 8 $((MAX_WORKERS - 1)); do fast="$fast,t5-fast@$w"; done
  kernel workers complete-medium 8g "${fast#,}" "${list#,}" --encoding additive --budget 200
}

fastassoc() {
  # Head to head on complete genotypes: the same 1-df test (major-allele dosage vs minor-allele count is a sign flip).
  for d in complete-medium gmiss0; do
    kernel fastassoc "$d" 8g "t5-fast@1,t5-fast@$((MAX_WORKERS - 1)),t5-glm" \
      "t6-ref,t6-fast,t6-fast@$MAX_WORKERS" --encoding additive --budget 200
  done
  kernel fastassoc complete-large 16g "t5-fast@1,t5-fast@$((MAX_WORKERS - 1))" "t6-fast,t6-fast@$MAX_WORKERS" \
    --encoding additive --warmup 1 --iterations 3 --budget 240
  # With missing calls the two do different things (mean imputation vs dropped rows): reported separately.
  kernel fastassoc-missing medium 8g "t5-fast@1,t5-fast@$((MAX_WORKERS - 1))" "t6-fast,t6-fast@$MAX_WORKERS" \
    --encoding additive --budget 200
}

# --- end to end --------------------------------------------------------------------------------------------------

# timed OUTFILE-TAG CMD...: run CMD under /usr/bin/time -l and append wall, peak RSS, and the command to e2e-rss.tsv.
timed() {
  local tag="$1"
  shift
  local tfile="$WORK/time.txt"
  local rss_out="$RESULTS/e2e-rss.tsv"
  [[ -s "$rss_out" ]] || echo -e "tag\twall_s\tuser_s\tsys_s\tpeak_rss_bytes\tcommand" >"$rss_out"
  /usr/bin/time -l -o "$tfile" "$@" >/dev/null 2> >(grep -v "INFO\|invariant\|WARNING" >&2)
  local real user sys rss
  real=$(awk '/ real /{print $1}' "$tfile")
  user=$(awk '/ real /{print $3}' "$tfile")
  sys=$(awk '/ real /{print $5}' "$tfile")
  rss=$(awk '/maximum resident set size/{print $1}' "$tfile")
  # The command is recorded with the JDK as "java", repository paths relative, and the home directory as "~".
  local cmd="$*"
  cmd="${cmd//$JAVA/java}"
  cmd="${cmd//$ROOT\//}"
  local home="~/"
  cmd="${cmd//$HOME\//$home}"
  echo -e "$tag\t$real\t$user\t$sys\t$rss\t$cmd" >>"$rss_out"
}

# e2e_one DATASET HEAP REPS [cli]: the TASSEL 5 harness (stages), the TASSEL 6 harness at 1 and at every worker, and
# with "cli" also the TASSEL 5 command line; each its own process under /usr/bin/time.
e2e_one() {
  local d="$1" heap="$2" reps="$3" cli="${4:-}" tassel6="${5:-yes}" i
  local out="$RESULTS/e2e.tsv" scratch="$WORK/e2e/$d"
  mkdir -p "$scratch"
  for ((i = 1; i <= reps; i++)); do
    log "e2e $d iteration $i"
    if [[ "$cli" == cli ]]; then
      timed "$d|t5-cli|1|$i" "$JAVA" $(jvm_flags "$heap") -cp "$T5_DIR/sTASSEL.jar" net.maizegenetics.pipeline.TasselPipeline \
        -fork1 -h "$DATA/$d/geno.hmp.txt" -fork2 -r "$DATA/$d/pheno.txt" -combine3 -input1 -input2 -intersect \
        -FixedEffectLMPlugin -endPlugin -export "$scratch/t5cli.stats,$scratch/t5cli.effects" -runfork1 -runfork2
    fi
    timed "$d|t5-glm|1|$i" "$JAVA" $(jvm_flags "$heap") -cp "$T5_DIR/sTASSEL.jar:$WORK/t5classes" Tassel5Bench \
      --mode e2e --impl t5-glm --data "$DATA/$d" --dataset "$d" --suite e2e --iteration "$i" --work "$scratch" --out "$out"
    [[ "$tassel6" == yes ]] || continue
    timed "$d|t6-table|1|$i" "$JAVA" $(jvm_flags "$heap") -cp "$(classpath)" net.maizegenetics.tassel.association.bench.MainKt \
      t6-e2e --impl t6-table --workers 1 --data "$DATA/$d" --dataset "$d" --suite e2e --iteration "$i" --work "$scratch" --out "$out"
    timed "$d|t6-table|$MAX_WORKERS|$i" "$JAVA" $(jvm_flags "$heap") -cp "$(classpath)" net.maizegenetics.tassel.association.bench.MainKt \
      t6-e2e --impl t6-table --workers "$MAX_WORKERS" --data "$DATA/$d" --dataset "$d" --suite e2e --iteration "$i" --work "$scratch" --out "$out"
  done
}

e2e() {
  e2e_one small 4g 5 cli
  e2e_one medium 8g 3 cli
  e2e_one large 16g 1 cli
  # TASSEL 6's HapMap reader held at most Int.MAX_VALUE genotypes when this ran, so these two are TASSEL 5 only.
  # PR #224 has since lifted that cap; running TASSEL 6 here too is a follow-up.
  e2e_one diversity 40g 1 "" no
  e2e_one stress 48g 1 "" no
}

# --- sink --------------------------------------------------------------------------------------------------------

# TASSEL 5's kernel time includes building its result tables; TASSEL 6's kernel runs count records and drop them. This
# suite times TASSEL 6 both ways (glm into a counting sink, glmTable into an AssociationTable) next to TASSEL 5.
sink() {
  kernel sink base 4g "$GLM5" "t6-ref,t6-table-ref,t6-fast,t6-table,t6-fast@$MAX_WORKERS,t6-table@$MAX_WORKERS"
  kernel sink medium 8g "" "t6-fast,t6-table,t6-fast@$MAX_WORKERS,t6-table@$MAX_WORKERS" --budget 200
}

# --- minimum heap ----------------------------------------------------------------------------------------------

# Peak RSS follows the heap each JVM is given (-Xms = -Xmx), so the e2e suite bounds memory rather than measuring it.
# This suite finds the smallest heap with which each files-to-reports run still completes: bisection on a log scale
# between a heap that fails and one that completes, to within 10%. Every attempt is a row of results/minheap.tsv.

# minheap_run DATASET IMPL WORKERS MB: one attempt; returns 0 if it completed, 1 on OutOfMemoryError.
minheap_run() {
  local d="$1" impl="$2" workers="$3" mb="$4" scratch="$WORK/minheap/$d" status start=$SECONDS
  local out="$RESULTS/minheap.tsv"
  mkdir -p "$scratch"
  [[ -s "$out" ]] || echo -e "dataset\timpl\tworkers\theap_mb\tstatus\twall_s" >"$out"
  local flags=($(jvm_flags "${mb}m") -XX:+ExitOnOutOfMemoryError)
  if [[ "$impl" == t5-glm ]]; then
    "$JAVA" "${flags[@]}" -cp "$T5_DIR/sTASSEL.jar:$WORK/t5classes" Tassel5Bench --mode e2e --impl t5-glm \
      --data "$DATA/$d" --dataset "$d" --suite minheap --iteration 1 --work "$scratch" --out "$scratch/e2e.tsv" \
      >"$scratch/log.txt" 2>&1 && status=ok || status=failed
  else
    "$JAVA" "${flags[@]}" -cp "$(classpath)" net.maizegenetics.tassel.association.bench.MainKt t6-e2e --impl t6-table \
      --workers "$workers" --data "$DATA/$d" --dataset "$d" --suite minheap --iteration 1 --work "$scratch" \
      --out "$scratch/e2e.tsv" >"$scratch/log.txt" 2>&1 && status=ok || status=failed
  fi
  if [[ "$status" == failed ]]; then
    grep -q OutOfMemoryError "$scratch/log.txt" || die "minheap $d $impl@$workers ${mb}m failed without running out of heap"
    status=oom
  fi
  echo -e "$d\t$impl\t$workers\t$mb\t$status\t$((SECONDS - start))" >>"$out"
  log "minheap $d $impl@$workers ${mb} MB: $status"
  [[ "$status" == ok ]]
}

# minheap_one DATASET IMPL WORKERS LO_MB HI_MB: HI_MB is the heap the e2e suite used, which completes. If LO_MB
# completes too, it is halved until a run fails, down to 8 MB.
minheap_one() {
  local d="$1" impl="$2" workers="$3" lo="$4" hi="$5" mid
  while minheap_run "$d" "$impl" "$workers" "$lo"; do
    hi=$lo
    ((lo > 8)) || return 0
    lo=$((lo / 2))
  done
  while ((hi * 10 > lo * 11)); do
    mid=$(awk -v a="$lo" -v b="$hi" 'BEGIN { printf "%d", sqrt(a * b) }')
    if minheap_run "$d" "$impl" "$workers" "$mid"; then hi=$mid; else lo=$mid; fi
  done
}

minheap() {
  local d
  for d in small:4096 medium:8192; do
    minheap_one "${d%%:*}" t5-glm 1 64 "${d##*:}"
    minheap_one "${d%%:*}" t6-table 1 64 "${d##*:}"
    minheap_one "${d%%:*}" t6-table "$MAX_WORKERS" 64 "${d##*:}"
  done
}

# --- column norms --------------------------------------------------------------------------------------------------

qrnorms() {
  local before=a812743 after=d110258 c
  for c in "$before" "$after"; do
    local wt="$WORK/worktrees/$c"
    if [[ ! -d "$wt" ]]; then git -C "$ROOT" worktree add --detach "$wt" "$c" >/dev/null; fi
    local dest="$wt/tassel-core/src/jvmTest/kotlin/net/maizegenetics/tassel/association"
    mkdir -p "$dest"
    cp "$ROOT/spikes/glm-bench/qr-ablation/QrNormsAblationTest.kt" "$dest/QrNormsAblationTest.kt"
    log "qrnorms at $c"
    (cd "$wt" && GLM_QR_ABLATION_OUT="$RESULTS/qr-norms.tsv" GLM_QR_ABLATION_LABEL="$c" \
      GLM_QR_ABLATION_DATA="$DATA/small,$DATA/base" GLM_QR_ABLATION_RUNS="$RUNS" \
      ./gradlew -q :tassel-core:jvmTest --tests '*QrNormsAblationTest*' --rerun)
  done
  for c in "$before" "$after"; do git -C "$ROOT" worktree remove --force "$WORK/worktrees/$c"; done
}

# --- accuracy ------------------------------------------------------------------------------------------------------

# accuracy_panel DATASET COVARIATES TRAITS: every implementation's full-precision output and the 100-digit refit.
accuracy_panel() {
  local d="$1" cov="$2" tr="$3" acc="$WORK/accuracy"
  mkdir -p "$acc"
  log "accuracy $d"
  t5 2g --mode dump --impl t5-glm --data "$DATA/$d" --covariates "$cov" --traits "$tr" --prefix "$acc/$d.t5-glm" 2>/dev/null >/dev/null
  t6 2g t6-dump --variant t6-ref --data "$DATA/$d" --covariates "$cov" --traits "$tr" --prefix "$acc/$d.t6-ref"
  t6 2g t6-dump --variant t6-fast --data "$DATA/$d" --covariates "$cov" --traits "$tr" --prefix "$acc/$d.t6-fast"
  t6 2g t6-dump --variant "t6-fast@$MAX_WORKERS" --data "$DATA/$d" --covariates "$cov" --traits "$tr" --prefix "$acc/$d.t6-fast-par"
  t6 2g t6-dump --variant t6-fast-pattern --data "$DATA/$d" --covariates "$cov" --traits "$tr" --prefix "$acc/$d.t6-fast-pattern"
  t6 2g hp-refit --data "$DATA/$d" --covariates "$cov" --traits "$tr" --out "$acc/$d.hp.tsv"
  if [[ "$d" == acc-complete ]]; then
    t5 2g --mode dump --impl t5-fast@1 --data "$DATA/$d" --covariates "$cov" --traits "$tr" --prefix "$acc/$d.t5-fast" 2>/dev/null >/dev/null
    t6 2g t6-dump --variant t6-fast --encoding additive --data "$DATA/$d" --covariates "$cov" --traits "$tr" --prefix "$acc/$d.t6-fast-additive"
    t6 2g t6-dump --variant t6-ref --encoding additive --data "$DATA/$d" --covariates "$cov" --traits "$tr" --prefix "$acc/$d.t6-ref-additive"
    t6 2g hp-refit --data "$DATA/$d" --covariates "$cov" --traits "$tr" --encoding additive --out "$acc/$d.hp-additive.tsv"
  fi
}

accuracy() {
  local d cov tr
  for d in acc-base acc-complete acc-collinear acc-illcond acc-aliased acc-largemean acc-tinyp acc-struct; do
    cov=3
    [[ "$d" == acc-collinear || "$d" == acc-illcond ]] && cov=6
    [[ "$d" == acc-aliased ]] && cov=5
    tr=3
    [[ "$d" == acc-tinyp ]] && tr=10
    accuracy_panel "$d" "$cov" "$tr"
  done
  Rscript "$ROOT/spikes/glm-bench/R/accuracy.R" "$DATA" "$WORK/accuracy" "$RESULTS"
}

# --- tutorial ------------------------------------------------------------------------------------------------------

# The TASSEL tutorial panel: 3 traits (EarHT, dpoll, EarDia), each with its own missing phenotypes, and covariates Q1,
# Q2. Fast Association is not run: it refuses missing phenotypes.
tutorial() {
  [[ -f "$DATA/tutorial/geno.hmp.txt" ]] ||
    Rscript "$ROOT/spikes/glm-bench/R/tutorial-dataset.R" "$ROOT/testdata/tutorial" "$DATA/tutorial"
  kernel tutorial tutorial 2g "$GLM5" "t6-ref,t6-fwl,t6-fwl-cache,t6-fwl-closed,t6-fast,t6-fast@$MAX_WORKERS" \
    --covariates 2 --iterations 10
  accuracy_panel tutorial 2 3
  Rscript "$ROOT/spikes/glm-bench/R/accuracy.R" "$DATA" "$WORK/accuracy" "$RESULTS"
}

# --- main --------------------------------------------------------------------------------------------------------

[[ $# -gt 0 ]] || { sed -n '2,/^#   all/p' "$0" | sed 's/^# \{0,1\}//'; exit 1; }
for suite in "$@"; do
  case "$suite" in
    all)
      for s in setup generate accuracy ablation genomissing structured phenomissing collinearity covariates traits \
        workers fastassoc scaling qrnorms size e2e sink minheap tutorial; do "$s"; done
      ;;
    setup | generate | size | sizechunked | scaling | traits | covariates | genomissing | structured | phenomissing | collinearity | \
      ablation | workers | fastassoc | e2e | sink | minheap | qrnorms | accuracy | tutorial) "$suite" ;;
    *) die "unknown suite '$suite'" ;;
  esac
done
