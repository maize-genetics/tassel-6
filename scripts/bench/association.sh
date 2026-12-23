# Association benchmarks for scripts/bench/run-benchmarks.sh --analysis (tassel-6#206). Sourced, not run: it uses
# the toolchain the main script sets up (JAVA, T5, TASSEL6, measure helpers) and these options:
#
#   --analysis LIST    glm, mlm, fast-association (comma-separated)
#   --datasets LIST    see association_dataset below; default small,medium
#   --threads LIST     CPU threads per run, for example 1,2,4,8,16,32,64; default: every CPU this process may use
#   --modes LIST       compute (inputs in memory, no report I/O) and/or e2e (files to finished reports); default both.
#                      Two TASSEL 6 modes are off unless named (tassel-6#276): stages, e2e with --stage-profile, written
#                      to the e2e run's paths so the reports can be compared byte for byte; and writer, a writer-only
#                      replay of the streamed reports (tassel dev association-report-bench)
#   --methods LIST     a subset of the analysis's methods (see association_methods); default all that apply. It may also
#                      name the opt-in methods of association_optional_methods
#   --max-p LIST       report thresholds, each a run of its own (comma-separated); default 1, and 1e-5 for the
#                      many-trait panels
#   --scratch DIR      inputs, outputs, and results.tsv; default build/bench/association
#   --timeout SECONDS  per run; a run past it is killed and recorded as a timeout (default 86400)
#   --warmup N         warm-up runs before the measured ones, 1 (default) or 0 for runs that take hours
#   --heap SIZE        overrides the dataset's heap; every JVM in a comparison gets the same -Xms and -Xmx
#
# A run is pinned with taskset to THREADS CPUs, one per Bulldozer module (shared FPU) before the second core of any
# module, filling NUMA nodes in order, and every JVM sees -XX:ActiveProcessorCount=THREADS, which sets TASSEL 6's
# workers, the coroutine dispatcher, and the GC thread counts. TASSEL 5 FastAssociation gets -maxThreads THREADS + 1
# (THREADS site testers, plus its reader and writer threads); PLINK 2 --threads and GCTA --thread-num get THREADS.
#
# Without taskset (macOS) runs are not pinned, without timeout the time limit is not enforced, and off Linux x86-64 the
# external tools are skipped: enough for the smoke datasets, not for the designated node's campaigns.
#
# Every run, warm-up included, is one row of SCRATCH/results.tsv. The stages and writer modes add stages.tsv (seconds
# per stage), writer.tsv (rates, allocation, and collections per replay), and checksums.tsv (every report file of the
# e2e, stages, and writer runs). scripts/bench/association-report.py turns these into medians, spread flags, scaling,
# speedups, stage shares, and the on/off checksum comparison; scripts/bench/association-agree.py compares the kept
# outputs.

ASSOC_BUILD_SPIKE=0
SPIKE_CP=""
T5_BENCH_CLASSES="$CACHE/t5bench"
TOOLS="$CACHE/tools"
PLINK2_URL="https://github.com/chrchang/plink-ng/releases/download/v2.0.0-b.1.6/plink2_linux_x86_64.zip"
PLINK2_SHA256="49de9a7976df188323a4219d94d9857550364de96abf6fba4cab36449b340d8a"
GCTA_URL="https://github.com/jianyangqt/gcta/releases/download/v1.94.1/gcta-1.94.1-linux-x86_64-static"
GCTA_SHA256="dbb2b5e5d51e278328ff297a403d3dd8ee5f5280f0b6d3d8db74b3e7fead7b49"
GEMMA_URL="https://github.com/genetics-statistics/GEMMA/releases/download/v0.98.5/gemma-0.98.5-linux-static-AMD64.gz"
GEMMA_SHA256="bd4abd32433a660f7dda929e703f7f5d4fcbfc7c9330b66e287fb53013feb59d"

# Datasets: NAME -> "TAXA MARKERS TRAITS GENO_MISSING HEAP". Generated once by spikes/glm-bench (seed 2026: three
# subpopulations, three covariates Q1 Q2 E3, 10 causal markers per trait; see its Generate.kt), which streams marker
# by marker, so panels past Int.MAX_VALUE calls work. large is the #247 baseline (1,000 x 1,000,000 x 3, complete).
association_dataset() {
  case "$1" in
    small) echo "300 3000 3 0 4g" ;;
    medium) echo "1000 100000 3 0 16g" ;;
    medium-missing) echo "1000 100000 3 0.02 16g" ;;
    large) echo "1000 1000000 3 0 32g" ;;
    wide) echo "5000 1000000 3 0 128g" ;;
    cohort3k) echo "3000 1000000 3 0 96g" ;;
    cohort10k) echo "10000 1000000 3 0 192g" ;;
    cohort25k) echo "25000 1000000 3 0 384g" ;;
    traits-check) echo "1000 10000 200 0 16g" ;;
    traits100k) echo "1000 100000 2000 0 32g" ;;
    traits1m) echo "1000 1000000 2000 0 64g" ;;
    tutorial) echo "281 3093 3 tutorial 4g" ;;
    ames) die "ames: the Ames diversity panel is not available offline on this host; see docs/poc/benchmarks.md" ;;
    *) die "unknown dataset '$1'" ;;
  esac
}

# Methods of one analysis on one dataset, in run order. Plan section 9 leaves TASSEL 5 out at 5,000 x 1,000,000, and
# the larger cohorts are the FastAssociation comparison only (#247).
association_methods() {
  local analysis="$1" dataset="$2" t5=1
  case "$dataset" in wide | cohort*) t5=0 ;; esac
  case "$analysis" in
    glm)
      if ((t5)); then echo "t5-glm t6-glm t6-glm-add plink2-glm"; else echo "t6-glm t6-glm-add plink2-glm"; fi ;;
    mlm)
      local methods="kinship"
      ((t5)) && methods+=" t5-mlm"
      methods+=" t6-mlm t6-mlm-add gcta-mlma"
      # Per-marker REML is the slow path in every tool; it is timed where a run takes minutes, not days.
      case "$dataset" in small | medium | tutorial) methods+=" t6-mlm-em-add gemma-lmm" ;; esac
      echo "$methods"
      ;;
    fast-association) echo "t5-fast t6-fast t6-glm-add" ;;
    *) die "unknown analysis '$analysis'" ;;
  esac
}

# Methods run only when --methods names them: the modern report with BH adjustment (tassel-6#276).
association_optional_methods() {
  case "$1" in
    glm) echo "t6-glm-bh" ;;
    mlm) echo "t6-mlm-bh" ;;
  esac
}

# MiB in a JVM heap size such as 32g, for PLINK 2's --memory (the same budget the JVMs get).
heap_megabytes() {
  case "$1" in
    *g | *G) echo $((${1%[gG]} * 1024)) ;;
    *m | *M) echo "${1%[mM]}" ;;
    *) die "unrecognized heap '$1'; use 32g or 512m" ;;
  esac
}

# CPU list for N threads: one core of each module first (even CPUs), then the second cores.
cpu_list() {
  local n="$1" cpus=() c
  for ((c = 0; c < HOST_CPUS; c += 2)); do cpus+=("$c"); done
  for ((c = 1; c < HOST_CPUS; c += 2)); do cpus+=("$c"); done
  local IFS=,
  echo "${cpus[*]:0:n}"
}

# Bytes in a file, on Linux and on macOS.
assoc_bytes() {
  stat -c %s "$1" 2>/dev/null || stat -f %z "$1"
}

# sha256sum's "HASH  FILE" lines for each FILE, with the main script's portable sha256.
checksum_lines() {
  local file
  for file in "$@"; do echo "$(sha256 "$file")  $file"; done
}

# Writes the header of a TSV file from the names given, unless the file exists.
tsv_header() {
  local file="$1"
  shift
  [[ -f "$file" ]] || printf '%s\n' "$(IFS=$'\t'; echo "$*")" >"$file"
}

assoc_setup() {
  HOST_CPUS=$(nproc --all 2>/dev/null || sysctl -n hw.ncpu)
  [[ -n "$ASSOC_THREADS" ]] || ASSOC_THREADS="$HOST_CPUS"
  local t
  for t in ${ASSOC_THREADS//,/ }; do ((t >= 1 && t <= HOST_CPUS)) || die "--threads $t: this host has $HOST_CPUS CPUs"; done
  ASSOC_SCRATCH="${ASSOC_SCRATCH:-$CACHE/association}"
  mkdir -p "$ASSOC_SCRATCH/data" "$ASSOC_SCRATCH/out" "$ASSOC_SCRATCH/logs"
  RESULTS="$ASSOC_SCRATCH/results.tsv" STAGES="$ASSOC_SCRATCH/stages.tsv" WRITER="$ASSOC_SCRATCH/writer.tsv"
  CHECKSUMS="$ASSOC_SCRATCH/checksums.tsv"
  tsv_header "$RESULTS" "${RESULT_COLUMNS[@]}"
  tsv_header "$STAGES" "${STAGE_COLUMNS[@]}"
  tsv_header "$WRITER" "${WRITER_COLUMNS[@]}"
  tsv_header "$CHECKSUMS" "${CHECKSUM_COLUMNS[@]}"
  ASSOC_LOG="$ASSOC_SCRATCH/logs/run-$(date +%Y%m%d-%H%M%S).log"

  echo "Building the GLM benchmark spike (generator and TASSEL 5 harness)"
  (cd "$ROOT" && ./gradlew --quiet -Ptassel.spikes=true :spikes:glm-bench:writeClasspath) || die "could not build spikes/glm-bench"
  SPIKE_CP="$(cat "$ROOT/spikes/glm-bench/build/glm-bench/classpath.txt")"
  mkdir -p "$T5_BENCH_CLASSES"
  "$JAVA_HOME/bin/javac" --release 21 -nowarn -cp "$T5/sTASSEL.jar" -d "$T5_BENCH_CLASSES" \
    "$ROOT/spikes/glm-bench/tassel5/Tassel5Bench.java" || die "could not compile Tassel5Bench"

  EXTERNAL_TOOLS=0
  if [[ "$(uname -sm)" == "Linux x86_64" ]]; then
    EXTERNAL_TOOLS=1
    mkdir -p "$TOOLS"
    fetch_tool "$PLINK2_URL" "$PLINK2_SHA256"
    fetch_tool "$GCTA_URL" "$GCTA_SHA256"
    fetch_tool "$GEMMA_URL" "$GEMMA_SHA256"
    [[ -x "$TOOLS/plink2" ]] || { unzip -oq "$TOOLS/$(basename "$PLINK2_URL")" plink2 -d "$TOOLS" && chmod 755 "$TOOLS/plink2"; }
    [[ -x "$TOOLS/gcta" ]] || { cp "$TOOLS/$(basename "$GCTA_URL")" "$TOOLS/gcta" && chmod 755 "$TOOLS/gcta"; }
    [[ -x "$TOOLS/gemma" ]] || { gunzip -c "$TOOLS/$(basename "$GEMMA_URL")" >"$TOOLS/gemma" && chmod 755 "$TOOLS/gemma"; }
  fi
  record_environment >"$ASSOC_SCRATCH/environment-$(date +%Y%m%d-%H%M%S).tsv"
}

fetch_tool() {
  local url="$1" sum="$2" file
  file="$TOOLS/$(basename "$url")"
  [[ -f "$file" ]] || curl -fsSL -o "$file" "$url" || die "could not download $url"
  [[ "$(sha256 "$file")" == "$sum" ]] || die "checksum mismatch for $file"
}

# The facts docs/poc/benchmarks.md records about the machine and the software.
record_environment() {
  echo -e "key\tvalue"
  echo -e "date\t$(date -u +%Y-%m-%dT%H:%M:%SZ)"
  echo -e "host\t$(hostname)"
  if [[ "$(uname -s)" == Linux ]]; then
    echo -e "cpu\t$(awk -F': ' '/model name/ { print $2; exit }' /proc/cpuinfo)"
    echo -e "cpus\t$HOST_CPUS ($(lscpu | awk -F': +' '/^Socket|^Core|^Thread|^NUMA node\(s\)/ { printf "%s=%s; ", $1, $2 }'))"
    echo -e "affinity\t$(taskset -pc $$ | awk -F': ' '{ print $2 }')"
    echo -e "memory\t$(awk '/MemTotal/ { printf "%.1f GiB", $2 / 1048576 }' /proc/meminfo)"
    echo -e "cgroup_memory_max\t$(cat "/sys/fs/cgroup$(awk -F: '{ print $3 }' /proc/self/cgroup)/memory.max" 2>/dev/null || echo none)"
    echo -e "numa\t$(numactl -H 2>/dev/null | awk '/^available/ { print }')"
    echo -e "scratch\t$ASSOC_SCRATCH ($(findmnt -no FSTYPE --target "$ASSOC_SCRATCH"), $(df -h --output=avail "$ASSOC_SCRATCH" | tail -1 | tr -d ' ') free)"
    echo -e "os\t$(. /etc/os-release && echo "$PRETTY_NAME") ($(uname -r))"
  else
    echo -e "cpu\t$(sysctl -n machdep.cpu.brand_string)"
    echo -e "cpus\t$HOST_CPUS (performance=$(sysctl -n hw.perflevel0.physicalcpu 2>/dev/null || echo NA); efficiency=$(sysctl -n hw.perflevel1.physicalcpu 2>/dev/null || echo NA))"
    echo -e "affinity\tnot pinned (no taskset)"
    echo -e "memory\t$(sysctl -n hw.memsize | awk '{ printf "%.1f GiB", $1 / 1073741824 }')"
    echo -e "scratch\t$ASSOC_SCRATCH ($(df -h "$ASSOC_SCRATCH" | awk 'NR == 2 { print $4 }') free)"
    echo -e "os\t$(sw_vers -productName) $(sw_vers -productVersion) ($(uname -r))"
  fi
  echo -e "jdk.tassel6\t$("$JAVA_HOME/bin/java" -version 2>&1 | head -1)"
  echo -e "jdk.tassel5\t$("$JAVA_HOME/bin/java" -version 2>&1 | head -1)"
  echo -e "tassel6.commit\t$(git -C "$ROOT" rev-parse HEAD)$(git -C "$ROOT" diff --quiet || echo ' (with local changes)')"
  echo -e "tassel5\tv$TASSEL5_VERSION standalone ($TASSEL5_SHA256)"
  if ((EXTERNAL_TOOLS)); then
    echo -e "plink2\t$("$TOOLS/plink2" --version)"
    echo -e "gcta\t$("$TOOLS/gcta" --version 2>&1 | grep -m1 -o 'version [^ ]* [^ ]*')"
    echo -e "gemma\t$("$TOOLS/gemma" 2>&1 | head -1)"
  else
    echo -e "external_tools\tskipped: PLINK 2, GCTA, and GEMMA are Linux x86-64 binaries"
  fi
  echo -e "wall_time_limit\t$(ulimit -t) (cpu seconds, ulimit -t)"
}

RESULT_COLUMNS=(date dataset analysis method mode threads workers heap max_p run status wall_s model_s test_s
  read_s rss_mib rows bytes taxa markers traits report)
# The stages mode's --stage-profile and the writer replays' stages, one row per measure and run (tassel-6#276).
STAGE_COLUMNS=(date dataset analysis method mode threads max_p run measure kind seconds calls bytes rows)
# One row per writer replay.
WRITER_COLUMNS=(date dataset analysis method threads max_p run wall_s rows bytes rows_per_s mib_per_s alloc_mib
  gc_count gc_s heap_peak_mib spill_bytes rss_mib)
# One row per report file of an e2e or stages run, and per file of a writer's run and of its last replay.
CHECKSUM_COLUMNS=(date dataset analysis method mode threads max_p run file bytes sha256)

# --- Inputs ------------------------------------------------------------------------------------------------------

# Generates DATASET once into $ASSOC_SCRATCH/data/DATASET and sets DATA, GENO, PHENO_IN (TASSEL 6 inputs),
# T5_PHENO (TASSEL 5 phenotype forks, from -fork2), COVARIATES (TASSEL 6 options), TAXA, MARKERS, TRAITS, DATASET_HEAP.
prepare_dataset() {
  local name="$1" spec
  spec=($(association_dataset "$name"))
  TAXA="${spec[0]}" MARKERS="${spec[1]}" TRAITS="${spec[2]}" DATASET_HEAP="${spec[4]}"
  if [[ -n "$ASSOC_HEAP" ]]; then DATASET_HEAP="$ASSOC_HEAP"; fi
  DATA="$ASSOC_SCRATCH/data/$name"
  mkdir -p "$DATA"
  COVARIATES=()
  if [[ "${spec[3]}" == "tutorial" ]]; then
    GENO="$ROOT/testdata/tutorial/mdp_genotype.hmp.txt"
    PHENO_IN=(-i "$ROOT/testdata/tutorial/mdp_traits.txt" -i "$ROOT/testdata/tutorial/mdp_population_structure.txt")
    COVARIATES=(--covariates Q1,Q2)
    T5_PHENO=(-fork2 -t "$ROOT/testdata/tutorial/mdp_traits.txt"
      -fork3 -q "$ROOT/testdata/tutorial/mdp_population_structure.txt" -excludeLastTrait)
  else
    GENO="$DATA/geno.hmp.txt"
    PHENO_IN=(-i "$DATA/pheno.txt")
    T5_PHENO=(-fork2 -r "$DATA/pheno.txt")
    if [[ ! -f "$DATA/dataset.tsv" ]]; then
      echo "Generating $name: $TAXA taxa x $MARKERS markers x $TRAITS traits, missing calls ${spec[3]}"
      "$JAVA_HOME/bin/java" -Xmx16g -cp "$SPIKE_CP" net.maizegenetics.tassel.association.bench.MainKt generate \
        --out "$DATA" --taxa "$TAXA" --markers "$MARKERS" --traits "$TRAITS" --geno-missing "${spec[3]}" \
        >>"$ASSOC_LOG" 2>&1 || die "could not generate $name; see $ASSOC_LOG"
      checksum_lines "$DATA/geno.hmp.txt" "$DATA/pheno.txt" "$DATA/dataset.tsv" >"$DATA/checksums.sha256"
    fi
  fi
}

# Kinship for MLM (Centered IBS from `tassel kinship`), written once outside every timer. TASSEL 5, TASSEL 6, GCTA,
# and GEMMA all read this same matrix.
prepare_kinship() {
  KINSHIP="$DATA/kinship.txt"
  [[ -f "$KINSHIP" ]] && return
  echo "Kinship for $(basename "$DATA")"
  JAVA_OPTS="-Xms$DATASET_HEAP -Xmx$DATASET_HEAP" "$TASSEL6" --quiet kinship -i "$GENO" -o "$KINSHIP" \
    >>"$ASSOC_LOG" 2>&1 || die "kinship failed; see $ASSOC_LOG"
  checksum_lines "$KINSHIP" >>"$DATA/checksums.sha256"
}

# PLINK binary genotypes and the tools' phenotype, covariate, and kinship files, written once outside every timer:
# TASSEL 6 exports the HapMap as VCF, plink2 --vcf converts it, and association-tool-inputs.py writes the rest.
prepare_tool_inputs() {
  [[ -f "$DATA/traits.txt" && ( -z "${KINSHIP:-}" || -f "$DATA/kinship.grm.bin" ) ]] && return
  echo "External tool inputs for $(basename "$DATA")"
  if [[ ! -f "$DATA/geno.bed" ]]; then
    JAVA_OPTS="-Xms$DATASET_HEAP -Xmx$DATASET_HEAP" "$TASSEL6" --quiet filter-sites -i "$GENO" -o "$DATA/geno.vcf" \
      >>"$ASSOC_LOG" 2>&1 || die "VCF export failed; see $ASSOC_LOG"
    # --mac 1 leaves out monomorphic sites, which TASSEL skips and GCTA stops at (Xt_Vi_X is not invertible).
    "$TOOLS/plink2" --vcf "$DATA/geno.vcf" --mac 1 --make-bed --allow-extra-chr --threads "$HOST_CPUS" \
      --out "$DATA/geno" >>"$ASSOC_LOG" 2>&1 || die "plink2 --make-bed failed; see $ASSOC_LOG"
    rm -f "$DATA/geno.vcf"
  fi
  python3 -I "$ROOT/scripts/bench/association-tool-inputs.py" "$DATA" ${KINSHIP:+"$KINSHIP"} >>"$ASSOC_LOG" 2>&1 ||
    die "association-tool-inputs.py failed; see $ASSOC_LOG"
}

# --- Methods -----------------------------------------------------------------------------------------------------

# Fills CMD (and ENVIRONMENT, WORKERS, REPORT, OUTPUTS) for one method, mode, and thread count, writing into OUT.
# Leaves CMD empty when the method has no such mode on this dataset, with SKIP saying why.
method_command() {
  local method="$1" mode="$2" threads="$3" maxp="$4"
  CMD=() SKIP="" WORKERS="$threads" REPORT="" OUTPUTS=() STATS=""
  case "$method" in plink2-* | gcta-* | gemma-*)
    ((EXTERNAL_TOOLS)) || { SKIP="the external tools are Linux x86-64 binaries"; return 0; } ;;
  esac
  local t6=("$TASSEL6" --quiet)
  # stages is the e2e command with a stage profile (tassel-6#276).
  if [[ "$mode" == stages ]]; then
    [[ "$method" == t6-glm* || "$method" == t6-mlm* || "$method" == t6-fast ]] ||
      { SKIP="stage profiles are for TASSEL 6's association runs"; return 0; }
    mode=e2e
    t6+=(--stage-profile "$OUT/stages.tsv")
  fi
  local writer=("${t6[@]}" dev association-report-bench --runs "$RUNS" --replay-dir "$OUT/replay" -i "$GENO"
    "${PHENO_IN[@]}")
  local glm_add=(--encoding additive)
  local t5_pipeline=("$JAVA_HOME/bin/java" "-Xms$DATASET_HEAP" "-Xmx$DATASET_HEAP" "-XX:ActiveProcessorCount=$threads"
    -cp "$T5/sTASSEL.jar" net.maizegenetics.pipeline.TasselPipeline -maxThreads "$threads")
  local t5_bench=("$JAVA_HOME/bin/java" "-Xms$DATASET_HEAP" "-Xmx$DATASET_HEAP" "-XX:ActiveProcessorCount=$threads"
    -cp "$T5/sTASSEL.jar:$T5_BENCH_CLASSES" Tassel5Bench --mode kernel --data "$DATA" --traits "$TRAITS"
    --warmup "$ASSOC_WARMUP" --iterations "$RUNS" --out "$OUT/t5-kernel.tsv" --maxp "$maxp")
  local bench=("${t6[@]}" dev association-bench --runs "$RUNS" -i "$GENO" "${PHENO_IN[@]}")
  # TASSEL 5 forks: 1 is the genotype, then T5_PHENO's; they are joined by intersect and run in order.
  local forks=$((1 + $(printf '%s\n' "${T5_PHENO[@]}" | grep -c '^-fork'))) k t5_inputs=(-input1) t5_run=(-runfork1)
  for ((k = 2; k <= forks; k++)); do t5_inputs+=(-input$k) t5_run+=(-runfork$k); done
  local t5_join=(-combine$((forks + 1)) "${t5_inputs[@]}" -intersect)
  local tutorial=0
  [[ "$GENO" == "$ROOT/testdata/"* ]] && tutorial=1
  case "$method:$mode" in
    t5-glm:compute)
      ((tutorial)) && { SKIP="the TASSEL 5 harness reads the generated layout only"; return; }
      WORKERS=1 REPORT="in-memory TableReports"
      CMD=("${t5_bench[@]}" --variants t5-glm) ;;
    t5-glm:e2e)
      WORKERS=1 REPORT="glm_stats + glm_genotypes (saveToFile)"
      OUTPUTS=("$OUT/stats.txt" "$OUT/genotypes.txt") STATS="$OUT/stats.txt"
      CMD=("${t5_pipeline[@]}" -fork1 -h "$GENO" "${T5_PHENO[@]}" "${t5_join[@]}"
        -FixedEffectLMPlugin -saveToFile true -siteFile "$OUT/stats.txt" -alleleFile "$OUT/genotypes.txt" -endPlugin
        "${t5_run[@]}") ;;
    t6-glm:compute | t6-glm-add:compute | t6-glm-bh:compute)
      REPORT="in-memory AssociationTable"
      CMD=("${bench[@]}" --operation glm --set "maxP=$maxp")
      [[ ${#COVARIATES[@]} -gt 0 ]] && CMD+=(--set "covariates=${COVARIATES[1]}")
      [[ "$method" == t6-glm-add ]] && CMD+=(--set encoding=additive)
      [[ "$method" == t6-glm-bh ]] && CMD+=(--set correction=bh) ;;
    t6-glm:e2e | t6-glm-add:e2e)
      REPORT="glm_stats + glm_genotypes (saveToFile)"
      OUTPUTS=("$OUT/stats.txt" "$OUT/genotypes.txt") STATS="$OUT/stats.txt"
      CMD=("${t6[@]}" glm -i "$GENO" "${PHENO_IN[@]}" ${COVARIATES[@]+"${COVARIATES[@]}"} --max-p "$maxp"
        --save-to-file --site-file "$OUT/stats.txt" --allele-file "$OUT/genotypes.txt")
      [[ "$method" == t6-glm-add ]] && CMD+=("${glm_add[@]}") ;;
    t6-glm-bh:e2e)
      REPORT="association + association_effects, modern with BH (saveToFile)"
      OUTPUTS=("$OUT/stats.tsv" "$OUT/genotypes.tsv") STATS="$OUT/stats.tsv"
      CMD=("${t6[@]}" glm -i "$GENO" "${PHENO_IN[@]}" ${COVARIATES[@]+"${COVARIATES[@]}"} --max-p "$maxp"
        --save-to-file --site-file "$OUT/stats.txt" --allele-file "$OUT/genotypes.txt" --report modern --correction bh) ;;
    t6-glm:writer | t6-glm-add:writer | t6-glm-bh:writer)
      REPORT="writer-only replay of the saveToFile reports"
      OUTPUTS=("$OUT/stats." "$OUT/genotypes.") STATS="$OUT/stats.txt"
      [[ "$method" == t6-glm-bh ]] && STATS="$OUT/stats.tsv"
      CMD=("${writer[@]}" --operation glm --set "maxP=$maxp" --set saveToFile=true --set "siteFile=$OUT/stats.txt"
        --set "alleleFile=$OUT/genotypes.txt")
      [[ ${#COVARIATES[@]} -gt 0 ]] && CMD+=(--set "covariates=${COVARIATES[1]}")
      [[ "$method" == t6-glm-add ]] && CMD+=(--set encoding=additive)
      [[ "$method" == t6-glm-bh ]] && CMD+=(--set report=modern --set correction=bh) ;;
    plink2-glm:e2e)
      ((tutorial)) && { SKIP="tutorial calls are partly missing and multiallelic; #205 covers it"; return; }
      REPORT="glm.linear (one file per trait)"
      OUTPUTS=("$OUT/plink2") STATS="$OUT/plink2.*.glm.linear"
      CMD=("$TOOLS/plink2" --bfile "$DATA/geno" --pheno "$DATA/plink2.pheno.txt" --covar "$DATA/plink2.covar.txt"
        --glm omit-ref hide-covar cols=chrom,pos,ref,alt,a1freq,nobs,beta,se,tz,p --threads "$threads"
        --memory "$(heap_megabytes "$DATASET_HEAP")" --out "$OUT/plink2")
      [[ "$maxp" != 1 ]] && CMD+=(--pfilter "$maxp") ;;
    kinship:compute)
      REPORT="none"
      CMD=("${t6[@]}" dev kinship-bench --input "$GENO" --runs "$RUNS") ;;
    kinship:e2e)
      REPORT="Centered IBS square matrix"
      OUTPUTS=("$OUT/kinship.txt") STATS=""
      CMD=("${t6[@]}" kinship -i "$GENO" -o "$OUT/kinship.txt") ;;
    t5-mlm:e2e)
      REPORT="mlm statistics + effects (mlmOutputFile)"
      OUTPUTS=("$OUT/mlm") STATS="$OUT/mlm*_stats.txt"
      CMD=("${t5_pipeline[@]}" -fork1 -h "$GENO" "${T5_PHENO[@]}" -fork$((forks + 1)) -k "$KINSHIP"
        -combine$((forks + 2)) "${t5_inputs[@]}" -intersect -combine$((forks + 3)) -input$((forks + 2)) -input$((forks + 1))
        -mlm -mlmVarCompEst P3D -mlmCompressionLevel None -mlmOutputFile "$OUT/mlm" "${t5_run[@]}" -runfork$((forks + 1))) ;;
    t6-mlm:compute | t6-mlm-add:compute | t6-mlm-em-add:compute | t6-mlm-bh:compute)
      REPORT="in-memory AssociationTable"
      CMD=("${bench[@]}" -i "$KINSHIP" --operation mlm --set "maxP=$maxp")
      [[ ${#COVARIATES[@]} -gt 0 ]] && CMD+=(--set "covariates=${COVARIATES[1]}")
      [[ "$method" == *-add ]] && CMD+=(--set encoding=additive)
      [[ "$method" == t6-mlm-em-add ]] && CMD+=(--set varianceEstimation=EachMarker)
      [[ "$method" == t6-mlm-bh ]] && CMD+=(--set correction=bh) ;;
    t6-mlm:e2e | t6-mlm-add:e2e | t6-mlm-em-add:e2e | t6-mlm-bh:e2e)
      REPORT="mlm statistics + effects (outputFile)"
      OUTPUTS=("$OUT/mlm") STATS="$OUT/mlm.mlm_statistics.txt"
      CMD=("${t6[@]}" mlm -i "$GENO" "${PHENO_IN[@]}" -i "$KINSHIP" ${COVARIATES[@]+"${COVARIATES[@]}"}
        --max-p "$maxp" --output-file "$OUT/mlm")
      [[ "$method" == *-add ]] && CMD+=("${glm_add[@]}")
      [[ "$method" == t6-mlm-em-add ]] && CMD+=(--variance-estimation each-marker)
      if [[ "$method" == t6-mlm-bh ]]; then
        REPORT="association + association_effects, modern with BH (outputFile)" STATS="$OUT/mlm.association.tsv"
        CMD+=(--report modern --correction bh)
      fi ;;
    t6-mlm:writer | t6-mlm-add:writer | t6-mlm-em-add:writer | t6-mlm-bh:writer)
      REPORT="writer-only replay of the outputFile reports"
      OUTPUTS=("$OUT/mlm.") STATS="$OUT/mlm.mlm_statistics.txt"
      [[ "$method" == t6-mlm-bh ]] && STATS="$OUT/mlm.association.tsv"
      CMD=("${writer[@]}" -i "$KINSHIP" --operation mlm --set "maxP=$maxp" --set "outputFile=$OUT/mlm")
      [[ ${#COVARIATES[@]} -gt 0 ]] && CMD+=(--set "covariates=${COVARIATES[1]}")
      [[ "$method" == *-add ]] && CMD+=(--set encoding=additive)
      [[ "$method" == t6-mlm-em-add ]] && CMD+=(--set varianceEstimation=EachMarker)
      [[ "$method" == t6-mlm-bh ]] && CMD+=(--set report=modern --set correction=bh) ;;
    gcta-mlma:e2e)
      ((tutorial)) && { SKIP="tutorial calls are partly missing and multiallelic; #205 covers it"; return; }
      REPORT="mlma (one file per trait)"
      OUTPUTS=("$OUT/gcta") STATS="$OUT/gcta.*.mlma"
      CMD=(bash -c 'for k in $(seq 1 "$1"); do "$2" --bfile "$3/geno" --grm "$3/kinship" --pheno "$3/gcta.pheno.txt" \
        --mpheno "$k" --qcovar "$3/gcta.qcovar.txt" --mlma --mlma-no-preadj-covar --thread-num "$4" \
        --out "$5/gcta.$k" >/dev/null || exit 1; done' gcta "$TRAITS" "$TOOLS/gcta" "$DATA" "$threads" "$OUT") ;;
    gemma-lmm:e2e)
      ((tutorial)) && { SKIP="tutorial calls are partly missing and multiallelic; #205 covers it"; return; }
      WORKERS=1 REPORT="assoc.txt (one file per trait)"
      OUTPUTS=("$OUT/gemma") STATS="$OUT/gemma.*.assoc.txt"
      CMD=(bash -c 'cd "$5" && for k in $(seq 1 "$1"); do "$2" -bfile "$3/gemma" -k "$3/gemma.kinship.txt" \
        -c "$3/gemma.covar.txt" -n "$k" -lmm 1 -maf 0 -outdir "$5" -o "gemma.$k" >/dev/null || exit 1; done' \
        gemma "$TRAITS" "$TOOLS/gemma" "$DATA" "$threads" "$OUT") ;;
    t5-fast:compute)
      ((tutorial)) && { SKIP="FastAssociation needs complete phenotypes"; return; }
      WORKERS="$threads testers + reader + writer" REPORT="in-memory TableReport"
      CMD=("${t5_bench[@]}" --variants "t5-fast@$threads") ;;
    t5-fast:e2e)
      ((tutorial)) && { SKIP="FastAssociation needs complete phenotypes"; return; }
      WORKERS="$threads testers + reader + writer" REPORT="fast association (writeToFile)"
      OUTPUTS=("$OUT/fast") STATS="$OUT/fast*.txt"
      CMD=("${t5_pipeline[@]}" -fork1 -h "$GENO" "${T5_PHENO[@]}" "${t5_join[@]}"
        -FastMultithreadedAssociationPlugin -MaxPValue "$maxp" -maxThreads $((threads + 1)) -writeToFile true
        -outputFile "$OUT/fast.txt" -endPlugin "${t5_run[@]}") ;;
    t6-fast:compute)
      ((tutorial)) && { SKIP="FastAssociation needs complete phenotypes"; return; }
      REPORT="in-memory AssociationTable"
      CMD=("${bench[@]}" --operation fast-association --set "maxP=$maxp" --set "maxThreads=$threads") ;;
    t6-fast:e2e)
      ((tutorial)) && { SKIP="FastAssociation needs complete phenotypes"; return; }
      REPORT="fast association (writeToFile)"
      OUTPUTS=("$OUT/fast") STATS="$OUT/fast*.txt"
      CMD=("${t6[@]}" fast-association -i "$GENO" "${PHENO_IN[@]}" --max-p "$maxp" --max-threads "$threads"
        --write-to-file --output-file "$OUT/fast.txt") ;;
    t6-fast:writer)
      ((tutorial)) && { SKIP="FastAssociation needs complete phenotypes"; return; }
      REPORT="writer-only replay of the writeToFile report"
      OUTPUTS=("$OUT/fast.") STATS="$OUT/fast*.txt"
      CMD=("${writer[@]}" --operation fast-association --set "maxP=$maxp" --set "maxThreads=$threads"
        --set writeToFile=true --set "outputFile=$OUT/fast.txt") ;;
    *:compute) SKIP="no in-process harness; end to end only" ;;
    *:writer) SKIP="the writer-only replay is for TASSEL 6's streamed association reports" ;;
    *) SKIP="no such mode" ;;
  esac
  return 0
}

# --- Running -----------------------------------------------------------------------------------------------------

# One process under /usr/bin/time -v, pinned to THREADS CPUs, killed after the timeout. Sets RUN_STATUS, RUN_WALL,
# RUN_RSS, and leaves the process's standard output in $OUT/stdout.
timed_run() {
  local threads="$1"
  shift
  local stats="$OUT/time.txt" start end code=0 limits=()
  # Linux pins and time-limits every run; a host without these tools (macOS) runs it unpinned and unlimited.
  command -v timeout >/dev/null && limits+=(timeout --signal=KILL "$ASSOC_TIMEOUT")
  command -v taskset >/dev/null && limits+=(taskset -c "$(cpu_list "$threads")")
  start=$(date +%s.%N)
  OMP_NUM_THREADS="$threads" OPENBLAS_NUM_THREADS="$threads" MKL_NUM_THREADS="$threads" \
    JAVA_OPTS="-Xms$DATASET_HEAP -Xmx$DATASET_HEAP -XX:ActiveProcessorCount=$threads --enable-native-access=ALL-UNNAMED" \
    ${limits[@]+"${limits[@]}"} \
    /usr/bin/time "$TIME_FLAG" -o "$stats" "$@" >"$OUT/stdout" 2>>"$ASSOC_LOG" || code=$?
  end=$(date +%s.%N)
  RUN_WALL=$(awk -v a="$start" -v b="$end" 'BEGIN { printf "%.3f", b - a }')
  if [[ "$TIME_FLAG" == "-l" ]]; then
    RUN_RSS=$(awk '/maximum resident set size/ { printf "%.0f", $1 / 1048576 }' "$stats" 2>/dev/null)
  else
    RUN_RSS=$(awk -F': ' '/Maximum resident set size/ { printf "%.0f", $2 / 1024 }' "$stats" 2>/dev/null)
  fi
  case "$code" in
    0) RUN_STATUS=ok ;;
    137) RUN_STATUS=timeout ;;
    *) RUN_STATUS="exit-$code" ;;
  esac
  cat "$OUT/stdout" >>"$ASSOC_LOG"
}

result_row() {
  local run="$1" status="$2" wall="$3" model="$4" test="$5" read="$6" rss="$7" rows="$8" bytes="$9"
  printf '%s\t' "$(date -u +%Y-%m-%dT%H:%M:%SZ)" "$DATASET_NAME" "$ANALYSIS" "$METHOD" "$MODE" "$THREADS" \
    "$WORKERS" "$DATASET_HEAP" "$MAXP" "$run" "$status" "$wall" "$model" "$test" "$read" "${rss:-NA}" "$rows" \
    "$bytes" "$TAXA" "$MARKERS" "$TRAITS" >>"$RESULTS"
  printf '%s\n' "$REPORT" >>"$RESULTS"
}

# Bytes of everything a run wrote under OUTPUTS, and rows: the lines below the header of each statistics file
# (STATS), a modern report's # lines included in its header. TASSEL's MLM statistics add one null-model row per trait.
count_outputs() {
  OUT_ROWS=0 OUT_BYTES=0
  local prefix file
  for prefix in "${OUTPUTS[@]}"; do
    for file in "$prefix"*; do
      [[ -f "$file" && "$file" != "$OUT/time.txt" && "$file" != "$OUT/stdout" ]] || continue
      OUT_BYTES=$((OUT_BYTES + $(assoc_bytes "$file")))
    done
  done
  [[ -n "$STATS" ]] || { OUT_ROWS=NA; return 0; }
  for file in $STATS; do
    [[ -f "$file" ]] || continue
    OUT_ROWS=$((OUT_ROWS + $(grep -vc '^#' "$file") - 1))
  done
  return 0
}

# Appends one row per file a run wrote under OUTPUTS to CHECKSUMS, as run RUN.
record_checksums() {
  local run="$1" prefix file
  for prefix in "${OUTPUTS[@]}"; do
    for file in "$prefix"*; do
      [[ -f "$file" ]] || continue
      printf '%s\t' "$(date -u +%Y-%m-%dT%H:%M:%SZ)" "$DATASET_NAME" "$ANALYSIS" "$METHOD" "$MODE" "$THREADS" "$MAXP" \
        "$run" "$(basename "$file")" "$(assoc_bytes "$file")" >>"$CHECKSUMS"
      sha256 "$file" >>"$CHECKSUMS"
    done
  done
}

# Appends the stage profile PROFILE (tassel --stage-profile's TSV) to STAGES, as run RUN.
record_stages() {
  local run="$1" profile="$2"
  awk -F'\t' -v key="$(date -u +%Y-%m-%dT%H:%M:%SZ)\t$DATASET_NAME\t$ANALYSIS\t$METHOD\t$MODE\t$THREADS\t$MAXP\t$run" \
    'NR > 1 { print key "\t" $0 }' "$profile" >>"$STAGES"
}

# Turns the output of tassel dev association-report-bench into rows: per replay (pass), one of RESULTS (its wall time,
# with the rows and bytes count_outputs finds in the run's files), one of WRITER (rows there are every report's), and one
# of STAGES per stage; per file, the run's and the last replay's CHECKSUMS.
record_writer() {
  awk -v now="$(date -u +%Y-%m-%dT%H:%M:%SZ)" -v dataset="$DATASET_NAME" -v analysis="$ANALYSIS" -v method="$METHOD" \
    -v threads="$THREADS" -v workers="$WORKERS" -v heap="$DATASET_HEAP" -v maxp="$MAXP" -v rss="${RUN_RSS:-NA}" \
    -v taxa="$TAXA" -v markers="$MARKERS" -v traits="$TRAITS" -v report="$REPORT" -v results="$RESULTS" \
    -v out_rows="$OUT_ROWS" -v out_bytes="$OUT_BYTES" \
    -v writer="$WRITER" -v stages="$STAGES" -v checksums="$CHECKSUMS" -v labels="$STAGE_LABELS" '
    {
      delete f
      for (i = 1; i <= NF; i++) { eq = index($i, "="); f[substr($i, 1, eq - 1)] = substr($i, eq + 1) }
      key = now "\t" dataset "\t" analysis "\t" method "\twriter\t" threads "\t" maxp
    }
    $1 ~ /^pass=/ {
      run = f["pass"]
      print now "\t" dataset "\t" analysis "\t" method "\twriter\t" threads "\t" workers "\t" heap "\t" maxp "\t" run \
        "\tok\t" f["wall"] "\tNA\tNA\tNA\t" rss "\t" out_rows "\t" out_bytes "\t" taxa "\t" markers "\t" traits "\t" \
        report >>results
      print now "\t" dataset "\t" analysis "\t" method "\t" threads "\t" maxp "\t" run "\t" f["wall"] "\t" f["rows"] "\t" \
        f["bytes"] "\t" f["rows_per_s"] "\t" f["mib_per_s"] "\t" f["alloc_mib"] "\t" f["gc_count"] "\t" f["gc_s"] "\t" \
        f["heap_peak_mib"] "\t" f["spill_bytes"] "\t" rss >>writer
      print key "\t" run "\ttotal\ttotal\t" f["wall"] "\t1\t" f["bytes"] "\t" f["rows"] >>stages
      n = split(labels, stage, " ")
      for (i = 1; i <= n; i++) print key "\t" run "\t" stage[i] "\tstage\t" f[stage[i]] "\tNA\t0\t0" >>stages
      print key "\t" run "\treport_io\tnested\t" f["report_io"] "\tNA\t" f["bytes"] "\t0" >>stages
      print key "\t" run "\tspill_io\tnested\t" f["spill_io"] "\tNA\t" f["spill_bytes"] "\t0" >>stages
    }
    $1 ~ /^file=/ {
      print key "\trun\t" f["file"] "\t" f["bytes"] "\t" f["sha256"] >>checksums
      print key "\treplay\t" f["file"] "\t" f["bytes"] "\t" f["replay_sha256"] >>checksums
    }' "$OUT/stdout"
}

# The stages of tassel --stage-profile and of a writer replay, in AssociationStage order.
STAGE_LABELS="other read align analysis collect adjust table format write spill replay close output"

run_method() {
  method_command "$METHOD" "$MODE" "$THREADS" "$MAXP"
  if ((${#CMD[@]} == 0)); then
    if [[ -n "$SKIP" ]]; then result_row - "skipped: $SKIP" NA NA NA NA NA NA NA; fi
    return 0
  fi
  echo "  $DATASET_NAME $METHOD $MODE threads=$THREADS"
  echo "### $DATASET_NAME $ANALYSIS $METHOD $MODE threads=$THREADS: ${CMD[*]}" >>"$ASSOC_LOG"
  case "$MODE" in
    compute)
      rm -f "$OUT/t5-kernel.tsv"
      timed_run "$THREADS" "${CMD[@]}"
      if [[ "$RUN_STATUS" != ok ]]; then
        result_row all "$RUN_STATUS" "$RUN_WALL" NA NA NA "$RUN_RSS" NA NA
        return
      fi
      if [[ "$METHOD" == t5-* ]]; then
        # Tassel5Bench: one TSV row per run, warm-up first; the file read is not in these rows.
        awk -F'\t' 'NR == 1 { for (i = 1; i <= NF; i++) c[$i] = i; next }
          { print ($(c["phase"]) == "warmup" ? "warmup" : $(c["iteration"])), $(c["wall_s"]), $(c["fits_ok"]) }' \
          "$OUT/t5-kernel.tsv" | while read -r run wall rows; do
          result_row "$run" ok "$wall" NA NA NA "$RUN_RSS" "$rows" NA
        done
      elif [[ "$METHOD" == kinship ]]; then
        local median
        median=$(sed -n 's/.*median=\([0-9.]*\).*/\1/p' "$OUT/stdout")
        result_row median ok "$median" NA NA NA "$RUN_RSS" NA NA
      else
        local read
        read=$(sed -n 's/^operation=.* read=\([0-9.]*\) .*/\1/p' "$OUT/stdout")
        sed -n 's/^run=\([a-z0-9]*\) total=\([0-9.]*\) model=\([0-9.]*\) test=\([0-9.]*\) rows=\([0-9]*\)$/\1 \2 \3 \4 \5/p' \
          "$OUT/stdout" | while read -r run total model test rows; do
          result_row "$run" ok "$total" "$model" "$test" "$read" "$RUN_RSS" "$rows" NA
        done
      fi
      ;;
    e2e | stages)
      local run label
      for ((run = 1 - ASSOC_WARMUP; run <= RUNS; run++)); do
        local prefix
        label=$( ((run == 0)) && echo warmup || echo "$run")
        for prefix in "${OUTPUTS[@]}"; do rm -f "$prefix"*; done
        rm -f "$OUT/stages.tsv"
        timed_run "$THREADS" "${CMD[@]}"
        count_outputs
        result_row "$label" "$RUN_STATUS" "$RUN_WALL" NA NA NA "$RUN_RSS" "$OUT_ROWS" "$OUT_BYTES"
        [[ "$RUN_STATUS" == ok ]] || break
        # TASSEL 6's reports, for the stages mode's byte-for-byte comparison with e2e (tassel-6#276).
        if [[ "$METHOD" == t6-* ]]; then record_checksums "$label"; fi
        if [[ "$MODE" == stages ]]; then record_stages "$label" "$OUT/stages.tsv"; fi
      done
      ;;
    writer)
      local prefix
      for prefix in "${OUTPUTS[@]}"; do rm -f "$prefix"*; done
      timed_run "$THREADS" "${CMD[@]}"
      if [[ "$RUN_STATUS" != ok ]]; then
        result_row all "$RUN_STATUS" "$RUN_WALL" NA NA NA "$RUN_RSS" NA NA
        return
      fi
      count_outputs
      record_writer
      ;;
  esac
  return 0
}

run_association() {
  assoc_setup
  local datasets="${ASSOC_DATASETS:-small,medium}" modes="${ASSOC_MODES:-compute,e2e}"
  echo "Association benchmarks: analyses $ASSOC_ANALYSES, datasets $datasets, threads $ASSOC_THREADS, modes $modes"
  echo "Results: $RESULTS"
  echo "Log:     $ASSOC_LOG"
  for DATASET_NAME in ${datasets//,/ }; do
    prepare_dataset "$DATASET_NAME"
    local thresholds="${ASSOC_MAXP:-}"
    [[ -n "$thresholds" ]] || { ((TRAITS >= 1000)) && thresholds=1e-5 || thresholds=1; }
    for MAXP in ${thresholds//,/ }; do
      # Several thresholds keep their outputs apart; one keeps the paths association-agree.py reads.
      local suffix=""
      [[ "$thresholds" == *,* ]] && suffix="-p$MAXP"
      for ANALYSIS in ${ASSOC_ANALYSES//,/ }; do
        KINSHIP=""
        [[ "$ANALYSIS" == mlm ]] && prepare_kinship
        local methods
        methods=$(association_methods "$ANALYSIS" "$DATASET_NAME")
        if [[ -n "$ASSOC_METHODS" ]]; then
          methods=$(for m in $methods $(association_optional_methods "$ANALYSIS"); do
            [[ ",$ASSOC_METHODS," == *",$m,"* ]] && echo "$m"
          done; true)
        fi
        if ((EXTERNAL_TOOLS)) && [[ "$methods" == *plink2* || "$methods" == *gcta* || "$methods" == *gemma* ]] &&
          [[ "$GENO" != "$ROOT/testdata/"* ]]; then
          prepare_tool_inputs
        fi
        for METHOD in $methods; do
          for THREADS in ${ASSOC_THREADS//,/ }; do
            for MODE in ${modes//,/ }; do
              # stages writes where e2e does, so the two runs' reports can be compared byte for byte.
              OUT="$ASSOC_SCRATCH/out/$DATASET_NAME/$ANALYSIS/$METHOD/${MODE/#stages/e2e}-$THREADS$suffix"
              mkdir -p "$OUT"
              run_method
            done
          done
        done
      done
    done
  done
  echo
  python3 -I "$ROOT/scripts/bench/association-report.py" "$RESULTS"
}
