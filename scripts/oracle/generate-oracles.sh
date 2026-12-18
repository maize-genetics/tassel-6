#!/usr/bin/env bash
# Generate the independent oracle fixtures in testdata/oracle/ (ADR-0029 kind 2, tassel-6#183).
#
# Rebuilds testdata/oracle/ and its MANIFEST from scratch with pinned tools run in containers:
#   * NIST StRD linear-regression datasets (public domain), normalized by nist.py;
#   * mpmath log-survival grids for F, t, and chi-square, from tails.py;
#   * R lm()/anova()/drop1() fixtures, from lm-fixtures.R (seed set; tassel-6#186 adds the model designs);
#   * R fixtures for the GLM kernel (replicated taxa and the glm-synthetic departures), from glm-fixtures.R
#     (tassel-6#191); it reads the hand-built inputs in testdata/association/;
#   * an independent base-R REML fit of every MLM null model in the TASSEL 5 goldens, from mlm-fixtures.R
#     (tassel-6#196); it reads the tutorial, replicate, and synthetic inputs under testdata/.
#   * an independent OLS fit of every marker test in the unfiltered TASSEL 5 FastAssociation goldens, from
#     fast-association-fixtures.R (tassel-6#244), and of every additive + dominance test in the unfiltered
#     EqtlAssociationPlugin goldens (tassel-6#248); it reads the tutorial, phenotype, and association inputs under testdata/.
#   * Bonferroni and Benjamini-Hochberg adjustments and lambda GC by base R's p.adjust() and qchisq(), from
#     p-adjust-fixtures.R (tassel-6#207): families of p-values made in the script (seed 207), and the p column of the
#     TASSEL 5 GLM tutorial golden.
#   * with --tools, PLINK 2 --glm, GCTA --mlma, and GEMMA -lmm 1 on the tutorial and synthetic genotypes, in
#     testdata/oracle/tools/ (tassel-6#205): tool-inputs.py writes the tools' inputs from testdata/, and the pinned
#     x86-64 release binaries run under linux/amd64. Without --tools, testdata/oracle/tools/ is kept as it is; the
#     MANIFEST describes it either way.
# Output is deterministic: running the script twice gives byte-identical files. Nothing outside
# testdata/oracle/ is modified. Run by people regenerating fixtures, never by CI or Gradle.
#
# Requires docker (a running daemon), curl, and a shasum or sha256sum; --tools also needs unzip and gunzip. The
# first run pulls the images by digest and downloads the NIST files (and, with --tools, the three binaries) into
# build/oracle/ (git-ignored); every later run verifies their checksums. pip installs the pinned mpmath inside the
# container on each run. Containers run as linux/arm64 so R's floating-point output is the same on every host; the
# tools run as linux/amd64, under emulation on an arm64 host, with one thread and MKL's reproducible code path.
#
# Usage: scripts/oracle/generate-oracles.sh [--tools]
set -euo pipefail

PLATFORM="linux/arm64"
PYTHON_IMAGE="python@sha256:2199a62885a12290dc9c5be3ca0681d367576ab7bf037da120e564723292a2f0"
PYTHON_TAG="python:3.12.8-slim"
R_IMAGE="rocker/r-ver@sha256:df26749182af64d5263bf64149d51a427b476ed28c4e046997143be3f97fdd7c"
R_TAG="rocker/r-ver:4.4.2"
MPMATH_VERSION="1.3.0"
# R designs written by lm-fixtures.R for tassel-6#186; lm-collinear has no drop1 file.
LM_MODELS=(lm-covariates lm-factors lm-mixed lm-mixed-sum lm-strong lm-collinear lm-empty-level lm-unbalanced lm-weighted)

NIST_BASE="https://www.itl.nist.gov/div898/strd/lls/data/LINKS/DATA"
# name sha256 of the NIST .dat file, as downloaded.
NIST_FILES=(
  "Norris 5ab6906c68a9c4b2eb1661c0cd7d2a09f5a469a6d4e05b6b691f190f5f7b944f"
  "Pontius de60baa5dc66fd804f9316f895bc5aa2b8f791c09d1ecc1ec39f8b199b8c15c7"
  "NoInt1 d8234c428dedaa9de23b67df7d04aeee83befae73ceb6b38321b224955a9b667"
  "NoInt2 a71c2810b1edcef8fec6b864c20c5f9d9908e530282a174772ce610999ca7c69"
  "Filip 403b34689e401d915cb28bd69311d3ca5c3007d88d3b670b00e3203042315072"
  "Longley fc4b0c824f8f0b834eb8e7d1c4c7e0b3cebdd7987bcb085e8f5e1007582480ea"
  "Wampler1 8bcd6f00dbe8c307ebc5c971e12b950eb3cdb75afbc2b38573082b5fcb0d7fbc"
  "Wampler2 01ba5f08b5b9f84431f3754216e006939a80264a1caa69fe08b3cbc543f9ee3e"
  "Wampler3 c5b025f6ebf0365de92d80e478ad826b01a6dfdafb71964ea8bae7eec993ce53"
  "Wampler4 dcff32075a52ecf31af70dad340776237544b1a29b5034a40f8b3e6b607cf9c1"
  "Wampler5 c4e260a6638db61287bfea75a2dd3b324c86c5d40931ddc6d8fab0c0305ffa39"
)

# External tools (tassel-6#205; plan decision Q8). The image is PYTHON_TAG again, by its linux/amd64 manifest: the
# binaries are x86-64 Linux builds, and Python is not used. Each download is pinned by sha256 and each binary's
# reported version is checked.
TOOLS_PLATFORM="linux/amd64"
TOOLS_IMAGE="python@sha256:8859bd6ca943079262c27e38b7119cdacede77c463139a15651dd340087a6cc9"
TOOLS_ENVIRONMENT="MKL_CBWR=COMPATIBLE OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1"
PLINK2_URL="https://github.com/chrchang/plink-ng/releases/download/v2.0.0-b.1.6/plink2_linux_x86_64.zip"
PLINK2_SHA256="49de9a7976df188323a4219d94d9857550364de96abf6fba4cab36449b340d8a"
PLINK2_VERSION="PLINK v2.0.0-b.1.6LM 64-bit Intel (8 Dec 2026)"
GCTA_URL="https://github.com/jianyangqt/gcta/releases/download/v1.94.1/gcta-1.94.1-linux-x86_64-static"
GCTA_SHA256="dbb2b5e5d51e278328ff297a403d3dd8ee5f5280f0b6d3d8db74b3e7fead7b49"
GCTA_VERSION="version v1.94.1 Linux"
GEMMA_URL="https://github.com/genetics-statistics/GEMMA/releases/download/v0.98.5/gemma-0.98.5-linux-static-AMD64.gz"
GEMMA_SHA256="bd4abd32433a660f7dda929e703f7f5d4fcbfc7c9330b66e287fb53013feb59d"
GEMMA_VERSION="GEMMA 0.98.5 (2021-08-25)"
# fixture, then its traits in the order tool-inputs.py writes them (checked against its traits.txt).
GLM_TOOL_FIXTURES=("glm-tutorial EarHT dpoll EarDia" "glm-synthetic y1 y2")
MLM_TOOL_FIXTURES=("mlm-tutorial EarHT dpoll EarDia" "mlm-synthetic y_upper y_lower y_mid")

ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
SCRIPTS="$ROOT/scripts/oracle"
CACHE="$ROOT/build/oracle"
STAGE="$CACHE/stage"
ORACLE="$ROOT/testdata/oracle"
MANIFEST="$STAGE/MANIFEST"

die() {
  echo "generate-oracles: $*" >&2
  exit 1
}

sha256() {
  if command -v sha256sum >/dev/null; then
    sha256sum "$1" | cut -d' ' -f1
  else
    shasum -a 256 "$1" | cut -d' ' -f1
  fi
}

manifest() { printf '%s\n' "$@" >>"$MANIFEST"; }

TOOLS=0
for arg in "$@"; do
  case "$arg" in
    --tools) TOOLS=1 ;;
    *) die "unknown argument '$arg'; usage: generate-oracles.sh [--tools]" ;;
  esac
done

docker info >/dev/null 2>&1 || die "the docker daemon is not running"
command -v curl >/dev/null || die "curl is required"
if ((TOOLS)); then
  command -v unzip >/dev/null || die "unzip is required with --tools"
  command -v gunzip >/dev/null || die "gunzip is required with --tools"
else
  [[ -d "$ORACLE/tools" ]] || die "testdata/oracle/tools/ is missing; rerun with --tools"
fi

# The commands, as run in the tools container from build/oracle/tools-run/ and as recorded in the MANIFEST.
plink2_command() { # fixture
  echo "plink2 --bfile in/$1/geno --pheno in/$1/pheno.txt --covar in/$1/covar.txt --glm omit-ref hide-covar" \
    "cols=chrom,pos,ref,alt,a1count,totallele,a1freq,nobs,beta,se,tz,p,err --threads 1 --out out/$1/plink2"
}
gcta_command() { # fixture, trait column (from 1), trait
  echo "gcta --bfile in/$1/geno --grm in/$1/kinship --pheno in/$1/gcta.pheno.txt --mpheno $2" \
    "--qcovar in/$1/gcta.qcovar.txt --mlma --mlma-no-preadj-covar --thread-num 1 --out out/$1/gcta.$3"
}
gemma_command() { # fixture, trait column (from 1), trait
  echo "gemma -bfile in/$1/gemma -k in/$1/gemma.kinship.txt -c in/$1/gemma.covar.txt -n $2 -lmm 1 -maf 0" \
    "-outdir out/$1 -o gemma.$3"
}

# --- Inputs -------------------------------------------------------------------

download() { # url, sha256, file
  if [[ ! -f "$3" ]]; then
    echo "Downloading $1"
    curl -fsSL -o "$3.part" "$1"
    mv "$3.part" "$3"
  fi
  [[ "$(sha256 "$3")" == "$2" ]] || die "checksum mismatch for $3; delete it and rerun"
}

mkdir -p "$CACHE/nist"
for entry in "${NIST_FILES[@]}"; do
  read -r name hash <<<"$entry"
  download "$NIST_BASE/$name.dat" "$hash" "$CACHE/nist/$name.dat"
done

docker pull -q --platform "$PLATFORM" "$PYTHON_IMAGE" >/dev/null
docker pull -q --platform "$PLATFORM" "$R_IMAGE" >/dev/null

TOOLS_BIN="$CACHE/tools/bin"
if ((TOOLS)); then
  download "$PLINK2_URL" "$PLINK2_SHA256" "$CACHE/tools/$(basename "$PLINK2_URL")"
  download "$GCTA_URL" "$GCTA_SHA256" "$CACHE/tools/$(basename "$GCTA_URL")"
  download "$GEMMA_URL" "$GEMMA_SHA256" "$CACHE/tools/$(basename "$GEMMA_URL")"
  rm -rf "$TOOLS_BIN"
  mkdir -p "$TOOLS_BIN"
  unzip -q "$CACHE/tools/$(basename "$PLINK2_URL")" plink2 -d "$TOOLS_BIN"
  cp "$CACHE/tools/$(basename "$GCTA_URL")" "$TOOLS_BIN/gcta"
  gunzip -c "$CACHE/tools/$(basename "$GEMMA_URL")" >"$TOOLS_BIN/gemma"
  chmod 755 "$TOOLS_BIN/plink2" "$TOOLS_BIN/gcta" "$TOOLS_BIN/gemma"
  docker pull -q --platform "$TOOLS_PLATFORM" "$TOOLS_IMAGE" >/dev/null
fi

rm -rf "$STAGE"
mkdir -p "$STAGE/nist" "$STAGE/tails" "$STAGE/r" "$STAGE/models"

run_python() {
  docker run --rm --platform "$PLATFORM" --user "$(id -u):$(id -g)" \
    -e HOME=/tmp -e PYTHONUSERBASE=/tmp/py -e PYTHONHASHSEED=0 \
    -v "$SCRIPTS:/work/scripts:ro" -v "$CACHE/nist:/work/in:ro" -v "$STAGE:/work/out" \
    "$PYTHON_IMAGE" sh -c "pip install -q --disable-pip-version-check --no-cache-dir --user mpmath==$MPMATH_VERSION && $1"
}

run_r() {
  docker run --rm --platform "$PLATFORM" --user "$(id -u):$(id -g)" \
    -v "$SCRIPTS:/work/scripts:ro" -v "$ROOT/testdata/association:/work/association:ro" \
    -v "$ROOT/testdata:/work/testdata:ro" -v "$STAGE:/work/out" \
    "$R_IMAGE" "$@"
}

# --- Fixtures -----------------------------------------------------------------

run_python "python /work/scripts/nist.py /work/in /work/out/nist"
run_python "python /work/scripts/tails.py /work/out/tails/log-sf.tsv"
run_r Rscript /work/scripts/lm-fixtures.R /work/out/r
run_r Rscript /work/scripts/glm-fixtures.R /work/out/models /work/association
run_r Rscript /work/scripts/mlm-fixtures.R /work/out/models /work/testdata
run_r Rscript /work/scripts/fast-association-fixtures.R /work/out/models /work/testdata
run_r Rscript /work/scripts/p-adjust-fixtures.R /work/out/models /work/testdata

PYTHON_VERSION="$(run_python "python --version" | tr -d '\r')"
MPMATH_INSTALLED="$(run_python "python -c 'import mpmath; print(mpmath.__version__)'" | tr -d '\r')"
[[ "$MPMATH_INSTALLED" == "$MPMATH_VERSION" ]] || die "mpmath $MPMATH_INSTALLED installed, expected $MPMATH_VERSION"
R_VERSION="$(run_r R --version | head -n 1)"

run_tools() {
  docker run --rm --platform "$TOOLS_PLATFORM" --user "$(id -u):$(id -g)" -v "$TOOLS_BIN:/opt/tools:ro" \
    -v "$CACHE/tools-run:/work/run" -e PATH=/opt/tools:/usr/local/bin:/usr/bin:/bin "$TOOLS_IMAGE" "$@"
}

if ((TOOLS)); then
  RUN="$CACHE/tools-run"
  rm -rf "$RUN"
  mkdir -p "$RUN"
  docker run --rm --platform "$PLATFORM" --user "$(id -u):$(id -g)" -e PYTHONHASHSEED=0 \
    -v "$SCRIPTS:/work/scripts:ro" -v "$ROOT/testdata:/work/testdata:ro" -v "$RUN:/work/run" \
    "$PYTHON_IMAGE" python /work/scripts/tool-inputs.py /work/testdata /work/run/in

  version="$(run_tools plink2 --version 2>&1 || true)"
  [[ "$version" == "$PLINK2_VERSION" ]] || die "plink2 reports '$version', expected '$PLINK2_VERSION'"
  version="$(run_tools gcta --version 2>&1 || true)"
  [[ "$version" == *"* $GCTA_VERSION"* ]] || die "gcta does not report '$GCTA_VERSION'"
  version="$(run_tools gemma 2>&1 || true)"
  [[ "${version%%$'\n'*}" == "$GEMMA_VERSION "* ]] || die "gemma reports '${version%%$'\n'*}'"

  {
    echo "set -eu"
    echo "export $TOOLS_ENVIRONMENT"
    echo "cd /work/run"
    for entry in "${GLM_TOOL_FIXTURES[@]}"; do
      read -r fixture traits <<<"$entry"
      echo "mkdir -p out/$fixture"
      echo "$(plink2_command "$fixture") >/dev/null"
    done
    for entry in "${MLM_TOOL_FIXTURES[@]}"; do
      read -r fixture traits <<<"$entry"
      echo "mkdir -p out/$fixture"
      column=0
      for trait in $traits; do
        column=$((column + 1))
        echo "$(gcta_command "$fixture" "$column" "$trait") >/dev/null"
        echo "$(gemma_command "$fixture" "$column" "$trait") >/dev/null"
      done
    done
  } >"$RUN/run.sh"
  run_tools sh /work/run/run.sh

  for entry in "${GLM_TOOL_FIXTURES[@]}" "${MLM_TOOL_FIXTURES[@]}"; do
    read -r fixture traits <<<"$entry"
    written="$(tr '\n' ' ' <"$RUN/in/$fixture/traits.txt")"
    [[ "$written" == "$traits " ]] || die "$fixture: tool-inputs.py wrote the traits '$written', expected '$traits'"
    mkdir -p "$STAGE/tools/$fixture"
    cp "$RUN/in/$fixture/sites.tsv" "$STAGE/tools/$fixture/"
    for trait in $traits; do
      out="$RUN/out/$fixture"
      if [[ "$fixture" == glm-* ]]; then
        cp "$out/plink2.$trait.glm.linear" "$STAGE/tools/$fixture/"
        continue
      fi
      grep -qx 'Log-likelihood ratio converged\.' "$out/gcta.$trait.log" || die "GCTA's REML did not converge: $fixture $trait"
      sed -n '/^Performing  REML analysis/,/^Log-likelihood ratio converged\.$/p' "$out/gcta.$trait.log" \
        >"$STAGE/tools/$fixture/gcta.$trait.reml.txt"
      cp "$out/gcta.$trait.mlma" "$out/gemma.$trait.assoc.txt" "$STAGE/tools/$fixture/"
    done
  done
else
  cp -R "$ORACLE/tools" "$STAGE/tools"
fi

# --- MANIFEST -----------------------------------------------------------------

# Starting tolerances for a port to meet, in the syntax of testdata/golden/MANIFEST (ADR-0029).
# The issue that consumes a fixture may tighten its line and records why in its PR.
NIST_EASY_TOLERANCE="rel 1e-10"
NIST_HARD_TOLERANCE="rel 1e-8"   # Wampler4 and Wampler5: large noise, condition number 1e12 or so
NIST_FILIP_TOLERANCE="rel 1e-6"  # a degree-10 polynomial; double-precision QR reaches about 7 digits
TAIL_TOLERANCE="rel 1e-10"       # on log_sf, natural log
R_TOLERANCE="rel 1e-10"
GLM_TOLERANCE="rel 1e-10"
# MLM null models: optimize() polishes delta by function values only, so it lands within about sqrt(eps) of the
# optimum in log10(delta); variance components then agree to about 1e-7, inside ADR-0029's MLM starting tolerance.
MLM_TOLERANCE="rel 1e-6"
MLM_PROFILE_TOLERANCE="rel 1e-10" # l(delta) at fixed delta: a function value, no optimizer
# FastAssociation: TASSEL 5's projection and this lm() fit agreed to 5.5e-12 relative on r2 and p when the fixture was
# made (tassel-6#244), the worst on p near 1 in the tutorial runs.
FAST_ASSOCIATION_TOLERANCE="rel 1e-10"
P_ADJUST_TOLERANCE="rel 1e-12"     # log10-space adjustment of an exact p: about 1e-13 at p = 1e-300
LAMBDA_TOLERANCE="rel 1e-10"       # qchisq of the median p, inverted by Newton steps on the chi-square tail
# The tutorial's p are TASSEL 5's, which TASSEL 6's match to the golden's tolerance (golden/MANIFEST [glm-tutorial]).
TUTORIAL_P_ADJUST_TOLERANCE="rel 1e-8"
# External tools (tassel-6#205), from the equivalence analysis in each [tools-*] section's mismatch notes. A tool's
# printed number stands for an interval (see printed in [external-tools]); these bound TASSEL 6's distance from it.
PLINK2_LOG10P_TOLERANCE="abs 1e-6" # the issue's bound
PLINK2_TOLERANCE="rel 1e-9"        # BETA, SE, T_STAT: double-precision OLS both sides
GCTA_LOG10P_TOLERANCE="abs 1e-3"   # 32-bit marker tests: 3.7e-4 at worst when the fixture was made
GCTA_B_TOLERANCE="abs 1e-3"        # in units of GCTA's se: 4.3e-4 at worst
GCTA_SE_TOLERANCE="rel 1e-4"       # 2.1e-5 at worst
GCTA_REML_TOLERANCE="rel 1e-4"     # AI-REML's stopping rule: 3.1e-5 at worst
GEMMA_LOG10P_TOLERANCE="abs 1e-5"  # 2.0e-6 at worst
GEMMA_BETA_TOLERANCE="abs 1e-5"    # in units of GEMMA's se: 3.5e-6 at worst
GEMMA_SE_TOLERANCE="rel 1e-5"      # 6.9e-7 at worst
GEMMA_LAMBDA_TOLERANCE="rel 5e-5"  # GEMMA's Newton stopping rule: 1.01e-5 at worst
PRINTED_TOLERANCE="rel 1e-9"       # frequencies, printed to fewer digits than any difference

: >"$MANIFEST"
manifest \
  "# Independent oracle fixtures (ADR-0029 kind 2, tassel-6#183). Written by" \
  "# scripts/oracle/generate-oracles.sh from pinned containers, never edited by hand, never" \
  "# regenerated by CI. Not TASSEL 5 goldens: no golden-update label; owner review via CODEOWNERS." \
  "#" \
  "# Format: [section] headers, then 'key = value' lines. A key that starts with oracle/ is a" \
  "# fixture file (relative to testdata/) and its value is its tolerance, in the syntax of" \
  "# testdata/golden/MANIFEST: exact | rel X | abs X, optionally followed by up-to-sign or" \
  "# rows-unordered. Tolerances are starting points for the port to meet, set per file here," \
  "# never in test code. 'command' may repeat. Tool versions and image digests are recorded." \
  "# In a [tools-*] section a tool output's tolerance is on log10 of its p value, column.<tool>.<column>" \
  "# gives each other column compared, and mismatch.<kind>.<class> explains each way TASSEL 6 and the" \
  "# tool differ; a test uses every note of the kinds it compares and nothing that is not noted." \
  "" \
  "[tools]" \
  "platform = $PLATFORM" \
  "python_image = $PYTHON_IMAGE" \
  "python_tag = $PYTHON_TAG" \
  "python_version = $PYTHON_VERSION" \
  "mpmath_version = $MPMATH_INSTALLED" \
  "r_image = $R_IMAGE" \
  "r_tag = $R_TAG" \
  "r_version = $R_VERSION" \
  "" \
  "[nist]" \
  "source = https://www.itl.nist.gov/div898/strd/lls/lls.shtml" \
  "citation = NIST Statistical Reference Datasets (StRD), Information Technology Laboratory, linear regression datasets" \
  "license = public domain (work of the US government)" \
  "base_url = $NIST_BASE" \
  "format = <Name>.data.tsv holds the data as NIST prints it; <Name>.certified.txt holds 'key = value' certified values copied as printed; B<i> = estimate standard_error" \
  "command = python /work/scripts/nist.py /work/in /work/out/nist"
for entry in "${NIST_FILES[@]}"; do
  read -r name hash <<<"$entry"
  manifest "source_sha256.$name = $hash"
done
for entry in "${NIST_FILES[@]}"; do
  read -r name hash <<<"$entry"
  case "$name" in
    Wampler4 | Wampler5) tolerance="$NIST_HARD_TOLERANCE" ;;
    Filip) tolerance="$NIST_FILIP_TOLERANCE" ;;
    *) tolerance="$NIST_EASY_TOLERANCE" ;;
  esac
  manifest "oracle/nist/$name.certified.txt = $tolerance" "oracle/nist/$name.data.tsv = exact"
done

manifest \
  "" \
  "[tails]" \
  "description = natural log of the survival function P(X > x) for F, Student's t, and chi-square" \
  "precision = mpmath at 80 digits, printed to 50 significant digits" \
  "columns = dist df1 df2 x log_sf (df2 is - except for f; x is an exact double printed with repr)" \
  "range = log p from -1 down to -50000, plus small-x and small-|t|, large-df rows that scripts/golden/Distributions.java drops as ill-conditioned; rows with x above 1e300 are not representable and are omitted" \
  "command = python /work/scripts/tails.py /work/out/tails/log-sf.tsv" \
  "oracle/tails/log-sf.tsv = $TAIL_TOLERANCE" \
  "" \
  "[r-lm]" \
  "description = R lm(), anova(), drop1(F) on covariate, factor, and mixed designs (tassel-6#186)" \
  "contrasts = treatment coding takes the LAST present level as the reference (TASSEL 5's convention); sum coding is contr.sum" \
  "files = <name>.data.tsv (all rows; keep = 0 rows are left out of the fit), <name>.model.txt (formula, contrast, weights), <name>.coefficients.tsv, <name>.anova.tsv (sequential), <name>.drop1.tsv (marginal); NA is written as NA; log10p is R's own log-scale tail in base 10" \
  "command = Rscript /work/scripts/lm-fixtures.R /work/out/r" \
  "oracle/r/lm-smoke.data.tsv = exact"
for part in coefficients anova drop1; do
  manifest "oracle/r/lm-smoke.$part.tsv = $R_TOLERANCE"
done
for name in "${LM_MODELS[@]}"; do
  manifest "oracle/r/$name.data.tsv = exact" "oracle/r/$name.model.txt = exact"
  parts=(coefficients anova)
  [[ "$name" == "lm-collinear" ]] || parts+=(drop1)
  for part in "${parts[@]}"; do
    manifest "oracle/r/$name.$part.tsv = $R_TOLERANCE"
  done
done

manifest \
  "" \
  "[r-glm]" \
  "description = R lm() and anova() fixtures for the GLM kernel (tassel-6#191): GLM with replicated taxa, which TASSEL 5 refuses (taxa nested within the marker, decision Q1), and the departures from TASSEL 5 in the glm-synthetic goldens" \
  "inputs = testdata/association/ (glm_synthetic.hmp.txt, glm_synthetic_traits.txt, glm_synthetic_collinear.txt); the replicate data is simulated in the script (seed 191) and written as glm-replicates.phenotype.tsv and glm-replicates.genotypes.tsv" \
  "files = glm-replicates.tests.tsv and glm-synthetic.tests.tsv and glm-collinear.tests.tsv hold one row per trait and marker: observations, classes, marker and error df, F, p, log10 p, R squared, mean squares, and the additive and dominance tests with allele-copy coding; glm-synthetic.effects.tsv holds the marker coefficients and addEffect and domEffect from them; NA is written as NA" \
  "command = Rscript /work/scripts/glm-fixtures.R /work/out/models /work/association" \
  "oracle/models/glm-replicates.phenotype.tsv = exact" \
  "oracle/models/glm-replicates.genotypes.tsv = exact" \
  "oracle/models/glm-replicates.tests.tsv = $GLM_TOLERANCE" \
  "oracle/models/glm-synthetic.tests.tsv = $GLM_TOLERANCE" \
  "oracle/models/glm-synthetic.effects.tsv = $GLM_TOLERANCE" \
  "oracle/models/glm-collinear.tests.tsv = $GLM_TOLERANCE" \
  "" \
  "[r-mlm]" \
  "description = independent REML fits of the MLM null model (tassel-6#196): every null model of the mlm-p3d, mlm-replicates, and mlm-synthetic goldens, fitted in base R by Cholesky of Z K Z' + delta I at each delta, with no eigendecomposition and no TASSEL code" \
  "inputs = testdata/tutorial/ (mdp_traits.txt, mdp_population_structure.txt without Q3, mdp_kinship.txt, mdp_genotype_chr9_10.hmp.txt taxa), testdata/golden/kinship/centered_ibs.txt, testdata/phenotype/earht_with_rep.txt, testdata/association/ (mlm_synthetic_traits.txt, mlm_synthetic_kinship*.txt, glm_synthetic.hmp.txt taxa); phenotype and kinship values rounded to 32-bit floats as TASSEL stores them" \
  "likelihood = l(delta) = -(m log(2 pi s2) + log|H| + log|X' H^-1 X| - log|X' X| + m) / 2 with H = Z K Z' + delta I, m = n - q, s2 = y' P y / m; NA where H is not positive definite" \
  "search = 1001 values of log10(delta) evenly spaced on [-5, 5], the best polished by optimize() between its neighbors; an end of the interval is reported as itself with boundary = low or high" \
  "files = mlm-null.tsv holds one row per null model: observations, taxa, rank, delta, genetic and residual variance, heritability, REML log-likelihood, boundary; mlm-null-profile.tsv holds l(delta) for each model at delta = 1e-5, 1e-4, ..., 1e5" \
  "command = Rscript /work/scripts/mlm-fixtures.R /work/out/models /work/testdata" \
  "oracle/models/mlm-null.tsv = $MLM_TOLERANCE" \
  "oracle/models/mlm-null-profile.tsv = $MLM_PROFILE_TOLERANCE" \
  "" \
  "[r-fast-association]" \
  "description = independent OLS fits of TASSEL 5's FastAssociation marker tests (tassel-6#244): every trait and marker of the unfiltered fast-association-tutorial and fast-association-synthetic goldens, fitted as lm(y ~ factors + covariates + x) with anova(), with x coded as TASSEL 5 codes a marker (major-allele copies / 2 less the major-allele frequency of the joined taxa, a missing call 0)" \
  "inputs = testdata/association/ (mdp_genotype_chr9_10_nomissing.hmp.txt, glm_synthetic.hmp.txt, fast_synthetic_traits.txt, fast_dominance_edges.hmp.txt), testdata/tutorial/ (mdp_genotype_chr9_10.hmp.txt, mdp_population_structure.txt without Q3), testdata/phenotype/mdp_traits_nomissing.txt; trait and covariate values rounded to 32-bit floats as TASSEL stores them" \
  "files = fast-association.tests.tsv holds one row per run, trait, and marker: chromosome, position, observations, missing calls, called alleles, error df, partial r2, F, p, and log10 p; a marker with no variation outside the base model has no row" \
  "files.dominance = fast-association-dominance.tests.tsv (tassel-6#248) holds the same for every trait and marker of the unfiltered fast-association-dominance-tutorial and fast-association-dominance-synthetic goldens, fitted as lm(y ~ factors + covariates + add + dom) with anova(), coded as TASSEL 5's EqtlAssociationPlugin codes a marker (add: major-allele copies / 2, a missing call the mean of the tested observations; dom: 1 for a heterozygous call, half calls included); dom is left out, giving 1 df, when it has no residual (norm below 1e-10) after the base model and add, and a marker whose add has none has no row; extra columns: half calls, genotype classes, heterozygous calls, and marker df" \
  "command = Rscript /work/scripts/fast-association-fixtures.R /work/out/models /work/testdata" \
  "oracle/models/fast-association.tests.tsv = $FAST_ASSOCIATION_TOLERANCE" \
  "oracle/models/fast-association-dominance.tests.tsv = $FAST_ASSOCIATION_TOLERANCE" \
  "" \
  "[r-p-adjust]" \
  "description = R's p.adjust(p, \"bonferroni\") and p.adjust(p, \"BH\"), and lambda GC as qchisq(median(p), 1, lower.tail = FALSE) / qchisq(0.5, 1), for TASSEL 6's multiple-testing corrections (tassel-6#207); NA is an untested marker, which p.adjust leaves out of n and median leaves out" \
  "inputs = families of p-values made in the script (seed 207, Mersenne-Twister): uniform, null mixed with strong signals, spread over 1e-300 to 1, ties with several p = 1, a single test, and untested markers; testdata/golden/glm-tutorial/mdp_traits.stats.full.txt, whose p column is adjusted trait by trait" \
  "files = p-adjust.tsv and glm-tutorial.p-adjust.tsv hold each p with its Bonferroni and BH adjustments, p-adjust.lambda.tsv and glm-tutorial.lambda.tsv each family's or trait's tested count, median p, and lambda GC; every p made here is written with %.17g and reads back as the same double" \
  "command = Rscript /work/scripts/p-adjust-fixtures.R /work/out/models /work/testdata" \
  "oracle/models/p-adjust.tsv = $P_ADJUST_TOLERANCE" \
  "oracle/models/p-adjust.lambda.tsv = $LAMBDA_TOLERANCE" \
  "oracle/models/glm-tutorial.p-adjust.tsv = $TUTORIAL_P_ADJUST_TOLERANCE" \
  "oracle/models/glm-tutorial.lambda.tsv = $TUTORIAL_P_ADJUST_TOLERANCE"

TASSEL_MLM="MlmOptions(marker = MarkerOptions(encoding = additive, classOrder = Mlm), varianceEstimation = P3d for GCTA or EachMarker for GEMMA)"
CONVERTER="python /work/scripts/tool-inputs.py /work/testdata /work/run/in"
manifest \
  "" \
  "[external-tools]" \
  "description = PLINK 2, GCTA, and GEMMA, the reference implementations TASSEL 6's additive GLM, P3D MLM, and EachMarker MLM are checked against (tassel-6#205, plan decision Q8); x86-64 Linux release binaries, pinned by sha256, run under $TOOLS_PLATFORM (emulated on an arm64 host) with one thread and MKL's reproducible code path, so a run with --tools rewrites testdata/oracle/tools/ byte for byte" \
  "platform = $TOOLS_PLATFORM" \
  "image = $TOOLS_IMAGE" \
  "image_tag = $PYTHON_TAG, by its linux/amd64 manifest; Python is not used" \
  "environment = $TOOLS_ENVIRONMENT" \
  "plink2_url = $PLINK2_URL" \
  "plink2_sha256 = $PLINK2_SHA256" \
  "plink2_version = $PLINK2_VERSION" \
  "gcta_url = $GCTA_URL" \
  "gcta_sha256 = $GCTA_SHA256" \
  "gcta_version = GCTA $GCTA_VERSION" \
  "gemma_url = $GEMMA_URL" \
  "gemma_sha256 = $GEMMA_SHA256 (of the .gz)" \
  "gemma_version = $GEMMA_VERSION" \
  "converter = $CONVERTER, in python_image under $PLATFORM: the tools' inputs from testdata/ with the same taxa, the same 32-bit float values TASSEL reads, NA for TASSEL's missing values, biallelic sites only, and A1 (column 5 of the .bim) the allele with fewer copies among the fixture's taxa; see its docstring" \
  "alleles = PLINK 2's A1, GCTA's A1, and GEMMA's allele1 are the .bim's A1; TASSEL 6's effect allele is its minor allele among a trait's observations, so effects are compared after aligning the allele by name, and allele counts are converted" \
  "printed = a tool prints a number to printed_digits.<tool> significant digits (GEMMA's af and GCTA's REML log to a fixed number of decimals), so it stands for the interval of half a unit in its last digit around it; a tolerance bounds TASSEL 6's distance from that interval, and from log10 of the interval for a p value" \
  "printed_digits.plink2 = 6" \
  "printed_digits.gcta = 6" \
  "printed_digits.gemma = 7"

plink2_columns() {
  manifest \
    "column.plink2.OBS_CT = exact" \
    "column.plink2.A1_CT = exact" \
    "column.plink2.ALLELE_CT = exact" \
    "column.plink2.A1_FREQ = $PRINTED_TOLERANCE" \
    "column.plink2.BETA = $PLINK2_TOLERANCE" \
    "column.plink2.SE = $PLINK2_TOLERANCE" \
    "column.plink2.T_STAT = $PLINK2_TOLERANCE"
}

mlm_columns() {
  manifest \
    "column.gcta.Freq = $PRINTED_TOLERANCE" \
    "column.gcta.b = $GCTA_B_TOLERANCE" \
    "column.gcta.se = $GCTA_SE_TOLERANCE" \
    "column.gemma.af = $PRINTED_TOLERANCE" \
    "column.gemma.beta = $GEMMA_BETA_TOLERANCE" \
    "column.gemma.se = $GEMMA_SE_TOLERANCE" \
    "column.gemma.l_remle = $GEMMA_LAMBDA_TOLERANCE"
}

tool_files() { # fixture, traits...
  local fixture="$1"
  shift
  manifest "oracle/tools/$fixture/sites.tsv = exact"
  for trait in "$@"; do
    if [[ "$fixture" == glm-* ]]; then
      manifest "oracle/tools/$fixture/plink2.$trait.glm.linear = $PLINK2_LOG10P_TOLERANCE"
    else
      manifest \
        "oracle/tools/$fixture/gcta.$trait.mlma = $GCTA_LOG10P_TOLERANCE" \
        "oracle/tools/$fixture/gcta.$trait.reml.txt = $GCTA_REML_TOLERANCE" \
        "oracle/tools/$fixture/gemma.$trait.assoc.txt = $GEMMA_LOG10P_TOLERANCE"
    fi
  done
}

PLINK2_FILES="files = sites.tsv lists every site with what tool-inputs.py did with it (kept, monomorphic, multiallelic, missing-calls) and its A1 and A2; plink2.<trait>.glm.linear is PLINK 2's output as written"
PLINK2_IDENTICAL="the taxa of each test (one missing the call, the trait, or a covariate is left out, as in TASSEL); x is the count of one allele; OBS_CT, A1_CT, and ALLELE_CT are TASSEL's observations and allele counts; PLINK 2's t with n - p df is TASSEL's F with 1 and n - p df, so p is the same"
PLINK2_DIFFERS="PLINK 2 prints 6 significant digits; BETA and T_STAT change sign where TASSEL's effect allele is not A1"
PRINTED_NOTE="PLINK 2 prints every --glm number to 6 significant digits (dtoa_g in plink2_glm_linear.cc, with no option for more), so P is known only to half a unit in its sixth digit, as much as 2.2e-6 in log10 p; TASSEL 6 is compared with the interval P stands for"
MONOMORPHIC_NOTE="a site with one allele among the fixture's taxa has no tool row (a .bed site holds two alleles); TASSEL 6 skips it as Monomorphic"
MULTIALLELIC_NOTE="a site with three alleles among the fixture's taxa has no tool row; TASSEL 6 skips it as Multiallelic (additive coding counts one of two alleles)"

read -r fixture traits <<<"${GLM_TOOL_FIXTURES[0]}"
manifest \
  "" \
  "[tools-$fixture]" \
  "description = TASSEL 6's additive GLM against PLINK 2 --glm on the tutorial chr9-10 genotypes, missing calls included, with the Q1 and Q2 covariates" \
  "tassel = glmTable with GlmOptions(marker = MarkerOptions(encoding = additive)), covariates Q1 and Q2" \
  "inputs = testdata/tutorial/ (mdp_genotype_chr9_10.hmp.txt, mdp_traits.txt, mdp_population_structure.txt Q1 and Q2)" \
  "traits = $traits" \
  "command = $CONVERTER" \
  "command = $(plink2_command "$fixture")" \
  "$PLINK2_FILES" \
  "identical = the model trait = mean + Q1 + Q2 + x by least squares; $PLINK2_IDENTICAL" \
  "differs = $PLINK2_DIFFERS" \
  "mismatch.plink2.printed-digits = $PRINTED_NOTE; 61 of the 1169 tests are more than 1e-6 from log10 of the printed P, and none is more than 1.7e-8 outside its interval (when the fixture was made)" \
  "mismatch.plink2.const-omitted-allele = a site with two alleles among the fixture's taxa has one among a trait's observations: PLINK 2 reports CONST_OMITTED_ALLELE and no statistics, TASSEL 6 skips it as Monomorphic" \
  "mismatch.sites.monomorphic = $MONOMORPHIC_NOTE"
plink2_columns
# shellcheck disable=SC2086
tool_files "$fixture" $traits

read -r fixture traits <<<"${GLM_TOOL_FIXTURES[1]}"
manifest \
  "" \
  "[tools-$fixture]" \
  "description = TASSEL 6's additive GLM against PLINK 2 --glm on the synthetic genotypes (an indel, rare alleles, missing calls) with the grp factor and the c1 and c2 covariates" \
  "tassel = glmTable with GlmOptions(marker = MarkerOptions(encoding = additive)), every attribute of the phenotype file" \
  "inputs = testdata/association/ (glm_synthetic.hmp.txt, glm_synthetic_traits.txt)" \
  "traits = $traits" \
  "command = $CONVERTER" \
  "command = $(plink2_command "$fixture")" \
  "$PLINK2_FILES" \
  "identical = the model trait = mean + grp + c1 + c2 + x by least squares, grp a categorical covariate in PLINK 2 (an indicator per level but the first) and a factor in TASSEL 6, the same column space; $PLINK2_IDENTICAL" \
  "differs = $PLINK2_DIFFERS" \
  "mismatch.plink2.printed-digits = $PRINTED_NOTE; every test is within 1e-6 of log10 of the printed P (when the fixture was made)" \
  "mismatch.sites.monomorphic = $MONOMORPHIC_NOTE" \
  "mismatch.sites.multiallelic = $MULTIALLELIC_NOTE"
plink2_columns
# shellcheck disable=SC2086
tool_files "$fixture" $traits

MLM_FILES="files = sites.tsv lists every site with what tool-inputs.py did with it and its A1 and A2; gcta.<trait>.mlma and gemma.<trait>.assoc.txt are the tools' output as written; gcta.<trait>.reml.txt is the REML part of GCTA's log, from 'Performing  REML analysis' to 'Log-likelihood ratio converged.', whose last iteration holds the variance components of GCTA's tests"
MLM_IDENTICAL="V = Vg K + Ve I over the taxa with the trait and every covariate, K the kinship as TASSEL stores it (32-bit floats; GCTA's .grm.bin holds the same floats); the fixed effects fitted jointly by generalized least squares (GCTA's --mlma-no-preadj-covar: by default it adjusts the trait for the covariates first); REML once per trait for GCTA and P3D, at every marker for GEMMA and EachMarker, delta = Ve/Vg on [1e-5, 1e5] in TASSEL and lambda = Vg/Ve on [1e-5, 1e5] in GEMMA; GEMMA's p_wald is TASSEL's F test with 1 and n - q - 1 df; Freq and af are the A1 frequency among the trait's taxa"
MLM_DIFFERS="GCTA tests in 32-bit floats and by chi-square; GCTA's AI-REML and GEMMA's lambda search stop at their own tolerances; the effect changes sign where TASSEL's effect allele is not A1"
SINGLE_NOTE="GCTA computes the marker tests in 32-bit floats (mlma_calcu_stat_covar in main/mlm_assoc.cpp holds V^-1, X, and y as floats and multiplies them with sgemm and sgemv): b differs from TASSEL 6's by up to 4.3e-4 of se and se by up to 2.1e-5 relative on the tutorial data, against 1.2e-5 of se for y_mid on the 38 synthetic taxa (when the fixtures were made); the error grows with n"
CHI_NOTE="GCTA's p is chi-square with 1 df of (b/se)^2, TASSEL 6's is F with 1 and n - q - 1 df; TASSEL 6's F is referred to chi-square(1) to compare them (the two tests' log10 p differ by up to 0.04 on the tutorial data)"
REML_NOTE="GCTA's AI-REML stops once the squared change of the components is under 1e-8 of their squared norm and logL changes by under 1e-4 (main/est_hsq.cpp), so its components are known to about 1e-4 relative, and its log prints them to 5 decimals; they agree with TASSEL 6's null model to 3.1e-5 (when the fixtures were made)"
LAMBDA_NOTE="GEMMA's Newton search for lambda stops on a step under 1e-5 relative (gsl_root_test_delta in CalcLambda, src/lmm.cpp); l_remle differs from TASSEL 6's Vg/Ve by up to 1.01e-5 relative, and an independent base-R REML fit at the three worst markers was within 1.6e-6 of TASSEL 6 and 1.0e-5 of GEMMA (when the fixture was made)"

read -r fixture traits <<<"${MLM_TOOL_FIXTURES[0]}"
manifest \
  "" \
  "[tools-$fixture]" \
  "description = TASSEL 6's P3D MLM against GCTA --mlma and its EachMarker MLM against GEMMA -lmm 1 on the tutorial chr9-10 genotypes without missing calls, with the Q1 and Q2 covariates and the centered IBS kinship" \
  "tassel = mlmTable with $TASSEL_MLM, covariates Q1 and Q2" \
  "inputs = testdata/association/mdp_genotype_chr9_10_nomissing.hmp.txt, testdata/tutorial/ (mdp_traits.txt, mdp_population_structure.txt Q1 and Q2), testdata/golden/kinship/centered_ibs.txt" \
  "traits = $traits" \
  "command = $CONVERTER"
column=0
for trait in $traits; do
  column=$((column + 1))
  manifest "command = $(gcta_command "$fixture" "$column" "$trait")" "command = $(gemma_command "$fixture" "$column" "$trait")"
done
manifest \
  "$MLM_FILES" \
  "identical = the fixed effects mean + Q1 + Q2 + x; $MLM_IDENTICAL" \
  "differs = $MLM_DIFFERS" \
  "mismatch.gcta.single-precision = $SINGLE_NOTE" \
  "mismatch.gcta.chi-square = $CHI_NOTE" \
  "mismatch.gcta.reml-convergence = $REML_NOTE" \
  "mismatch.gemma.lambda-search = $LAMBDA_NOTE" \
  "mismatch.sites.monomorphic = $MONOMORPHIC_NOTE"
mlm_columns
# shellcheck disable=SC2086
tool_files "$fixture" $traits

read -r fixture traits <<<"${MLM_TOOL_FIXTURES[1]}"
manifest \
  "" \
  "[tools-$fixture]" \
  "description = TASSEL 6's P3D MLM against GCTA --mlma and its EachMarker MLM against GEMMA -lmm 1 on the synthetic genotypes, kinship, and traits: y_upper's REML optimum is at TASSEL's upper delta bound, y_lower's at its lower bound, and y_mid's inside" \
  "tassel = mlmTable with $TASSEL_MLM, covariate c1" \
  "inputs = testdata/association/ (glm_synthetic.hmp.txt, mlm_synthetic_traits.txt, mlm_synthetic_kinship.txt)" \
  "traits = $traits" \
  "command = $CONVERTER"
column=0
for trait in $traits; do
  column=$((column + 1))
  manifest "command = $(gcta_command "$fixture" "$column" "$trait")" "command = $(gemma_command "$fixture" "$column" "$trait")"
done
manifest \
  "$MLM_FILES" \
  "identical = the fixed effects mean + c1 + x; $MLM_IDENTICAL; at a bound GEMMA and TASSEL 6 stop at the same value" \
  "differs = $MLM_DIFFERS; at a bound GCTA's null model is another point (mismatch.gcta.constraint)" \
  "mismatch.gcta.single-precision = $SINGLE_NOTE" \
  "mismatch.gcta.chi-square = $CHI_NOTE" \
  "mismatch.gcta.reml-convergence = $REML_NOTE" \
  "mismatch.gcta.constraint = where TASSEL 6 holds delta at a bound (boundary-high for y_upper, boundary-low for y_lower), GCTA's AI-REML drives Vg (y_upper) or Ve (y_lower) negative and constrain_varcmp (main/est_hsq.cpp) sets it to 1e-6 of var(y) and takes the difference out of the other component; that fixed point is not the REML maximum on the boundary: the free component is 2.60982 for y_upper's Ve and 8.75593 for y_lower's Vg, where TASSEL 6 and the base-R fits in oracle/models/mlm-null.tsv have 2.607877 and 8.532757. b does not depend on the scale of V and is compared as it is; se grows with the square root of the free component, so with r = GCTA's free component / TASSEL 6's, TASSEL 6's se is multiplied by sqrt(r) and its F divided by r before the comparison" \
  "mismatch.gemma.lambda-search = $LAMBDA_NOTE" \
  "mismatch.sites.monomorphic = $MONOMORPHIC_NOTE" \
  "mismatch.sites.multiallelic = $MULTIALLELIC_NOTE" \
  "mismatch.sites.missing-calls = missing_calls and mostly_missing have taxa without a call; GCTA and GEMMA give a missing call the mean dosage where TASSEL 6 leaves the taxon out of that marker's test, so tool-inputs.py leaves the sites out: TASSEL 6 tests them, and they have no tool row"
mlm_columns
# shellcheck disable=SC2086
tool_files "$fixture" $traits

# --- Publish ------------------------------------------------------------------

rm -rf "$ORACLE"
mkdir -p "$ORACLE"
cp -R "$STAGE/nist" "$STAGE/tails" "$STAGE/r" "$STAGE/models" "$STAGE/tools" "$ORACLE/"
cp "$MANIFEST" "$ORACLE/MANIFEST"
echo "Wrote $(find "$ORACLE" -type f | wc -l | tr -d ' ') files under testdata/oracle/"
