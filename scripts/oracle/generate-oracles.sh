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
#     fast-association-fixtures.R (tassel-6#244); it reads the tutorial, phenotype, and association inputs under testdata/.
# Output is deterministic: running the script twice gives byte-identical files. Nothing outside
# testdata/oracle/ is modified. Run by people regenerating fixtures, never by CI or Gradle.
#
# Requires docker (a running daemon), curl, and a shasum or sha256sum. The first run pulls the two
# images by digest and downloads the NIST files into build/oracle/ (git-ignored); every later run
# verifies the NIST checksums. pip installs the pinned mpmath inside the container on each run.
# Containers run as linux/arm64 so R's floating-point output is the same on every host.
#
# Usage: scripts/oracle/generate-oracles.sh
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

docker info >/dev/null 2>&1 || die "the docker daemon is not running"
command -v curl >/dev/null || die "curl is required"

# --- Inputs -------------------------------------------------------------------

mkdir -p "$CACHE/nist"
for entry in "${NIST_FILES[@]}"; do
  read -r name hash <<<"$entry"
  file="$CACHE/nist/$name.dat"
  if [[ ! -f "$file" ]]; then
    echo "Downloading $NIST_BASE/$name.dat"
    curl -fsSL -o "$file.part" "$NIST_BASE/$name.dat"
    mv "$file.part" "$file"
  fi
  [[ "$(sha256 "$file")" == "$hash" ]] || die "checksum mismatch for $file; delete it and rerun"
done

docker pull -q --platform "$PLATFORM" "$PYTHON_IMAGE" >/dev/null
docker pull -q --platform "$PLATFORM" "$R_IMAGE" >/dev/null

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

PYTHON_VERSION="$(run_python "python --version" | tr -d '\r')"
MPMATH_INSTALLED="$(run_python "python -c 'import mpmath; print(mpmath.__version__)'" | tr -d '\r')"
[[ "$MPMATH_INSTALLED" == "$MPMATH_VERSION" ]] || die "mpmath $MPMATH_INSTALLED installed, expected $MPMATH_VERSION"
R_VERSION="$(run_r R --version | head -n 1)"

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
  "inputs = testdata/association/ (mdp_genotype_chr9_10_nomissing.hmp.txt, glm_synthetic.hmp.txt, fast_synthetic_traits.txt), testdata/tutorial/ (mdp_genotype_chr9_10.hmp.txt, mdp_population_structure.txt without Q3), testdata/phenotype/mdp_traits_nomissing.txt; trait and covariate values rounded to 32-bit floats as TASSEL stores them" \
  "files = fast-association.tests.tsv holds one row per run, trait, and marker: chromosome, position, observations, missing calls, called alleles, error df, partial r2, F, p, and log10 p; a marker with no variation outside the base model has no row" \
  "command = Rscript /work/scripts/fast-association-fixtures.R /work/out/models /work/testdata" \
  "oracle/models/fast-association.tests.tsv = $FAST_ASSOCIATION_TOLERANCE"

# --- Publish ------------------------------------------------------------------

rm -rf "$ORACLE"
mkdir -p "$ORACLE"
cp -R "$STAGE/nist" "$STAGE/tails" "$STAGE/r" "$STAGE/models" "$ORACLE/"
cp "$MANIFEST" "$ORACLE/MANIFEST"
echo "Wrote $(find "$ORACLE" -type f | wc -l | tr -d ' ') files under testdata/oracle/"
