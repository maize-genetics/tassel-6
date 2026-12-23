# Association validation suite

The statistical validation suite for GLM and MLM (tassel-6#204, epic #181). It is ADR-0029's third
kind of reference: tests that check the kernels against hand computations, invariances, and
simulations with known truth, beside the TASSEL 5 goldens and the independent oracle fixtures.

The suites live in `tassel-core/src/commonTest/kotlin/net/maizegenetics/tassel/association/validation/`
and run on every core target (jvm, wasmJs on Node, the native targets) as part of
`./gradlew check`:

| Suite | What it checks |
|---|---|
| `EdgeCaseValidationTest` | One named test per edge case in the brief, run end to end through GLM (fast and reference kernels) and MLM |
| `SimulationValidationTest` | Known effects recovered; null tests holding their size at 0.05 and 0.001 |
| `CrossPlatformValidationTest` | One simulated analysis gives the same results on every target |
| `BoundedMemoryValidationTest` | Genotypes read only by site block, sinks fed one bounded chunk per block, `maxP` runs keep only what passes |
| `KnownDefectsValidationTest` | The behavior a fix must reach for defects this suite found, ignored until each issue is fixed and kept as a regression test after |

## Running it

```bash
./gradlew :tassel-core:allTests                                   # every target, default sizes
./gradlew :tassel-core:jvmTest -Ptassel.longValidation=true       # the long simulation run
./gradlew :tassel-core:jvmTest --tests '*SimulationValidationTest*' -Ptassel.longValidation=true -i   # with the counts printed
```

`-Ptassel.longValidation=true` reaches every test runtime as `TASSEL_LONG_VALIDATION=true`
(`tassel-core/build.gradle.kts`) and is a task input, so turning it on reruns the tests. Only
`SimulationValidationTest` reads it: it runs the same checks with more taxa, markers, traits, and
seeds. At the default sizes the suites take about 2 s on the JVM, 7 s on wasm (Node), and 23 s on
macOS native; the long run takes under two minutes of `jvmTest`.

## Statistical design

- Every simulation has a fixed seed, and `simulateGenotypes` and `simulatePhenotypes` give the same
  bits on every target (#203), so every check is deterministic.
- Rejection counts are compared with the exact two-sided binomial acceptance region at level 0.001:
  a correctly sized test falls outside it with probability below 0.001. Under P3D the tests of one
  trait share its variance components, so their rejections are correlated; the long run spreads its
  tests over many traits to keep the counts close to binomial.
- Estimates must lie within four standard errors of the true effect, and the 95% intervals' coverage
  of the causal effects is checked against the same binomial rule.
- Heritability is compared on the kinship's scale (ADR-0028): `sigma_g^2` times the kinship's mean
  diagonal against the simulator's realized `h2`.
- The null MLM test takes its kinship from markers that are not tested, as GCTA's LOCO does. With the
  tested markers in the kinship, MLM is conservative (proximal contamination): at 240 taxa and 300
  markers it rejected 2.5% of null markers at 0.05. That is expected behavior of the method, not of
  this port, and it matters when MLM is compared with GCTA and GEMMA (#205).

## Results

Default sizes (`./gradlew check`), on the JVM; the counts are the same on every target:

| Check | Result | Acceptance region |
|---|---|---|
| GLM genotype test, null traits, 2,000 tests | 104 at 0.05; 6 at 0.001 | 69..133; 0..8 |
| GLM additive test, null traits, 2,000 tests | 96 at 0.05; 4 at 0.001 | 69..133; 0..8 |
| MLM additive test, structured null markers, 1,000 tests | 50 at 0.05; 1 at 0.001 | 29..74; 0..6 |
| GLM additive test, same markers (confounded by structure) | 231 at 0.05 | must exceed 74 |

Long run (`-Ptassel.longValidation=true`), on the JVM:

| Check | Result | Acceptance region |
|---|---|---|
| GLM genotype test, null traits, 60,000 tests | 2,912 at 0.05; 56 at 0.001 | 2,826..3,177; 36..87 |
| GLM additive test, null traits, 60,000 tests | 2,931 at 0.05; 50 at 0.001 | 2,826..3,177; 36..87 |
| MLM additive test, structured null markers, 25,000 tests over 100 traits | 1,258 at 0.05; 33 at 0.001 | 1,138..1,365; 10..43 |
| GLM additive test, same markers | 8,866 at 0.05 | must exceed 1,365 |
| MLM `h2` of a polygenic background, 20 seeds | mean error 0.017 | within 0.05 |
| GLM causal effects, 30 seeds x 2 traits x 4 markers | every estimate within 4 SE; 95% intervals cover at the binomial rate | |

## The brief's cases and their tests

New tests are in the `validation` package. The kernel suites already held some of these cases; they
are listed after the new ones.

| Case | Tests |
|---|---|
| Unsorted and partly overlapping taxa | `EdgeCaseValidationTest.unsortedAndPartlyOverlappingTaxaGiveTheResultsOfTheirIntersection`; `GlmTest.resultsDoNotDependOnObservationOrTraitOrder`; `MlmTest.observationsWithoutAKinshipRowAreLeftOutAndCounted` |
| Replicates | `EdgeCaseValidationTest.balancedReplicatesTestTheMarkerAgainstTaxaWithinMarkerLikeTheTaxonMeans`; `GlmOracleTest.replicatedTaxaTestTheMarkerAgainstTaxaWithinMarkerLikeR`; `MlmTest.replicatedTaxaCountObservationsAndTaxa`; `NullMixedModelTest.replicatedTaxaEnterThroughZ` |
| Missing phenotypes | `EdgeCaseValidationTest.aMissingPhenotypeIsTheSameAsADeletedObservation`; `GlmTest.rolesFollowTassel5AndMissingValuesGiveEachTraitItsOwnObservations` |
| Missing covariates | `EdgeCaseValidationTest.aMissingCovariateDropsTheObservationForEveryTrait` |
| Missing genotypes | `EdgeCaseValidationTest.aMissingGenotypeDropsTheObservationFromThatMarkerOnly`; `MlmTest.aGenotypeTestIsTheGlsFitOfTheKeptRows`, `everyDroppedRowStrategyIsUsedAndAgrees`; `GlmFastTest.matchesTheReferenceOnRandomDesignsWithMissingGenotypes` |
| Monomorphic alleles | `EdgeCaseValidationTest.monomorphicMarkersAreSkippedWithTheirReason`, `alleleFrequenciesAndMonomorphismAreJudgedOnEachTraitsOwnObservations`; `GlmTest.filteredAndMonomorphicMarkersAreSkippedWithReasonsAndCounted`; `KnownDefectsValidationTest.mlmSkipsAMonomorphicMarkerUnderEveryEncoding` (#255, fixed) |
| Rare alleles | `EdgeCaseValidationTest.aRareAlleleIsTestedAndFilteredByCountOrFrequency`; `GenotypeMarkerSourceTest.minMafAndMinMacUseTheAnalysisObservations`, `minClassSizeSetsSmallClassesToMissingOrSkipsTheSite` |
| Multiallelic sites | `EdgeCaseValidationTest.aMultiallelicSiteGetsTheOmnibusTestAndNoAlleleCountTest`; `GlmOracleTest.allelesAreCountedByCopyAtAMultiallelicSiteLikeR`; `GenotypeMarkerSourceTest.multiallelicSitesAreSkippedOrExpandedNeverCollapsed` |
| Heterozygous sites | `EdgeCaseValidationTest.aHeterozygoteIsOneClassWhateverItsPhaseAndOneAlleleCopy`; `GenotypeMarkerSourceTest.genotypeClassesMergePhasedHeterozygotesAndDropMissingCalls`; `GlmTest.oneWayAnovaByHand` |
| Collinear covariates | `EdgeCaseValidationTest.aCollinearCovariateIsAliasedAndLeavesEveryTestUnchanged`; `GlmOracleTest.aNearCollinearCovariateIsAliasedLikeR`; `NullMixedModelTest.aliasedFixedEffectsAreReportedAndLeftOut` |
| Rank-deficient designs | `EdgeCaseValidationTest.aRankDeficientMarkerCountsOnlyItsEstimableColumns`; `MlmTest.aMarkerAliasedWithAFactorIsNotEstimable`; `GlmTest.aMarkerWithNothingToTestIsNotEstimableUnderEveryEncoding`; `KnownDefectsValidationTest.glmRecordsAMarkerWithNothingToTestAsNotEstimable` (#254, fixed) |
| Zero residual variance | `EdgeCaseValidationTest.aResponseTheFixedEffectsFitExactlyFailsTheMixedModelWithItsReason` (MLM); `KnownDefectsValidationTest.glmGivesNoPValueForATraitTheFixedEffectsFitExactly`, `glmReportsAnExactMarkerFitAsAPerfectFit` (GLM, #253, fixed); `GlmExactFitTest` (GLM: every encoding, both kernels, missing calls, replicated taxa, the compatible report, and the permutation null); `FastAssociationExactFitTest` (`fast-association`, #321: a marker that fits a trait exactly, both marker models, every kernel); `MultipleTestingTest.anExactFitIsATestWhoseAdjustedPIsZero`, `AssociationMultipleTestingTest.anExactFitCountsInItsFamilyAndInLambda` (such a marker in the corrections and lambda GC, #324) |
| Insufficient df | `EdgeCaseValidationTest.noResidualDegreesOfFreedomLeavesNothingToTest`; `GlmTest.aMarkerWithNothingToTestIsNotEstimableUnderEveryEncoding`; `KnownDefectsValidationTest.glmRecordsAMarkerWithNothingToTestAsNotEstimable` (#254, fixed) |
| Singular and non-PSD kinship | `EdgeCaseValidationTest.aSingularKinshipFitsAndAnIndefiniteOneFailsEveryRecordWithoutFallingBackToGlm`; `NullMixedModelTest.aSingularSemidefiniteKinshipFitsAndRecordsTassel5sBend`, `anIndefiniteKinshipFailsByDefaultAndFitsOnlyWhereTheCovarianceIsPositiveDefiniteWhenAccepted`; `MlmTest.aFailedNullModelGivesFailedRecordsAndNeverAGlm` |
| Boundary variance solutions | `EdgeCaseValidationTest.boundaryVarianceSolutionsAreFlaggedOnEveryRecordOfTheTrait`; `NullMixedModelTest.aGeneticResponseOnTheLeadingProjectedDirectionPinsDeltaAtTheLowerEnd`, `aResponseOnTheTrailingProjectedDirectionPinsDeltaAtTheUpperEnd` |
| `p < 1e-300` | `EdgeCaseValidationTest.pValuesBelow1e300KeepAFiniteLog10PThatMatchesTheTTest`; `LogTailTest` (against the `mpmath` oracle) |
| Deterministic ordering | `EdgeCaseValidationTest.resultsComeInOneDeterministicOrderWhateverTheWorkersBlocksOrRowOrder`; `GlmFastTest.anyNumberOfWorkersGivesTheSameBytes`; `MlmTest.anyNumberOfWorkersGivesTheSameBytes` |
| Known effects | `SimulationValidationTest.glmRecoversKnownAdditiveEffects`, `mlmRecoversKnownEffectsAndHeritabilityUnderPopulationStructure` |
| Null type I error at 0.05 and 0.001 | `SimulationValidationTest.nullGlmTestsHoldTheirSizeAt005And0001`, `nullMlmTestsHoldTheirSizeUnderStructureWhereGlmIsInflated` |
| Cross-platform agreement | `CrossPlatformValidationTest.glmAndMlmGiveTheSameResultsOnEveryPlatform`, and every suite here on every target |
| Bounded memory (counting stubs) | `BoundedMemoryValidationTest` (three tests); `GlmTest.noFullGenotypeMatrixIsMaterialized`; `StreamingMemoryTest` (jvmTest, heap of a streamed run) |

## Defects found

Each has an issue and an ignored test in `KnownDefectsValidationTest` that the fix un-ignores.

| Issue | Behavior today |
|---|---|
| #253 | Fixed. GLM tested rounding noise when the fixed effects fit a trait exactly (a constant trait got `F = 0.57, p = 0.60`), and reported a marker that fits the trait exactly as `F = 6.8e31, p = 8.6e-64` with a negative `dom_F` instead of a perfect fit. A residual sum of squares at most `1e-13` times the observations' `Σy²` (`GLM_ZERO_RESIDUAL`) now counts as zero: such a trait's records are `Failed` ("the fixed effects fit the trait exactly"), as MLM fails it, and keep TASSEL 5's row with `NaN` statistics; such a marker is a perfect fit, `F = Infinity, p = 0`, in both kernels and the permutation null |
| #254 | Fixed. GLM recorded a marker with no estimable column or no error df as `Ok` with `NaN` statistics, where MLM records `Skipped(NotEstimable)`; it now records `Skipped(NotEstimable)` in both kernels under every encoding (an `add_F` on the additive model's own error that keeps an error df stays `Ok`), and TASSEL 5's compatible report keeps the marker's row |
| #255 | Fixed. MLM under `additive` and `additive-dominance` recorded a monomorphic or all-heterozygous marker as `Failed` (a fit of 0 observations) instead of `Skipped(Monomorphic)`; it now records `Skipped(Monomorphic)` under P3D and EachMarker, as GLM does |

## Updating the cross-platform pins

`CrossPlatformValidationTest` pins a SHA-256 hash of the fields that must be exact and sums of the
statistics, taken on the JVM, to GLM's `rel 1e-8` and MLM's `rel 1e-6`. A deliberate kernel change
that moves them makes the test print the new values. Update the pins only after the goldens, the
oracle tests, and the other validation suites pass, and say why in the PR.
