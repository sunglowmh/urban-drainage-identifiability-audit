# Supplementary Notes

## Supplementary Note S1 — Literature lineage supporting the Introduction (companion to §1)

This note records the literature context moved out of the Introduction (which is
held to a single printed page); no analysis or number in the main text is affected.

**Practice and feasibility strand (companion to §1, sentence with Barco/Crowley/Razavi).**
The audit design presumes three operational substrates that the urban-drainage literature
has built independently: network-scale automatic calibration practice for SWMM
(Barco et al. 2008, large-catchment automatic calibration with multi-objective
refinements since), information-theoretic sensor placement that justifies dense
water-level sensing (Crowley et al. 2025), and surrogate modeling that makes
large simulation ensembles affordable (Razavi et al. 2012, the standard review of
surrogate methods across water resources; emulator-based inference of the kind used
here is one instance). None of these strands addresses error-structure sensitivity of
identifiability grading itself, which is the gap the main text takes up.

**Practical-identifiability methods.** Practical-identifiability methodology has
advanced considerably: tracer-based information analysis in transient storage models
(Bonanno et al. 2022), re-examination of how few parameters remain identifiable even
under data-rich conditions in a soil organic matter model (Van de Broek and Six 2026),
and screening-then-identification workflows for SWMM combining Morris screening with
GLUE (Zhong et al. 2023). These methods share the operational premise audited in the
main text: identifiability is assessed under a single assumed error model. The epistemic
alternative — behavioral reasoning under equifinality — originates with GLUE
(Beven and Binley 1992; Beven 2006) and remains in active methodological development,
for example in diagnostic-embedded samplers that calibrate and diagnose simultaneously
(Wu et al. 2025).

**The error model as a modeling decision.** In catchment hydrology, the
formal-likelihood lineage spans three decades: MCMC-based parameter uncertainty
assessment (Kuczera and Parent 1998), Bayesian total error analysis separating input,
model and observation error (Thyer et al. 2009), likelihoods for correlated,
heteroscedastic and non-Gaussian residuals (Schoups and Vrugt 2010), and analyses of
the pitfalls of jointly inferring heteroscedasticity and autocorrelation (Evin et al. 2013, 2014). Residual heteroscedasticity and correlation are widespread in practice
(Lombardo et al. 2025); accommodation remains contested between formal correlated
likelihoods (Herrera et al. 2022), GLUE-type behavioral reasoning (Beven and Binley 1992; Beven 2006, 2025), and diagnostic-embedded samplers (Wu et al. 2025).

**From calibration diagnostics to prediction.** Split-sample calibration–evaluation
remains the default transfer test (Guilpart et al. 2021; Hassan et al. 2026), with
probabilistic verification metrics such as the CRPS (Gneiting and Raftery 2007;
Huang and Zhao 2022) as its tooling. Surrogate-accelerated calibration (Tanim et al.
2024) and stochastic-calibration uncertainty frameworks (Crowley and Harrington
2026) inherit the same premise: gains are claimed at calibration
time under an assumed error model, and their transfer to unseen events is rarely
audited. Pool et al. (2026) show that additional calibration constraints can even
degrade predictive uncertainty; those tests, however, were run at catchment scale,
not in urban networks.

**Table S1.** Positioning of this study relative to the urban-drainage and nearest
catchment studies of error-model effects (companion to §1).

| Axis | Del Giudice et al. (2013; 2015) | Cedillo et al. (2024) | This study |
|---|---|---|---|
| Domain | urban drainage network | river reach | urban drainage network |
| Question | error-model choice vs predictive reliability; bias redistribution with model complexity | likelihood choice vs calibrated effective roughness | error structure vs identifiability grading and held-out skill |
| Practical-identifiability grading | not assessed | not assessed | per-cell grading under twin-calibrated thresholds |
| Held-out prediction test | validation periods (not pre-registered) | not performed | pre-registered leave-one-event-out with frozen CRPS criterion |
| Mechanism arm | — | — | per-station datum-offset correction |

---

## Supplementary Note S2 — Computational reproducibility and model assets (companion to §2.1 and §3.1–§3.5)

All stochastic and discretization choices are fixed and archived. The profile grids
of §3.2 — the eight-point geometric s² grid and the five-point τ grid — are anchored
by the same rule in every analysis arm (full-network calibration, LOEO, LOCO, and
transfer), with the anchor always the residual scale of the design-mean simulation at
the current grid level, so no arm receives a sharper nuisance grid than another. GP
hyperparameters involve no gradient-based optimization: for each principal-component
score, the lengthscale is selected from a fixed five-point candidate grid by
leave-one-out predictive error, and the noise variance is set to that error's mean
square. The 90-point Latin hypercube design is archived in full as the run manifest,
so the emulator input set is exactly reproducible without re-sampling; prediction
sampling, event bootstrap (B = 10,000), and the Monte-Carlo error propagation of §3.6
each draw from a fixed seed recorded in the archived scripts. The bootstrap-based
point estimate carries a Monte-Carlo sampling error of 8.5 × 10⁻⁵ m (§4.4), which
bounds the reproducibility of the reported interval under seed changes.

---

**GP emulator hyperparameters (companion to §3.1; fixed, no gradient-based optimization; fixed candidate grid with leave-one-out selection).** Matérn 5/2 length scale 0.4 in the unit cube; signal variance equal to the empirical variance of the standardized training outputs; nugget (10⁻³ × output sd)² for factorization stability.

**Profile grids and fixed nuisance values (companion to §3.2).** E2 τ five-point grid: {0.02, 0.05, 0.10, 0.20, 0.40} m. φ_i clipped to [0, 0.95]; stations with fewer than 30 valid lag-1 pairs retain the default 0.5.

**Pilot model asset inventory (companion to §2.1).** The model file contains 2,290 conduits, of which 2,274 are circular conduits retained in the pilot subnetwork and 16 are dummy links at virtual confluence nodes; 82 free pseudo-outfalls are placed at dead-end nodes.

## Supplementary Note S3 — Event screening, stratification, and perturbation records (companion to §2.2–§2.3)

**Stratified event selection.** Per-stratum candidate lists and the selected events
for the stratified ten-event draw (§2.3) are recorded in the archived screening
manifest (p0_audit/ in the archived repository).

**Table S2.** Per-event station availability after quality control (companion table to §2.2).

| Event | Valid stations | Notes |
|---|---|---|
| ev00 (anchor) | 27 | 2,729 valid cells; φ median 0.61 |
| ev01 | 28 | |
| ev02 | 27 | |
| ev03 | 28 | |
| ev04 | 27 | |
| ev05 | **17** | 13 in-event exclusions (insufficient observations); low-coverage event |
| ev06 | 27 | |
| ev07 | 27 | |
| ev08 | 28 | |
| ev09 | 28 | |
| ev10 | 29 | |

*Fixed exclusions at all events: stations 14, 17, 20 (§2.2 text); per-event
station counts exclude these three stations. The zero rainfall-correction deviation of ev02, ev03, ev09 and ev10 is a rainfall-audit property and is reported with the rainfall
audit. Valid observation cells are listed for the anchor event
only; per-event cell counts, which enter the event-level CRPS aggregation, are provided in the archived repository.*

**Event information index J_e.** The full J_e value list for the 11 events and the
recomputation table under the corrected rainfall aggregation are provided as
`ie_recompute_corr.csv` and `ie_reproduce_check.csv` in the archived repository.

**Rainfall-perturbation comparison set.** The randomly drawn rainfall-perturbation
comparison set (registered before any posterior was computed; §3.4) is part of the
frozen job manifests (`jobs_*.json`) in the archived repository.

---

**Stratification cut-offs (companion to §2.3).** Intensity terciles: T1 ≤ 2.86 ≤ T2 ≤ 3.99 < T3 (mm/h). Groundwater class High: GW pct ≥ 0.5, Low otherwise.

**Rainfall re-aggregation, per-event window-total differences (companion to §2.2), expressed as (original − corrected)/corrected:** +7.69% for ev00, ev01, ev04 and ev08; +16.67% for ev05; +8.18% for ev07; +0.57% for ev06; ev02, ev03, ev09 and ev10 bit-identical.

## Supplementary Note S4 — Exclusion and low-coverage sensitivity audits

This note documents two rule-driven exclusion/coverage audits referenced in §2.2. Both are inference-layer recomputations on the archived posterior grids;
no simulation was re-run.

**S4.1 Station 20 re-inclusion (QC-boundary exclusion).** Station 20 (TQ61003301)
was excluded from every event by the fixed QC rules of §2.2 (anchor-event offset
+0.60 m, RMSE 0.67 m), the exclusion closest to the QC boundary. Because its
observations are present in the archive, we re-included it (unmasked its QC-valid
cells) and recomputed all 33 grading labels under each error structure:

- *Raw re-inclusion* (offset retained): all 33 grading labels are unchanged, and
  the six flip units are identical to the archived analysis (pass totals E0/E1/E2
  = 27/32/33 before and after).
- *Datum-corrected re-inclusion* (per-station offset removed, R-A8 protocol):
  one unit changes — the ev05–n₂ flip disappears (6 → 5 flips) and one E0 grading
  passes (27 → 28); the other 32 labels are unchanged.

Station 20's offsets on the other ten events are near-constant (−0.044 to −0.075 m,
median ≈ −0.05 m), so its anchor-event exclusion reflects a datum shift rather than
event-specific dynamics: the exclusion is conservative and not results-driven.

**S4.2 ev05 exclusion (low-coverage event).** Excluding ev05 (17 of 30 stations)
entirely leaves the sensitivity result of §4.2 intact; the full accounting is given
with the construction-sensitivity checks of Note S11.

**S4.3 Per-event station-20 offsets.** ev00 +0.605; ev01 −0.061; ev02 −0.051;
ev03 −0.053; ev04 −0.049; ev05 −0.075; ev06 −0.049; ev07 −0.051; ev08 −0.052;
ev09 −0.045; ev10 −0.044 (m).

---

## Supplementary Note S5 — Twin construction details (companion to §3.3)

**Truth vectors.** Five truth vectors (t₁–t₅) span the prior box θ ∈ [0.009, 0.022]³
(prior width Δ = 0.013, uniform prior, §3.1): interior corners (all-low 0.010;
all-high 0.021), a mixed extreme placed exactly on the prior-support corners
(0.009, 0.022, 0.009), a gradient (0.012, 0.016, 0.020), and the center
(0.0155; t₅). The prior box is the shared frozen constant `PRIOR = (0.009, 0.022)`
in the archived analysis library, used identically by the twin and real-data
inversions.

**Structural-mismatch scenarios.** Two scenarios impose a discrepancy between data
generation and the inversion family, both at the central truth t₅: m1 — the
generation-side dry-weather-flow multiplier is 0.5 while the inversion assumes 1.0;
m2 — subcatchment widths are inflated by 10% on the generation side. Noise is
injected under E2 so that any degradation is attributable to structural mismatch
rather than noise-model mis-specification.

**Noise construction (common random numbers).** For each (truth run, seed), a single
innovation field ξ ~ N(0,1) and a single station-bias vector b ~ N(0, 0.10²) are
drawn; the three error structures are derived as exact nestings of the same
realization — E0: e = σᵢξ; E1: e = AR(1)(h·σᵢξ); E2: E1 + b — where h is a
depth-dependent heteroscedastic scale, h_i(t) = 0.1 + 0.9·clip(y_i(t)/d90_i, 0, 2),
with y_i(t) the true simulated depth and d90_i the 90th percentile of station i's
valid observed depths (h ≈ 0.1 at low water, h = 1 at d90_i, capped at 1.9). E0
noise is unscaled white noise σᵢξ and therefore carries no depth scaling, so
marginal noise variances are not exactly matched across structures — E0 noise is
relatively larger at low depths. Noise parameters are taken from the real residuals
of the anchor event (per-station σᵢ; median lag-1 autocorrelation), so the twins
inherit the actual error magnitude of the data.

**Run accounting.** 7 SWMM truth runs (5 truths + 2 mismatch generations) are reused
across generation models and seeds; 68 synthetic datasets (60 acceptance-matrix +
8 mismatch); 204 posterior evaluations (180 matrix + 24 mismatch); with the
pre-registered seed expansion, 270 acceptance-matrix and 294 total synthetic
inversions.


**Reporting history and secondary diagnostics (main-text v1, retained here for auditability).**

At the initial sample size (n = 20
runs per diagonal cell), the same rule returned eight PASS and one MARGINAL
(E1–n₂ then 0.75, PASS; E2–n₁ 0.60, MARGINAL). The pre-registered expansion to ten
seeds moved E1–n₂ from PASS to
MARGINAL (0.75 → 0.680) and left E2–n₁ MARGINAL (0.60 → 0.640). No cell changed to
FAIL. The acceptance decision and the frozen thresholds are based on the
expanded matrix.

Posterior intervals calibrated with one
error structure and evaluated on data generated with another cover the truth as
follows (pooled over the three parameters; n = 20 runs per off-diagonal cell): when
data generated under E1 or E2 are inverted with E0, coverage falls to 0.633 and 0.517;
when data generated under E0 are inverted with E1 or E2, coverage is 0.967 and 0.983;
the E1↔E2 cross cells lie at 0.800–0.817. The corresponding diagonal pooled values
are 0.927 (E0), 0.800 (E1), and 0.773 (E2). Off-diagonal cells were not extended by
the seed expansion and rest on n = 20 runs each; we report them as observed values
without interval adjudication.

Descriptive mismatch-scenario results from the
same stage (not part of the pre-registered acceptance battery; indicative at
n = 12 per scenario): under physically mismatched generation with E2 noise,
per-parameter coverage was 0.50/0.25/0.75 (m1) and 0.67/0.67/0.67 (m2), and the
parameter-recovery criterion was met in 3 of 8 checks.

Across all 810 (run × parameter)
combinations of the 3×3 matrix on truth cases, the grading statistic R_j has median
0.921 and per-run range 0.104–0.998; low values concentrate in isolated case–seed
combinations (e.g., n₁ under E1/E2 for one truth triplet) rather than in whole
matrix cells. The threshold
freeze was executed after the acceptance decision reported above and before
any real-data computation; the C1–C4 labels therefore carry the
diagnostic status stated in §3.3.

---

**First-round defect and audit trail (companion to §3.3).** Under the pre-registered invalidation rules, the twin gate caught one fatal defect: first-round twin posteriors were near-flat (posterior sd ≈ prior sd, R_j ≈ 0). Root-cause analysis exposed a grid-unit mismatch in the emulator reconstruction — physical θ values were passed directly into the normalized GP whose inputs are unit-scaled — so the emulator surface, and with it every first-round twin and real-data posterior, was invalid. The affected results were discarded and archived (audit trail in the archived repository), the reconstruction fixed and verified (emulator truth error RMS 0.006–0.012 m on the 24 validation runs), and the full twin and real-data sequence re-run from the corrected emulator. The near-flat signature itself is what the gate is designed to catch: a correct emulator must transmit some parameter information on the high-information anchor forcing, so near-zero R_j is evidence of a reconstruction fault rather than of genuine non-identifiability.

## Supplementary Note S6 — High-excitation twin replication (AMP = 2.5)

**Design.** The registered twin (§3.3 of the manuscript) inherits the anchor event's
forcing. This arm repeats the full pipeline with the anchor rainfall multiplied by a
factor of 2.5: peak 15-min intensity 7.1 mm, event total 96 mm. All other design
elements are held fixed: the same 90-point Latin-hypercube emulator design (27
parameters), the same 24-point validation set and W-map construction, the same noise
injection (per-station σᵢ from anchor residuals, median σᵢ = 0.0794; shared
innovation fields; φ_gen = 0.82; τ_b = 0.10), the same five truths t₁–t₅, the two
mismatch scenarios m1/m2 at t₅ (E2-generated), two seeds {0, 1}, and the frozen A25
grading thresholds (Rⱼ ≥ 0.5 and info ≥ 0.1). Total 121 SWMM runs (90 LHS + 7
truth/mismatch + 24 validation); all completed without failure.

**Results** (34 cases × 3 inversion structures = 102 case-by-parameter cells):

- Diagonal identification rate (generation model = inversion model, A25 flags):
  1.00 for all nine (structure × parameter) cells under the 2.5× forcing. Matched-seed
  comparison at the registered forcing: E0 0.90/1.00/1.00, E1 0.90/0.90/1.00,
  E2 0.857/0.929/1.00 (n₁/n₂/n₃).
- Cross-structure grading flips (a parameter's A25 flag differing across E0/E1/E2
  inversions of the same synthetic data): **0 of 102 cells**, versus grading
  disagreement observed on the real events at anchor forcing (6/33 cells, §4.2).
- Structural mismatch: all mismatched-inversion Rⱼ ≥ 0.98 (per-parameter minimum
  0.980), versus −0.173 to 0.998 at the registered forcing; the mismatch signature
  (Rⱼ degradation on the affected parameter, and two n₁ cells dropping below
  threshold) disappears at 2.5× excitation.

**Interpretation.** Raising the excitation level removes the cross-structure grading
disagreement entirely and simultaneously masks the structural-mismatch signature:
high-information regimes are permissive for grading and blunt for ranking-based
mismatch diagnostics alike. The registered anchor forcing is therefore not a worst
case for grading stability — it is the regime in which error-structure sensitivity
is expressible at all. All scripts and outputs of this arm are in the archived
repository.

---

## Supplementary Note S7 — Rainfall-perturbation design details (companion to §3.4)

**LOO calibration of perturbation magnitudes.** Dropping each gauge shifts
event-total areal depths by up to 7.69% (per-event standard deviation 0.72–3.48%,
median 2.25%), the same order as the audited correction at the anchor.

**Stratified realization set.** For each family, perturbations are at the central
scale of both signs plus one double-magnitude realization:
ε ∈ {−0.0225, +0.0225, −0.0450} under a normal family N(0, 0.0225²) centered on the
median LOO spread, and ε ∈ {−0.077, +0.077, +0.0385} under a uniform family spanning
the LOO envelope U(±0.077); signs are balanced in aggregate across the two families
but not within each.

**Event-level linearized propagation.** Across all 11 events,

$$\Delta \theta = (J^{\mathsf T} C^{-1} J + P^{-1})^{-1} J^{\mathsf T} C^{-1}\, \delta y,$$

where J is the GP Jacobian at the event's posterior mean (finite differences in
normalized space), C = diag(s²* + W) the local covariance, a common diagonal
approximation across the three structures (E1's AR(1) correlation and E2's rank-one
offset covariance are not carried into C) chosen so that the three sensitivity axes
share one prior-width scale, P the prior covariance, and δy the simulated depth
shift; the linearization's fidelity is checked against the anchor's full
re-inversions, and the marginalization sensitivity check (§4.2) bounds the effect of
the nuisance-treatment differences.

---

## Supplementary Note S8 — Holdout implementation details (companion to §3.5)

**Prediction profiling grid.** The profiling grid for prediction uses 12 log-spaced
variance values spanning four orders of magnitude around the emulator-error scale, a
wider range than the inversion grid, so that the profile argmax cannot be truncated
at a grid boundary for θ values sampled from the prior; truncation would artificially
sharpen the prior predictive and inflate the apparent benefit of calibration.

**Event-specific E2 offsets.** The E2 offset b_i is event-specific: it is
re-marginalized analytically within each held-out event's likelihood, and no
cross-event joint estimation is attempted, as the s² and W floors are not stationary
across events and a hierarchical bias model lies beyond the registered scope. The
AR(1) coefficients of a held-out event are its own baseline-residual estimates, a
station-level property fixed across structures.

**Transfer of error-structure profiles.** The prediction-time s²(θ) and τ(θ) are not re-profiled against the held-out data; they are transferred from the calibration events as the median profile value at the same θ (over calibration stations for the station holdout). Profiling the error structure against held-out data is retained only as a sensitivity check (§4.4). The held-out event's QC mask and its baseline-residual φᵢ are likewise event-derived, conditioning the task on these fixed event properties.

**Station clustering construction.** Clusters come from complete-linkage hierarchical
clustering of the 30 candidate stations on a pipe-length-weighted shortest-path
distance matrix, computed once and frozen before any holdout computation. The frozen
clustering carries seven labels, six of which are populated: five in-sewer clusters
(labels 1–5) and the river-boundary gauge as a single-station cluster (label 7);
label 6 remained unpopulated because the boundary gauge, which has no conduit path to
the network, was assigned its own label before freezing.

**Station-subset ladder.** The station-subset ladder (30/15/5 stations) used in the
observation-density diagnostic at the anchor event follows the registered
nested-subset design: the 30-station full set, a 15-station quality-ranked subset,
and a 5-station subset, each defined before any holdout computation.

---

## Supplementary Note S9 — C1–C4 decision rules per analysis unit

This note gives the full classification rule table referenced in §3.7. Each
analysis unit is an event *e* × parameter *j* pair (11 × 3 = 33 units). Evaluation
is strictly sequential: the first satisfied row determines the class; a C2 unit
then receives exactly one sub-label, with grading non-unanimity (2a) taking
precedence over drift (2b). Grading status refers to the full-station calibration
posterior of each error structure against the twin-calibrated thresholds (§3.1);
drift is the cross-structure posterior-mean range expressed in units of the largest
posterior standard deviation across the three structures (§3.6);
prediction improvement is the LOEO holdout median across structures (§3.5).
(The prior-width fractions reported in the main text are the companion effect-size
scale, not this decision variable; §3.6.)

**Table S3.** C1–C4 decision rules per analysis unit (event *e* × parameter *j*).

| Step | Condition | Label | Interpretation |
|---|---|---|---|
| 1 | All three structures pass grading ∧ drift < 1 ∧ prediction improvement ≥ 5% | **C1** | Robustly identifiable and prediction-relevant |
| 2 | At least one structure passes grading (all other cases) | **C2** | Conditional — see sub-labels |
| 2a | └ Grading non-unanimous across structures | C2 · grading flip | Pass/fail depends on the error structure |
| 2b | └ Grading unanimous ∧ drift ≥ 1 | C2 · drift-dominated | Posterior location depends on the error structure |
| 2c | └ Grading unanimous ∧ drift < 1 | C2 · grading-stable, prediction-deficient | Grading passes but prediction improvement < 5% |
| 3 | No structure passes grading ∧ prediction improvement ≥ 5% | **C3** | Not identifiable yet prediction-relevant |
| 4 | No structure passes grading ∧ prediction improvement < 5% | **C4** | Neither identifiable nor prediction-relevant |

**Exhaustiveness check.** The rules are exhaustive and mutually exclusive: every
combination of (grading pattern × drift × prediction outcome) maps to exactly one
label, which was verified by enumeration before any unit was classified. An
independent re-implementation of Table S3 reproduced all 33 labels without
discrepancy.

**Mapping to registered artifacts.** The registered artifacts predate the
paper-facing sub-label names and carry filenames that are literal Chinese
translations of them; the one-to-one correspondence is recorded in the archived
integrity log, together with the pre-declared sub-label mechanism (A30-3:
partition within C2 without re-labeling). In the archived classification output,
6 units are grading flips, 24 drift-dominated, and 3 grading-stable/prediction-deficient;
classes C1, C3, and C4 are empty by outcome, not by construction (C1–C4 are
reachable in general).

---

## Supplementary Note S10 — Inference-layer robustness arms and secondary verification metrics (companion to §4)

This note documents post hoc, pre-submission robustness arms and the secondary
verification metrics requested for complete reporting. S10.1–S10.6 are inference-layer
recomputations on frozen archives (no new hydraulic simulations); S10.7 is a twin
replication with a new simulation batch (half the anchor forcing); S10.8 is a
posterior-layer cross-validation (MCMC check and alternative-seed twin replication,
no new hydraulic simulations); S10.9 assembles the per-unit grading statistics
(R_j and I_j, companion to §4.2); S10.10 documents the magnitude-matched placebo,
common-mode, and sign-flip arms for the datum-offset correction arm of §3.8
(inference-layer recomputation, no new hydraulic simulations). All scripts and
outputs are in the archived repository (`p5_pc1`–`p5_pc7`; `output/p2/gate10/`).

### S10.1 Positive control for the RQ2 detection pipeline

The pre-registered ≥5% CRPS-improvement threshold is a detection criterion; a negative
result is informative only if the pipeline can detect an improvement of that size when
parameter information is genuinely present. We therefore ran the registered
prior-versus-posterior scoring (the §3.5 predictive pipeline, in-sample analogue of the
LOEO worker) on the registered twin with synthetic observations: 5 truth triplets × 3
generation structures × 2 innovation seeds (seeds shared with the high-excitation arm of
Note S6), each scored under all three structures (90 scored units; diagonal units
discussed here).

**Anchor forcing (AMP = 1).** Even though grading passes in every diagonal twin unit,
the median within-event CRPS improvement is 3.1%, and only 5 of 30 diagonal units
(16.7%) reach 5% (by truth triplet: t₁ 0/6, t₂ 3/6, t₃ 1/6, t₄ 1/6, t₅ 0/6). This
matches the range observed on the real events, whose in-sample posterior-versus-prior
improvements have median 0.2% and maximum 3.8% (11 events × 3 structures). At anchor
excitation the ≥5% threshold is thus rarely attainable even with identifiable
parameters — the threshold is demanding relative to the share of predictive variance
attributable to parameter uncertainty.

**High-excitation forcing (AMP = 2.5; the Note S6 arm).** The identical pipeline
detects the improvement: median 7.8%, 18 of 30 diagonal units ≥5%. All 18 units of
the three informative truth triplets reach the threshold (medians 8.9–9.4%), while
the moderately separated t₄ and the prior-center truth t₅ do not (0/6 each; medians
2.3% and 0.5%) — an embedded negative control that behaves as expected. Excitation
alone moves the median diagonal improvement from 3.1% to 7.8%.

Together these arms validate the detection pipeline (it reports ≥5% precisely when
forcing makes the parameter signal dominant in the predictive decomposition) and
support the reading that the 0/33 held-out result reflects the information content of
the observed events rather than insensitivity of the scoring pipeline.

### S10.2 W (emulator-error floor) sensitivity

The likelihood floor W = diag(σ²_emu) down-weights observations where the surrogate is
least trusted (§3.2); if it were severe enough it could create a floor effect on
identifiability independent of the error structure. We re-ran the anchor (ev00) and
ev08 inversions under all three structures with (i) W capped at its per-event median
over QC-valid cells (3.6 × 10⁻⁵ m for ev00, 2.8 × 10⁻⁷ m for ev08) and (ii) W removed
entirely (W = 0, the information upper bound); the two arms give near-identical
results. No grading label changes in either arm in either event, and every R_j is
unchanged or increases (by 0 to 0.17, largest for ev00 under E1), so the grading
sensitivities of §4.2 are not an artifact of observation down-weighting — removing the
floor only adds information.

### S10.3 Flow-regime stratification of the datum offsets

The datum-offset attribution (§4.5) treats the removed per-station offsets as
time-invariant sensor datum error; a flow-dependent structural bias would instead grow
with stage. Stratifying each event's valid timesteps by the baseline water level
(within-station median split, plus a lower-vs-upper quartile contrast) shows the
offsets to be essentially flow-independent: across the 11 events the median
|high-flow − low-flow offset| is 0.28–0.76 cm against median |offset| 3.7–7.2 cm
(5–10% of the offset magnitude; 57–93% of stations per event within half the offset),
and the quartile contrast stays below 1.9 cm. As a second check, the E2 structure's
per-station offset term has an analytic posterior mean at the maximum-likelihood
parameter (b̂ᵢ = τ²cᵢ/(1 + τ²aᵢ) at the profile-optimal τ, the conjugate update of the registered
Sherman–Morrison marginalization); at ev00 and ev08 these recovered biases match the
datum offsets closely (Spearman ρ = 0.83 and 0.98; Pearson r = 0.87 and 0.99; median
absolute difference 0.96 and 0.61 cm). The additive-offset reading of §4.5 is
therefore "consistent with" in a quantitative sense: the removed quantities behave as
datum shifts, and E2's absorbed offsets are the same quantities.

### S10.4 Common-random-number (CRN) paired differences

The registered Monte-Carlo error propagation (§4.4) drew posterior and prior predictive
residuals with independent seeds. A CRN variant that shares the standardized residual
fields (white-noise field for E0; AR(1) field and per-draw offset innovations for
E1/E2) between the posterior and prior predictive draws reproduces the pooled paired
change almost exactly (+0.000675 m against +0.000677 m independent-seed) while
reducing per-unit Monte-Carlo standard errors 10–20-fold (E0 4.0 × 10⁻⁵ → 2.0 × 10⁻⁶;
E1 3.9 × 10⁻⁵ → 3.8 × 10⁻⁶; E2 2.6 × 10⁻⁴ → 2.6 × 10⁻⁵ m). Under CRN the paired change
is positive (degradation) in 29 of 33 units and in 10 of 11 events under E2. The E2
degradation is therefore systematic rather than Monte-Carlo noise.

**MDE₈₀ derivation (companion to §4.4).** The event-cluster bootstrap standard
error of the pooled paired mean is SE = 1.04 × 10⁻⁴ m (B = 10,000, seed 20261112;
resampling unit = event, 11 clusters, within-event model pairing preserved). The
minimum detectable effect at 80% power under a two-sided test at α = 0.05 is
MDE₈₀ = (z₀.₉₇₅ + z₀.₈₀) · SE = (1.96 + 0.84) × 1.04 × 10⁻⁴ m ≈ 0.00029 m, i.e.
0.29 mm on the observed event CRPS scale (0.054–0.104 m; §3.5). The boundary applies
to the pooled mean only, with no per-event power statement implied.

### S10.5 Acceptance-matrix robustness: by-truth clustering and a variance-matched E0 arm

The n = 50 runs per acceptance cell (§4.1) group into 5 truth triplets, so a simple
Wilson interval may understate uncertainty if truth triplets differ systematically. A
by-truth cluster bootstrap (resampling the 5 triplets, B = 20,000) widens several
intervals — most notably E2–n₁ from [0.501, 0.759] to [0.44, 0.84] — but no cell drops
status: E2–n₁, MARGINAL under Wilson, passes under the cluster interval (upper bound
0.84, above the 0.80 PASS boundary), leaving eight PASS and one MARGINAL (E1–n₂,
[0.62, 0.74]) and no FAIL; the E1–n₁ PASS is confirmed ([0.62, 0.92]). The by-truth
intra-class correlations range from 0.00 to 0.63. Because the cluster intervals are
equal or wider on the failing side, the two MARGINAL flags of §4.1 remain the
conservative reading, and we retain them in the main text.

Second, the registered E0 generation uses homoscedastic white noise, so E0's coverage
could in principle reflect a variance composition advantage rather than the absence of
memory and offset terms. Repeating the full 50-run design with a variance-matched E0
generation — white noise scaled by the same depth-dependent factor
(h = 0.1 + 0.9 d̂/d₉₀) used in the E1/E2 innovations, matching their pointwise
variance — reproduces the registered E0 coverage row almost exactly (hits 46/44/46 of
50, against 46/44/49; all three cells PASS under the registered rule; diagonal grading
rate 1.00, with E1/E2 inversions of the same observations at 0.96–1.00). E0's
acceptance therefore does not depend on the variance composition of its generation
arm, and the E1/E2 differences are attributable to the memory and offset components of
the error structure rather than to variance mismatch.

### S10.6 Secondary verification metrics (LOEO held-out predictions)

Table S4 assembles the registered secondary metrics for the 33 LOEO held-out
comparisons (per-fold values in the archived repository,
`secondary_metrics.csv`). The picture is consistent with §4.4: posterior predictive
distributions differ little from their priors in CRPS, with E2 purchasing its
near-nominal 90% coverage with visibly wider intervals.

**Table S4.** LOEO held-out secondary verification metrics (median across the 11
folds, with [minimum, maximum]; posterior predictive distributions; PIT =
probability integral transform).

| Metric | E0 | E1 | E2 |
|---|---|---|---|
| CRPS (m) | 0.0733 [0.0549, 0.1028] | 0.0737 [0.0540, 0.1042] | 0.0744 [0.0585, 0.1026] |
| Coverage 50% | 0.556 [0.497, 0.666] | 0.520 [0.466, 0.614] | 0.586 [0.532, 0.717] |
| Coverage 90% | 0.857 [0.782, 0.927] | 0.834 [0.730, 0.923] | 0.887 [0.820, 0.928] |
| Width 90% (m) | 0.371 [0.369, 0.378] | 0.324 [0.311, 0.334] | 0.493 [0.454, 0.503] |
| PIT mean | 0.640 [0.628, 0.683] | 0.639 [0.628, 0.687] | 0.628 [0.616, 0.658] |
| PIT outside [0.025, 0.975] | 0.124 [0.072, 0.184] | 0.148 [0.073, 0.233] | 0.064 [0.018, 0.161] |
| Brier (p90 threshold exceedance) | 0.176 [0.139, 0.201] | 0.184 [0.143, 0.207] | 0.173 [0.143, 0.198] |
| Peak error, median signed (m) | 0.183 [0.079, 0.219] | 0.150 [0.047, 0.191] | 0.053 [−0.112, 0.085] |
| Peak error, MAE (m) | 0.184 [0.160, 0.334] | 0.165 [0.136, 0.364] | 0.115 [0.073, 0.347] |
| Peak-timing error, median (steps) | +1 [−5, +3] | +1 [−5, +3] | +1 [−5, +2] |

Prior-predictive reference values (same folds, medians): CRPS 0.0729/0.0731/0.0737 m;
coverage 90% 0.858/0.836/0.876; width 90% 0.382/0.326/0.431 m; Brier
0.1835/0.1844/0.1845 (E0/E1/E2).

**Per-structure improvement-rate detail (companion to §4.4).** Improvement rate
= (prior − posterior CRPS)/prior CRPS, negative values indicating worse posterior
than prior performance. Median rates: −0.2% (E0), −0.5% (E1), −2.1% (E2). Events
with any positive improvement: 3 of 11 for E0 (maximum +0.5%), 1 of 11 for E1
(+0.6%), and 1 of 11 for E2 (+1.7%). Per-structure worst cases: −1.6% (E0), −2.5%
(E1), −4.4% (E2).

---

### S10.7 Low-excitation twin replication (AMP = 0.5)

**Design.** This arm mirrors Note S6 with the anchor rainfall multiplied by 0.5 instead
of 2.5 (peak 15-min intensity 1.43 mm, event total 19.3 mm; simulation window unchanged).
All other design elements are held fixed: the same 90-point Latin-hypercube emulator
design (27 parameters), the same 24-point validation set and W-map construction
(validation RMSE 0.0002–0.0029 m), noise injection with per-station σᵢ computed from
anchor residuals against this arm's own ensemble mean (median σᵢ = 0.0383 m), shared
innovation fields across the registered, 2.5×, and 0.5× arms (matched seeds), φ_gen =
0.69, τ_b = 0.10, the same five truths t₁–t₅ and two mismatch scenarios m1/m2
(E2-generated), two seeds {0, 1}, and the frozen A25 grading thresholds (Rⱼ ≥ 0.5 and
info ≥ 0.1). Total 121 SWMM runs (90 LHS + 7 truth/mismatch + 24 validation); all
completed without failure. The arm is post hoc: it was motivated by the observation,
raised in peer review of a draft of this manuscript, that the grading thresholds were
calibrated at the anchor excitation (event information index J_e = 10.66) but applied to
real events carrying 3–30× less information, so their operating characteristics in the
low-information regime were unverified. Half forcing is a coarse proxy for that regime:
parameter information scales superlinearly with excitation, so 0.5× forcing probes
information levels at or below those of the real low-information events.

**Results** (34 cases × 3 inversion structures = 102 case-by-parameter cells; the 90
cells from the five registered truth triplets are quoted unless stated):

- Diagonal identification rate (generation model = inversion model, A25 flags):
  E0 1.00/1.00/1.00 (n₁/n₂/n₃ — unchanged from 2.5×); E1 0.60/0.90/0.90;
  E2 0.20/0.00/0.20. Diagonal Rⱼ ranges: E0 0.515–0.970; E1 0.189–0.948;
  E2 −0.107 to 0.812.
- Cross-structure grading flips (a parameter's A25 flag differing across E0/E1/E2
  inversions of the same synthetic data): **46 of 90 truth-case cells** (t₁–t₄: 37/72;
  prior-center t₅: 9/18), and 53 of 102 cells including the two mismatch scenarios
  (7/12). For comparison: 0 of 102 at 2.5× forcing (Note S6) and 6 of 33 on the real
  events (§4.2 of the manuscript).
- Flip direction is one-sided: E2 is never the sole passing structure, and every flip
  pairs an E0 pass (27 cells with E1 also passing; 19 with E0 alone) against
  flexible-structure failure. On data generated under E2, the correctly specified E2
  inversion fails its own grading in 26 of 30 cells — with the misspecified E0
  inversion passing in all 26.
- Structural mismatch (m1/m2 at t₅): E2-inversion Rⱼ 0.44–0.95 with flips 7/12; the
  mismatch signature, masked at 2.5× (Note S6), re-emerges at low excitation.

**Interpretation.** The frozen, anchor-calibrated thresholds are excitation-transportable
for the independent structure but not for the flexible ones: at half the anchor forcing,
E1 and E2 fail the grading rule on data generated under their own structure, because
variance allocated to nuisance terms (AR innovation, station offset) lowers Rⱼ below the
frozen cut, while E0 — which spends no variance on nuisance terms — retains anchor-like
contraction. Cross-structure grading disagreement is therefore abundant in the
low-information regime even under known truth. Two consequences follow for the
manuscript's reading. First, the six registered real-data flips, which occur in exactly
this low-information regime, cannot be read as pure error-structure signals: the grading
instrument contributes a structure-asymmetric, excitation-dependent component of its
own, so a grading flip at low information reflects the joint effect of error-structure
sensitivity and threshold-regime mismatch. Second, the threshold-free evidence is
unaffected: posterior-mean displacement (68.3% of the prior width, §4.2) and the pooled
holdout degradation (§4.4) do not depend on any threshold. The practical reading feeds
Box 1: a grading statement should report the excitation regime under which its
thresholds were calibrated, alongside the labels themselves. The arm scripts and
result summaries are in the archived repository (`p4_c2b_stage1_runs_low.py`,
`p4_c2b_stage2_grade_low.py`; `output/p2/gate10/c2b_low_stage2_grading.csv`,
`c2b_low_stage2_summary.json`); the 121 raw SWMM series are retained in the
project output tree (`output/p2/twin_low/`) under the frozen seeds.

### S10.8 Posterior-layer cross-checks: MCMC validation and alternative-seed twin replication (companion to §3.1 and §3.3)

**S10.8.1 MCMC cross-validation of the grid posterior (post hoc; no new hydraulic
simulations).** The grid-based profile quasi-posterior of §3.1 was cross-validated
with an independent MCMC sampler on three event–structure cases chosen to span the
posterior shapes that enter the grading results: ev01/E1 (posterior mean piled at the
upper prior bound), ev05/E0 (the low-coverage event; its ev05–n₂ grading cell lies
just below the threshold), and ev08/E2 (the high-information event with
cross-structure-consistent posteriors; E2–n₁ is a MARGINAL twin cell). The sampler is
a differential-evolution Metropolis sampler in the DREAM family (ter Braak and Vrugt
2008): ten chains, 20,000 generations, 6,000-generation burn-in with per-chain
step-scale adaptation, thinning 5 (28,000 retained draws per case), all chain
proposals evaluated in one batched likelihood call per generation. The target density
is exactly the registered one: exp(profile log-likelihood) on the prior box
[0.009, 0.022]³, with s² (and, for E2, τ) profiled on the registered grids; the s²
grid anchor is held fixed at the final grid-refinement level's anchor so that the
MCMC target coincides with the target that produced the reported posteriors. As a
reproduction check, recomputing the registered grid posterior inside the same script
reproduced the archived R_j values exactly (max |ΔR_j| = 0.0000) and posterior means
to ≤ 2.7 × 10⁻⁷ before any MCMC was run.

Across all nine (case × parameter) comparisons: posterior means agree within 0.18
posterior standard deviations; R_j agrees within 0.045 (maximum difference at the
boundary-piled ev01/E1 n₁ cell, 0.830 grid versus 0.785 MCMC); split-R-hat ≤ 1.003
and effective sample sizes 3,400–6,600 per parameter (of 28,000 kept draws). All nine
grading labels are identical between the grid and MCMC evaluations, including the two
threshold-proximate cells (ev05–n₂ under E0: grid R_j = 0.441, MCMC 0.459, both below
the 0.5 threshold; ev01–n₁ under E1: 0.830/0.785, both above). Central 95% interval
bounds agree within 1.9% of the prior width in eight of nine comparisons; the
exception is the upper bound of the boundary-piled ev01/E1 n₁ posterior (6.4% of the
prior width, ≈ 0.5 posterior sd), consistent with grid-resolution limits against a
hard prior boundary — a tail-level difference that leaves every reported grading
label and posterior moment unchanged. The pre-declared numeric agreement rules
(posterior mean within max(3 × MCSE, 0.5% of prior width); R_j within 0.05; interval
bounds within 1% of prior width) are met in full by the concentrated ev08/E2 case;
for the two diffuse or boundary-piled cases the mean and interval rules are exceeded
only because their absolute prior-width floors are tighter than the posterior
resolution of those cases (disagreements of 0.05–0.18 posterior sd), so the
sd-scaled agreement quantities above are reported rather than a binary verdict.
Scripts, per-case result files, and the retained chain draws:
`p5_b1_mcmc_check.py`; `output/p2/mcmc_check/` (summaries archived under
`output/p2/gate10/mcmc_check_*.json`).

**S10.8.2 Alternative-seed twin replication (companion to §3.3; no new hydraulic
simulations).** The full registered twin grading pipeline of §3.3 (same 90-run
emulator design, injection levels, 24-point validation W map, frozen thresholds) was
re-run with two innovation-draw seeds outside the registered set {0, …, 9} (seeds 10
and 11; random streams disjoint from the registered ones); the truth simulations and
the W map are reused, so no new SWMM simulations were required. The 102 inversions
(34 cases × 3 structures) reproduce the registered diagonal grading rates for E0 and
E1 within 0.05 (E0: 1.00/1.00/1.00 against 0.95/1.00/1.00 registered; E1:
0.90/0.90/1.00 against 0.95/0.90/1.00) and the diagonal coverage pattern at these
smaller per-cell samples (n = 10–14; E0 0.90–1.00, E1 0.80–0.90, E2 0.71–1.00). The
one visible difference is the E2–n₁ diagonal grading rate (0.57 under the
alternative seeds against 0.93 registered): every disagreeing case lies within 0.14
of the frozen cut (R_j 0.365–0.464 against the 0.5 threshold), consistent with the
anti-conservative MARGINAL status already registered for this cell (§3.3) and
reinforcing the reading of grading labels as discretizations of a continuous
statistic whose near-threshold behavior is sample- and seed-sensitive. Full
per-case outputs (R_j, posterior mean and sd, coverage, and grading labels for all
102 inversions) are archived (`p5_b7_twin_altseed.py`;
`output/p2/gate10/twin_altseed_results.csv`, `twin_altseed_summary.json`).

### S10.9 Grading statistics per analysis unit: R_j and I_j (companion to §4.2)

§3.1 defines the grading statistic R_j and reports the information measure I_j as a
complementary scale. Table S5 lists both quantities for every real-data analysis unit
(11 events × 3 parameters, anchor event included) under each error structure, so the
"reported alongside" commitment of §3.1 is discharged in one place. I_j is the
registered monotone transform of R_j, I_j = −½ ln(1 − R_j) (Eq. 1); values are
computed from the archived per-cell R_j (`xev_raw_v2.json`,
`matrixA_stats_v2.json`) and were verified against the stored per-cell information
values. Negative R_j (posterior variance exceeding the prior variance) occurs only
in n₁ cells of the low-information events and corresponds to negative I_j.

**Table S5.** Per-unit grading statistics: R_j / I_j (nats) per event × parameter ×
error structure. The grading threshold is R_j ≥ 0.5 (equivalently I_j ≥ 0.347 nats);
the auxiliary pre-registered criterion I_j ≥ 0.1 nats never binds independently
(§3.1). Bold-free presentation; boundary case ev09–n1 under E0 (R_j = 0.500) is
shown as computed.

| Unit | E0: R_j / I_j | E1: R_j / I_j | E2: R_j / I_j |
|---|---|---|---|
| ev00–n1 | 0.995 / 2.66 | 0.779 / 0.76 | 0.905 / 1.18 |
| ev00–n2 | 0.899 / 1.15 | 0.837 / 0.91 | 0.846 / 0.94 |
| ev00–n3 | 0.949 / 1.49 | 0.922 / 1.27 | 0.949 / 1.49 |
| ev01–n1 | -0.519 / -0.21 | 0.830 / 0.89 | 0.966 / 1.69 |
| ev01–n2 | 0.879 / 1.06 | 0.996 / 2.74 | 0.998 / 3.24 |
| ev01–n3 | 0.870 / 1.02 | 0.971 / 1.77 | 0.997 / 2.85 |
| ev02–n1 | -0.346 / -0.15 | -0.447 / -0.18 | 0.938 / 1.39 |
| ev02–n2 | 0.671 / 0.56 | 0.748 / 0.69 | 0.881 / 1.06 |
| ev02–n3 | 0.946 / 1.46 | 0.756 / 0.71 | 0.988 / 2.22 |
| ev03–n1 | -0.129 / -0.06 | 0.787 / 0.77 | 0.952 / 1.52 |
| ev03–n2 | 0.818 / 0.85 | 0.998 / 3.19 | 0.969 / 1.74 |
| ev03–n3 | 0.858 / 0.98 | 0.685 / 0.58 | 0.970 / 1.76 |
| ev04–n1 | 0.165 / 0.09 | 0.884 / 1.08 | 0.939 / 1.40 |
| ev04–n2 | 0.849 / 0.95 | 0.998 / 3.24 | 0.998 / 3.13 |
| ev04–n3 | 0.969 / 1.74 | 0.991 / 2.36 | 0.997 / 2.97 |
| ev05–n1 | 0.690 / 0.59 | 0.813 / 0.84 | 0.988 / 2.23 |
| ev05–n2 | 0.441 / 0.29 | 0.713 / 0.62 | 0.964 / 1.66 |
| ev05–n3 | 0.984 / 2.07 | 0.996 / 2.77 | 0.998 / 3.18 |
| ev06–n1 | -0.253 / -0.11 | 0.828 / 0.88 | 0.942 / 1.42 |
| ev06–n2 | 0.754 / 0.70 | 0.988 / 2.21 | 0.999 / 3.28 |
| ev06–n3 | 0.944 / 1.44 | 0.836 / 0.90 | 0.997 / 2.96 |
| ev07–n1 | 0.821 / 0.86 | 0.834 / 0.90 | 0.933 / 1.35 |
| ev07–n2 | 0.880 / 1.06 | 0.998 / 3.10 | 0.999 / 3.60 |
| ev07–n3 | 0.903 / 1.17 | 0.967 / 1.70 | 0.999 / 3.51 |
| ev08–n1 | 0.987 / 2.18 | 0.965 / 1.68 | 0.996 / 2.78 |
| ev08–n2 | 0.920 / 1.26 | 0.935 / 1.36 | 0.984 / 2.07 |
| ev08–n3 | 0.998 / 3.06 | 0.998 / 3.24 | 1.000 / 4.27 |
| ev09–n1 | 0.500 / 0.35 | 0.898 / 1.14 | 0.860 / 0.98 |
| ev09–n2 | 0.874 / 1.03 | 0.996 / 2.79 | 0.975 / 1.85 |
| ev09–n3 | 0.975 / 1.85 | 0.751 / 0.70 | 0.940 / 1.41 |
| ev10–n1 | 0.697 / 0.60 | 0.961 / 1.63 | 0.914 / 1.23 |
| ev10–n2 | 0.823 / 0.87 | 0.996 / 2.73 | 0.686 / 0.58 |
| ev10–n3 | 0.983 / 2.05 | 0.983 / 2.03 | 0.990 / 2.32 |

### S10.10 Datum-offset correction arm: placebo and discrimination arms (companion to §3.8 and §4.5)

The datum-offset correction arm of §3.8 is post hoc, so its interpretation is
supported by a chain of placebo and discrimination arms, all inference-layer
recomputations with zero new hydraulic simulations. All scripts and outputs are
archived (`p5_b8*.py`; `ems_archive/output/p2/gate10/datum_*.csv|json`).

**Grid-resolution check.** The correction arm was first evaluated on the archived
final grids of the original (uncorrected) arm. Because those grids were adapted to
the uncorrected posteriors — flat for E0 in the flip cells — they under-resolve the
corrected posteriors and overstate the residual drift (53.9% of the prior width).
Re-running the arm with freshly adapted grids under the registered pipeline
(`invert_real`; 165 inversions) reproduces the original arm's R_j to archived
precision (e.g. ev01–n₁ E0 R_j = −0.5185, 0.879, 0.8702 identical to the registered
values) and lowers the corrected arm's median drift to 39.0% of the prior width;
the fresh-grid value is used in §4.5 and Table 5. Under the fresh-grid correction
all 33 units pass (seven grading-label changes relative to the original arm: the
six flips plus ev02–n₁ under E1).

**Magnitude-matched placebo (station-shuffled offsets).** The offsets are shuffled
across stations within each event, preserving the marginal magnitude distribution
exactly and breaking the station pairing; ten draws on the archived grids (seeds
20261202 + ev_idx·100 + k) and three draws on fresh grids (seeds … + 50 + k). On
the archived grids the six flip cells pass in 85% of the sixty flip-cell draws
(per-cell pass fractions 0.6–1.0) and each draw changes five to seven grading
labels; the per-structure median R_j moves like the true correction (E0 0.870 →
0.979, E1 0.922 → 0.981, E2 0.970 → 0.978). The fresh-grid replication shows the
same pattern (fifteen of eighteen flip-cell draws pass; five to nine label changes
per draw). Because permuting the offsets preserves their mean, the placebo removes
approximately the network-level common-mode component rather than the
station-specific pairing: removing offsets of the right magnitude removes the
flips almost regardless of station assignment.

**Common-mode arm.** Subtracting the per-event median offset from every station
(`O − median(d)`) removes only the common-mode component. On fresh grids the arm
restores passes in 32 of 33 units — the single residual failure is ev05–n₂ under
E0 (R_j = 0.48) — while the median drift falls only from 68.3% to 64.2% of the
prior width. Comparison with the full correction (drift 39.0%) decomposes the
effect: the flip removal is carried by the common-mode component, and most of the
drift reduction by the station-specific components.

**Sign-flip arm.** Adding the offsets with reversed sign (`O + d_i`) doubles the
common-mode error. On fresh grids the median R_j falls for E0 (0.870 → 0.766) and
E1 (0.922 → 0.875) and is essentially unchanged for E2 (0.970 → 0.971), whose
explicit offset term b_i absorbs the injected shift. Failures appear in 14 of 33
units (19 all-pass), including all six original flip cells (E0 R_j −0.33 to
+0.18) and eight additional units concentrated in E0/E1; no E2 cell fails. The
grading response therefore tracks the sign and the common-mode content of the
injected offsets as the absorption account predicts, and the one structure with an
explicit offset mechanism is the one immune to the manipulation.

**Interpretation and limitations.** (i) The operative quantity for the grading
flips is the network-level common-mode offset component, not per-station pairing;
the manuscript's mechanism statement is refined accordingly (§4.5, §6). (ii) The
corrected arm raises R_j (E0 0.870 → 0.990 archived; consistent on fresh grids),
so a variance-sharpening contribution to the magnitude of the R_j change cannot be
excluded; the sign-flip response shows the effect is not a generic consequence of
manipulating additive structure, since a manipulation of the same magnitudes with
reversed sign lowers R_j. (iii) The placebo arms are limited (ten archived-grid
and three fresh-grid draws); their consistency across grid types, together with
the dedicated common-mode and sign-flip arms, is what supports the attribution.
(iv) All arms inherit the post hoc status of §3.8 and are read as mechanistic
sensitivity checks, not registered tests.

## Supplementary Note S11 — Control-arm tail percentiles and construction-sensitivity checks (companion to §4.3)

Corrected forcing arm (63 cells): median 0.88%, 90th percentile 9.3%, maximum 26.0%
of the prior width. Rainfall perturbation arm (54 cells): median 9.2%, 90th
percentile 26.5%, maximum 42.6%.

Emulator error map W localization: 95th percentile of cell sd ≤ 0.032 m for every
event. Anchor-event cluster bootstrap, flexible structures: with all stations retained,
E1–n₂ P(R_j ≥ 0.5) = 0.640 (500 resamples; the value quoted in §4.3); with boundary
clusters excluded, 0.628 (500 resamples). ev08 cross-structure drift: per-parameter
maxima of 0.7–2.3 posterior sd (1.1–18.6% of the prior width), all means interior to
the prior.

**Predictive variance decomposition provenance (companion to §4.4).** The
decomposition of the registered S = 500 LOEO posterior predictive sets and the
W-localization quantification above are produced by `p4_c2a_crps_decomp.py` and
`p3_ra7_w_floor.py`; outputs `crps_decomposition_summary.json` and
`w_floor_summary.json` under `output/p2/gate10/` in the archived repository.

**Construction-sensitivity checks (companion to §4.3).** Replacing the profile likelihood with full-grid marginalization over s² and τ (log-uniform weights; τ grid extended downwards to 0.005) changed no grading label across the 33 units, and boundary hits on the τ grid were absent (median mass 0.0%). Re-evaluating the six flipped units on a global 41³ grid without box shrinkage likewise changed no label (posterior mass outside the shrunken box ≤ 4.1%; posterior-mean shift ≤ 0.9% of the prior width). Varying the acceptance cut from R_j ≥ 0.5 to 0.45 or 0.55 leaves the flip count at 6 and 7 respectively, with all six registered flips present in both bands. A data-coverage check excludes the reduced-coverage event ev05 (17 of 30 stations) entirely: 5 of the remaining 30 units flip (the only lost flip being ev05–n₂'s own), and the median cross-structure drift is 66.2% of the prior width (90th percentile 96.3% vs 96.8% over all 33 units), so the sensitivity result is not driven by the least-covered event.

---


## Supplementary references

Works cited in this Supplementary Material that do not appear in the main
manuscript reference list.

Beven KJ (2006) A manifesto for the equifinality thesis. J Hydrol 320:18-36. https://doi.org/10.1016/j.jhydrol.2005.07.007

Beven KJ, Binley A (1992) The future of distributed models: model calibration and uncertainty prediction. Hydrol Process 6:279-298. https://doi.org/10.1002/hyp.3360060305

Bonanno E, Blöschl G, Klaus J (2022) Exploring tracer information in a small stream to improve parameter identifiability and enhance the process interpretation in transient storage models. Hydrol Earth Syst Sci 26:6003-6028. https://doi.org/10.5194/hess-26-6003-2022

Guilpart E, Espanmanesh V, Tilmant A, Anctil F (2021) Combining split-sample testing and hidden Markov modelling to assess the robustness of hydrological models. Hydrol Earth Syst Sci 25:4611-4629. https://doi.org/10.5194/hess-25-4611-2021

Hassan ZU, Su J, Wang D, Tang L, Hou Y, Huang W, Zhang J, Zhu Z (2026) Comparative evaluation of parallel optimization algorithms for urban drainage modeling using OSTRICH-SWMM. Front Water 8:1786203. https://doi.org/10.3389/frwa.2026.1786203

Huang Z, Zhao T (2022) Predictive performance of ensemble hydroclimatic forecasts: verification metrics, diagnostic plots and forecast attributes. WIREs Water 9:e1580. https://doi.org/10.1002/wat2.1580

Tanim AH, Smith-Lewis C, Downey AR, Imran J, Goharian E (2024) Bayes_Opt-SWMM: A Gaussian process-based Bayesian optimization tool for real-time flood modeling with SWMM. Environ Model Softw 179:106122. https://doi.org/10.1016/j.envsoft.2024.106122

ter Braak CJF, Vrugt JA (2008) Differential Evolution Markov Chain with snooker updater and fewer chains. Stat Comput 18:435-446. https://doi.org/10.1007/s11222-008-9104-9

Wu S, Tetzlaff D, Beven K, Soulsby C (2025) DREAM(LoAX): simultaneous calibration and diagnosis for tracer-aided ecohydrological models under the equifinality thesis. Water Resour Res 61:e2024WR038779. https://doi.org/10.1029/2024WR038779

Zhong B, Wang Z, Yang H, Xu H, Gao M, Liang Q (2023) Parameter optimization of SWMM model using integrated Morris and GLUE methods. Water 15:149. https://doi.org/10.3390/w15010149
