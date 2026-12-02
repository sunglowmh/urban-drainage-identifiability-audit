# Error-structure dependence of practical identifiability and the limited transfer of calibration gains to held-out events in urban drainage modeling

**Authors and affiliations**

Maohui Zheng a*, Junbing Liu b

a Shanghai Institute of Disaster Prevention and Relief, Tongji University, No. 1239 Siping Road, Shanghai 200092, China

b School of Civil Engineering, Newcastle University, Newcastle upon Tyne, NE1 7RU, United Kingdom

*Corresponding author. E-mail address: zmh@tongji.edu.cn (M. Zheng).

**Running title:** Error structure and identifiability

## Abstract

In urban drainage modeling, parameter identification is assessed under an assumed
observation error structure, yet that assumption is itself a modeling decision. We ask
whether identifiability conclusions and predictive skill survive changes to it. In a real
Storm Water Management Model (SWMM) network (30 water-level stations, 11 storm events), we audited three zoned conduit-roughness
parameters under three error structures, using twin-calibrated grading thresholds and a
pre-registered, leave-one-event-out continuous ranked probability score (CRPS) holdout.
Error-structure choice moved posterior means by a median of 68.3% of the prior width
— 22% on the two highest-information events, 78% on the remaining nine, against a
perturbation-control median of 9.2% — and flipped 6 of 33 grading outcomes. The flips
concentrated in low-information events and vanished after per-station datum-offset
correction; placebo, common-mode, and sign-flip arms attribute this removal to the
network-level common-mode offset component. Yet no holdout task met the pre-registered 5% skill threshold (a
non-detection established on a low-information event set: nine of 11 events),
and pooled posterior-minus-prior CRPS skill was slightly degraded (+0.0006 m, 95%
confidence interval [+0.0004, +0.0009]), with detectability confined to improvements above 0.29 mm.
Identifiability grading is therefore contingent on the error model, and contraction does
not certify predictive benefit, though non-detection is not equivalence. Calibration
remains the basis for usable posterior prediction; what these results delimit is the
marginal, detectable benefit of parameter learning on unseen events under the tested
threshold. Where grading-style identifiability evidence informs management
or regulatory decisions, the results argue for pairing it with an error-model
sensitivity check rather than resting decisions on a single-model verdict. Code, data, and
outputs are released as a frozen, pre-registered protocol designed for reuse on other
networks and model families.

**Keywords:** urban drainage modeling; practical identifiability; error
structure; Bayesian inference; predictive uncertainty; leave-one-event-out
validation; SWMM; twin experiments

## 1. Introduction

Urban drainage models support design, flood forecasting, and real-time control, and their
most influential free parameters (conduit and surface roughness) are inferred, not
measured, at network scale: calibration against water-level or flow observations supplies
them. Automatic calibration of SWMM-type models is standard practice and is increasingly
paired with scalable uncertainty quantification (Crowley and Harrington 2026; Tanim et al. 2024), yet reviews report
persistent subjectivity in parameterization and objective-function choice (Herrera et al. 2022). Calibration delivers a constrained parameter distribution, but three quantities
that practice tends to conflate are logically distinct: the degree of parameter constraint,
goodness of fit, and predictive skill on data not used in calibration. Posterior
contraction is routinely read as evidence that parameters have been "identified", but
identifiability is almost always evaluated under a single assumed error model, and whether
calibration-time diagnostics carry implications for out-of-sample prediction is rarely
tested explicitly (Beven 2025; Van de Broek and Six 2026). Auditing this chain end to end
is operationally feasible: decades of SWMM calibration practice (Barco et al. 2008),
sensor-placement methods for large sewer networks (Crowley et al. 2025), and surrogate-based
inference (Razavi et al. 2012) supply the required machinery.

The assumed error structure is part of the inference itself: the likelihood determines
how error is partitioned between parameters and noise. In
catchment hydrology, a formal-likelihood lineage has built this argument over three
decades, from Bayesian total error analysis (Kuczera and Parent 1998; Thyer et al. 2009)
through likelihoods for correlated, heteroscedastic residuals (Schoups and Vrugt 2010;
Evin et al. 2013, 2014; lineage reviewed in Supplementary Note S1, Supporting Information). In urban drainage, Del Giudice et al. (2013, 2015) are an explicit partial precedent: an autoregressive treatment of persistent bias yields markedly more reliable flow
predictions, and remaining bias redistributes between structural deficit and input
error as model complexity increases. Error-model choice matters there, but the
grading and holdout axes are not taken up (Supplementary Table S1 locates the
increments). Closest to our question, Cedillo et al. (2024) show that likelihood
choice alters calibration of effective channel roughness, but in a river reach
rather than an urban network, and without identifiability grading or holdout tests. The
question takes a specific form in drainage networks: roughness must be zoned
across large networks, single storms excite only part of a network, and dense water-level
sensing exhibits structured observation errors — serial persistence within each
station and station-specific datum offsets, and, potentially, cross-station
spatial correlation — that simple independent likelihoods ignore. The error
structures audited here cover the first two of these components, within-station serial
correlation and station offsets (§3.2); cross-station spatial covariance is part
of the motivation but not of the audited arms (§5.4).

These strands rarely meet: the urban-drainage studies above compare bias descriptions and
model complexities for predictive reliability, but none asks whether the assumed error
structure changes practical-identifiability grading, nor whether parameter-learning gains
transfer to held-out events. Evidence that added calibration constraints can degrade
predictive uncertainty (Pool et al. 2026) remains confined to catchment scale. To
our knowledge, no study of a real urban drainage network combines multiple error
structures within one model–data framework, reports whether the resulting grading changes,
and quantifies whether those changes carry predictive consequences under a pre-registered
holdout design with a fixed continuous ranked probability score (CRPS) criterion.

We address this gap with two research questions, posed to a real urban drainage network
under a pre-registered protocol:

> **RQ1.** Does the assumed error structure change posterior location and
> practical-identifiability grading for the same events and data?
>
> **RQ2.** Does grading, or parameter learning more broadly, transfer into
> out-of-sample predictive benefit on held-out events?

The design is a calibration-audit experiment on a pilot SWMM-type network: three zoned
Manning-roughness parameters, 11 storm events, an anchor event hosting the twin-experiment
grading thresholds, leave-one-event-out holdout, and rainfall-perturbation and
forcing-convention control arms; grading thresholds, holdout tasks and analysis code were
frozen before real-data analysis. The study contributes, first, error-structure sensitivity
as an explicit dimension of practical-identifiability grading; second, a separation of
grading from predictive evaluation in which, unlike the post hoc skill comparisons of
catchment-scale audits (Pool et al. 2026), the prediction target is fixed in advance as a
pre-registered CRPS threshold on held-out events with a quantified detection boundary;
and third, a mechanism finding: datum-offset
correction removes all six grading flips, with magnitude-matched placebo,
common-mode, and sign-flip arms attributing the removal to the network-level
common-mode offset component absorbed by flexible error structures (§4.5). The scope is deliberately
narrow: one city, one model structure, three parameters, 11 events. Throughout, "benefit"
means out-of-sample skill on held-out storm events.

## 2. Study system, data, and events

### 2.1 Study area, pilot network, and model boundary

The observations derive from the Blue Heart monitoring program (Sweetapple et al. 2026), a cooperating sewer observatory on the south coast of England (Eastbourne–Pevensey area; all spatial data in British National Grid, EPSG:27700). The telemetry index lists 497 sensors (398 sewer-level, Southern Water; 58 fluvial; 15 rain gauges; 15 highway gullies; 11 groundwater boreholes), with quality flags used in the observation screening (§2.2). Throughout, *water level* is the generic quantity of interest; *depth* denotes the observed water depth above the sensor datum, *stage* the modeled water surface at the same node, and the generic term is used where the distinction is immaterial.

The hydraulic model was built from the utility's GIS network export; the pilot subnetwork used throughout this study retains 2,274 circular conduits, 2,238 junctions, 15 real outfalls, 82 free pseudo-outfalls, 16 virtual confluence nodes, and 2,018 subcatchments totaling 4.50 km² (full asset inventory: Supplementary Note S2). Non-conduit assets (weirs, pumps, orifices, and river reaches) are excluded from the pilot model, and conduit lengths are computed from map geometry. Runoff is generated per subcatchment, with area-weighted Horton infiltration parameters, imperviousness aggregated from runoff coefficients, and slopes derived from an elevation surface (clipped to 0.5–10%); rainfall forcing is the 15-gauge areal-mean series at 15-min resolution. Routing uses the dynamic-wave solver with a 30-s step. The anchor event (§2.3) is simulated over a 38-h window that includes warm-up and recession buffer; on this run the flow-routing continuity error is 0.25% and the surface-runoff continuity error is −0.07%.

Roughness is parameterized in three spatial zones (§3.1), so the calibration vector is θ = (n₁, n₂, n₃) with one Manning coefficient per zone.

Thirty sewer-level stations were selected as candidate observation sites from the 102 active stations inside the pilot area, ranked primarily by quality-valid rate (flag-1 cells over total cells; selected range 0.991–1.000) and secondarily by record volume. 

Several processes are deliberately omitted; for each, we state the responses it can plausibly affect: (i) 13 pumping stations: wet-well storage is absorbed by free pseudo-outfalls, so drainage capacity at pumped sites is overestimated and pumped retention dynamics are absent; (ii) dry-weather flow: base levels in the foul system, and therefore low-flow water levels, are not represented; (iii) rainfall-derived infiltration into the sewer system: the groundwater-driven portion of the storm response is absent; (iv) in-line weirs, orifices, and river reaches: flow control and backwater effects at these assets are not simulated; and (v) sensor datum offsets: the physical zero of the observed depth series is not aligned to the model datum at the build stage, and their treatment is part of the observation screening. These choices are held fixed across all experiments in this paper; coordinate-reference-system verification, GIS repairs, and processing logs are provided in the archived repository. Fig. 1 maps the network, the 30 candidate stations, the station clusters used in the site holdout design (§3.5), and the boundary station.

![figures/figure1_study_area_network.png](figures/figure1_study_area_network.png){width="6.3in"}

**Fig. 1** Study area and pilot monitoring network (Eastbourne–Pevensey, south coast of England). Main panel: pilot SWMM network (2,274 conduits; British National Grid, EPSG:27700) and the 30 candidate sewer-level stations colored by effective monitoring cluster (six populated clusters, labels 1–5 and 7); the river-boundary station TV60998101 forms its own cluster (7, star) and enters the model as boundary forcing. Inset: study-area outline with the zoom extent. Basemap: simplified label-free vector rendering of OpenStreetMap data; © OpenStreetMap contributors (ODbL license). Map lines delineate study areas and do not necessarily depict accepted national boundaries.


### 2.2 Observation data and quality control

The analysis uses pressure-transducer water-level records from the 30 candidate stations of §2.1, aggregated to a common 15-minute time base aligned with the model routing step and the areal rainfall series; sewer records span June 2022 to May 2026 (rainfall telemetry from February 2024). All series enter the likelihood as within-event windows only; no data outside the event windows of §2.3 is used.

Stations enter an
event's likelihood only if they pass two pre-specified screening rules applied
per event: (i) a datum rule on the offset between observations and a deliberately uncalibrated baseline simulation of the pilot model (all three zone roughnesses at the build-stage value n = 0.013, with build-stage dry-weather-flow treatment), and (ii) a completeness rule on the number of valid 15-minute cells contributed within the event window. For the datum rule, the offset is the median observation-minus-baseline depth difference over the event window, and the root-mean-square error (RMSE) is computed after removing this offset. A station is excluded by the datum rule when the absolute offset exceeds 1.0 m or the de-biased RMSE exceeds 0.5 m; it is excluded for insufficient observations when fewer than 20 valid 15-minute cells remain in the event window. The screening targets datum misalignment and data gaps, not goodness of fit; the cut-offs are fixed constants of the analysis code, applied identically to every station and event before any likelihood was fitted (per-station outcomes: Supplementary Note S3). Applying these rules across the 11 events identifies three
stations excluded from every event: station 14 (offset −4.89 m, RMSE 2.09 m,
indicating a structural datum mismatch), station 17 (insufficient observations),
and station 20 (offset +0.60 m, RMSE 0.67 m). Station 20 lies closest to the screening boundary; re-inclusion audits are reported in Supplementary Note S4.
Beyond these fixed exclusions, per-event availability is 27–29 stations (Supplementary Note S3, Table S2). One event departs from this range: ev05 retains only 17 stations,
with 13 additional in-event exclusions for insufficient observations. ev05
results therefore arise from a low-coverage event; the 27–29-station range applies to the other
ten events. At the anchor event the 27 valid stations contribute 2,729 valid
observation cells, with a median lag-1 residual autocorrelation of 0.61 (used
for the φ calibration of §3.2). One boundary station (TV60998101) has zero
QC-valid cells, which makes the single-station leave-one-cluster-out arm
structurally unevaluable at the boundary (§3.5).

Event rainfall is the
areal mean of 15 rain gauges over the pilot area, computed per 15-minute bin.
A data-layer audit of the raw telemetry records found 8.8% off-grid timestamps
at one gauge and 782 duplicated 15-minute bins, deficiencies that cause the original aggregation pipeline to inflate event totals. A corrected aggregation was therefore defined:
per-station sums within each 15-minute bin, followed by a cross-station mean
subject to a minimum coverage requirement of 60% of gauges per bin; the correction is a pure re-aggregation of raw records, independent of the calibration targets. Window-total rainfall differences between the original and corrected pipelines, expressed as (original − corrected)/corrected, range from +0.57% to +16.67% across the seven affected events (the corrected series is smaller in every one); the remaining four events are bit-identical between pipelines (per-event values: Supplementary Note S3). Both aggregation variants are carried forward
as the forcing-convention arms defined in §3.4, with the original series
as the main-line convention; event segmentation (§2.3) uses the original series
throughout. The complete bin-level audit table is reproducible from the open
Blue Heart telemetry dataset using the archived aggregation pipeline.

All reported analyses use the same per-event QC-valid station sets: event grading, posterior inference, the leave-one-event-out holdout predictions (CRPS computed as the mean over the event’s valid cells), and the transfer matrix; the leave-one-cluster-out arm compares posterior and full-station predictions at the same stations within the same event. Outside these pre-defined designs, no analysis adds, drops, or reweights stations.

### 2.3 Event library and event inclusion

Rainfall events are segmented from the 15-gauge areal
mean series (February 2024 – May 2026) using rules fixed before any analysis:
wet periods are defined by areal rainfall ≥ 2.0 mm, and consecutive periods are merged when the intervening dry gap does not exceed 6 hours, yielding 133 candidate events. Two successive restrictions define the analysis pool: a depth threshold of ≥ 5 mm, giving 82 events; and availability within the common
window (30 June 2025 – 30 April 2026) in which all five telemetry types are
simultaneously covered, giving 38 events. This coverage requirement is an inclusion condition for the pool, not part of the likelihood (Table 1).

**Table 1. Event screening pipeline.**

| Stage | Rule | Events remaining |
|---|---|---|
| S0 Segmentation | areal rain ≥ 2.0 mm; dry-gap merge ≤ 6 h | 133 |
| S1 Main-analysis subset | event depth ≥ 5 mm | 82 |
| S2 Common window | five telemetry types covered 2025-06-30 → 2026-04-30 | 38 |
| S3 Anchor | largest in-window event (2025-10-22, 38.35 mm) | 1 (ev00) |
| S4 Stratified selection | T × GW strata, deterministic rule (below) | 10 (ev01–ev10) |
| Final event set | ev00 + ev01–ev10 | 11 |

The anchor event ev00 (2025-10-22; 38.35 mm; peak 1-h intensity 9.2 mm/h) is the pre-registered calibration anchor, retained from the pilot stage without re-running. The remaining ten events are drawn from the 38-event
pool by a deterministic stratified rule (no random sampling): the pool is
crossed by peak 1-h intensity tercile and antecedent groundwater class, with a
fixed allocation of 1/2/2/1/2/2 events across the six strata
(T1-Low/T1-High/T2-Low/T2-High/T3-Low/T3-High); within each stratum the rule
prefers events near the stratum-median depth and enforces temporal
dispersion (selected events more than 14 days apart). The ten events are a purposive stratified draw; results describe this selected set without frequency weighting (Supplementary Note S3). Pool strata are seasonally unbalanced (T1-Low holds 1 event, T3-High 4), so the strata serve selection and reporting only; the analysis uses the continuous covariates. Table 2 lists the event set.

**Table 2. The 11-event set (manifest values; Depth and Peak 1-h are areal means over the 15-gauge network).**

| Event | Stratum | Depth (mm) | Peak 1-h (mm/h) | GW pct | Window (h) |
|---|---|---|---|---|---|
| ev00 (anchor) | — | 38.35 | 9.20 | 0.37 | 14.0 |
| ev01 | T1-Low | 7.85 | 1.94 | 0.21 | 21.5 |
| ev02 | T1-High | 8.07 | 2.33 | 0.75 | 17.0 |
| ev03 | T1-High | 6.99 | 2.37 | 0.57 | 17.75 |
| ev04 | T2-Low | 8.05 | 2.89 | 0.42 | 18.5 |
| ev05 | T2-Low | 7.77 | 3.72 | 0.34 | 14.75 |
| ev06 | T2-High | 7.97 | 3.25 | 0.84 | 20.75 |
| ev07 | T3-Low | 18.55 | 5.20 | 0.27 | 24.75 |
| ev08 | T3-Low | 19.02 | 8.91 | 0.24 | 24.25 |
| ev09 | T3-High | 22.20 | 4.27 | 0.75 | 20.0 |
| ev10 | T3-High | 22.90 | 5.91 | 0.60 | 25.0 |

*Peak 1-h is the maximum clock-hour sum of the 15-min areal-mean series within
the event window; GW pct is the 7-day antecedent groundwater percentile at
event start (daily borehole series); Window (h) is the rainfall-detection
window from the event segmentation (simulation windows add a 3-h lead-in and a 9-h
recession buffer). Stratification cut-offs: Supplementary Note S3.*

ev00 hosts anchor-stage reanalysis, error-map W construction, station-subset diagnostics, and the forcing comparison arms; it did not enter threshold selection, which was frozen from twin-experiment evidence alone (§3.3). ev00 enters the leave-one-event-out design like every other event (§3.5), and the remaining ten enter calibration, holdout prediction, and classification on an equal footing.

A cross-event posterior stage re-runs 240 verification simulations (24 frozen off-design points per event under its own forcing) to form each event's error map W (§3.2); the anchor reuses its registered 24-run map, and no verification run enters GP training or preprocessing estimation (§3.1).

Each event carries a prior-predictive information index J_e: the 90th percentile, over active stations (peak prior cross-parameter spread exceeding 1 mm), of the per-station maximum-over-time cross-parameter standard deviation of simulated stage, divided by the registered effective noise scale σ_eff = 0.050 m (median per-station residual scale of the anchor event; §3.3). J_e is computable from the 90 Latin-hypercube runs before any posterior is formed; registered values span 10.66 (ev00), 7.68 (ev08), and 0.31–3.18 for the remaining nine events, and J_e entered neither event selection nor grading. Recomputation under the corrected rainfall aggregation (§2.2) swaps the top two events (ev00: 10.66 → 3.44; ev08: 7.68 → 7.19, now first), so the ordering is not robust to the forcing correction (full list and recomputation table: Supplementary Note S3).

## 3. Methods

### 3.1 Model parameters, priors, and practical identifiability definitions

All experiments use a SWMM 5.2.4 model of the pilot subnetwork (2,274 conduits plus 16 dummy outfall links, 4.50 km²) with dynamic-wave routing (30 s routing step), driven from Python through PySWMM 2.2.0 (Tryby et al. 2024). The calibration vector θ = (n₁, n₂, n₃) comprises three Manning roughness coefficients, one per spatial zone: conduits are ordered by midpoint easting (EPSG:27700) and split at the 33.3rd and 66.7th percentiles, which yields three zones of approximately equal conduit count, and every conduit in zone *j* is assigned the roughness n_j. The zoning tracks the network's west-to-east hydraulic gradient (invert elevations 6.4/2.2/1.5 m by zone; 1,419 east- vs 816 west-flowing links; mean topologic distance to the nearest outfall decreasing from 21 to 8), and n₁, n₂, and n₃ are referred to as the upstream-, central-, and downstream-zone parameters throughout. All remaining model inputs are held at baseline values (§2.1). This low-dimensional parameterization is what makes the audit exhaustive: every posterior is evaluated on dense grids over the full prior box, which is exactly the regime where error-structure sensitivity, not search capacity, is the binding constraint. Manning roughness is also the coefficient most commonly adjusted in drainage calibration practice, so the three-coordinate vector is the natural first target for an audit meant to speak to routine calibration use rather than to research-grade parameterizations.

Each n_j carries an independent uniform prior on [0.009, 0.022], spanning the physically plausible roughness range for the conduit materials present in the network. The prior width Δ = 0.013 is the common denominator for all effect sizes reported in this paper (§3.6). For every event, the simulated depth series at the monitoring nodes are emulated by a Gaussian-process (GP) surrogate trained on the same 90-point Latin hypercube design over the prior cube, re-simulated under that event's forcing; per-station series are standardized, compressed by PCA (99.9% of variance retained), and each component emulated by a Matérn 5/2 GP with fixed hyperparameters (values: Supplementary Note S2). The standardization and PCA parameters are estimated from the 90 training simulations alone; the 24 validation runs (§3.2) enter neither GP training nor preprocessing estimation.

Posteriors are evaluated on deterministic grids over the prior box, giving direct access to normalized posterior weights and capturing non-Gaussian posterior features. Inference starts from a 21³ regular grid spanning the prior and refines adaptively for up to four levels of 21 points per dimension with endpoints included (9,261 nodes per level). At each level, grid weights are proportional to exp(ℓ(θ) − max ℓ), with ℓ the profile log-likelihood of §3.2 (s², and τ² under E2, profiled at each θ); the result is a profile-based quasi-posterior, and "posterior" is used throughout as narrative shorthand, with credible intervals understood as profile-based. Refinement stops when the posterior standard deviation of every parameter is at least twice the local grid spacing; otherwise each dimension is shrunk around the weighted posterior mean (half-width max(3 sd, 5 grid spacings), clipped to the prior support) and the grid rebuilt; the stop rule was pre-specified. Posterior moments and the diagnostics below are computed from the final grid weights. Because the grid is confined to the prior support, posterior means are physically feasible by construction; boundary accumulation is monitored separately. A post hoc MCMC cross-check of the grid machinery (a differential-evolution sampler in the DREAM family, ten chains, on three representative event–structure cases including a boundary-piled posterior; Supplementary Note S10.8) reproduced the grid posterior means within 0.18 posterior standard deviations and the grading statistics R_j within 0.045, with every grading label unchanged, indicating that adaptive grid refinement does not distort the reported quantities.

For parameter *j* under a given error structure (§3.2), practical identifiability is graded from two complementary quantities:

$$R_j = 1 - \frac{\mathrm{Var}(\theta_j \mid y)}{\mathrm{Var}(\theta_j)}, \qquad I_j = \tfrac{1}{2}\,\ln\!\frac{\mathrm{Var}(\theta_j)}{\mathrm{Var}(\theta_j \mid y)}, \tag{1}$$

where Var(θ_j) = Δ²/12 is the variance of the uniform prior. R_j is the fractional posterior variance reduction, and I_j is a Gaussian entropy-reduction measure in nats (half the log prior-to-posterior variance ratio); not a Kullback–Leibler divergence. Parameter *j* is graded practically identifiable for a given event if R_j ≥ 0.5; I_j is reported alongside as a complementary scale (relative contraction versus information in nats; per-unit values for all 33 real-data units: Supplementary Note S10.9, Table S5). The pre-registered protocol also stated an auxiliary criterion, I_j ≥ 0.1 nats; because I_j = −½ ln(1 − R_j) is a strictly monotone transform of R_j, this auxiliary criterion can never bind independently of the primary one (R_j ≥ 0.5 corresponds to I_j ≥ 0.347 nats); it is retained for registration fidelity and is not applied as a separate test. Grading is applied to every event-specific posterior and to the pooled posteriors of the leave-one-event-out design (§3.5); the resulting (event × parameter × error structure) triples are the units of the cross-model comparison.

The grading threshold was fixed before any real-data analysis and frozen after the twin calibration of §3.3 (with its registered auxiliary transform, I_j = −½ ln(1 − R_j)), with pre-registered threshold-sensitivity checks (±0.1 on each threshold) accompanying the grading results; the epistemic status of the resulting labels is stated with the twin evidence (§3.3). Practical identifiability is thereby a property of the joint (data, monitoring design, assumed error structure) triple rather than of the parameter alone. Throughout, continuous quantities (R_j, I_j, posterior moments) and discrete pass/fail labels are kept distinct: magnitudes are read from the metrics, labels provide the fixed discretization for cross-model and cross-event comparison.

### 3.2 Error structures and the treatment of input error

For station *i* and time step *t*, the residual is e_ti(θ) = y_ti − ŷ_ti(θ), where ŷ is the GP emulator of §3.1 and y the observed depth. The likelihood separates three error sources. *(i) Emulator error*, the discrepancy between the GP reconstruction and the full SWMM simulation, is quantified independently of the calibration data and enters as an event-specific, θ-independent variance floor W_ti (in the spirit of the model-discrepancy term of Kennedy and O'Hagan 2001, but estimated from validation simulations outside the joint inference). *(ii) Residual error*, observation error plus structural error of the process model, is represented by a homoscedastic variance s², optionally with temporal correlation and station-level systematic offsets. *(iii) Input (forcing) error* is deliberately excluded from the likelihood and addressed by a separate forcing-contrast design (§3.4), so that its influence on grading is measured explicitly. This decomposition is a modeling convention, not a claim of mutual exclusivity: unstructured structural error can in principle be absorbed by either W or s², and W is quantified first so that the emulator contribution is not inflated by process error.

The emulator error map W is constructed per event from a frozen set of 24 validation points in θ-space, disjoint from the 90-point training design (pre-registered). Each point is re-simulated with the full SWMM model under that event's forcing, and W_ti is the mean squared GP-reconstruction difference averaged over the 24 runs, per (station, time) cell. W is a conservative local error floor: root-mean-square typically below 2 mm, reaching 0.1–0.2 m at flood-peak cells of the largest events, where emulator bias concentrates.

All three error structures assume zero-mean Gaussian residuals with cell variance Var(e_ti) = s² + W_ti and per-station covariance

$$\mathrm{Cov}(e_{ti},\,e_{t'i}) = \sqrt{(s^2+W_{ti})(s^2+W_{t'i})}\;\rho_i(|t-t'|) \;+\; \mathbb{1}_{E2}\,\tau^2, \tag{2}$$

where ρ_i(h) = 𝟏[h=0] for E0, i.e. temporal independence (the naive reference common in drainage calibration practice, whose neglect of systematic error is a known weakness; Del Giudice et al. 2013). For E1, ρ_i(h) = φ_i^h, a station-specific lag-1 autocorrelation. E2 extends E1 with an event-persistent station offset b_i ~ N(0, τ²), time-invariant within each event likelihood, not shared across events, and independent across stations, representing systematic sensor or datum bias. E1 and E2 follow the formal-likelihood lineage for correlated and offset-affected residuals (Schoups and Vrugt 2010; Del Giudice et al. 2013). Residuals at different stations are independent under all three structures; Table 3 summarizes the components. The E2 bias is marginalized analytically (rank-one Sherman–Morrison update), the AR(1) precision is tridiagonal, and all three likelihoods are cheap on dense θ-grids; exhaustive grid evaluation replaces MCMC samplers such as DREAM, avoiding sampler tuning, burn-in and convergence diagnostics.

**Table 3.** Error-structure definitions. All structures share Var(e_ti) = s² + W_ti; entries mark which dependence structures are added.

| Component | Treatment | E0 | E1 | E2 |
|---|---|---|---|---|
| Emulator error (per cell) | W_ti fixed, θ-independent | ✓ | ✓ | ✓ |
| Unstructured residual variance | s², profiled per θ | ✓ | ✓ | ✓ |
| Temporal correlation | AR(1), φ_i fixed per event | — | ✓ | ✓ |
| Station systematic offset | b_i ~ N(0, τ²), τ profiled | — | — | ✓ |

Nuisance parameters are handled by profile likelihood: for each θ, s² is maximized over an eight-point geometric grid spanning four orders of magnitude, and for E2 the profile is joint over (s², τ) on a five-point τ grid (grid values and anchoring rule: Supplementary Note S2). The autocorrelations φ_i are estimated once per event as the lag-1 autocorrelation of residuals against the design-mean simulation (clipping and fallback rules: Supplementary Note S2) and held fixed, which by design sidesteps the anti-conservative interactions of jointly inferred heteroscedasticity and autocorrelation documented by Evin et al. (2013, 2014). Because W and φ are shared across E0/E1/E2 wherever applicable, the three-structure contrast isolates the correlation and bias assumptions (the object of RQ1) from nuisance-estimation differences. Likelihoods are evaluated on valid observation cells only (quality control, §2.2).

### 3.3 Twin experiments and threshold diagnostics

Before any real-data inference was accepted, the entire grading machinery (GP emulator, error map W, likelihoods, grid posteriors, grading rules) was validated on synthetic twins built on the anchor event's forcing and monitoring geometry. Five truth vectors span the prior box, and two structural-mismatch scenarios impose a generation–inversion discrepancy at the central truth, with noise injected under E2 so that degradation is attributable to structural mismatch rather than noise-model mis-specification. Observation noise is drawn once per (truth run, seed): a single innovation field and station-bias vector from which the three error structures are derived as exact nestings, with noise parameters from the anchor event's real residuals, so cross-structure comparisons are paired rather than confounded by Monte-Carlo noise (full construction: Supplementary Note S5). This yields 7 SWMM truth runs, 68 synthetic datasets, and 204 posterior evaluations (68 × 3), each inverted with exactly the machinery of §3.2, including per-case re-estimation of φ from the synthetic residuals; after the pre-registered seed expansion the counts are 270 acceptance-matrix cells and 294 total (breakdown: Supplementary Note S5).

Acceptance is judged on the diagonal cells (generation = inversion; 3 structures × 3 parameters = 9 cells) by the coverage of the central 95% profile-based credible interval (§3.1) for the true parameter, using the deployed procedure: a cell passes if its Wilson 95% interval for the coverage probability intersects [0.80, 1.00], fails if that interval's upper bound falls below 0.70 (systematic anti-conservatism), and otherwise occupies a pre-registered MARGINAL gray zone (sample expansion or downgraded wording). With the base design (four seeds), one cell was MARGINAL, triggering the pre-registered expansion to ten seeds (90 additional posteriors, diagonal only), which brings each acceptance cell to n = 50. The expanded verdict is seven PASS, two MARGINAL, and no FAIL; the two MARGINAL cells are E1–n₂ (coverage 0.680, CI [0.542, 0.792]) and E2–n₁ (0.640, CI [0.501, 0.759]), both anti-conservative (point coverage < 0.80 and CI upper bound < 0.80); under the more flexible error structures, posterior credible intervals for one parameter run too narrow, so grading carries an elevated false-positive risk there. A secondary pre-registered check confirmed that, under E2-generated data inverted with E2, station biases are recovered without degrading parameter coverage, guarding against bias absorption masking wrong parameter contraction. Cell-by-cell results, the descriptive mis-specification-direction findings (under-parameterized inversion degrades anti-conservatively, over-parameterized conservatively), and their implications are reported in Table 4.

The grading thresholds of §3.1 were frozen after this acceptance, under pre-registered rules and before any real-data posterior was computed. One dependency conditions this chain: twin acceptance itself is conditioned on anchor-event data (noise parameters and monitoring geometry derive from the anchor's residuals), so the chain separates real-data posteriors from threshold calibration but not from the anchor event. The epistemic status of the twin evidence is therefore deliberately narrow: a limited-sample calibration diagnostic (binomial Monte-Carlo standard error ≈ ±0.10 at these sample sizes) supporting the claim that the grading machinery is calibrated well enough for diagnostic use, *not* a certified coverage guarantee; all grading labels in Sections 4–5 inherit both the anchor dependency and this status.

A supplementary high-excitation replication (Supplementary Note S6) repeats the full twin pipeline (the same 90-run emulator design, noise injection, 24-point validation, and frozen thresholds) with the anchor rainfall scaled by a factor of 2.5 (peak 15-min intensity 7.1 mm; event total 96 mm), adding 121 SWMM runs.

The pre-registered gate proved its function in practice: it caught one emulator grid-unit mismatch that had left first-round posteriors near-flat, before any affected result was used. The first-round twin and real-data posteriors were discarded and archived, the reconstruction fixed and verified, and the full sequence re-run (root-cause detail and audit trail: Supplementary Note S5).

### 3.4 Forcing aggregation and rainfall-perturbation contrasts

Because forcing error is excluded from the likelihood (§3.2), its influence is measured by two pre-registered contrasts. The telemetry audit of §2.2 (off-grid timestamps; 782 duplicated bins) motivates a re-aggregation of the areal rainfall. The corrected forcing averages, within each 15-min bin, the per-gauge bin sums over gauges with at least 60% bin coverage:

$$R_t^{\mathrm{corr}} = \frac{1}{|S_t|}\sum_{i \in S_t} \sum_{b \subseteq t} P_{ib}, \qquad S_t = \{i : \text{coverage}_i \geq 0.60\}, \tag{3}$$

a purely data-layer operation whose estimation uses no model output and no water-level target. Corrected window-total depths differ from the original forcing on seven of 11 events (+0.57% to +16.67%; +7.69% at the anchor), and are bit-identical on the remaining four, for which corrected and original forcings are deterministically equivalent and runs are shared. The original arm (reused runs) and the corrected arm (90 training + 24 validation points re-simulated on the seven affected events, with PCA-GP and W maps rebuilt identically) thus differ only in this aggregation rule.

The perturbation arm quantifies how strongly parameter inference responds to rainfall multiplicative error. Perturbation magnitudes are calibrated by a leave-one-gauge-out (LOO) re-aggregation of the gauge data itself, purely observational evidence: dropping each gauge shifts event-total areal depths by up to 7.69%, the same order as the audited correction at the anchor. Six perturbation realizations are drawn as fixed values in a stratified design (two distribution families × three fixed realizations each, not randomly sampled; realization values, family specification, and construction: Supplementary Note S7), with signs balanced across the two families in aggregate but not within each. The 7.69% bound is an audit-calibrated perturbation envelope, not a probabilistic rainfall-error model. Perturbations are event-constant multipliers applied to the corrected series and shared across events within a realization (paired design). Two levels of evaluation are used: full posterior re-inversion under all six realizations at the anchor (90 runs × 6), and an event-level linearized propagation across all 11 events (propagation rule, Jacobian and covariance construction, and fidelity check: Supplementary Note S7; registered comparison set: Supplementary Note S3). For every realization and parameter, the confusion table cross-tabulates sign(ε) against the sign of the posterior shift, quantifying how rainfall bias propagates into parameter bias.

Both contrasts are auxiliary sensitivity analyses; grading under both arms uses the frozen thresholds of §3.1.

### 3.5 Holdout prediction design

The third evidence axis evaluates whether posterior inferences translate into predictive skill that calibration could not have borrowed from the scored data: two complementary holdout designs (event, station) plus a cross-event transfer analysis. All three operate on the existing simulation ensemble and require no new SWMM simulations: holdout is enforced purely at the inference and prediction layers.

#### Event holdout (leave-one-event-out calibration)

For each event *e* (n = 11), the calibration likelihood pools the profile log-likelihoods
of the remaining ten events, Σ ll(θ | y_c), each evaluated with its own emulator, error
map W, and φ (§3.2–§3.3); the grid refinement of §3.1 is applied to the pooled
surface. The held-out event contributes nothing to calibration: its GP emulator and W map are pure model components containing no observations of that event. All inference uses
the original forcing aggregation (§3.4, raw arm), matching the grading evidence; the corrected arm is not carried into holdout prediction (registered decision, §2.2; the two arms' grading comparison is reported in §4.3). Each (event × error structure) combination yields one pooled inversion:
33 in total.

#### Predictive distributions

Two leakage-prevention rules apply (construction details and rationale: Supplementary Note S8): s²(θ) and τ(θ) are transferred from the calibration events rather than profiled against held-out data (held-out profiling retained only as a sensitivity check, §4.4), and the prediction profiling grid is wider than the inversion grid, so the profile argmax cannot truncate at a grid boundary. Because s², τ, φ, and W enter prior and posterior predictions under the same rules, any CRPS difference is attributable to the θ update alone.

#### Verification metrics

The primary criterion is the event-level CRPS improvement rate,
(CRPS_prior − CRPS_post)/CRPS_prior, computed as a mean over valid space–time cells
(the same QC mask as §3.2). The 5% threshold was fixed before any holdout computation: it corresponds to ≥ 3–5 mm on the observed event CRPS scale (0.054–0.104 m), well above the scoring pipeline's Monte-Carlo sampling error, and was chosen as the smallest operationally meaningful improvement for flood-forecast use; no observed result entered this choice. Secondary metrics follow the pre-registered verification set: empirical CRPS (sample-based form; Gneiting and Raftery 2007; Hersbach 2000); coverage and mean width of the central 50% and 90% intervals; probability integral transform (PIT) values (rank statistic with ½ correction); signed peak-magnitude and peak-timing errors (15-min steps); and the Brier score of threshold exceedance at each station's observed within-event 90th percentile. Paired
differences and their uncertainty use the event as the sampling unit (§3.6).

#### Station holdout and cross-event transfer

Spatial generalization is tested by leave-one-cluster-out (LOCO) calibration: the stations of one monitoring cluster are removed from the likelihood, the remaining stations calibrate, and the excluded stations are scored. The frozen station clustering populates six clusters (construction and label bookkeeping: Supplementary Note S8). The six populated clusters × 11 events × 3 structures give 198 inversions; GP,
W, and φ are unchanged (φ is a station attribute), and for E2 the excluded stations'
offsets are propagated from the prior, since no calibration information about them
remains. The spatial transfer cost is the CRPS difference, at the same stations and
events, between predictions from the full-network posterior (33 inversions, reused
across analyses) and from the LOCO posterior. Finally, a transfer matrix scores, for
every ordered pair of distinct events (c → e), predictions of e from the full-network
posterior calibrated on c alone (330 predictions, sampling cost only); its diagonal
corresponds to the single-event in-sample reference. Together these designs separate
three questions that a single holdout cannot: whether calibration helps beyond the events it saw (leave-one-event-out, LOEO), beyond the stations it saw (leave-one-cluster-out, LOCO), and beyond the specific event it was tuned to (transfer).

All stochastic and discretization choices are fixed and archived across every arm (nuisance grids, GP hyperparameters, sampling and bootstrap seeds; Supplementary Note S2).

### 3.6 Effect sizes and uncertainty estimation

*Parameter-effect conventions.* Parameter-effect reporting needs an explicit scale choice: posterior standard deviations can become very small under informative likelihoods, and posterior-sd multiples then grow mechanically as posteriors shrink, independent of any physical change. We therefore report parameter differences on three levels. The
primary measure expresses each effect as a fraction of the prior width
(Δ = 0.022 − 0.009 = 0.013), which is fixed by design and identical across parameters
and error structures. The secondary measure is the absolute difference in units of
the roughness coefficient. Posterior-sd multiples are retained only as a diagnostic and never used as primary evidence. Under these conventions, the cross-structure dispersion of posterior means is computed for each of the 33 event–parameter units as the range of the three posterior means across E0/E1/E2 divided by Δ; the same statistic is also evaluated on the pooled posteriors of the leave-one-event-out holdout design (§3.5). The two summaries describe different posterior families (11 event-specific posteriors per structure versus one pooled inversion per structure) and are both retained because the holdout design underpins the prediction analysis (values in §4.2); because the compared designs differ in coverage, the metric orders tested sources within this study rather than providing a general decomposition.

Predictive skill is reported as the paired
CRPS change, CRPS_post − CRPS_prior, per event and error structure; *positive values
mean the posterior predicts worse than the prior*. The improvement rate
(CRPS_prior − CRPS_post)/CRPS_prior is used only for the pre-registered 5% threshold
test (§3.5).

The sampling unit for predictive comparisons is the
event. Uncertainty intervals for mean paired CRPS changes use a cluster bootstrap
over events (B = 10,000, seed 20261111) that resamples whole events, recomputing the pooled mean within each resample and preserving the within-event pairing across error structures; per-structure summaries use the same
design with n = 11 events. Two caveats bind all such intervals. First, 11 events provide few resampling units: the intervals quantify uncertainty about these events and
this monitoring configuration, not about a broader population of events. Second, events are not fully independent: they share stations, emulator design, and catchment state, so the bootstrap treats exchangeability as an approximation, and Wilcoxon
signed-rank tests on event-level differences inherit the same limitation. A pair-level bootstrap variant resampling the 33 pairs individually is reported in the archived repository for comparison.

No equivalence margins were pre-registered. We therefore do not
perform or claim equivalence tests. Where a confidence interval includes zero we report exactly that: the data do not detect an effect at the pre-registered threshold, and, where relevant, we state the bound the interval places on the effect (e.g., the
largest improvement compatible with the data). Absence of a detected effect is never
rephrased as demonstrated absence.

The drift statistic used by the classification rule
(§3.7) is the cross-structure range of posterior means divided by the largest of the
three posterior standard deviations, with drift declared when this ratio reaches one.
The drift statistic is a registered decision variable for the taxonomy (§3.7), not a physical effect size; results labeled by it are always accompanied by the prior-width fractions above.

### 3.7 The C1–C4 classification rule

The four-way taxonomy (C1–C4) aggregates the three evidence axes of this section into
a single label per analysis unit. It aggregates the three evidence axes into a single label per analysis unit; the underlying measures are always reported alongside, so the labels standardize how units are counted and compared without replacing the continuous evidence. The
analysis unit is one parameter *j* in one event *e*, judged jointly across the three
error structures (33 units). Three registered inputs feed the rule: the grading
outcome per structure (§3.1 thresholds), the cross-structure drift statistic (§3.6,
diagnostic status), and the event-level holdout prediction improvement (§3.5, median
across the three structures, with per-structure values reported alongside).

Evaluation is strictly sequential: the class is determined first, then a C2 unit
receives exactly one sub-label, with grading non-unanimity taking precedence over
drift. The full C1–C4 rule table, including the enumeration check that every
combination of (grading pattern × drift × prediction outcome) maps to exactly one
label, is given in Supplementary Note S9 (Table S3). In the text, the substantive structure is
the C2 tri-partition: grading flip (pass/fail depends on the error structure),
drift-dominated (grading unanimous but posterior location drifts by ≥ 1 posterior
standard deviation of the widest structure across the three structures; §3.6), and grading-stable, prediction-deficient (grading
passes everywhere yet the holdout improvement falls below the pre-registered 5%
threshold). Each sub-label rests on a declared posterior family: grading status on
the full-station calibration posterior of each structure against the twin-calibrated
thresholds, drift on the three full-calibration posteriors, and prediction on the LOEO holdout posteriors.

Two conventions need emphasis. First, C2 is a generalized conditional class: by
construction it collects every unit that passes grading in at least one structure
without meeting all C1 conditions, so the sub-label distribution — not the class
count — is the informative summary. Second, the grading-stable, prediction-deficient sub-label anticipates a combination the original taxonomy did not name; the pre-registered handling, fixed before any unit was classified, keeps such units inside C2 under an explicit sub-label, avoiding both a fifth class and re-labeling to fit a preferred category (name mapping: Supplementary Note S9).

The rule was applied mechanically: no unit was re-classified after inspection, and an
independent re-implementation of the rule table reproduced all 33 labels without
discrepancy.

### 3.8 Datum-offset correction arm

A final arm tests whether station-level datum offsets alone can account for the
cross-structure grading differences of §4.2. The arm was added during review response
rather than pre-registered, so its results (§4.5) are read as a mechanistic
sensitivity check rather than a registered test. For each station *i* and event *e*,
the datum offset is

$$d_i = \operatorname*{median}_{t \in \mathrm{QC}(i)}\left(y_{ti} - \bar{y}^{\mathrm{base}}_{ti}\right), \tag{4}$$

the median, over QC-valid cells (at least 20 valid cells required; QC mask of §2.2),
of the observed depth minus the corresponding cell of the baseline run mean
$\bar{y}^{\mathrm{base}}$ — the per-cell mean of the 90-point training simulations of
§3.1 — so the offset is defined without any calibrated parameter. The correction arm
replaces the observations with $y'_{ti} = y_{ti} - d_i$ and repeats the inversions on
the archived final grids of §3.1, with s² re-anchored by the same profiling rule, φ
held at its original per-event values, and the QC mask unchanged, so the datum factor
is isolated from nuisance re-estimation; a companion re-run with freshly adapted
grids under the registered pipeline serves as a grid-resolution check. No new
hydraulic simulation is required in either variant. Because removing *any* per-station
constant changes the residual scale, the arm is accompanied by a magnitude-matched
placebo — the offsets shuffled across stations within each event, preserving their
marginal magnitude distribution exactly while breaking the station pairing (ten
draws, fixed seeds) — and by two companion arms that sharpen the reading: a
common-mode arm that subtracts the per-event median offset from every station, and a
sign-flip arm that adds the offsets with reversed sign (all variants and seeds in
Supplementary Note S10.10). Companion flow-regime stratification and an analytic
cross-check against E2's offset posterior are reported in Supplementary Note
S10.3.

## 4. Results

### 4.1 Twin-experiment calibration diagnostics

Fig. 2 and Table 4 report the acceptance matrix of §3.3: per structure and parameter, the fraction of twin posterior 95% intervals containing the truth, its Wilson 95% interval, the MCSE, and the status under the pre-registered rule. All cells are based on n = 50 runs per cell (5 truth triplets × 10 innovation seeds); the seven-PASS/two-MARGINAL/no-FAIL verdict includes two MARGINAL cells (E1–n₂, E2–n₁), both of which lie below the nominal 0.95 coverage. The E1–n₁ cell passes at coverage 0.760 because its Wilson CI intersects the pre-registered [0.80, 1.00] tolerance band. The MARGINAL intervals (width ≈ 0.25) are of the same order as their distance to 0.80, so their status is not settled at this sample size.

![figures/figure2_twin_acceptance.png](figures/figure2_twin_acceptance.png){width="6.3in"}

**Fig. 2** Twin-experiment acceptance of the frozen grading thresholds: coverage of the central 95% posterior credible interval for the true parameter in the nine diagonal acceptance cells (generation = inversion; n = 50 runs per cell; hits/n annotated). Error bars are Wilson 95% confidence intervals. A cell passes if its CI intersects [0.80, 1.00] (green dashed) and fails if its upper bound falls below 0.70 (red dotted); dash-dot line marks the nominal 0.95. Seven cells pass (blue); two are MARGINAL (orange; E1–n₂ and E2–n₁), both anti-conservative.


**Table 4.** Twin acceptance matrix: 95% central posterior interval coverage of the
generating truth (n = 50 runs per cell). Status rule: PASS = Wilson CI intersects
[0.80, 1.00]; FAIL = upper bound < 0.70; MARGINAL otherwise.

| Structure | Parameter | Hits/n | Coverage | Wilson 95% CI | MCSE | Status |
|---|---|---|---|---|---|---|
| E0 | n₁ | 46/50 | 0.920 | [0.812, 0.968] | 0.038 | PASS |
| E0 | n₂ | 44/50 | 0.880 | [0.762, 0.944] | 0.046 | PASS |
| E0 | n₃ | 49/50 | 0.980 | [0.895, 0.996] | 0.020 | PASS |
| E1 | n₁ | 38/50 | 0.760 | [0.626, 0.857] | 0.060 | PASS |
| E1 | n₂ | 34/50 | 0.680 | [0.542, 0.792] | 0.066 | MARGINAL |
| E1 | n₃ | 48/50 | 0.960 | [0.865, 0.989] | 0.028 | PASS |
| E2 | n₁ | 32/50 | 0.640 | [0.501, 0.759] | 0.068 | MARGINAL |
| E2 | n₂ | 36/50 | 0.720 | [0.583, 0.825] | 0.063 | PASS |
| E2 | n₃ | 48/50 | 0.960 | [0.865, 0.989] | 0.028 | PASS |

At the initial sample size (n = 20 runs per diagonal cell) the same rule returned eight PASS and one MARGINAL; the pre-registered expansion to ten seeds moved E1–n₂ from PASS to MARGINAL (0.75 → 0.680) and left E2–n₁ MARGINAL (0.60 → 0.640), with no cell changing to FAIL; the acceptance decision and the frozen thresholds are based on the expanded matrix (full expansion history, off-diagonal coverage, mismatch-scenario detail, and the R_j distribution audit: Supplementary Note S5). Two post hoc checks address the composition of these cells (Supplementary Note S10.5). A by-truth cluster bootstrap (resampling the 5 truth triplets, B = 20,000) leaves no cell worse than its Wilson verdict (E2–n₁ passes under the cluster interval [0.44, 0.84]; E1–n₂ remains MARGINAL), so the reported seven-PASS/two-MARGINAL pattern is the conservative reading. And a variance-matched E0 arm, regenerating all 50 runs with white noise scaled by the same depth-dependent variance profile as E1/E2, reproduces the E0 coverage row (46/44/46 against 46/44/49 hits; all PASS), so E0's acceptance does not rest on a variance advantage of its generation arm.

For E2 (the only structure with an explicit offset term), the pre-registered check recovers the sign-and-magnitude of the true per-station offsets within 2 posterior sd for 91.5% of 540 station–case pairs (0.935 on the registered central-truth t₅ subset; construction detail: Supplementary Note S5). Executed at the initial n = 20 stage and not re-run after the expansion, it is reported at its registered basis as a supplementary diagnostic. The threshold freeze followed the acceptance decision and preceded any real-data computation; the C1–C4 labels therefore carry the diagnostic status stated in §3.3.

### 4.2 Error-structure sensitivity of real-data posteriors and gradings

This section reports how posterior positions, grading labels, and parameter rankings respond to the choice among E0, E1, and E2. The three levels are complementary diagnostics computed from *the same posterior ensemble* (11 events × 3 structures × 3 parameters).

For each (event, parameter) cell we measure the
cross-structure drift as the range of the three posterior means, and express it as a
fraction of the prior width (0.013 per parameter). Across the 33 cells, the median
absolute drift is 0.0089, i.e. 68.3% of the prior width (per-parameter medians 53.3%,
93.4%, and 86.8% for n₁, n₂, n₃; 90th percentile 96.8%,
maximum 98.1%); in posterior-sd multiples (denominator: the largest of the three
structures' posterior sd) the median is 4.2 and the maximum 26.7.
Two patterns organize these shifts. First, in the small events (ev01–ev06) the shifted means pile at the prior bounds: E1 at the upper bound (0.0216–0.0219), E2 at the lower bound (0.0091–0.0097); only ev08 (and ev00 for its E1–E2 pair) shows posterior means internally consistent across structures (drift 0.7–2.3 posterior sd, the smallest in the event set; Supplementary Note S11) and interior to the prior. Second,
the pattern persists when posteriors are tightened: under the LOEO holdout
calibration of §3.5 the same cross-structure drift has median 0.0069 (53.2% of the
prior width, maximum 99.4%; per parameter: n₁ 53.2%, n₂ 97.7%, n₃ 24.3%), while
its sd-multiple expression rises to a median of 10.3 (maximum 25.0), an inflation caused by the compressed posterior sd, not by
larger physical differences (Fig. 3b). The n₃ LOEO share is reported as unexplained heterogeneity: it is
consistent with pooled posteriors contracting toward common values while the
boundary-piled E1/E2 posteriors for n₃ leave little room for cross-structure
displacement, but no decomposition was registered to separate the two.

![figures/figure3_heatmap_drift.png](figures/figure3_heatmap_drift.png){width="6.3in"}

**Fig. 3** Error-structure sensitivity of parameter grading and posterior location. (a) Grading statistic R_j (fractional posterior variance reduction, Eq. 1) per event × parameter × error structure; red frames mark cells below the frozen threshold R_j = 0.5. (b) Cross-structure drift of the posterior mean (max − min across E0/E1/E2) as a percentage of the prior width: baseline calibration (blue circles; pooled median 68.3%, dashed line) and leave-one-event-out calibration (gray diamonds; pooled median 53.2%, dotted line). Open circles on the baseline series mark the six grading flips (red) and the three grading-stable, prediction-deficient units (purple, "fragile grading").


Under the frozen twin-calibrated thresholds (§3.3), the
event-level grading (all three parameters graded identifiable, R_j ≥ 0.5) is met by 5/11 events under E0,
10/11 under E1, and 11/11 under E2. At the cell level (11 events × 3 parameters),
27/33 cells pass under all three structures and 6/33 cells flip (Fig. 3a). All six flips
are E0-fail with at least one flexible structure passing (in five cells both E1 and
E2 pass; in one cell, ev02–n₁, only E2); no cell fails under E1 or E2 without also
failing under E0. Five flips involve n₁ (one n₂, in ev05); no n₃ cell flips. A boundary-mass audit addresses one mechanical explanation: posterior mass at either prior bound never reached 0.5 (maximum 0.32 across the 33 cells), ruling out pile-up at the bounds as an explanation. The drift is, however, strongly event-information dependent: on the two highest-information events (ev00, ev08) the median drift is 22% of the prior width, against 78% for the remaining nine; the pooled 68.3% is driven by the low-information stratum, and the flips (all in ev01–ev06) lie entirely within it.

The high-excitation twin replication (§3.3; Supplementary Note S6) separates excitation level from error structure directly: with the anchor forcing scaled by 2.5 and every other design element unchanged, all 30 diagonal grading cells identify all three parameters under all three structures (diagonal rate 1.00, against 0.86–1.00 at the registered forcing on matched seeds), and none of the 102 case-by-parameter cells changes its grading across structures. In the same runs, the structural-mismatch scenarios (m1, m2) lose their Rⱼ-degradation signature (all mismatched-inversion Rⱼ ≥ 0.98, versus −0.17 to 0.998 at the registered forcing), indicating that a strong forcing can mask structural error in ranking-based diagnostics. The cross-structure disagreement observed on the real events is thus confined to the low-information regime: present at anchor-level excitation, absent when excitation is raised. Read jointly, the replication is double-edged evidence: the same design that
removes cross-structure disagreement also blinds ranking-based diagnostics to
structural error, so grading stability under strong forcing is not evidence of
diagnostic validity.

We rank the three parameters by R_j
within each event and compare structures: the Kendall τ between per-event rankings
(median over 11 events) is 1.00 for E1–E2 and 0.33 for both E0–E1 and E0–E2. The
corresponding identifiable sets (R_j ≥ 0.5, pooled over the 33 cells; Jaccard
index, designated the primary aggregation convention) are 0.97 (E1–E2), 0.84 (E0–E1), and 0.82 (E0–E2); per-event-mean aggregation preserves this ordering. The flexible structures
thus agree with each other both in which parameters are identified and in their
relative ranking, while E0 disagrees with both.

Three construction- and coverage-sensitivity checks bound artifact explanations of the grading labels: replacing the profile likelihood with full-grid marginalization over s² and τ (no box shrinkage), moving the acceptance cut from R_j ≥ 0.5 to 0.45 or 0.55, and excluding the least-covered event ev05 each leaves the six registered flips present, with the flip count within 6–7 and median cross-structure drift 66.2% of the prior width under ev05 exclusion (full detail and per-unit tables: Supplementary Note S11). A fourth check addresses the likelihood's emulator-error floor W (§3.2), which could in principle create a floor effect by down-weighting observations: capping W at its per-event median or removing it entirely changes no grading label at the anchor or ev08, and every R_j is unchanged or increases (Supplementary Note S10.2), so observation down-weighting does not manufacture the sensitivities above. A fifth check, also post hoc, addresses the excitation regime of the thresholds themselves: repeating the full twin at half the anchor forcing (post hoc; Supplementary Note S10.7) leaves E0's diagonal grading intact (identification rate 1.00 for all three parameters) but drops the flexible structures' diagonal rates to 0.60–0.90 (E1) and 0.20/0.00/0.20 (E2), with cross-structure disagreement rising to 46 of 90 truth-case cells (against 0 of 102 at 2.5× excitation, Supplementary Note S6). The frozen thresholds are therefore excitation-transportable for the independent structure but not for the flexible ones, and cross-structure grading disagreement in the low-information regime — including the six registered flips — carries a threshold-regime component on top of the error-structure signal; the threshold-free posterior displacements (68.3%) are unaffected.

Together, these checks describe one coherent pattern: positions shift, a minority of grading labels flip, and rankings reorder; the implications for grading labels as evidence are assessed in §5.

### 4.3 Forcing-convention and perturbation controls: bounding the error-structure sensitivity

§4.2 quantified how strongly posterior positions respond to error structure. This section sets that sensitivity against two other disturbances the same pipeline was subjected to, a corrected rainfall aggregation (7 events) and synthetic rainfall perturbations (6 realizations at the anchor event), using the same effect-size metric throughout: absolute posterior-mean shift as a fraction of the prior width (0.013). The three arms differ in event coverage (11 vs 7 vs one anchor event) and in the nature of the disturbance, so the ordering below is a descriptive comparison of magnitudes within this pipeline (Table 5, last row).

*Corrected forcing arm.* Re-aggregating the areal rainfall (§2.3) and re-running
the affected inversions shifts posterior means by a median of 0.9% of the prior
width (63 cells = 7 events × 3 structures × 3 parameters, relative to the
original-arm posteriors; tail percentiles in Supplementary Note S11). The
grading labels are nearly unaffected: one change across the corrected arm, at the anchor event under E1, where n₂ falls from R_j = 0.84 to 0.25 and E1's passing parameters drop from three to two.

*Rainfall perturbation arm.* Six synthetic rainfall perturbations at the anchor
event (§3.4) shift posterior means by a median of 9.2% of the prior width relative
to the unperturbed baseline (54 cells = 6 realizations × 3 structures × 3
parameters). The grading response is
sign-dependent for the flexible structures (exploratory: sign split 3/3,
Fisher exact *p* ≈ 0.10): E1 passes the grading rule in the three
positive-ε realizations and fails in all three negative-ε ones; E2 fails in one
realization and passes in the other five; E0 passes in all six. In the strongest negative perturbation (ε = −0.077), the E1 grading statistic for n₁ and n₂ collapses to 0.06 and −0.14, whereas E0 remains within 0.89–1.00 across all six realizations (registered perturbation-arm
response).

On the common prior-width metric, the median posterior
position shift is 68.3% for the error-structure axis (§4.2), 9.2% for the
perturbation axis, and 0.9% for the forcing-convention axis (Supplementary Note S11). The ordering is unchanged under the earlier sd-normalized metric; we report the prior-width metric because posterior sd is itself structure-dependent.

Following the registered
evidence-separation rule (§3.6), the E0-related observations are three distinct diagnostics, not a single verdict: (i) *sampling stability*: in
the anchor-event cluster bootstrap, P(R_j ≥ 0.5) = 1.0 for all three E0 parameters
(150 resamples as registered; the corresponding flexible-structure values
are 0.64 for E1–n₂ at 500 resamples and 0.66 for E2–n₂ at 150 resamples); (ii) *twin calibration*: E0's
three parameters all PASS the coverage criterion of §4.1 (0.920/0.880/0.980);
(iii) *grading disagreement*: E0
fails in all six grading-flip cells of §4.2 while E1/E2 pass.

### 4.4 Holdout prediction consequences (RQ2 main result)

*Leave-one-event-out (LOEO) prediction.* Under the LOEO design (§3.5), none of the
33 held-out comparisons (11 events × 3 error structures) reached the pre-registered
5% CRPS-improvement threshold. The median improvement rate (prior − posterior CRPS,
relative to prior) was −0.2% for E0, −0.5% for E1, and −2.1% for E2 (negative values
indicate worse posterior than prior performance; per-structure positive counts,
maxima, and worst cases: Supplementary Note S10.6). On the event CRPS scale of §3.5, the cross-structure spread of posterior CRPS within each event (relative to the event’s prior CRPS) was 0.86–8.17% with a median of 2.9%. No decomposition of this scale was performed; it is reported descriptively. The 5% criterion was rarely attainable at this excitation even in the positive control below (5 of 30 twin diagonal units), so the per-task pass counts carry little design power; the inferential weight of the holdout result rests on the pooled paired comparison that follows.

The pooled event-level paired CRPS change
(posterior − prior; positive = degradation, §3.6) averaged +0.0006 m across all 33 comparisons, with a 95% event-cluster bootstrap interval of [+0.0004, +0.0008] m (resampling unit = event, 11 clusters, within-event model pairing preserved; B = 10,000, seed 20261111). The paired difference carries Monte-Carlo sampling error from posterior predictive sampling (S = 500): 20 independent repeats of the full scoring gave a pooled standard error of 8.5 × 10⁻⁵ m (per structure 4.0 × 10⁻⁵, 3.9 × 10⁻⁵, 2.6 × 10⁻⁴ m, widest for E2); combined with the bootstrap standard error, the total 95% interval is [+0.0004, +0.0009] m, which continues to exclude zero. Predictive residuals were drawn with independent seeds rather than common random numbers, avoiding artificial variance reduction at the cost of this larger error. A common-random-number variant that shares the standardized residual fields between the posterior and prior predictive draws reproduces the pooled change almost exactly (+0.000675 against +0.000677 m) with 10–20-fold smaller per-unit Monte-Carlo standard errors, and shows degradation in 29 of 33 units (Supplementary Note S10.4): the pooled change, and the E2 change in particular, is systematic rather than sampling noise.
The interval excludes zero, ruling out a pooled mean improvement, while remaining consistent with pooled degradations between 0.4 and 0.9 mm; it does not preclude improvements for individual events or structures, which are reported separately below. A retrospective power calculation on the same 11 events (post hoc, not pre-registered) bounds what the design could detect about the *pooled mean*: the minimum detectable effect is MDE₈₀ = (z₀.₉₇₅ + z₀.₈₀) · SE ≈ 0.29 mm at 80% power (two-sided α = 0.05; SE value and step-by-step derivation: Supplementary Note S10.4), a boundary that applies to the pooled mean only, with no per-event power statement implied. This boundary is an order of magnitude below the registered 5% criterion (3–5 mm on the observed CRPS scale). The design would have been sensitive to any pooled improvement that mattered for the registered claim, and what remains undetected is confined to pooled effects below the 0.29-mm boundary. By structure, the mean change was +0.0002 m [−0.00002, +0.0005] for E0
(an interval crossing zero; Wilcoxon signed-rank *p* = 0.12 on n = 11 events),
+0.0004 m [+0.0001, +0.0008] for E1 (*p* = 0.019), and +0.0012 m [+0.0005, +0.0019]
for E2 (*p* = 0.007); Holm-corrected (the ordered p-values multiplied by 3, 2, and 1 from smallest to largest), the values are 0.12 (E0), 0.038 (E1), and 0.021 (E2), so E1 and E2 remain significantly degraded and E0 does not (the §3.6 caveats bind these intervals). A pair-level bootstrap variant ([+0.0003, +0.0009] m; archived repository) reflects the non-independent pairing unit rather than stronger evidence. Fig. 4 shows the event-level paired differences under the unified sign
convention.


![figures/figure4_loeo_paired.png](figures/figure4_loeo_paired.png){width="6.3in"}

**Fig. 4** Leave-one-event-out (LOEO) prediction consequences. (a) Event-level paired CRPS change (posterior − prior; positive = degradation) for all 33 held-out event × structure comparisons; none reached the pre-registered 5% improvement threshold. (b) Per-structure and pooled means; error bars are 95% event-cluster bootstrap intervals (11 clusters, B = 10,000, seed 20261111). Intervals are as reported in §4.4.

*Positive control.* The 5% criterion is a detection threshold, so the null result is informative only if the pipeline can detect improvements of that size when parameter information is genuinely present. Running the identical prior-versus-posterior scoring on the registered twin with synthetic observations (5 truth triplets × 3 generation structures × 2 innovation seeds; Supplementary Note S10.1) shows both regimes. At anchor forcing, the median within-event CRPS improvement is 3.1% and only 5 of 30 diagonal units reach 5%, compatible with the real events' in-sample improvements (median 0.2%, maximum 3.8%): even with identifiable parameters, the threshold is rarely attainable at this excitation. Under 2.5× forcing, the same pipeline detects the improvement (median 7.8%; 18 of 30 diagonal units; the three informative truth triplets 18 of 18), while the prior-center truth remains near zero (median 0.5%) as an embedded negative control. The 0/33 held-out result therefore reflects the information content of the observed events, not insensitivity of the scoring pipeline. Nor is the conclusion an artifact of where the 5% line was drawn: the largest single held-out improvement across all 33 tasks is 1.7% (ev08, E2), so no task would meet even a 2% threshold, and none reaches the twin anchor median of 3.1% cited above; only a threshold below 1.7% would begin to register isolated passes.

*Site holdout (LOCO).* Within the evaluable sewer clusters we did not observe a clear CRPS holdout penalty: full-network minus LOCO posterior CRPS ranged from −0.0029 to −0.0017 m across clusters 1–5 (per-cluster standard deviations 0.0022–0.0046 m; 33 event × structure pairs per cluster), not distinguishable from zero. Negative values mean the full-network posterior predicted slightly better at the excluded stations (expected, since its likelihood includes them), so this comparison quantifies how much the excluded stations add to their own cluster; the generalization reading is the LOCO posterior against its own prior, where per-cluster posterior-vs-prior changes ranged from +0.1% to −2.3% with no consistent improvement: a held-out cluster’s own stations add little beyond what the remaining network already provides. The boundary station (cluster 7) remained
structurally non-evaluable (zero QC-valid cells; §2.2), so the three-layer design degraded to the sewer-cluster layer and the all-site
aggregate, as registered. In the station-dropout ladder (15- and 5-station configurations; Supplementary Note S8), no systematic grading or prediction benefit was observed under the
tested configurations.

*Single-event transfer.* Across the 330 off-diagonal cells of the
calibration-event → prediction-event transfer matrix (11 × 11, per structure), the
median CRPS improvement was −1.0% (E0 −0.7%, E1 −0.9%, E2 −1.4%); 8 of the 330 cells
(2.4%) reached the 5% threshold and 93 of 330 (28.2%) showed any positive
improvement. Single-event
calibration therefore provided no systematic transfer benefit for any structure.

E2 achieved the highest mean 90%
coverage among the three structures (0.888, against 0.859 for E0 and 0.838 for E1;
nominal 0.90) while showing the largest median LOEO degradation (−2.1%) and the
widest 90% predictive intervals (mean width 0.484 m, against 0.371 m for E0 and
0.324 m for E1). Coverage near nominal does not by itself indicate a better-calibrated error model: wider intervals purchase coverage at the cost of sharpness, and the CRPS variance decomposition quantifies that trade-off. The registered self-profile sensitivity check (§3.5), which profiles s² against the held-out data, worsens the median improvement under E1/E2 (up to −8.6%), supporting the median transfer rule. The registered secondary verification metrics for the same 33 held-out predictions (Brier scores for threshold exceedance, peak magnitude and timing errors, and coverage/PIT diagnostics) are assembled in Supplementary Note S10.6 and show the same pattern: near-prior CRPS and near-nominal coverage under E2, accompanied by visibly wider intervals.

*Predictive variance decomposition (post hoc).* A post hoc decomposition of the registered S = 500 LOEO posterior predictive sets locates the scale that the holdout criterion must move: the error-model floor (s² plus W) accounts for essentially all of the predictive variance under E0 and E1 (floor share ≈ 1.01 of the total; the GP-mean spread contributes below 0.1%), while under E2 the share falls to 0.15 — the persistent-offset term dominates. PIT histograms of the same predictions are close to uniform (RMS deviation from uniformity 0.046–0.051 across structures; full secondary metrics: Supplementary Note S10.6). The emulator-error map W is highly localized — below 0.006 m at the median cell for every event (95th percentile of cell sd ≤ 0.032 m), with cells above 0.05 m confined to four events (≤ 3.5% of all cells; Supplementary Note S11) — down-weighting peak-region observations precisely where parameter information concentrates, a candidate contributor to the non-detection whose share was not separated (§5.5).

The joint coding of these prediction outcomes with the grading results of §4.2 is reported in §4.6; scope limits are collected in Table 5 and §5.4.

### 4.5 Datum-offset correction arm

A note on terms: *datum offsets* below are the observed per-station offsets computed here; *station offsets* denote the modeled likelihood term *b_i* of E2 (§3.2); *additive offset* is used generically for a per-station shift. The two quantities are distinct, and their empirical correspondence is examined at the end of this section.

The correction arm of §3.8 removes per-station median observation-minus-baseline offsets (0.008–0.044 m; largest absolute offsets 0.28–0.42 m per event; all within the 1 m QC threshold, §2.2) and repeats the inversions. All six flips disappear: all 33 cells pass under all three structures (previously E0 27, E1 32, E2 33), and the median drift falls from 68.3% to 39.0% of the prior width in the fresh-grid re-run under the registered pipeline (the archived-grid value is 53.9%, inflated because those grids were adapted to the flat uncorrected posteriors; the same re-run reproduces the original arm's R_j to archived precision; Supplementary Note S10.10). Mechanistically, the flexible structures (E1 through the noise floor, E2 additionally through the offset term *b_i*) absorb station-level offsets that E0 cannot, and the absorbed offsets surface as different roughness posteriors and grading labels; correction restores unanimous passes under E0 as well, and the flip direction mirrors the twin acceptance matrix (the anti-conservative MARGINAL cells of §3.3 lie where the flexible structures gain their passes). Three qualifications bound the attribution. First, the removed offsets bundle sensor datum error with any station-level structural or boundary bias, so additive adjustments are sufficient to remove the flips without being their unique cause. Second, E1 has no explicit offset term and can still absorb a time-invariant bias through its residual low-frequency component and AR(1) variance inflation. Third — the mechanical concern that a post hoc arm could manufacture passes by shrinking the residual variance the likelihood must absorb — under the correction arm the median R_j in fact rises for E0 (0.870 → 0.990 on the archived grids; 32 of 33 cells increase) and E1 (0.922 → 0.982; 33 of 33) and falls slightly for E2 (0.970 → 0.964; 27 of 33 decrease), so the R_j movements alone do not exclude a variance-sharpening contribution. The magnitude-matched placebo of §3.8 supplies the discrimination. Under the placebo the six flip cells pass in 85% of ten archived-grid draws (five to seven grading-label changes per draw; a three-draw fresh-grid replication shows fifteen of eighteen flip-cell draws pass), so removing offsets of the right magnitude removes the flips almost regardless of which station each offset is assigned to. Because shuffling preserves the mean offset, the quantity the placebo removes is the network-level common-mode component rather than the station pairing; a dedicated common-mode arm confirms this, restoring passes in 32 of 33 units (ev05–n₂ remains failed) while leaving the median drift nearly unchanged (68.3% → 64.2%), whereas the full correction lowers it to 39.0%. The flip removal is therefore carried by the common-mode component, and most of the drift reduction by the station-specific components. Conversely, a sign-flip arm that adds the offsets with reversed sign — doubling the common-mode error — moves grading in the opposite direction: median R_j falls for E0 (0.870 → 0.766) and E1 (0.922 → 0.875), failures appear in 14 of 33 units including all six flips, and E2, whose explicit offset term *b_i* absorbs the injected shift, is essentially unchanged (median R_j 0.970 → 0.971). The grading response thus tracks the sign and the common-mode content of the injected offsets as the absorption account predicts, and the one structure with an explicit offset mechanism is the one immune to the manipulation; a variance-sharpening contribution to the magnitude of the R_j change cannot be excluded (above), but the sign-flip response shows the effect is not a generic consequence of manipulating additive structure (Supplementary Note S10.10). Two further checks support the additive-offset reading (Supplementary Note S10.3): the removed offsets are essentially flow-independent within events (median |high-flow − low-flow offset| 0.28–0.76 cm against median |offset| 3.7–7.2 cm), and the per-station offsets recovered analytically from E2's offset posterior match the datum offsets closely (Spearman ρ = 0.83 at the anchor and 0.98 at ev08; median absolute difference 0.6–1.0 cm). Residual offsets of this size survive standard screening yet are decision-relevant for grading audits (§5.3).

### 4.6 Synthesis and C1–C4 classification outcome

Sections 4.2–4.5 answer the two registered research questions: error structure materially moves posteriors and flips a minority of grading labels while the prediction criterion is nowhere met (§4.2, §4.4), with the error-structure axis the largest of the three tested disturbances on the shared prior-width metric (§4.3). Applying the pre-registered decision rules (§3.7 and
Supplementary Note S9)
to all 33 (event × parameter) units yielded C2 (conditionally identifiable) for all
33 units; no unit was coded C1, C3, or C4. Because the pre-registered taxonomy has no class for "grading passed under all structures but prediction threshold not met", units were partitioned within C2 by the pre-declared sub-label mechanism, without re-labeling the taxonomy; the sub-label distribution is the primary reported outcome:

- Grading-stable, drift ≥1σ (24 units): grading passed under all three structures, but the
  cross-structure posterior-mean drift was ≥1σ.
- Grading flip (6 units): grading was not concordant across structures (ev01–n₁, ev02–n₁, ev03–n₁, ev04–n₁, ev05–n₂, ev06–n₁).
- Grading-stable, prediction-deficient (3 units): grading passed under all
  structures and drift <1σ (unrounded values 0.97, 0.73, and 0.78σ for ev05–n₁,
  ev08–n₁, and ev08–n₃; ev05–n₁ lies within 0.03σ of the 1σ boundary, so its
  sub-label is boundary-sensitive), yet the LOEO prediction threshold was not met. This
  sub-label records that grading was satisfied while the prediction criterion was not; it does not indicate predictive equivalence or grading instability (the "fragile grading" units of Fig. 3; sub-label name mapping: Supplementary Note S9).

The category-level coding assigned all 33 units to C2 (11 per parameter), so discrimination resided entirely in the sub-labels: two of the three prediction-deficient units involve n₁ (the third is ev08–n₃), and n₃ had no grading flips.

Table 5
summarizes the parameter-drift, grading-flip, LOEO, LOCO, and transfer outcomes
together with their main scope limits; the full seven-axis flip matrix (99 rows)
is provided in the archived repository.

**Table 5.** Synthesis of main results across evidence axes (the pre-registration
fixed rules, thresholds and designs; values computed from the final frozen analysis).

| Dimension | Result | Value |
|---|---|---|
| Parameter drift (primary effect size) | Cross-structure posterior-mean drift / prior width | Median 68.3% (n₁ 53.3% / n₂ 93.4% / n₃ 86.8%; p90 96.8%, max 98.1%) |
| Grading | Concordance of the composite grading criterion across structures | 27/33 passed under all structures; 6/33 flips (5 failed under E0 only, 1 (ev02–n₁) passed under E2 only; none involve n₃; one flip lies in the low-coverage event ev05, and 5/30 flips remain after ev05 exclusion, Supplementary Note S11) |
| Datum-offset correction arm (post hoc sensitivity, §3.8) | Grading and drift after removing per-station median offsets | 33/33 pass under all structures (flips 6 → 0); median drift 39.0% of prior width (fresh-grid re-run; placebo/common-mode/sign-flip arms attribute flip removal to the network-level common-mode component, S10.10); offset medians 0.008–0.044 m, all within QC threshold |
| Parameter ranking | Kendall τ (E1–E2 / E0–E1, E0–E2) | 1.00 vs 0.33 |
| Descriptive magnitude ordering | Unified prior-width metric (descriptive comparison of tested perturbation magnitudes) | Error structure 68.3% > rainfall perturbation 9.2% > forcing convention 0.9% |
| LOEO prediction | ≥5% threshold met / paired difference (event-cluster bootstrap + Monte-Carlo) | 0/33; +0.0006 m [+0.0004, +0.0009] total 95% (E0 interval crosses zero; E1/E2 positive) |
| LOCO | Full-station minus LOCO posterior CRPS (clusters 1–5) | −0.0029 to −0.0017 m (per-cluster sd 0.0022–0.0046 m; negative = full-network better, expected as its likelihood includes the held-out stations; cluster 7 structurally non-evaluable) |
| Transfer matrix | Median improvement over 330 off-diagonal pairs | −1.0% (≥5% threshold in 8/330 cells; any positive improvement in 93/330) |
| Final classification | C1–C4 with sub-labels | C2 33/33; grading-stable drift ≥1σ 24 / grading flip 6 / grading-stable, prediction-deficient 3 |
| Principal scope limits | Range restriction | 11 events, single model structure, 3 parameters, water-level observations, single pilot network; no post hoc equivalence testing |

All coded evidence derives from one posterior set per design arm under the scope limits of Table 5 (last row); the joint pattern (grading sensitivity without a corresponding prediction gain) is the empirical basis for the Discussion.

## 5. Discussion

### 5.1 Principal findings in context

The audit yields one clearly detected effect (grading sensitivity to the error
structure) and one pre-registered criterion clearly not met (the 5% LOEO
improvement threshold, alongside a small pooled degradation); two
questions it was not designed to close are predictive equivalence (§3.6) and the effect of complementary observation sources.

The practical reading is that two commonly conflated quantities came apart in
the same model–data framework: posterior contraction and grading showed that
the data constrain the parameters under each assumed error structure, while
pre-registered out-of-sample
skill did not follow. The grading side has a mechanism supported at the data-adjustment level (absorption of station-level additive
offsets, §4.5), while why predictive gains fail to follow is narrowed to four candidate explanations (§5.2). The cross-structure displacement (§4.2) gives the premise of the Introduction its quantified form: because the likelihood partitions residuals between parameters and error, changing the partition changes both what the posterior states and what its grading certifies; identifiability is read here as a property of the model–error–data configuration as a whole. The results establish that the separation is observable in a real pilot network, under frozen decision rules. The quantitative ordering of §4.3, measured against the shared prior width, is the audit's first contribution: the reviewed literature establishes that likelihood structure matters, but offers no urban-drainage-scale counterpart to this three-axis magnitude comparison.

Against the three literature strands of the Introduction, the agreement is partial; the additions are specific. The
posterior-location result parallels the finding that likelihood structure
alters effective roughness calibration in a river hydraulics setting
(Cedillo et al. 2024), and is consistent with large-sample evidence that
non-white, heteroscedastic residuals are widespread (Lombardo et al. 2025); our design adds an urban drainage instance in which the
consequence is quantified against a shared prior width. The grading-versus-prediction divergence parallels catchment-scale reports that
additional calibration effort or constraints do not reliably purchase predictive improvement (Pool et al. 2026; Beven 2025; Van de Broek and Six 2026), with the difference that our prediction target is a pre-registered
CRPS threshold on held-out events, not a post hoc skill metric.

Two observations were not anticipated. First, the error-structure axis produced
larger shifts than both the rainfall-perturbation axis (9.2%) and the
forcing-convention axis (0.9%); this ordering is a descriptive comparison (§4.3). It nonetheless differs, within the ranges tested, from the emphasis on rainfall-input error as the dominant systematic source in urban flood modeling (Bárdossy and Anwar 2023). The contrast partly reflects design: the perturbation envelope was calibrated to the leave-one-gauge-out spread of the gauge network (event-total errors at most 7.7%, §3.4), so the ordering covers rainfall errors of that scale only. Second, grading flips clustered in one parameter; whether this
reflects the upstream zone's shorter residence times (its conduits are
hydraulically steeper, median conduit invert slope 11.5 versus 5.4–5.6 mm/m)
or parameter interaction is a question our data cannot distinguish.

Relative to the gap stated in the Introduction, the study closes it: a
single model–data framework in which error-structure comparison, per-cell grading audit, and holdout prediction task are reported together for a real urban drainage network. The negative prediction result sharpens the broader question of what calibration-time evidence carries out of sample.

The twin-calibrated threshold also has a precise reading in the hypothesis-testing view
of model evaluation (Beven 2025): the twin experiments play the role of a pre-set
rejection region. A grading decision on real data is a test whose null distribution —
the sampling behavior of the grading statistic when the model is correct and the
parameters known — is calibrated on synthetic data with known truth, in the same spirit
as Turing-like validation tests in which rejection requires performance the model cannot
achieve. The audit adds one dimension to that logic: the rejection region itself is
conditional on the assumed error structure (§4.2) and, at low excitation, on the forcing
regime (Supplementary Note S10.7), so the same real event can be "rejected" under one
likelihood and "accepted" under another. What the test evaluates, in other words, is not
the parameters alone but the joint model–error-structure–data configuration; a grading
pass under a single likelihood is a passing test under one specification of the null,
not evidence that other specifications would agree.

### 5.2 Why grading and prediction evidence can diverge

Grading and predictive skill answer different questions: grading asks whether the posterior has moved far enough from the prior, relative to twin-calibrated thresholds, to declare a parameter practically identifiable; prediction asks whether the posterior sharpens the CRPS of water levels on events never used in calibration. Nothing in the logic of the first entails the second, and our results show the two can separate (§4.2, §4.4).

Four explanations are consistent with our registered results; we state each
with its support status and claim none as an established cause. First, a scale
observation, quantified in §4.4: the event-level CRPS scale is set almost entirely by the observation- and structure-error terms rather than by parameter uncertainty, and the emulator-error map is localized in the peak-region cells where parameter information concentrates (§4.4). The median cross-model displacement (0.0089 in Manning n; §4.2) is small relative to this scale, though the quantities are not directly commensurable: parameter-position differences decisive against the prior width may be small against the errors governing prediction. This arithmetic follows from the
registered quantities; whether it is the operative
reason for non-transfer was not tested. Second, datum-offset absorption: the six grading flips are eliminated when per-station median datum offsets are removed before inversion (§4.5), and the companion arms attribute the flip removal to the network-level common-mode component of those offsets (§4.5; Supplementary Note S10.10), so part of what the flexible structures identify is absorption of offsets that do not transfer as parameter information; the twin MARGINAL cells (E1–n₂, E2–n₁) anticipated precisely this false-positive mode (§3.3). A further qualification comes from the low-excitation twin arm (Supplementary Note S10.7; §4.2): at half the anchor forcing the frozen thresholds fail the flexible structures on data generated under their own structure, so grading flips in the low-information regime carry an excitation-dependent threshold component as well as the offset mechanism above. Structural mismatch likewise degrades parameter recovery anti-conservatively while same-structure controls recover imposed station biases within 2 sd in 91.5% of cases (§4.1), so inversion-side flexibility is not automatically protective. Nor is it automatically beneficial on the prediction side: E2, which passes event-level grading most often (11/11), also shows the widest LOEO predictive intervals and the largest median degradation (§4.4). A grading pass can therefore indicate posterior movement without demonstrating identified physics; whether roughness–storage confounding under low-excitation windows contributes is untested. Third, finite-sample status: the thresholds rest on a limited-sample twin acceptance (§3.3) and the event-cluster resampling unit is 11. Fourth, event-information limitation: the event set
is dominated by low-information events (nine of 11 carry information indices
of 3.2 or less, against 10.7 at the anchor; §2.3), and the two high-information
events show a quarter of the cross-structure drift of the remainder, consistent with time-varying identifiability (Wagener et al. 2003; Reusser et al. 2009). The non-detection is thus established on a
low-information test, and should not be read as excluding parameter-learning
benefits under high-information forcing, a prediction directly testable under
the high-excitation replication of §4.2. Explicitly: the per-task 5% criterion
had close to zero design power on this event set — the twin positive control
attains it in only 5 of 30 diagonal units at anchor forcing, and nine of the
eleven real events are less informative than the anchor twin (§4.4; §2.3). The 0-of-33 per-task count is
therefore dominated by threshold–information mismatch, which is why the pooled
paired degradation (§4.4), not the per-task count, carries the falsifiable
content of RQ2.

This reading applies to water-level outputs, event-window timescales, and the holdout tasks examined here; it is not a claim that identifiability is irrelevant to prediction, and pooled mean improvements above the post hoc pooled-mean detection boundary are excluded at 80% power (§4.4).

### 5.3 Practical implications

The decision stakes are concrete: identifiability statements increasingly enter
regulatory and asset-management files as evidence that calibrated parameters are
fit for use, and these results delimit what that evidence can carry. The results
support three conditional recommendations for calibration reporting,
each bounded to the setting in which it was earned. First, where
identifiability is claimed through grading-style criteria, an error-model sensitivity check (at minimum one flexible error structure as a contrast: E1 or E2) is a low-cost addition to the audit: the contrast arm differs from the registered pipeline only in a closed-form likelihood evaluated on the same grids (Box 1(i)). In our study the choice materially moved posterior means and flipped gradings (§4.2); a single-error-model grading statement therefore carries conditionality that is not visible from that model alone. Second, posterior contraction and grading passes cannot by themselves demonstrate predictive benefit: our pre-registered holdout tasks separated the two quantities within one framework, and grading passes here were not accompanied by tasks meeting the pre-registered LOEO criterion (no formal association between grading status and holdout outcome was tested). The same reasoning extends to acceptance practices that rest on calibration fit alone, a gap long recognized in guided calibration practice (Doherty and Hunt 2010): if a contraction-plus-grading standard did not anticipate held-out behavior here, in-sample-fit criteria have at least as large a gap; held-out event tasks belong in acceptance specifications. Third, acceptance and transfer evidence should be reported jointly rather than in separate documents: E2 recorded the best calibration-side coverage of the three structures yet the largest holdout degradation (§4.4), so a grading statement can invert in sign precisely where its calibration-side evidence looks strongest. Box 1 condenses the three recommendations into a minimal protocol.

**Box 1 | Minimal audit protocol for grading-style identifiability claims.**
*(i) Contrast arm.* Repeat the grading under at least one flexible error structure (autoregressive-bias or additive-station-offset likelihood); the arm reuses the model-side machinery and costs likelihood evaluations only. *(ii) Holdout task.* Score at least three high-information held-out events (event information index J_e in the upper registered range) under a pre-registered predictive criterion; low-information events dominate operational records and cannot carry the test. *(iii) Offset diagnostic.* Report per-station residual datum offsets alongside grading labels: per-event median offsets of 0.8–4.4 cm (largest per-event absolute offsets 28–42 cm) survived the 1-m QC screen yet erased all grading flips here (§4.5). *(iv) Maintenance.* Schedule the datum cross-check (concurrent-baseflow comparison across neighbouring sensors or against a stable hydraulic control) within routine network operation and maintenance, not only within calibration campaigns. *(v) Degraded mode (no twin facility).* Where twin-calibrated thresholds are unavailable, components (i) and (iii) remain fully executable — the contrast arm needs only the machinery of (i), and the offset diagnostic only the observed residuals — and any grading statement should then be read as conditional (the C2 level of the taxonomy, §3.7) rather than against absolute pass/fail thresholds, since the latter inherit the twin calibration that such a setting cannot provide. Every component reuses machinery already present in this audit; none requires new simulation.

For practice, the results bound the reach of grading-style claims without discarding the underlying machinery (§6). Because station count was not varied under a design capable of detecting its effect, the results concern offset *quality*, not sensor *number*. The flexible structures were the ones that flagged datum sensitivity that the simplest structure missed; the qualification attaches to interpreting their grading passes, not to their use.

For monitoring, the registered finding is configuration-bound: across the tested setup (a 30-station water-level network, nested 15- and 5-station dropout ladders at the anchor event, cluster-based station holdout, and 11 events), we did not observe systematic grading or prediction benefit from station count. Layout quality, event coverage, and observation-error quality were not varied independently, so the design dimension responsible cannot be isolated; the three should be stress-tested together. Information-based placement
methods optimize the information content of a configuration (Crowley et al. 2025); our results add that identifiability conclusions from any chosen configuration remain error-model conditional: a compatibility statement, not a demonstration.

### 5.4 Limitations and scope

Three groups of limitations bound the conclusions, ordered by which result
they bear on.

*Limitations on the sensitivity result.* The audit covers one city, one
model family, and a deliberately low-dimensional three-parameter roughness
parameterization; no statement is made about higher-dimensional parameter
spaces or other structural families, where error-structure sensitivity may
differ. The grading thresholds themselves inherit the status of their twin
calibration: acceptance passed 7 of 9 cells with two anti-conservative
MARGINAL cells (flexible structures E1–n₂ and E2–n₁), so the 6 grading flips
reported here are outcomes of a frozen but limited-sample diagnostic, a
status declared before real-data analysis, not a defect discovered after.
They also inherit the twin's excitation level: the low-excitation arm
(Supplementary Note S10.7) shows the frozen cut is excitation-transportable
for E0 but not for the flexible structures, which fail their own
correctly-generated data at half forcing, so cross-structure grading
disagreement at low information — including the six flips — should be read as
a joint product of error-structure sensitivity and threshold-regime mismatch
rather than as a pure error-structure signal.

*Limitations on the prediction result.* With 11 events, the pooled total
interval (§4.4; event-cluster bootstrap combined with Monte-Carlo error) is a statement about these events; uncertainty about any broader event population is not quantified by this design. The event set
is dominated by low-information events, so the non-detection is
established where parameter-learning benefits would be hardest to detect. No
equivalence margins were pre-registered, so the negative LOEO result cannot
be converted into a claim of predictive equivalence: the honest statement is
non-detection under the registered threshold. E2's predictive behavior
remains conditional on the registered nuisance-transfer operationalization
(the registered self-profile sensitivity check supported the main rule;
§4.4). Finally, the relative contributions of emulator, likelihood, and
unmodeled structural error to the CRPS floor were not separated; the last
can be absorbed partly by s² and the E2 offset.

*Untested dimensions and data coverage.* Observation-source complementarity
(rainfall, fluvial, groundwater) was not tested; the audit varies only the
number and position of in-sewer level gauges. Two further scope restrictions
belong here. First, the flexible structures operationalize error-structure
flexibility as within-station serial correlation and station-specific offsets
(E1, E2); cross-station spatial error correlation, though part of the
motivation (§1), was not modeled, so the audited contrast spans a subset of
the flexibility that dense water-level networks may require, and the reported
sensitivity is conditional on that subset. Second, the calibration and holdout
targets are water levels, not flows. Water levels respond to roughness through
storage and backwater effects and are observed under whatever dry-weather flow
the network carries, which the model omits (§2.1); low-flow portions of an
event window therefore carry little roughness information, one contributor to
the low information indices of §2.3. Identifiability statements earned under
flow-based objectives — the dominant target in SWMM calibration practice
(Barco et al. 2008) — need not transfer to water-level targets or the reverse,
so the grading and holdout conclusions here are target-specific as well as
network- and structure-specific. One event (ev05) entered with
reduced coverage (17 of 30 stations), and the fluvial boundary station was
structurally unevaluable for holdout, so the holdout analysis is effectively
an in-sewer result with uneven event coverage; excluding ev05 leaves the sensitivity result intact (§4.2). The
boundary station's record is subject to tidal and backwater influence, so the
n₃ (outlet-zone) grading results should be read as conditional on the
registered time-series boundary adequately representing the freshwater
boundary. These boundaries are stated in the Introduction and carried through: the audit
is a single-network, single-structure, event-scale diagnostic whose negative
prediction finding should be re-examined elsewhere before generalization.

The low dimension is part of the reading, not only a caveat. With three roughness parameters as the only free coordinates, the full identification pressure of each likelihood falls on them, which is what allows an error-structure difference to surface as a large, attributable posterior displacement (§4.2); the observed magnitude is therefore best read as an upper bound for this configuration rather than a typical effect size. The audit does not predict how the ordering of the three axes survives a higher-dimensional parameterization; the working expectation is that the direction of the error-structure effect persists while per-parameter magnitudes attenuate, as identification pressure is shared across more coordinates (§5.5).
One non-claim underlies all of the above: no counterfactual or
resource-allocation analysis was performed, and "benefit" is used only in the held-out-event predictive sense defined in the Introduction; the recommendations of §5.3 concern how calibration evidence is audited and reported, not how monitoring
budgets should be allocated.

### 5.5 Future work

Seven extensions follow from §5.4. Repeating the holdout design on a model with restored omitted processes (dry-weather flow, pumping, infiltration) would test whether the prediction floor is dominated by structural omission, since a process-complete model shrinks the room for unmodeled error and with it the threshold that parameter-learning benefits must clear. Replication in other cities and networks would test whether the grading-versus-prediction separation travels beyond a single system; complementing in-sewer gauges with rainfall, fluvial, and groundwater sources would close the observation-complementarity question; higher-dimensional parameterizations (adding, for example, rainfall-runoff and infiltration parameters alongside the three roughness coordinates) would establish whether the low-dimensional design understates or overstates error-structure sensitivity, with the working expectation from §5.4 of preserved direction and attenuated per-parameter magnitude; decomposing the prediction floor into emulator, likelihood, and structural contributions would replace the scale observation of §5.2 with a measured accounting; pre-registered equivalence margins would allow a negative result to be read as equivalence rather than non-detection; and extending the grading audit from the eleven selected events to the full 38-event pool (3,078 additional simulations at the registered per-event design) would test whether the flip rate is stable at larger event samples and across the pool's fuller range of forcing regimes, including the summer convective events the 10-month selection window excludes. Three methodological exits would let future audits convert negative or conditional statements into positive ones: two-one-sided-tests (TOST) equivalence margins, imported from bioequivalence testing (Schuirmann 1987), would replace non-detection with a bounded equivalence statement; the Diebold–Mariano framework for comparing predictive accuracy (Diebold and Mariano 1995) would formalize event-level paired comparisons and their loss-differential autocorrelation; and model risk management frameworks, which already require documented model limitations with compensating controls (Board of Governors of the Federal Reserve System 2011), provide a reporting vehicle through which error-model conditional grading statements can enter practice without overstatement.

## 6. Conclusions

We asked two questions of a real urban drainage network, under decision rules
frozen before real-data analysis: whether the choice of error structure
changes practical identifiability grading, and whether grading changes
translate into prediction skill on held-out events. Calibration remains the
basis for usable posterior prediction; what the audit delimits is the
*marginal, detectable* benefit of parameter learning on unseen events under
the tested threshold. Four conclusions follow.

*1. Grading conclusions are error-model conditional, with a mechanism
supported at the data-adjustment level.* Across three error
structures, posterior means for the same events and data moved by a median of 68.3% of the prior width, and 6 of 33 event–parameter gradings flipped, concentrated in the upstream-zone parameter, with none under the downstream zone. A datum-offset correction arm is consistent with all six flips arising from station-level additive offsets absorbed by the flexible structures: after removing per-station median offsets, all 33 units pass under all three structures and median drift falls to 39.0% of the prior width (post hoc, fresh-grid re-run; §4.5). Companion placebo, common-mode, and sign-flip arms attribute the flip removal to the network-level common-mode offset component rather than station-specific pairing — 32 of 33 passes under common-mode removal alone, and 14 of 33 failures with the offset-explicit structure E2 unchanged under sign reversal (Supplementary Note S10.10). The drift concentrated in lower-information events (§4.2), and the
error-structure axis exceeded both registered controls on the descriptive prior-width
metric (§4.3). Two twin replications bound the finding from both sides: at 2.5× forcing no grading changes across structures in any of the 102 case-by-parameter cells (though the same runs show that strong forcing can mask structural error in ranking-based diagnostics), and at half forcing the frozen thresholds fail the flexible structures on data generated under their own structure (§4.2; Supplementary Notes S6, S10.7), so the six flips — all in the low-information regime — carry an
excitation-dependent threshold component alongside the offset mechanism, and the
threshold-free posterior displacements remain the primary evidence (§5.4).

*2. Grading did not convert into held-out prediction skill on the tested
low-information event set.* None of the 33 leave-one-event-out tasks reached
the pre-registered 5% CRPS improvement threshold, and the pooled paired difference was slightly degraded (+0.0006 m,
event-cluster confidence interval excluding zero). The non-detection was established
on a low-information event set and does not exclude parameter-learning
benefits under high-information forcing (§5.2). The design could have detected pooled mean improvements above 0.29 mm at 80% power (a post hoc pooled-mean boundary, §4.4), so the registered prediction claim was put to an effective test with a quantified detection boundary. The spatial holdout over the five evaluable clusters showed no clear degradation, but neither the LOEO nor the LOCO design separates temporal from spatial contributions to the non-transfer.

*3. Grading and posterior contraction cannot by themselves demonstrate
predictive benefit.* A parameter can be graded identifiable and
show sharply contracted posteriors while adding nothing detectable to event
predictions: on the holdout sets the predictive scale is set almost entirely by the observation- and structure-error terms, with parameter uncertainty playing little role (§5.2). The converse is not licensed: non-detection is not equivalence (§3.6, §5.4).

*4. The audit's contribution is a re-testable procedure.*
It folds error-structure sensitivity into identifiability grading and
separates grading from held-out prediction within one frozen framework,
through twin-calibrated thresholds,
frozen decision rules, event-cluster uncertainty, and a pre-registered
holdout task: the combination the Introduction found missing. The procedure can be tested and adapted in other networks,
model families, and parameterizations, though its thresholds and twin designs
require re-validation in each new system. As a minimal commitment, the offset diagnostic of Box 1 (§5.3) can be run on any existing calibration output at no simulation cost: it needs only the observed series and the per-station residual offsets that most calibration workflows already compute. Whether the negative prediction
finding generalizes, and what observation sources beyond in-sewer water
levels would change, remain open.

These conclusions hold for one model family, three roughness parameters, a 30-station water-level network, and 11 events in a single city. Until high-information tests exist, identifiability statements used in acceptance or
reporting contexts should travel with their error-model conditions attached.

## References

Bárdossy A, Anwar F (2023) Why do our rainfall–runoff models keep underestimating the peak flows? Hydrol Earth Syst Sci 27:1987-2000. https://doi.org/10.5194/hess-27-1987-2023

Barco J, Wong KM, Stenstrom MK (2008) Automatic calibration of the U.S. EPA SWMM model for a large urban catchment. J Hydraul Eng 134:466-474. https://doi.org/10.1061/(ASCE)0733-9429(2008)134:4(466)

Beven KJ (2025) A short history of philosophies of hydrological model evaluation and hypothesis testing. WIREs Water 12:e1761. https://doi.org/10.1002/wat2.1761

Board of Governors of the Federal Reserve System (2011) Supervisory Guidance on Model Risk Management (SR Letter 11-7). Washington, DC. https://www.federalreserve.gov/supervisionreg/srletters/sr1107.htm

Cedillo S, Vázquez-Patiño Á, Sánchez-Cordero A, Duque-Sarango P, Sánchez-Cordero E (2024) Effect of the likelihood function on the calibration of the effective Manning roughness factor. Water 16:2879. https://doi.org/10.3390/w16202879

Crowley G, Tait S, Panoutsos G, Speight V, Esnaola I (2025) Information-theoretic sensor placement for large sewer networks. Water Res 268:122718. https://doi.org/10.1016/j.watres.2024.122718
Crowley R, Harrington J (2026) Uncertainty analysis of internal hydrological processes in two agricultural catchments in Ireland via stochastic calibration of SWAT+. Hydrol Process 40:e70509. https://doi.org/10.1002/hyp.70509

Del Giudice D, Honti M, Scheidegger A, Albert C, Reichert P, Rieckermann J (2013) Improving uncertainty estimation in urban hydrological modeling by statistically describing bias. Hydrol Earth Syst Sci 17:4209-4225. https://doi.org/10.5194/hess-17-4209-2013

Del Giudice D, Reichert P, Bareš V, Albert C, Rieckermann J (2015) Model bias and complexity – Understanding the effects of structural deficits and input errors on runoff predictions. Environ Model Softw 64:205-214. https://doi.org/10.1016/j.envsoft.2014.11.006

Diebold FX, Mariano RS (1995) Comparing predictive accuracy. J Bus Econ Stat 13:253-263. https://doi.org/10.1080/07350015.1995.10524599

Doherty J, Hunt RJ (2010) Approaches to highly parameterized inversion: A guide to using PEST for groundwater-model calibration. US Geol Surv Sci Investig Rep 2010–5169. https://doi.org/10.3133/sir20105169


Evin G, Kavetski D, Thyer M, Kuczera G (2013) Pitfalls and improvements in the joint inference of heteroscedasticity and autocorrelation in hydrological model calibration. Water Resour Res 49:4518-4524. https://doi.org/10.1002/wrcr.20284

Evin G, Thyer M, Kavetski D, McInerney D, Kuczera G (2014) Comparison of joint versus postprocessor approaches for hydrological uncertainty estimation accounting for error autocorrelation and heteroscedasticity. Water Resour Res 50:2350-2375. https://doi.org/10.1002/2013WR014185

Gneiting T, Raftery AE (2007) Strictly proper scoring rules, prediction, and estimation. J Am Stat Assoc 102:359-378. https://doi.org/10.1198/016214506000001437

Herrera PA, Marazuela MA, Hofmann T (2022) Parameter estimation and uncertainty analysis in hydrological modeling. WIREs Water 9:e1569. https://doi.org/10.1002/wat2.1569

Hersbach H (2000) Decomposition of the continuous ranked probability score for ensemble prediction systems. Weather Forecast 15:559-570. https://doi.org/10.1175/1520-0434(2000)015<0559:DOTCRP>2.0.CO;2

Kennedy MC, O'Hagan A (2001) Bayesian calibration of computer models. J R Stat Soc Ser B Stat Methodol 63:425-464. https://doi.org/10.1111/1467-9868.00294

Kuczera G, Parent E (1998) Monte Carlo assessment of parameter uncertainty in conceptual catchment models: The Metropolis algorithm. J Hydrol 211:69-85. https://doi.org/10.1016/S0022-1694(98)00198-X

Lombardo L, Papalexiou SM, Thébault C, Clark MP, Vogel RM, Viglione A (2025) Residual dynamics in hydrological models: insights from a large sample of catchments and models. Adv Water Resour 206:105165. https://doi.org/10.1016/j.advwatres.2025.105165


Pool S, Fowler K, Gardiya Weligamage H, Peel M (2026) Multivariate calibration can increase simulated discharge uncertainty and model equifinality. Hydrol Earth Syst Sci 30:2797-2815. https://doi.org/10.5194/hess-30-2797-2026

Razavi S, Tolson BA, Burn DH (2012) Review of surrogate modeling in water resources. Water Resour Res 48:W07451. https://doi.org/10.1029/2011WR011527

Reusser DE, Blume T, Schaefli B, Zehe E (2009) Analysing the temporal dynamics of model performance for hydrological models. Hydrol Earth Syst Sci 13:999-1018. https://doi.org/10.5194/hess-13-999-2009

Schoups G, Vrugt JA (2010) A formal likelihood function for parameter and predictive inference of hydrologic models with correlated, heteroscedastic, and non-Gaussian errors. Water Resour Res 46:W10531. https://doi.org/10.1029/2009WR008933

Schuirmann DJ (1987) A comparison of the two one-sided tests procedure and the power approach for assessing the equivalence of average bioavailability. J Pharmacokinet Biopharm 15:657-680. https://doi.org/10.1007/BF01068419

Sweetapple C, Illingworth T, Melville-Shreeve P (2026) Dataset: High resolution hydrometric and sewer system monitoring of an urban catchment with complex flood risk [Dataset], Version v1.0. Zenodo. https://doi.org/10.5281/zenodo.20699635

Thyer M, Renard B, Kavetski D, Kuczera G, Franks SW, Srikanthan S (2009) Critical evaluation of parameter consistency and predictive uncertainty in hydrological modeling: A case study using Bayesian total error analysis. Water Resour Res 45:W00B14. https://doi.org/10.1029/2008WR006825

Tryby M, Buahin C, McDonnell B, Knight W, Fortin-Flefil J, VanDoren M, Eckenwiler S, Boyer H (2024) Intelligent control of combined sewer systems using PySWMM—A Python wrapper for EPA’s Stormwater Management Model. Environ Model Softw 179:106114. https://doi.org/10.1016/j.envsoft.2024.106114

Van de Broek M, Six J (2026) Beyond behavioural models: equifinality and overparameterisation undermine confidence in predictions by soil organic matter models. Geosci Model Dev 19:8651-8672. https://doi.org/10.5194/gmd-19-8651-2026

Wagener T, McIntyre N, Lees MJ, Wheater HS, Gupta HV (2003) Towards reduced uncertainty in conceptual rainfall–runoff modelling: dynamic identifiability analysis. Hydrol Process 17:455-476. https://doi.org/10.1002/hyp.1135

---

## Statements and declarations

### Funding

This work was supported by the National Key Research and Development Program of China (2024YFC3808800).

### Competing interests

The authors declare no competing interests.

### Author contributions

M.Z. and J.L. wrote the main manuscript text. M.Z. conceived the study, developed the methodology, performed the formal analysis, and acquired the funding. J.L. implemented the software, performed the investigation and validation, curated the data, and prepared the figures. All authors reviewed the manuscript.

### Data availability

All analyses were implemented in Python 3.13.14 (NumPy 2.4.4, SciPy 1.18.1, pandas 3.0.5); hydraulic simulation uses the EPA SWMM 5.2.4 engine driven from Python through PySWMM 2.2.0. The complete analysis pipeline — quality control, rainfall re-aggregation and audit, GP emulation, grid-based inference, twin experiments, holdout scoring, and the classification rule, with frozen pre-registration documents, simulation job manifests, and the per-run integrity log — is available at https://github.com/sunglowmh/urban-drainage-identifiability-audit, with a versioned archive at https://doi.org/10.5281/zenodo.24162001 (concept DOI; current version 10.5281/zenodo.24714868, MIT license). SHA-256 checksums of the frozen pre-registration documents are deposited with the archive (preregistration/SHA256SUMS.txt). The archived outputs include, in addition to the registered runs, full grading results of the twin experiments under two alternative innovation seeds outside the registered seed set and an MCMC cross-validation of the grid posterior on three representative cases (Supplementary Note S10.8). The archive includes the event library, per-event QC station sets, aggregated rainfall series, and all posterior and scoring outputs required to reproduce every figure and table. Raw telemetry data are part of the publicly available Blue Heart dataset (Sweetapple et al. 2026), published with the permission of Southern Water at https://doi.org/10.5281/zenodo.20699635. Supplementary Notes S1–S11 and Tables S1–S4 are provided together in the Supporting Information. No proprietary software was used.

### Declaration of generative AI in the writing process

During the preparation of this work the authors used generative AI tools to assist with language editing and consistency checking; the authors reviewed and edited the content as needed and take full responsibility for it.

### Acknowledgements

We thank the Blue Heart project (co-funded by the UK Environment Agency and Southern Water) and Southern Water for collecting the telemetry and making it openly available, and the two utility data teams for access to the GIS network export on which the pilot model is built.
