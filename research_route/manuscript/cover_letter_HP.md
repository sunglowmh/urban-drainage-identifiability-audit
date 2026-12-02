# Cover Letter

Dear Editors of *Hydrological Processes*,

We are pleased to submit our manuscript **"Error-structure dependence of practical identifiability and the limited transfer of calibration gains to held-out events in urban drainage modeling"** for consideration as a research article.

*The question.* In urban drainage models, practical identifiability is almost always assessed under a single assumed observation error structure, although that assumption is itself a modeling decision. Whether identifiability conclusions and predictive skill survive changes to it has rarely been tested explicitly, despite three decades of formal-likelihood work — from GLUE (Beven and Binley 1992) and the equifinality manifesto (Beven 2006) to recent validation-oriented tests (Beven et al. 2022, *Hydrological Processes*) — showing that the error model determines how discrepancy is partitioned between parameters and noise.

*What we did.* In a real SWMM network (30 water-level stations, 11 storm events), we audited three zoned Manning-roughness parameters under three error structures, combining twin-calibrated grading thresholds with a pre-registered, leave-one-event-out continuous ranked probability score (CRPS) holdout. Grading thresholds, holdout tasks and analysis code were frozen before real-data analysis.

*What we found.* Error-structure choice moved posterior means by a median of 68.3% of the prior width (22% on the two highest-information events, against 9.2% for the anchor-event rainfall-perturbation contrast) and flipped 6 of 33 grading outcomes; the flips concentrated in low-information events and vanished after per-station datum-offset correction. Yet no holdout task met the pre-registered 5% skill threshold, and pooled posterior-minus-prior CRPS skill was slightly degraded (+0.0006 m, 95% CI [+0.0004, +0.0009]), with detectability confined to improvements above 0.29 mm at 80% power. Two takeaways follow directly for readers concerned with model evaluation and uncertainty: *identifiability claims are conditional on the assumed error model, and posterior contraction should not be billed as predictive skill.* The negative holdout result is reported under a frozen protocol with quantified detectability limits: non-detection is not equivalence, and the design bounds are stated so that future studies can weigh the evidence.

*Why Hydrological Processes.* The questions this paper raises — how error-structure assumptions shape parameter inference, and what calibration diagnostics can and cannot certify about prediction — sit at the center of the methodological conversation this journal has hosted, from equifinality and behavioral reasoning to the Turing-like test of model validation (Beven, Lane, Page, Kretzschmar, Hankin and Smith 2022) and stochastic-calibration uncertainty analysis (Crowley and Harrington 2026). Our study extends that conversation into an urban drainage network, where roughness must be zoned, single storms excite only part of the system, and dense water-level sensing exhibits spatially correlated errors that simple likelihoods ignore.

*Declarations.* The manuscript is original, has not been published previously, and is not under consideration elsewhere. All authors have read and approved the submitted version and declare no competing interests. The work was supported by the National Key Research and Development Program of China (2024YFC3808800). All code, data and outputs are permanently archived on Zenodo (concept DOI: 10.5281/zenodo.24162001) as a frozen, pre-registered protocol designed for reuse on other networks and model families; raw telemetry data derive from the publicly available Blue Heart dataset (Sweetapple et al. 2026). A graphical Table of Contents is provided as required.

Thank you for considering our manuscript. We suggest the following reviewers, none of whom has collaborated with us: D. Del Giudice, G. Schoups, M. Thyer, P. A. Herrera.

Yours sincerely,

Maohui Zheng (corresponding author, on behalf of all authors)
Shanghai Institute of Disaster Prevention and Relief, Tongji University
No. 1239 Siping Road, Shanghai 200092, China
zmh@tongji.edu.cn

Junbing Liu
School of Civil Engineering, Newcastle University
Newcastle upon Tyne, NE1 7RU, United Kingdom
