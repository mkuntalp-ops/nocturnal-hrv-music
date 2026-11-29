# TRIPOD+AI checklist — MUSIC PFC/OTIA manuscript (draft v0.9, BMJ Open format)

**Source:** Collins GS et al. TRIPOD+AI statement. BMJ 2024;385:e078378. doi:10.1136/bmj-2023-078378 (PMC11019967, Table 2, read 25 Nov 2026). The item wording below is a short paraphrase; use the official checklist for submission.
**Status labels:** *Not done (stated)* = deliberately not done and said so in the manuscript. Locations refer to the section names of draft v0.9, which has no section numbers; page numbers must be added on the official checklist at submission.
**Study type:** Development (penalised Cox models with nested cross-validation) to evaluate the incremental discrimination of two predictors within one cohort. Items marked D apply; E-only items (12f, 12g, 20c, 24) are not applicable.

| Item | Topic (paraphrase) | Where / status |
|---|---|---|
| 1 | Title: study type, population, outcome | Title |
| 2 | Abstract (TRIPOD+AI for Abstracts) | Abstract; checked item by item against TRIPOD+AI for Abstracts (Collins et al. 2024, Table 3) on 2026-11-28 — see the section below |
| 3a | Healthcare context, rationale, existing models | Introduction ¶1–4 |
| 3b | Target population, intended purpose, users | Introduction last ¶; Discussion, Implications (not a deployable model) |
| 3c | Known health inequalities | **Not done (stated)**: no analysis of inequalities; sex reported in Table 1; Discussion, Strengths and limitations (subgroups and fairness not examined) |
| 4 | Objectives (development/validation) | Introduction last ¶ |
| 5a | Data sources, rationale, representativeness | Methods, Data source and study design; Limitations (selected cohort) |
| 5b | Dates of accrual and follow-up | Methods, Data source and study design; Outcomes and follow-up |
| 6a | Setting, number and location of centres | Methods, Data source and study design (8 Spanish university hospitals) |
| 6b | Eligibility | Methods, Participants; Table 2 |
| 6c | Treatments and their handling | Methods, Covariates (beta-blocker, amiodarone as covariates); device exclusion in Methods, Participants |
| 7 | Data pre-processing and quality checks | Methods, ECG processing and index definitions; Measurement validity; Supplementary S3–S7, S12–S14, S18 (tie audit, controls, surrogate diagnostics, within-recording agreement) |
| 8a | Outcome definition, time horizon, assessment | Methods, Outcomes and follow-up |
| 8b | Outcome assessors (subjective) | Cause of death from the original MUSIC study; definitions of sudden cardiac and pump failure death from the dataset documentation (Methods, Outcomes and follow-up); who classified deaths is not documented (Discussion, Strengths and limitations) |
| 8c | Blinding of outcome assessment | Methods, Protocols, blinding and evidence status (blinding of our feature extraction, enforced in code); blinding of the original cause-of-death classification not documented, stated as unknown (Discussion, Strengths and limitations) |
| 9a | Choice of initial predictors | Methods, Covariates; Statistical analysis (prespecified hierarchy) |
| 9b | Predictor definitions, measurement, blinding | Methods, ECG processing and index definitions; Covariates |
| 9c | Predictor assessors | Not applicable (automated) |
| 10 | Sample size justification | **Not done (stated)**: Discussion, Strengths and limitations (no formal sample size or precision target; increments of about 0.01 not resolved precisely) |
| 11 | Missing data | Methods, Statistical analysis (imputer, partitions, variance, Rubin's rules); Results, Participants; Table 2; Supplementary S17 (variable-level missingness) |
| 12a | Use of data, partitioning | Methods, Statistical analysis (nested CV) |
| 12b | Predictor handling (form, scaling) | Methods, Statistical analysis (linear terms, standardised; log for creatinine/NT-proBNP) |
| 12c | Model type, building steps, tuning, internal validation | Methods, Statistical analysis |
| 12d | Heterogeneity across clusters (centres) | **Not done (stated)**: Discussion, Strengths and limitations |
| 12e | Performance measures and model comparison | Methods, Statistical analysis (Harrell C, pooled and within-fold ΔC, comparable-pair rule; Uno C); calibration and decision curves **Not done (stated)**, scope is ranking (Discussion, Strengths and limitations) |
| 13 | Class imbalance | Not applicable |
| 14 | Fairness | **Not done (stated)**: Discussion, Strengths and limitations |
| 15 | Model output | Linear predictor used for ranking only |
| 16 | Development vs evaluation differences | Not applicable (single cohort); development dataset of the indices differs — Introduction |
| 17 | Ethics | Methods, Ethics (secondary analysis of public de-identified data; original MUSIC approval and consent per dataset documentation) |
| 18a–b | Funding, conflicts | Author contributions, funding and declarations: Funding, Competing interests (none declared) |
| 18c | Protocol access | Methods, Protocols, blinding and evidence status; frozen protocols v2 and v3 as Supplementary Files 2 and 3, English translations as Supplementary Files 4 and 5; protocols, post hoc definitions and SHA-256 digests in the public code repository (<https://github.com/mkuntalp-ops/nocturnal-hrv-music>) |
| 18d | Registration | Methods, Protocols, blinding and evidence status: not registered |
| 18e | Data availability | PhysioNet DOI |
| 18f | Code availability | Public repository <https://github.com/mkuntalp-ops/nocturnal-hrv-music> (snapshot without history of the development repository); `requirements-lock.txt`, `scripts/reproduce_music.sh` (Methods, Measurement validity (Software and reproduction); Data availability statement). Code under the MIT licence; licences of documents and results in the repository README; copyright holders Mehmet Kuntalp and Damla Gürkan Kuntalp |
| 19 | Patient and public involvement | Methods, Patient and public involvement (none; public datasets only) |
| 20a | Participant flow, outcomes, follow-up | Table 2; Methods, Outcomes and follow-up (observed and reverse KM follow-up); Results, Participants |
| 20b | Characteristics, events, missing data | Table 1; Table 2 |
| 21 | Participants and events per analysis | Tables 3–4, S-tables |
| 22 | Full model specification | **Not done (stated)**: no usable risk model was developed (Discussion, Strengths and limitations); linear predictors used for ranking only |
| 23a | Performance with CIs, subgroups | Tables 4 and 6 (fixed-prediction CIs; refit-inclusive ranges); subgroups **Not done (stated)** |
| 23b | Cluster heterogeneity results | **Not done (stated)** |
| 25 | Interpretation incl. fairness and previous studies | Discussion |
| 26 | Limitations | Discussion, Strengths and limitations |
| 27a–b | Usability / input data handling | Not applicable (no model for implementation) |
| 27c | Next steps | Discussion, Implications |

## TRIPOD+AI for Abstracts (13 items; Collins et al. 2024, Table 3, PMC11019967, read 2026-11-28)

| Item | Requirement (paraphrased) | Where in the abstract | Status |
|---|---|---|---|
| 1 | Title: evaluation of a multivariable prediction model, target population, outcome | Title (evaluation of incremental value, chronic heart failure, all-cause mortality discrimination; title chosen by the authors on 2026-11-28 and names the design as BMJ Open requires) | Reported |
| 2 | Healthcare context and rationale | Objectives, first sentence (indices proposed from exploratory comparisons in open data; added prognostic value unknown) | Reported |
| 3 | Objectives, including development and/or evaluation | Objectives (internal cross-validated evaluation; no model for clinical use) | Reported |
| 4 | Sources of data | Design (secondary analysis of the prospective multicentre MUSIC cohort, PhysioNet version 1.0.1) | Reported |
| 5 | Eligibility criteria and setting | Setting and Participants (ambulatory NYHA II–III, eight Spanish university hospital HF clinics, 2003–2004, sinus rhythm, no pacing device, two clean night windows, complete data) | Reported |
| 6 | Outcome and time horizon | Primary and secondary outcome measures (all-cause death over the whole follow-up, median 1,839 days) | Reported |
| 7 | Model type, building steps, internal validation | Primary and secondary outcome measures (ridge Cox, nested 5-fold cross-validation, M1 with 11 clinical and 11 HRV predictors) | Reported |
| 8 | Performance measures | Primary and secondary outcome measures (Harrell's C and ΔC; calibration not assessed) | Reported |
| 9 | Participants and outcome events | Participants (508 patients) and Results (116 deaths) | Reported |
| 10 | Predictors in the final model (development studies) | Primary and secondary outcome measures (11 clinical and 11 HRV predictors; the split into 4 linear and 7 nonlinear HRV indices is given in Methods, Statistical analysis) | Reported (summary) |
| 11 | Performance estimates with confidence intervals | Results (ΔC with 95% CI; post hoc refit-inclusive pooled ranges) | Reported |
| 12 | Overall interpretation | Conclusions | Reported |
| 13 | Registration | Registration line (not registered; frozen protocols with SHA-256 digests in the public repository) | Reported |

