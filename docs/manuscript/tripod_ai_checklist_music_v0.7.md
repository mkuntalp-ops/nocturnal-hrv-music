# TRIPOD+AI checklist — MUSIC PFC/OTIA manuscript (draft v0.7, BMJ Open format)

**Source:** Collins GS et al. TRIPOD+AI statement. BMJ 2024;385:e078378. doi:10.1136/bmj-2023-078378 (PMC11019967, Table 2, read 25 Nov 2026). The item wording below is a short paraphrase; use the official checklist for submission.
**Status labels:** *Not done (stated)* = deliberately not done and said so in the manuscript. Section numbers refer to draft v0.7 (numbering as in v0.6, plus Methods 2.10 Patient and public involvement); page numbers must be added on the official checklist at submission.
**Study type:** Development (penalised Cox models with nested cross-validation) to evaluate the incremental discrimination of two predictors within one cohort. Items marked D apply; E-only items (12f, 12g, 20c, 24) are not applicable.

| Item | Topic (paraphrase) | Where / status |
|---|---|---|
| 1 | Title: study type, population, outcome | Title |
| 2 | Abstract (TRIPOD+AI for Abstracts) | Abstract; checked item by item against TRIPOD+AI for Abstracts (Collins et al. 2024, Table 3) on 2026-11-28 — see the section below |
| 3a | Healthcare context, rationale, existing models | Introduction ¶1–3 |
| 3b | Target population, intended purpose, users | Introduction ¶4; Discussion 4.5 (not a deployable model) |
| 3c | Known health inequalities | **Not done (stated)**: no analysis of inequalities; sex reported in Table 1; Limitations 4.4 (subgroups and fairness not examined) |
| 4 | Objectives (development/validation) | Introduction last ¶ |
| 5a | Data sources, rationale, representativeness | Methods 2.1; Limitations (selected cohort) |
| 5b | Dates of accrual and follow-up | Methods 2.1, 2.4 |
| 6a | Setting, number and location of centres | Methods 2.1 (8 Spanish university hospitals) |
| 6b | Eligibility | Methods 2.3; Table 2 |
| 6c | Treatments and their handling | Methods 2.6 (beta-blocker, amiodarone as covariates); device exclusion 2.3 |
| 7 | Data pre-processing and quality checks | Methods 2.5, 2.8; Supplementary S3–S7, S12–S14, S18 (tie audit, controls, surrogate diagnostics, within-recording agreement) |
| 8a | Outcome definition, time horizon, assessment | Methods 2.4 |
| 8b | Outcome assessors (subjective) | Cause of death from the original MUSIC study; definitions of sudden cardiac and pump failure death from the dataset documentation; who classified deaths is not documented (Limitations 4.4) |
| 8c | Blinding of outcome assessment | Methods 2.2 (blinding of our feature extraction, enforced in code); blinding of the original cause-of-death classification not documented, stated as unknown (Limitations 4.4) |
| 9a | Choice of initial predictors | Methods 2.6, 2.7 (prespecified hierarchy) |
| 9b | Predictor definitions, measurement, blinding | Methods 2.5–2.6 |
| 9c | Predictor assessors | Not applicable (automated) |
| 10 | Sample size justification | **Not done (stated)**: Limitations 4.4 (no formal sample size or precision target; increments of about 0.01 not resolved precisely) |
| 11 | Missing data | Methods 2.7 (imputer, partitions, variance, Rubin's rules); Results 3.1; Table 2; Supplementary S17 (variable-level missingness) |
| 12a | Use of data, partitioning | Methods 2.7 (nested CV) |
| 12b | Predictor handling (form, scaling) | Methods 2.7 (linear terms, standardised; log for creatinine/NT-proBNP) |
| 12c | Model type, building steps, tuning, internal validation | Methods 2.7 |
| 12d | Heterogeneity across clusters (centres) | **Not done (stated)**: Limitations 4.4 |
| 12e | Performance measures and model comparison | Methods 2.7 (Harrell C, pooled and within-fold ΔC, comparable-pair rule; Uno C); calibration and decision curves **Not done (stated)**, scope is ranking (Limitations 4.4) |
| 13 | Class imbalance | Not applicable |
| 14 | Fairness | **Not done (stated)**: Limitations 4.4 |
| 15 | Model output | Linear predictor used for ranking only |
| 16 | Development vs evaluation differences | Not applicable (single cohort); development dataset of the indices differs — Introduction |
| 17 | Ethics | Methods 2.9 Ethics (secondary analysis of public de-identified data; original MUSIC approval and consent per dataset documentation) |
| 18a–b | Funding, conflicts | Funding, competing interests (none declared) |
| 18c | Protocol access | Methods 2.2; frozen protocols v2 and v3 as supplementary files (Supplement); protocols, post hoc definitions and SHA-256 digests in the public code repository (<https://github.com/mkuntalp-ops/nocturnal-hrv-music>) |
| 18d | Registration | Methods 2.2: not registered |
| 18e | Data availability | PhysioNet DOI |
| 18f | Code availability | Public repository <https://github.com/mkuntalp-ops/nocturnal-hrv-music> (snapshot without history of the development repository); `requirements-lock.txt`, `scripts/reproduce_music.sh` (Methods 2.8, Data and code availability). Code under the MIT licence; licences of documents and results in the repository README; copyright holders Mehmet Kuntalp and Damla Gürkan Kuntalp |
| 19 | Patient and public involvement | Methods 2.10 Patient and public involvement (none; public datasets only) |
| 20a | Participant flow, outcomes, follow-up | Table 2; Results 3.1 (observed and reverse KM follow-up) |
| 20b | Characteristics, events, missing data | Table 1; Table 2 |
| 21 | Participants and events per analysis | Tables 3–4, S-tables |
| 22 | Full model specification | **Not done (stated)**: no usable risk model was developed (Limitations 4.4); linear predictors used for ranking only |
| 23a | Performance with CIs, subgroups | Tables 4 and 6 (fixed-prediction CIs; refit-inclusive ranges); subgroups **Not done (stated)** |
| 23b | Cluster heterogeneity results | **Not done (stated)** |
| 25 | Interpretation incl. fairness and previous studies | Discussion |
| 26 | Limitations | Discussion 4.4 |
| 27a–b | Usability / input data handling | Not applicable (no model for implementation) |
| 27c | Next steps | Discussion 4.5 |

## TRIPOD+AI for Abstracts (13 items; Collins et al. 2024, Table 3, PMC11019967, read 2026-11-28)

| Item | Requirement (paraphrased) | Where in the abstract | Status |
|---|---|---|---|
| 1 | Title: evaluation of a multivariable prediction model, target population, outcome | Title (evaluation of incremental value, chronic heart failure, all-cause mortality discrimination; v0.7 title chosen by the authors on 2026-11-28 and names the design as BMJ Open requires) | Reported |
| 2 | Healthcare context and rationale | Objectives, first sentence (indices proposed from exploratory development data; added prognostic value unknown) | Reported |
| 3 | Objectives, including development and/or evaluation | Objectives (internal cross-validated evaluation; no model for clinical use) | Reported |
| 4 | Sources of data | Design (secondary analysis of the prospective multicentre MUSIC cohort, PhysioNet version 1.0.1) | Reported |
| 5 | Eligibility criteria and setting | Setting and Participants (ambulatory NYHA II–III, eight Spanish university hospital HF clinics, 2003–2004, sinus rhythm, no pacing device, two clean night windows, complete data) | Reported |
| 6 | Outcome and time horizon | Primary and secondary outcome measures (all-cause death over the whole follow-up, median 1,839 days) | Reported |
| 7 | Model type, building steps, internal validation | Primary and secondary outcome measures (ridge Cox, nested 5-fold cross-validation, M1 composition) | Reported |
| 8 | Performance measures | Primary and secondary outcome measures (Harrell's C and ΔC; calibration not assessed) | Reported |
| 9 | Participants and outcome events | Participants (508 patients) and Results (116 deaths) | Reported |
| 10 | Predictors in the final model (development studies) | Primary and secondary outcome measures (11 clinical covariates, 4 linear and 7 nonlinear HRV indices) | Reported (summary) |
| 11 | Performance estimates with confidence intervals | Results (ΔC with 95% CI; refit-inclusive ranges) | Reported |
| 12 | Overall interpretation | Conclusions | Reported |
| 13 | Registration | Registration line (not registered; frozen protocols with SHA-256 digests in the public repository) | Reported |

