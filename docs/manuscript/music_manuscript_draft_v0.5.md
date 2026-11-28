<!--
DRAFT v0.5 (2026-11-26): v0.4 revised after reviewer report R3 (triage docs/manuscript/review_inputs/hakem_r3_triyaj.md;
post hoc definitions docs/music_r3_ek_analizler_tanim.md). Earlier rounds R1 and R2: see review_inputs/. Not reviewed again.
Target journal not chosen.
All numbers come from docs/manuscript/music_manuscript_tables.md (generated from saved outputs by
scripts/make_music_manuscript_tables.py) unless marked otherwise. Items in [square brackets] must be
completed by the authors. v0.1–v0.4 are kept unchanged.
-->

# Incremental prognostic discrimination of two nocturnal heart rate variability indices in chronic heart failure: an internal evaluation in the MUSIC cohort

[Authors, affiliations, corresponding author]

## Abstract

**Background.** Two time-irreversibility indices derived from RR series have been proposed: Poincaré flow curl (PFC) and a tie-aware ordinal transition irreversibility asymmetry (OTIA). Both differed between patients with heart failure (HF) and controls in development data. Whether either adds prognostic discrimination to established clinical and HRV predictors is unknown.

**Methods.** We studied ambulatory patients with chronic HF in sinus rhythm (NYHA II–III) from the open MUSIC cohort. Both indices were computed from clean 15-min windows recorded between 00:00 and 06:00. Signal processing and feature extraction were performed blind to outcomes. The PFC protocol was frozen before the data were downloaded; one outcome-coding error was corrected afterwards and is disclosed. The OTIA protocol was frozen after the PFC results were known, but before any association between OTIA and outcome had been examined. The primary outcome was all-cause death. Ridge Cox models were evaluated by nested 5-fold cross-validation. For each index, the prespecified criterion was a lower 95% confidence limit of the difference in Harrell's C (ΔC) above zero when the index was added to a model with 11 clinical covariates, 4 linear and 7 nonlinear HRV indices (M1). Post hoc analyses addressed measurement validity, split sensitivity and model-refitting uncertainty.

**Results.** The analysis cohort comprised 508 of 992 enrolled patients, with 116 deaths. M1 had a cross-validated C of 0.702.
- **PFC:** ΔC −0.0019 (95% CI −0.0042 to 0.0001).
- **OTIA:** ΔC 0.0033 (−0.0032 to 0.0088).

Neither index met the criterion. In post hoc analyses with model refitting (1,000 bootstrap resamples), approximate percentile ranges for ΔC were −0.0098 to 0.0081 (PFC) and −0.0083 to 0.0141 (OTIA) for the pooled ΔC, and −0.0106 to 0.0071 and −0.0073 to 0.0144 for a within-fold ΔC in which both patients of every pair are scored by the same fitted model. In the 563-patient signal-eligible cohort, observed values exceeded the mean of three window-matched IAAFT surrogates in 96% of patients for PFC and 99% for OTIA, and ties were present in at least one analysis window in 173 patients.

**Conclusions.** In this selected MUSIC cohort, adding PFC or OTIA to a prespecified clinical and HRV model did not meet the criterion for improved all-cause mortality discrimination. The refit-inclusive sensitivity analyses did not rule out a ΔC of 0.01 for OTIA. Both indices were generally higher in observed recordings than in matched IAAFT surrogates, but this comparison does not establish that either index specifically measures physiological time irreversibility.

**Keywords:** heart rate variability; time irreversibility; heart failure; prognosis; incremental value; Holter

## 1. Introduction

Autonomic markers derived from ambulatory ECG carry prognostic information in chronic heart failure (HF). In the MUSIC (MUerte Súbita en Insuficiencia Cardiaca) study, heart rate turbulence independently predicted all-cause mortality in patients in sinus rhythm [Cygankiewicz 2008]. In patients with ischaemic HF, nonlinear HRV indices discriminated high-risk patients [Voss 2013]. Separating patients with HF from controls is a different task from ranking patients with HF by their future risk of death. A new index therefore has to be tested against a model that already contains established clinical and HRV predictors.

Time irreversibility of heart period dynamics is one candidate source of additional information. Established measures include:
- the Porta and Guzik asymmetry indices [Porta 2009; Guzik 2006];
- ordinal-pattern approaches that compare forward and time-reversed pattern statistics [Martínez 2018; Zanin 2018; reviewed in Zanin 2021].

At typical Holter sampling rates, equal successive RR values ("ties") can bias permutation-based irreversibility estimates [Bian 2012; Yao 2019].

We developed two indices:
- **PFC** compares the curl of the forward and time-reversed displacement fields in a standardised Poincaré embedding.
- **OTIA** is a Jensen–Shannon divergence between forward ordinal transitions and their time-reversed conjugates on an alphabet that encodes ties. It is an incremental modification of existing ordinal irreversibility measures, in particular TiROP [Martínez 2018].

Both indices differed between HF patients and controls in a development dataset [internal report; not peer reviewed].

We asked whether PFC and OTIA, computed from nocturnal Holter recordings, improve the discrimination of all-cause death beyond clinical covariates and established linear and nonlinear HRV indices. The question concerns discrimination only. We did not aim to develop a model for absolute risk prediction or clinical use.

## 2. Methods

### 2.1 Data source and study design

We used MUSIC version 1.0.1, distributed by PhysioNet under the Open Database License [MUSIC dataset; Goldberger 2000].
- **Enrolment:** 992 consecutive ambulatory patients with chronic HF (NYHA class II–III), from the HF clinics of eight Spanish university hospitals, between April 2003 and December 2004.
- **Follow-up:** Until November 2008 [Vázquez 2009; Martín-Yebra 2024; dataset documentation].
- **Baseline assessment:** A 24-h Holter recording (3 leads in 96% of patients, according to the dataset documentation) and clinical, echocardiographic and laboratory assessment.

This is a secondary analysis of incremental discrimination. The index definitions were fixed in earlier development work. Prediction models were fitted and evaluated within MUSIC by nested cross-validation; there is no external validation of a fixed model. Reporting follows TRIPOD+AI [Collins 2024]; the checklist is in the Supplement.

### 2.2 Protocols, blinding and evidence status

The two analyses have different evidence status. We report them separately and do not describe them as two independent validations.

- **PFC (protocol v2):**
  - The protocol was approved and frozen, with a SHA-256 digest and timestamp, before MUSIC was downloaded.
  - A first analysis run was invalid: survivors, whose exit code is blank in the data file, were treated as having missing outcomes. This excluded 424 patients (reconstruction in Supplementary Table S3).
  - The invalid run's primary estimate was seen before the valid run: ΔC −0.0024 (95% CI −0.0064 to 0.0017) in a biased cohort of 126 patients [source: protocol v2 implementation log].
  - The coding was then corrected according to the data dictionary, without changing any model or parameter.
- **OTIA (protocol v3):**
  - The protocol was written and frozen after the PFC results and the performance of M1 were known.
  - At that point, no association between OTIA and outcome had been examined in any dataset.
  - Protocol v3 limited further confirmatory testing in MUSIC to this single index.
- **Registration:** Neither protocol was registered in a public registry.
- **Post hoc analyses:** Each set of post hoc analyses (penalty grid; reviewer rounds R1, R2 and R3) was defined in writing and frozen with a SHA-256 digest before it was run. The protocols, digests and dated deviation logs are part of the code repository.
- **Outcome blinding:** Blinding applies to cohort construction, signal processing and feature extraction. It was enforced in code:
  - the cohort manifest was built without loading outcome columns;
  - processing outputs were frozen with SHA-256 digests, which the analysis stage verified before reading outcomes;
  - the rule for including NT-proBNP was applied to the outcome-free cohort.

  The model comparisons themselves necessarily used outcomes.

### 2.3 Participants

Eligibility criteria:
1. A Holter recording was available.
2. Dominant sinus rhythm on Holter. Excluded were permanent atrial fibrillation, atrial flutter, pacemaker rhythm and one undocumented rhythm code (four patients).
3. No prior pacemaker, cardiac resynchronisation device or device of unknown type. Patients with an implantable cardioverter-defibrillator were retained.
4. At least two clean night windows (Section 2.5).
5. Complete data for outcome, covariates and HRV indices.

The target population is therefore patients with chronic HF in sinus rhythm, without pacing devices, who have adequate nocturnal Holter quality.

### 2.4 Outcomes and follow-up

- **Primary outcome:** All-cause death. Time zero was enrolment. Patients were censored at the end of follow-up, at last contact if lost to follow-up, or at heart transplantation.
- **Secondary outcome:** Cardiac death (sudden cardiac death or pump failure death), analysed as a cause-specific hazard with non-cardiac deaths censored. We report discrimination for this hazard only and do not estimate absolute cardiac-death risk under competing risks. No deaths had a missing cause.
- **Supportive outcome:** Death or heart transplantation.

The mapping from the raw exit and cause codes to event indicators is shown at each cohort stage in Supplementary Table S3.

Median follow-up in the analysis cohort was 1,839 days observed and 1,875 days by reverse Kaplan–Meier [source: results/music_r1_summary.json]. Both are longer than the 44 months reported in early MUSIC publications. A 44-month median was reported in 2008, before the November 2008 closing date [Cygankiewicz 2008], so it probably reflects an earlier data cut. This explanation is our inference; it is not stated in the dataset documentation.

### 2.5 ECG processing and index definitions

**Night windows.** The 00:00–06:00 span was located from the documented Holter start time.
- R peaks were detected with the WFDB XQRS detector (with a band-pass fallback detector) and refined by three-point parabolic interpolation.
- Where the local maximum was not a strict peak (for example, a flat top), no refinement was applied and the peak stayed on the 200 Hz sample grid.
- RR series were divided into consecutive 15-min windows.
- A beat was flagged as an artefact or ectopic beat if its RR interval was outside 300–2000 ms or deviated by more than 20% from a 21-beat running median.
- Runs of up to three flagged beats were interpolated with shape-preserving piecewise cubic interpolation.
- A window was retained if ≤ 5% of beats were flagged, no flagged run remained uninterpolated, and it contained ≥ 550 beats.
- If more than 12 windows were clean, 12 were selected at evenly spaced positions.
- Lead X was used by default. Leads Y and then Z were used only if lead X yielded fewer than two clean windows; this choice depended on signal quality only.
- Indices were computed per window, and the patient-level value was the median across windows.
- No processing setting was changed after outcomes were seen.

**Comparator indices.**
- **Linear:** mean RR, SDNN, RMSSD, LF/HF ratio (Welch spectrum of the 4-Hz resampled series; LF 0.04–0.15 Hz, HF 0.15–0.40 Hz).
- **Nonlinear:** complex correlation measure, Porta and Guzik asymmetry indices, sample entropy, DFA α1, deceleration capacity and LF spectral flatness.

**PFC (`pfc_rms_multi`).**
1. Each window's RR series is standardised to z (mean 0, SD 1).
2. For lag m, points (zₙ, zₙ₊ₘ) carry displacement vectors (zₙ₊ₘ − zₙ, zₙ₊₂ₘ − zₙ₊ₘ).
3. The displacement field is estimated on a fixed 12 × 12 grid spanning ±2.5 SD in both coordinates, by Nadaraya–Watson regression with a separable Gaussian kernel (bandwidth 0.55 SD).
4. The same estimate is made for the time-reversed series, on the same grid and in the same coordinates.
5. Curl (∂vᵧ/∂x − ∂vₓ/∂y) is computed for both fields by central finite differences.
6. Grid cells are retained if the kernel occupancy of both fields is at least max(0.5, 2% of the maximum occupancy).
7. PFC is the square root of the occupancy-weighted mean squared difference between forward and reversed curl, with weights equal to the normalised mean of the two occupancies.
8. The values for lags 1 and 2 are averaged.

Subtracting the reversed field is intended to remove the curl that a time-reversible process produces in expectation. In a finite window, however, estimation error leaves a non-zero value, which we quantified with synthetic controls (Section 2.8).

**OTIA (`otia_jsd`).**
1. Each overlapping triplet of RR intervals is encoded as one of the 13 weak orderings of three values. Two values count as equal if they differ by ≤ 10⁻⁹ ms.
2. OTIA is the base-2 Jensen–Shannon divergence between the joint distribution of successive symbol transitions and its exact time-reversed conjugate (each symbol reversed, transition direction reversed).

Because R-peak times were refined to sub-sample resolution, ties arise mainly where refinement was not applied (a flat-topped or non-strict local maximum leaves the peak on the 200 Hz grid); an RR value can also fall on a 5-ms multiple by chance after refinement. We therefore report the peak-level refinement flag separately from RR-level ties (Section 2.8).

**What the two indices add.** Both indices are unsigned magnitudes of a forward–reverse difference: reversing the series leaves each unchanged (verified in unit tests), so neither indicates the direction of temporal asymmetry. The Porta and Guzik indices in M1, by contrast, are signed summaries of the asymmetry of successive increments. PFC is intended to register a difference in the local rotation of the Poincaré displacement field between forward and reversed time, which need not appear as an imbalance of accelerations and decelerations. OTIA uses transitions between successive ordinal patterns rather than pattern frequencies alone, and it treats equal values as patterns of their own instead of breaking ties arbitrarily. Two properties of the estimators matter for interpretation:
- PFC has a non-zero expected value for time-reversible processes in finite windows. This value falls with window length and depends on the spectrum of the process (white noise and AR(2) differ; Figure 1).
- OTIA's tie encoding is active only in windows that contain ties.

A worked example of the OTIA computation with ties is given in Supplementary Note 1.

### 2.6 Covariates

The clinical covariates were:
- age and sex;
- NYHA class III (vs II);
- left ventricular ejection fraction;
- ischaemic aetiology and diabetes;
- log creatinine and sodium;
- beta-blocker use and amiodarone use;
- log NT-proBNP.

NT-proBNP was included because its missingness in the outcome-free cohort (9.6%) was below the prespecified threshold of 10%.

### 2.7 Statistical analysis

**Prespecified analyses.**

The model hierarchy was:

| Model | Predictors | Number of predictors |
|---|---|---|
| M0 | Clinical covariates + linear HRV | 15 |
| M1 | M0 + nonlinear HRV | 22 |
| M2 | M0 + index | 16 |
| M3 | M1 + index | 23 |

All predictors entered linearly after standardisation.

- **Model fitting:** Ridge-penalised Cox models. Nested cross-validation with 5 outer folds stratified on the event (seed 42). The penalty was selected in inner folds by cross-validated partial likelihood [Verweij 1993] from the grid 0.01, 0.1, 1, 10 and 100.
- **Data handling:** Imputation and standardisation were fitted on training partitions only.
- **Discrimination:** Harrell's C [Harrell 1982] of the pooled out-of-fold linear predictors.
- **Confidence intervals for ΔC:** Paired, event-stratified subject bootstrap (1,000 resamples) on the fixed out-of-fold predictions. These intervals do not include model-refitting variability.
- **Primary comparison:** M3 vs M1 for all-cause death.
- **Success criterion:** Lower 95% confidence limit of ΔC > 0.
- **Benchmark:** A point estimate of ΔC ≥ 0.01 was prespecified as a benchmark. The protocol called it a "clinical relevance" threshold, but it is not linked to a clinical decision, so we refer to it as a prespecified benchmark.
- **Multiplicity:** Each index had one primary test, and no multiplicity correction was applied.
- **Additional sensitivity model:** The protocol panel used by protocol v2 also contained a sensitivity model, M0 + PFC + LH-PAC robust modulation index. LH-PAC is not part of the present question. Its result is shown only in the Supplement (S2 and the internal report).

Supportive analyses had no success criteria:
- multiple imputation in the 563 signal-eligible patients, triggered because complete-case loss (9.8%) exceeded 5%. Missing values occurred in four covariates: NT-proBNP (54 patients), LVEF (2), creatinine (1) and sodium (1) (Supplementary Table S17).
  - In each of m = 20 imputations, a chained-equations imputer with posterior sampling (scikit-learn IterativeImputer) was fitted on the predictor matrix of each training partition only and applied to the corresponding held-out partition. This was done for the inner partitions used for penalty selection and for the outer training partitions used for the final fit. Outcomes and follow-up times were not used by the imputer.
  - Outer folds were the same across imputations.
  - Within each imputation, the variance of the paired ΔC was the squared standard error from a paired bootstrap (500 resamples) on that imputation's fixed out-of-fold predictions. Estimates and variances were combined with Rubin's rules;
- cardiac death;
- death or transplantation;
- M2 vs M0;
- a descriptive Cox model of the log-transformed index per SD adjusted for M0 covariates, with Wald CI, subject-level bootstrap CI (2,000 resamples) and a Schoenfeld test.

The log transformation was chosen before outcomes were examined: for PFC after an earlier exploratory cohort, and for OTIA from its outcome-free skewness.

**Post hoc analyses.** All post hoc analyses were defined and frozen in writing before they were run.
- **Penalty grid:** Because all selected penalties were at the upper limit of the grid, we repeated the primary analysis with the grid extended to 10,000.
- **Reviewer analyses** (prompted by an external review):
  1. ΔC within each outer fold, and a summary weighted by the number of comparable pairs.
  2. Repeated nested cross-validation with 20 split seeds. This shows split sensitivity and is not a confidence interval.
  3. A refit-inclusive bootstrap: 1,000 unstratified subject-level resamples, in each of which the whole nested cross-validation was rerun.
     - Outer (5) and inner (3) folds were formed by stratified group k-fold, with the original patient as the group, so that copies of a patient never fall in both training and test partitions.
     - Seeds were as in the analysis.
     - The code checked every outer and inner split (no patient in both partitions; every row tested once in the outer cross-validation) and would have stopped on any violation.
     - C was computed on the pooled out-of-fold predictions, counting duplicated patients with their multiplicity.
     - We report the 2.5th–97.5th percentiles as an approximate bootstrap percentile range. Each tail rests on about 25 replicates. We also report order-statistic bounds that reflect only the finite number of resamples. The range does not correct the bias of the cross-validation estimate.
     - The grouped splitter was also run once on the original cohort without resampling, beside the primary split.
  4. Uno's C truncated at τ = 1,095 days [Uno 2011]. τ is below the 5th percentile of survivors' follow-up in the full cohort (1,405 days), so the censoring weights are stable.
  5. Within-fold ΔC with refit-inclusive uncertainty (prompted by a third review). In the same 1,000 resamples and grouped cross-validation as item 3, each held-out fold's C and number of comparable pairs were kept, and the pair-weighted within-fold ΔC was computed in every resample. In this summary, both patients of every pair are scored by the same fitted model, so it is not affected by differences in score scale between folds. The pooled C of every resample reproduced item 3 exactly. The within-fold estimate with the grouped splitter in the original cohort is reported beside the pooled estimate.
- **Comparable pairs:** As in the C implementation, a patient with an event at time t_i was compared with patient j if t_j > t_i, or if t_j = t_i and j was censored; risk-score ties counted one half. Copies of one patient in a bootstrap sample therefore never form a pair with each other.
- **Interpretation of resampling summaries:** The share of resamples with ΔC ≥ 0.01 is reported descriptively. It is not a probability that the true gain exceeds 0.01.
- **Recomputation:** We saved the out-of-fold predictions and recomputed C and ΔC with a separately written implementation.

### 2.8 Measurement validity (outcome-free)

To separate "the index does not measure the intended property" from "the property does not carry prognostic information", we ran four outcome-free checks. None changed an index definition or processing setting.

1. **Ties and peak refinement in the whole analysed cohort.**
   - Every analysis window was rebuilt with the pipeline's own functions; the recomputed values matched the saved ones for all 563 patients.
   - We counted windows and patients containing ties. The tie rate of a window is the share of its length-3 patterns that contain equal values.
   - We flagged R peaks whose refined time stayed on the 200 Hz grid (refinement not applied).
   - A subsample (82 patients with a non-zero window-median tie rate and 40 without) was additionally re-detected without refinement.
2. **Generic synthetic controls.** Single windows of 600, 1,000 and 1,400 beats (MUSIC median 979), continuous and quantised to the 200 Hz grid, 200 replicates each.
   - Negative (time-reversible) controls: white noise and linear Gaussian AR(2).
   - Positive controls: a nonlinear asymmetric process and a weaker 30:70 mixture of it with AR(2).
   - Generator equations are given with Supplementary Table S5.
3. **Window-matched surrogates.** For each analysis window, three IAAFT surrogates were generated [Schreiber 1996].
   - Each surrogate has exactly the values of the window and approximately its power spectrum. The algorithm alternates spectral matching and rank ordering, for at most 100 iterations; diagnostics of the surrogates actually used are in Supplementary Table S18.
   - The usual reference for such surrogates is a stationary linear Gaussian process, possibly observed through a static monotonic transformation.
   - PFC and OTIA of the surrogates were summarised with the analysis rule: mean over the three surrogates, then median over windows.
   - We report the share of patients and windows whose observed value exceeded this reference. This is a descriptive contrast, not a formal test: with three surrogates per window no rejection rate is defined. Differences can also arise from nonstationarity or imperfect spectral matching, not only from irreversibility. We therefore also report the contrast in windows with close spectral matching, with converged surrogates and without ties.
4. **Within-recording agreement.** Agreement between the summaries of odd- and even-numbered night windows of the same recording, in patients with ≥ 4 windows, as ICC(2,1) [Shrout 1979]. This is not test–retest reliability across nights. We also computed correlations with the comparator indices.

**Software and reproduction.** Analyses used Python 3.12 with NumPy, pandas, SciPy, scikit-learn and the WFDB package. Exact package versions are listed in `requirements-lock.txt`, and one script (`scripts/reproduce_music.sh`) runs every MUSIC step in order from the raw files [repository link to be added]. In a clean checkout, the script regenerated every saved MUSIC result, intermediate file and manuscript table without numerical differences. The only differences were a logging column added to the code after the primary runs and the recorded code digests; the run also exposed, and we fixed, a digest check that failed once a result log had been appended to a frozen definition [source: docs/music_r3_ek_analizler_tanim.md].

### 2.9 Ethics

[To be completed: MUSIC was approved by the ethics committees of the participating hospitals and patients gave informed consent according to the original publications. Confirm wording against the dataset documentation and the target journal's policy for secondary analysis of de-identified open data.]

Patient and public involvement: [none — to be confirmed by the authors].

## 3. Results

### 3.1 Participants

Participant flow is shown in Table 2 and Supplementary Table S3.
- **Holter recordings:** 936 of 992 enrolled patients had one.
- **Largest losses:**
  - The sinus-rhythm requirement excluded 285 patients, including a disproportionate share of deaths: 100 of 253.
  - The night-window rule excluded 71 patients.
- **Outcome coding:** Of the 563 patients with sufficient night windows, 126 died. The remaining 437 comprised 424 survivors with a blank exit code, 7 patients lost to follow-up and 6 transplant recipients.
- **Missing data:** 55 of the 563 signal-eligible patients had at least one missing covariate, mostly NT-proBNP (Supplementary Table S17).
- **Analysis cohort:** 508 patients with 116 deaths (88 cardiac). The 392 patients without an observed death comprised 382 alive at the administrative end of follow-up, 4 lost to follow-up and 6 transplant recipients. The 122 events of the composite outcome are the 116 deaths plus 6 transplantations.

Baseline characteristics are given in Table 1: median age 63 years, 29.5% women, median LVEF 35%, 19.1% in NYHA class III. Patients who died were older, had lower LVEF and higher NT-proBNP, and were more often in NYHA class III. Median PFC and OTIA were similar in patients who died and in those without an observed death.

### 3.2 Primary analysis

The model hierarchy had moderate discrimination (Table 3):

| Model | Cross-validated C |
|---|---|
| M0 | 0.698 |
| M1 | 0.702 |

Neither index met the prespecified criterion (Table 4):

| Comparison | ΔC (95% CI) | C of M3 |
|---|---|---|
| M1 + PFC vs M1 | −0.0019 (−0.0042 to 0.0001) | 0.700 |
| M1 + OTIA vs M1 | 0.0033 (−0.0032 to 0.0088) | 0.705 |

These intervals are conditional on the fitted out-of-fold predictions.

### 3.3 Supportive analyses

All supportive estimates had confidence intervals that included zero (Table 4):

| Analysis | PFC ΔC (95% CI) | OTIA ΔC (95% CI) |
|---|---|---|
| Multiple imputation (n = 563, 126 deaths) | −0.0021 (−0.0076 to 0.0035) | 0.0008 (−0.0062 to 0.0078) |
| Cardiac death | 0.0018 (−0.0093 to 0.0141) | 0.0013 (−0.0115 to 0.0138) |
| Death or transplantation | 0.0018 (−0.0069 to 0.0095) | −0.0018 (−0.0106 to 0.0054) |
| Index added to M0 | −0.0016 (−0.0042 to 0.0009) | −0.0015 (−0.0117 to 0.0070) |

In the descriptive Cox models (Table 5):

| Index | HR per SD of log(index) | Wald 95% CI | Bootstrap 95% CI |
|---|---|---|---|
| PFC | 1.02 | 0.80 to 1.31 | 0.75 to 1.37 |
| OTIA | 0.85 | 0.69 to 1.05 | 0.65 to 1.05 |

The global Schoenfeld tests did not indicate a departure from proportional hazards (p = 0.59 and 0.72).

### 3.4 Post hoc sensitivity analyses

- **Extended penalty grid:** α = 100 was selected in every outer fold of M1 and M3, and all estimates were unchanged (Supplementary Table S1).
- **Recomputation:** Recomputing from the saved out-of-fold predictions with a separate implementation reproduced every C and ΔC exactly (Supplementary Table S2).
- **Within-fold ΔC** (Supplementary Table S8):

  | Comparison | Pair-weighted ΔC | Folds with ΔC > 0 |
  |---|---|---|
  | M1 + PFC vs M1 | −0.0004 | 2 of 5 |
  | M1 + OTIA vs M1 | 0.0039 | 4 of 5 |
  | M0 + OTIA vs M0 | 0.0005 | 4 of 5 |

  For M0 + OTIA vs M0, the sign was opposite to the pooled estimate of −0.0015.
- **Repeated cross-validation over 20 split seeds** (Supplementary Table S9):

  | Comparison | Median ΔC | Range | ΔC ≥ 0.01 |
  |---|---|---|---|
  | PFC | −0.0010 | −0.0051 to 0.0062 | 0 of 20 |
  | OTIA | 0.0027 | −0.0047 to 0.0148 | 1 of 20 |

  OTIA's ΔC was positive in 17 of 20 repeats.
- **Refit-inclusive bootstrap**, approximate percentile range (all 1,000 resamples successful; Supplementary Table S10):

  | Comparison | Median ΔC | 2.5th–97.5th percentile |
  |---|---|---|
  | PFC | −0.0018 | −0.0098 to 0.0081 |
  | OTIA | 0.0012 | −0.0083 to 0.0141 |

  These ranges are wider than the fixed-prediction intervals, about 4.1 times for PFC and 1.9 times for OTIA. For OTIA, the upper end exceeds the 0.01 benchmark.
  - Because of the finite number of resamples, the upper end is uncertain: 99% bounds 0.0058 to 0.0119 for PFC and 0.0124 to 0.0166 for OTIA.
  - ΔC ≥ 0.01 occurred in 1.7% of resamples for PFC and 7.2% for OTIA.
  - The first 200 resamples reproduced an earlier 200-replicate run exactly.
- **Pooled and within-fold ΔC side by side** (Table 6, Figure 2; Supplementary Tables S15 and S16):

  | Comparison | Pooled, primary split (fixed-prediction 95% CI) | Pooled, grouped split (refit range) | Within-fold, primary split | Within-fold, grouped split (refit range) |
  |---|---|---|---|---|
  | M1 + PFC vs M1 | −0.0019 (−0.0042 to 0.0001) | −0.0034 (−0.0098 to 0.0081) | −0.0004 | −0.0045 (−0.0106 to 0.0071) |
  | M1 + OTIA vs M1 | 0.0033 (−0.0032 to 0.0088) | 0.0013 (−0.0083 to 0.0141) | 0.0039 | −0.0007 (−0.0073 to 0.0144) |

  - For PFC, the within-fold refit range ended below 0.01, also when its Monte Carlo error is considered (bounds of the upper end 0.0052 to 0.0089). The upper end of the pooled range was less certain (0.0058 to 0.0119). Both are approximate ranges for this procedure and do not correct the bias of the cross-validation estimate, so we do not treat either as a firm exclusion of 0.01.
  - For OTIA, both refit ranges extended above 0.01 (pooled 0.0141, within-fold 0.0144).
  - Point estimates for OTIA ranged from −0.0007 to 0.0039, depending on the splitter and on pooled vs within-fold aggregation. For M0 + OTIA vs M0, the grouped splitter changed the sign of the pooled estimate (0.0011 vs −0.0015 with the primary split).
  - ΔC ≥ 0.01 occurred in 1.0% (PFC) and 9.0% (OTIA) of within-fold resamples; these shares are descriptive.

![Figure 2. ΔC for M1 + index vs M1 across the prespecified analysis and the post hoc sensitivity analyses. Circles with lines: fixed-prediction 95% CIs; squares with dotted lines: median and range over 20 split seeds (not an interval); diamonds with lines: estimate in the original cohort with the grouped splitter and the 2.5th–97.5th percentiles of 1,000 refit-inclusive bootstrap resamples (approximate); open circle: within-fold estimate with the primary splitter (no interval). Solid vertical line: zero; dashed vertical line: prespecified benchmark of 0.01.](figures/fig2_delta_c_summary.png)
- **Uno's C at three years** (Supplementary Table S11):

  | Comparison | ΔUno C (95% CI) |
  |---|---|
  | PFC | −0.0024 (−0.0052 to −0.0001; fixed-prediction interval, not evidence of harm) |
  | OTIA | 0.0029 (−0.0044 to 0.0090) |

### 3.5 Measurement validity

**Ties and refinement in the signal-eligible cohort, n = 563 (Supplementary Tables S4 and S12).**
- Ties occurred in at least one analysis window in 173 of 563 patients; the window-median tie rate was non-zero in 82.
- Ties occurred in 872 of 6,126 windows, with a mean triplet tie rate of 0.014.
- Without parabolic refinement (subsample), about 0.19 of triplets contained a tie.
- A median of 0.4% of R peaks per patient stayed unrefined; more than 1% did so in 246 patients. The share of unrefined peaks correlated with the window-median tie rate (ρ = 0.60).
- OTIA's tie encoding therefore affected a minority of windows, and its result mainly concerns ordinal transition irreversibility in general. The analysis does not isolate any prognostic contribution of the tie encoding.

**Generic synthetic controls (Figure 1; Supplementary Table S5).**

![Figure 1. Median PFC and OTIA in single synthetic windows of 600, 1,000 and 1,400 beats (continuous sampling, 200 replicates per cell): two time-reversible controls (white noise, linear AR(2)), a strongly asymmetric process (G3) and a weak mixture (30% G3, 70% AR(2)). Solid line: MUSIC patient median; dashed line: median of the window-matched IAAFT surrogates. Values and 95th percentiles are in Supplementary Table S5.](figures/fig1_synthetic_controls.png)
- Single windows of a time-reversible AR(2) process of 1,000 beats gave a median PFC of 0.109; the MUSIC patient median is 0.0966.
- For OTIA the corresponding AR(2) value was 0.0055 continuous and 0.016 quantised; the MUSIC patient median is 0.0201.
- Both indices detected the strong positive control (AUC ≈ 1.0). Neither separated the weak asymmetric control (30% asymmetric process, 70% AR(2)) from AR(2).
- PFC separated the two reversible controls: it was higher for white noise than for AR(2), and it decreased with window length. Its value for a reversible process therefore depends on the spectrum and the window length.
- Because these generic controls do not match the patients' spectra, and single windows are compared with medians over several windows, they do not show what produced the patient values.

**Window-matched IAAFT surrogates (Supplementary Tables S13 and S14).**

| Index | Observed median | Surrogate median | Patients with observed > surrogate |
|---|---|---|---|
| PFC | 0.0962 | 0.0620 | 96% |
| OTIA | 0.0206 | 0.0067 | 99% |

- At the window level, observed values exceeded the surrogates in 88% (PFC) and 86% (OTIA) of windows. This held in every window-length band.
- These are shares of patients or windows whose observed value exceeded the surrogate mean, not rejection rates of a formal test.
- Diagnostics (Supplementary Table S18): the regenerated surrogates matched the saved ones in all 6,126 windows, and their values were exactly those of the windows. Median spectral mismatch was 0.6% (interquartile range 0.5% to 1.1%; 99th percentile 10.9%). In 25% of windows at least one surrogate reached the 100-iteration cap. The surrogates contained fewer ties than the observed windows (mean triplet tie rate 0.012 vs 0.014).
- The share of windows with observed > surrogate was similar or higher in windows with close spectral matching (mismatch ≤ median: PFC 92%, OTIA 87%), in windows whose surrogates had all converged (91%, 87%) and in windows without ties (87%, 86%).
- The contrast shows that both indices respond to features of the recordings that the surrogates do not reproduce. These features may include nonlinearity, irreversibility or nonstationarity; the comparison cannot tell them apart.

**Reproducibility and correlations (Supplementary Tables S6 and S7).**
- Agreement between odd- and even-window summaries of the same recording: ICC 0.76 for PFC and 0.79 for OTIA, compared with 0.82 (RMSSD) to 0.98 (mean RR) for the comparators.
- PFC correlated with RMSSD (ρ = 0.69) and inversely with DFA α1 (ρ = −0.46).
- OTIA correlated inversely with DFA α1 (ρ = −0.52).

## 4. Discussion

### 4.1 Principal findings

In ambulatory patients with chronic HF in sinus rhythm, neither index showed a demonstrated incremental improvement in mortality discrimination beyond clinical covariates and established HRV indices.

All supportive intervals included zero, but point estimates varied in sign across analyses.
- **PFC:** The estimated gains were small across all sensitivity analyses. The largest single split estimate was 0.0062. The upper ends of the refit-inclusive ranges were 0.0081 (pooled) and 0.0071 (within-fold); these are approximate ranges for this procedure, and we do not interpret them as a firm exclusion of 0.01. In the post hoc Uno analysis, the fixed-prediction interval lay just below zero; this does not establish harm.
- **OTIA:** The fixed-prediction interval lay below the benchmark. However, the approximate refit-inclusive ranges, pooled and within-fold, did not exclude it, and one of 20 split seeds gave ΔC ≥ 0.01. The way ΔC was aggregated also mattered: with the grouped splitter, the pooled ΔC was 0.0013 and the within-fold ΔC −0.0007. The data are compatible with no gain and with a small gain. They do not show a gain.

### 4.2 What the indices measured

The measurement checks separate two questions: whether the indices capture something in the signal, and whether that something is prognostic.
- **Contrast with surrogates:** Against window-matched IAAFT surrogates, both indices were higher in nearly all patients. The indices therefore respond to features of the recordings that the surrogates do not reproduce. This is a descriptive contrast, not a test, and it does not identify which feature is responsible.
- **What the structure is:** The surrogate test cannot identify this structure as time irreversibility specifically. The generic AR(2) and white-noise controls showed that, in single windows of this length, a reversible process can produce PFC values of the same size as the patient medians. The weak positive control was detected by neither index. PFC also tracked short-term variability (RMSSD). Its values are therefore not evidence of time irreversibility on their own.
- **OTIA ties:** OTIA's tie encoding affected a minority of windows. Its inverse correlation with DFA α1 suggests overlap with complexity measures already in M1.

### 4.3 Interpretation

Other explanations are possible, and our design cannot distinguish between them:
1. The information may overlap with asymmetry and complexity indices in M1.
2. Within an HF population, between-patient variation in these indices may be unrelated to mortality risk.
3. Nocturnal windows without sleep staging may add noise.

Adding the nonlinear HRV indices to clinical covariates and linear HRV also changed C little (M0 0.698 vs M1 0.702; not a prespecified test). M1 is a comprehensive prespecified comparator, not an established best-performing clinical benchmark, and this change does not show how much room remains for a different marker. Markers not included here, such as heart rate turbulence [Cygankiewicz 2008], may behave differently.

### 4.4 Strengths and limitations

**Strengths**
- Prespecified protocols and a comprehensive prespecified comparison model.
- Nested penalty selection.
- Outcome-blind signal processing enforced in code.
- Saved predictions with a separate recomputation.
- Explicit measurement-validity checks.
- Open reporting of deviations.

**Limitations**
- **Protocols and their timing:** The protocols were not publicly registered. The OTIA protocol was written after the PFC results and M1's performance were known, and the invalid first PFC run was seen before the valid run.
- **Post hoc analyses:** All reviewer-prompted analyses were post hoc.
- **Uncertainty of ΔC:** The primary intervals do not capture refitting variability and were narrower than the refit-inclusive ranges in this study. The refit-inclusive ranges are approximate, based on 1,000 replicates, and their endpoints still carry Monte Carlo error. The choice of splitter and pooled vs within-fold aggregation shifted ΔC by a few thousandths (Table 6).
- **Selected cohort:** The rhythm and device exclusions removed 104 of the 253 deaths among patients with a Holter recording (rhythm 100, device 4). All eligibility steps together removed 150 of 266 deaths. The results apply to patients in sinus rhythm without pacing devices who have adequate night recordings. Imputation does not address this selection.
- **Sample size:** No formal sample size calculation or precision target was set, and the data do not resolve increments of the size discussed here (about 0.01 in C) precisely.
- **Outcome adjudication:** Causes of death and their adjudication come from the original MUSIC study. [Authors to confirm from the original publications how deaths were adjudicated and whether adjudicators were blinded; this is separate from the blinding of our feature extraction.]
- **Scope of evaluation:**
  - Calibration and decision-curve analysis were not done, because the question is limited to ranking; no usable risk model was developed or validated, and no absolute risk predictions are reported.
  - Heterogeneity across centres, subgroups and fairness were not examined.
  - No sleep staging was available.
  - The cohort was recruited in 2003–2004 in one country.

### 4.5 Implications

New HRV indices should be shown to measure their target property at realistic window lengths, against reversible and irreversible synthetic controls, before their prognostic value is tested. Group differences in development data are not sufficient. Incremental value should then be judged against strong baselines, with uncertainty that includes model refitting.

## 5. Conclusions

In this selected MUSIC cohort, adding PFC or OTIA to a prespecified clinical and HRV model did not meet the criterion for improved all-cause mortality discrimination. The refit-inclusive sensitivity analyses did not rule out a ΔC of 0.01 for OTIA. Both indices were generally higher in observed recordings than in matched IAAFT surrogates, but this comparison does not establish that either index specifically measures physiological time irreversibility.

## Data and code availability

MUSIC is available from PhysioNet (doi:10.13026/z3m7-rf58). [Repository link to be added: code, frozen protocols and post hoc definitions with SHA-256 digests, dated deviation logs, environment lockfile, the regeneration script and aggregate results. Patient-level derived tables and out-of-fold predictions will not be posted.]

## Funding, competing interests, author contributions

[To be completed by the authors.]

## References

Each reference was verified at DOI level (Crossref/PubMed/DataCite; see docs/music_kaynakca_dogrulama.md and the R1 log). Retraction status was not checked. Reference style is to be set for the target journal.

1. Bian C, et al. Modified permutation-entropy analysis of heartbeat dynamics. Phys Rev E. 2012. doi:10.1103/physreve.85.021906
2. Collins GS, et al. TRIPOD+AI statement: updated guidance for reporting clinical prediction models that use regression or machine learning methods. BMJ. 2024;385:e078378. doi:10.1136/bmj-2023-078378
3. Cygankiewicz I, et al. Heart rate turbulence predicts all-cause mortality and sudden death in congestive heart failure patients. Heart Rhythm. 2008;5(8):1095–1102. doi:10.1016/j.hrthm.2008.04.017
4. Goldberger AL, et al. PhysioBank, PhysioToolkit, and PhysioNet. Circulation. 2000. doi:10.1161/01.CIR.101.23.e215
5. Guzik P, et al. Heart rate asymmetry by Poincaré plots of RR intervals. Biomed Tech. 2006. doi:10.1515/bmt.2006.054
6. Harrell FE, et al. Evaluating the yield of medical tests. JAMA. 1982. doi:10.1001/jama.1982.03320430047030
7. Martínez JH, et al. Detection of time reversibility in time series by ordinal patterns analysis. Chaos. 2018. doi:10.1063/1.5055855
8. Martín-Yebra A, et al. The MUSIC database: sudden cardiac death in heart failure patients. Computing in Cardiology. 2024. doi:10.22489/CinC.2024.355
9. MUSIC (Sudden Cardiac Death in Chronic Heart Failure), version 1.0.1. PhysioNet. doi:10.13026/z3m7-rf58
10. Porta A, et al. Assessment of cardiovascular regulation through irreversibility analysis of heart period variability. Phil Trans R Soc A. 2009. doi:10.1098/rsta.2008.0265
11. Schreiber T, Schmitz A. Improved surrogate data for nonlinearity tests. Phys Rev Lett. 1996;77:635. doi:10.1103/PhysRevLett.77.635
12. Shrout PE, Fleiss JL. Intraclass correlations: uses in assessing rater reliability. Psychol Bull. 1979. doi:10.1037/0033-2909.86.2.420
13. Uno H, et al. On the C-statistics for evaluating overall adequacy of risk prediction procedures with censored survival data. Stat Med. 2011. doi:10.1002/sim.4154
14. Vázquez R, et al. The MUSIC Risk score: a simple method for predicting mortality in ambulatory patients with chronic heart failure. Eur Heart J. 2009;30(9):1088–1096. doi:10.1093/eurheartj/ehp032
15. Verweij PJM, van Houwelingen HC. Cross-validation in survival analysis. Stat Med. 1993. doi:10.1002/sim.4780122407
16. Voss A, et al. Short-term vs. long-term heart rate variability in ischemic cardiomyopathy risk stratification. Front Physiol. 2013;4:364. doi:10.3389/fphys.2013.00364
17. Yao W, et al. Equal heartbeat intervals and their effects on the nonlinearity of permutation-based time irreversibility. Phys Lett A. 2019. doi:10.1016/j.physleta.2019.03.002
18. Zanin M, et al. Assessing time series reversibility through permutation patterns. Entropy. 2018. doi:10.3390/e20090665
19. Zanin M, Papo D. Algorithmic approaches for assessing irreversibility in time series: review and comparison. Entropy. 2021. doi:10.3390/e23111474

## Supplement

The TRIPOD+AI checklist mapping is in docs/manuscript/tripod_ai_checklist_music.md. Supplementary Tables S1–S18 are in docs/manuscript/music_manuscript_tables.md.

### Supplementary Note 1. Worked OTIA example with ties

Take the series 1, 2, 3, 3, 1, 2, 3, 3, 1, 2, 3, 3 (a rising ramp with a plateau, then a drop). Its ten overlapping triplets are the weak-order patterns A = (0,1,2) rising, B = (0,1,1) rise then plateau, C = (1,1,0) plateau then drop, D = (2,0,1) drop then rise, in the order A, B, C, D, A, B, C, D, A, B. Patterns B and C contain a tie, so the tie rate is 5/10 = 0.5.

The nine transitions are A→B (3), B→C (2), C→D (2) and D→A (2). Under time reversal each pattern is reversed (A becomes (2,1,0), B and C swap, D becomes (1,0,2)) and each transition changes direction, so A→B maps to C→(2,1,0), B→C maps to itself, C→D maps to (1,0,2)→B and D→A maps to (2,1,0)→(1,0,2). Only B→C occurs in both directions. The Jensen–Shannon divergence between the forward and reversed transition distributions is therefore 0.5 × (7/9 + 7/9) = 7/9 ≈ 0.778 bits, and the reversed series gives the same value. A reversible counterpart, 1, 2, 2 repeated, whose reversal is a shifted copy of itself, gives 0 with every triplet tied. Both cases are unit tests of the implementation.
