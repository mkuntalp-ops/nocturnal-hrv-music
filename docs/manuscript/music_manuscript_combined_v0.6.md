# Incremental discrimination of all-cause mortality by two nocturnal heart rate variability indices in chronic heart failure: an internal evaluation in the MUSIC cohort


Mehmet Kuntalp, Damla Gürkan Kuntalp

Department of Electrical and Electronics Engineering, Dokuz Eylül University, İzmir, Türkiye

Corresponding author: Mehmet Kuntalp (mehmet.kuntalp@deu.edu.tr)

## Abstract

**Background.** Two time-irreversibility indices derived from RR series have been proposed: Poincaré flow curl (PFC) and a tie-aware ordinal transition irreversibility asymmetry (OTIA). In exploratory comparisons in open development data, OTIA differed between recordings from patients with heart failure (HF) and controls across 24-h windows but not in post hoc selected low-heart-rate windows, and PFC did so only in those low-heart-rate windows. Whether either adds prognostic discrimination to established clinical and HRV predictors is unknown. We therefore evaluated, by internal cross-validation, whether either index improves the discrimination of all-cause death beyond such predictors; no model was developed for clinical use.

**Methods.** We studied ambulatory patients with chronic HF (NYHA II–III) enrolled in 2003–2004 at the HF clinics of eight Spanish university hospitals (open MUSIC cohort, PhysioNet version 1.0.1), restricted to sinus rhythm without pacing devices and with at least two clean night windows and complete data. Both indices were computed from clean 15-min windows recorded between 00:00 and 06:00. Signal processing and feature extraction were performed blind to outcomes. The PFC protocol was frozen before the data were downloaded; one outcome-coding error was corrected afterwards and is disclosed. The OTIA protocol was frozen after the PFC results were known, but before any association between OTIA and outcome had been examined. The primary outcome was all-cause death over the whole follow-up (median 1,839 days). Ridge Cox models were evaluated by nested 5-fold cross-validation. For each index, the prespecified criterion was a lower 95% confidence limit of the difference in Harrell's C (ΔC) above zero when the index was added to a model with 11 clinical covariates, 4 linear and 7 nonlinear HRV indices (M1). Discrimination was the only performance measure; calibration was not assessed. Post hoc analyses addressed measurement validity, split sensitivity and model-refitting uncertainty.

**Results.** The analysis cohort comprised 508 of 992 enrolled patients, with 116 deaths. M1 had a cross-validated C of 0.702.
- **PFC:** ΔC −0.0019 (95% CI −0.0042 to 0.0001).
- **OTIA:** ΔC 0.0033 (−0.0032 to 0.0088).

Neither index met the criterion. In post hoc analyses with model refitting (1,000 bootstrap resamples), approximate percentile ranges for ΔC were −0.0098 to 0.0081 (PFC) and −0.0083 to 0.0141 (OTIA) for the pooled ΔC, and −0.0106 to 0.0071 and −0.0073 to 0.0144 for a within-fold ΔC in which both patients of every pair are scored by the same fitted model. In the 563-patient signal-eligible cohort, the patient median of each index over night windows exceeded the corresponding median of window-matched IAAFT surrogate references (mean of three surrogates per window) in 96% of patients for PFC and 99% for OTIA (descriptive contrast), and ties were present in at least one analysis window in 173 patients.

**Conclusions.** In this selected MUSIC cohort, adding PFC or OTIA to a prespecified clinical and HRV model did not meet the criterion for improved all-cause mortality discrimination. The refit-inclusive sensitivity analyses did not rule out a ΔC of 0.01 for OTIA. Both indices were generally higher in observed recordings than in matched IAAFT surrogates, but this comparison does not establish that either index specifically measures physiological time irreversibility.

**Registration.** Not registered. The protocols were frozen with SHA-256 digests and are available with the code at <https://github.com/mkuntalp-ops/nocturnal-hrv-music>.

**Keywords:** heart rate variability; time irreversibility; heart failure; prognosis; incremental value; Holter

## 1. Introduction

Autonomic markers derived from ambulatory ECG carry prognostic information in chronic heart failure (HF). In the MUSIC (MUerte Súbita en Insuficiencia Cardiaca) study, heart rate turbulence independently predicted all-cause mortality in patients in sinus rhythm [Cygankiewicz 2008]. In patients with ischaemic HF, nonlinear HRV indices discriminated high-risk patients [Voss 2013]. Separating patients with HF from controls is a different task from ranking patients with HF by their future risk of death. A new index therefore has to be tested against a model that already contains established clinical and HRV predictors.

Time irreversibility of heart period dynamics is one candidate source of additional information. Established measures include:
- the Porta and Guzik asymmetry indices [Porta 2009; Guzik 2006];
- ordinal-pattern approaches that compare forward and time-reversed pattern statistics [Martínez 2018; Zanin 2018; reviewed in Zanin 2021].

At typical Holter sampling rates, equal successive RR values ("ties") are common, and how they are handled affects permutation-based measures: permutation entropy [Bian 2012] and permutation-based irreversibility [Yao 2019].

We developed two indices:
- **PFC** compares the curl of the forward and time-reversed displacement fields in a standardised Poincaré embedding.
- **OTIA** is a Jensen–Shannon divergence between forward ordinal transitions and their time-reversed conjugates on an alphabet that encodes ties. It is an incremental combination of existing elements: transitions between successive ordinal patterns, as in ordinal partition transition networks [McCullough 2015]; an alphabet in which equal values form patterns of their own [Bian 2012]; and a Jensen–Shannon comparison of forward and time-reversed ordinal statistics, as in TiROP [Martínez 2018].

Both indices were specified before accessing MUSIC using synthetic benchmarks and exploratory comparisons in three open-access PhysioNet databases, distributed under the Open Data Commons Attribution License v1.0 [Goldberger 2000]. We used their published beat-annotation files (RR intervals; no ECG waveforms were processed): 54 healthy and 29 HF 24-h Holter recordings with 128 Hz annotation resolution in `nsr2db` and `chf2db`, and 20 young and 20 older supine recordings with 250 Hz resolution in `fantasia` (118 recordings passing quality control). In those exploratory comparisons (Benjamini–Hochberg false-discovery-rate adjustment across the 10 candidate metrics within each window selection and comparison; repository file `results/physionet_refinement_univariate.csv`), Two window selections were compared: up to 12 clean windows across the 24 h, and the three lowest-heart-rate windows among those with an absolute linear RR trend of at most 15 ms/min (all windows were ranked if fewer than three met this limit). OTIA was lower in HF than in healthy recordings across the 24 h (q = 0.017) but not in the low-heart-rate windows (q = 0.53), and lower in older than in young recordings in the low-heart-rate windows (q = 0.022; q = 0.053 across the 24 h). PFC (`pfc_rms_multi`) separated HF from healthy recordings in the low-heart-rate windows (q < 0.001) but not clearly across the 24 h (q = 0.067), and did not separate older from young recordings in either selection (q = 0.17). The low-heart-rate selection was post hoc and exploratory. These mixed results motivated testing fixed nocturnal windows in an independent HF cohort.

We asked whether PFC and OTIA, computed from nocturnal Holter recordings, improve the discrimination of all-cause death beyond clinical covariates and established linear and nonlinear HRV indices. The question concerns discrimination only. We did not aim to develop a model for absolute risk prediction or clinical use.

## 2. Methods

### 2.1 Data source and study design

We used MUSIC version 1.0.1, distributed by PhysioNet under the Open Database License [MUSIC dataset; Goldberger 2000].
- **Enrolment:** 992 consecutive ambulatory patients with chronic HF (NYHA class II–III), from the HF clinics of eight Spanish university hospitals, between April 2003 and December 2004.
- **Follow-up:** Until November 2008 [Vázquez 2009; Martín-Yebra 2024; dataset documentation].
- **Baseline assessment:** A 24-h Holter recording (3 leads in 96% of patients, according to the dataset documentation) and clinical, echocardiographic and laboratory assessment.

This is a secondary analysis of incremental discrimination. All index definitions and hyperparameters (grid size, kernel bandwidth, lags 1 and 2 for PFC, length-3 13-state alphabet for OTIA, and three-point parabolic R-peak refinement) were fixed in that earlier synthetic and open-PhysioNet development work before MUSIC was accessed. Prediction models were fitted and evaluated within MUSIC by nested cross-validation; there is no external validation of a fixed model. Reporting follows TRIPOD+AI [Collins 2024]; the checklist is in the Supplement.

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

Median follow-up in the analysis cohort was 1,839 days observed and 1,875 days by reverse Kaplan–Meier [source: results/music_r1_summary.json]. Both are longer than the 44-month median follow-up reported in 2008 for the MUSIC sinus-rhythm cohort [Cygankiewicz 2008], in 2009 for all 992 patients [Vázquez 2009] and in the dataset documentation [MUSIC dataset]. The reason for this difference is unknown: neither the reports' abstracts nor the dataset documentation explains it. The earlier analyses may have used a different data cut or definition of follow-up; we did not examine this further. Event counts also differ slightly: the PhysioNet distribution (version 1.0.1) contains 266 deaths among the 992 patients, 205 of them cardiac (Table 2; Supplementary Table S3), consistent with the dataset documentation (94 sudden cardiac, 111 pump failure and 61 non-cardiac deaths), whereas the risk-score report gives 267 and 213 [Vázquez 2009]. The source of this difference is not documented.

### 2.5 ECG processing and index definitions

**Night windows.** The 00:00–06:00 span was located from the documented Holter start time.
- R peaks were detected with the WFDB XQRS detector (with a band-pass fallback detector) and refined by three-point parabolic interpolation.
- Where the local maximum was not a strict peak (for example, a flat top), no refinement was applied and the peak stayed on the 200 Hz sample grid.
- RR series within each gap-free stretch were divided into consecutive 15-min (900-s) windows; a trailing window at the end of a stretch was accepted if it spanned at least 810 s (90% of 15 min).
- A beat was flagged as an artefact or ectopic beat if its RR interval was outside 300–2000 ms or deviated by more than 20% from a 21-beat running median.
- Internal runs of up to three flagged beats were interpolated with shape-preserving piecewise cubic interpolation.
- Up to two uninterpolated flagged beats at the start or end of a window were trimmed; a window was retained if ≤ 5% of its initial beats were flagged, no internal flagged run remained uninterpolated, and the trimmed window contained ≥ 550 beats.
- If more than 12 windows were clean, 12 were selected at evenly spaced positions.
- Lead X was used by default. Leads Y and then Z were used only if lead X yielded fewer than two clean windows; this choice depended on signal quality only.
- Indices were computed per window, and the patient-level value was the median across windows.
- No processing setting was changed after outcomes were seen.

**Comparator indices.**
- **Linear:** mean RR, SDNN, RMSSD, and LF/HF ratio (Welch power spectral density of the 4-Hz shape-preserving piecewise-cubic resampled and linearly detrended RR series, using Hann segments of up to 1,024 samples [256 s] with 50% overlap; LF 0.04–0.15 Hz, HF 0.15–0.40 Hz).
- **Nonlinear:** complex correlation measure [Karmakar 2009], Porta and Guzik asymmetry indices [Porta 2009; Guzik 2006], sample entropy (embedding dimension m = 2, Chebyshev tolerance r = 0.2 × SD, self-matches excluded) [Richman 2000], detrended fluctuation analysis short-term scaling exponent DFA α1 (non-overlapping boxes of 4 to 16 beats) [Peng 1995], deceleration capacity (four-point phase-rectified signal averaging at deceleration anchors RRₙ > RRₙ₋₁ with relative step |RRₙ − RRₙ₋₁| / RRₙ₋₁ < 25%, adapted from the 5% filter of Bauer et al. [Bauer 2006]), and LF spectral flatness (Wiener flatness, the ratio of geometric to arithmetic mean of the Welch power spectrum across 0.04–0.15 Hz [Dubnov 2004], included in M1 as a band-limited spectral-shape baseline; related sub-band spectral entropy features of short-term HRV were used by Shao et al. [Shao 2019]).
- **Porta and Guzik indices as implemented:** with Δₙ = RRₙ₊₁ − RRₙ and points on the line of identity (|Δₙ| ≤ 10⁻¹² ms) excluded, the Porta index is the share of the remaining points with Δₙ < 0 (below the line of identity), and the Guzik index is the share of the summed squared distances to the line of identity (Δₙ²/2) contributed by points with Δₙ > 0 (above the line). Both are uncentred proportions between 0 and 1 (0.5 when the two sides balance), not percentages; a window without off-line points is assigned 0.5. All predictors were standardised before model entry, so this scale does not affect the models.

**PFC (`pfc_rms_multi`).**
1. Each window's RR series is standardised to z (mean 0, SD 1).
2. For lag m, points (zₙ, zₙ₊ₘ) carry displacement vectors (zₙ₊ₘ − zₙ, zₙ₊₂ₘ − zₙ₊ₘ).
3. The displacement field is estimated on a fixed 12 × 12 grid spanning ±2.5 SD in both coordinates, by Nadaraya–Watson regression with a separable Gaussian kernel (bandwidth 0.55 SD; denominator regularised by 10⁻¹²).
4. The same estimate is made for the time-reversed series, on the same grid and in the same coordinates.
5. Curl (∂v~y~/∂x − ∂v~x~/∂y) is computed for both fields by second-order central finite differences at interior grid points and first-order one-sided differences at the grid boundary (`numpy.gradient`).
6. Grid cells are retained if the kernel occupancy of both fields is at least max(0.5, 2% of the maximum occupancy).
7. PFC is the square root of the occupancy-weighted mean squared difference between forward and reversed curl, with weights equal to the normalised mean of the two occupancies.
8. The values for lags 1 and 2 are averaged.

Subtracting the reversed field is intended to remove the curl that a time-reversible process produces in expectation. In a finite window, however, estimation error leaves a non-zero value, which we quantified with synthetic controls (Section 2.8).

**OTIA (`otia_jsd`).**
1. Each overlapping triplet of RR intervals is encoded as one of the 13 weak orderings of three values. Two values count as equal if they differ by ≤ 10⁻⁹ ms.
2. OTIA is the base-2 Jensen–Shannon divergence between the joint distribution of successive symbol transitions and its exact time-reversed conjugate (each symbol reversed, transition direction reversed).

Because R-peak times were refined to sub-sample resolution, we expected ties to arise mainly from peaks that remain on the 200 Hz grid (for example, where a flat-topped or non-strict local maximum leaves the peak unrefined); an RR value can also fall on a 5-ms multiple by chance after refinement. Consistent with this expectation, the share of on-grid peaks correlated with the tie rate across patients (Spearman ρ = 0.60; Supplementary Table S12), which does not establish the source of individual ties. We therefore report the share of peaks on the sample grid separately from RR-level ties (Section 2.8).

**What the two indices add.** Both indices are unsigned magnitudes of a forward–reverse difference: reversing the series leaves each unchanged (verified in unit tests), so neither indicates the direction of temporal asymmetry. The Porta and Guzik indices in M1, by contrast, are directional proportions of successive increments: values above or below 0.5 show which side of the line of identity dominates. PFC is intended to register a difference in the local rotation of the Poincaré displacement field between forward and reversed time, which need not appear as an imbalance of accelerations and decelerations. OTIA uses transitions between successive ordinal patterns rather than pattern frequencies alone, and it treats equal values as patterns of their own instead of breaking ties arbitrarily. Two properties of the estimators matter for interpretation:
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

NT-proBNP was included because its missingness in the outcome-free cohort (9.6%) was below the prespecified threshold of 10%. We fitted this prespecified clinical covariate set within nested cross-validation rather than entering the published MUSIC Risk Score [Vázquez 2009], because that score's variable selection and weights were derived on the same MUSIC cohort and applying them as fixed weights would introduce in-sample optimism.

### 2.7 Statistical analysis

**Prespecified analyses.**

The model hierarchy was:

| Model | Predictors | Number of predictors |
|-------|--------------------------------|--------------------|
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
  4. Uno's C truncated at τ = 1,095 days [Uno 2011]. τ was chosen below the 5th percentile of survivors' follow-up in the full MUSIC cohort (1,405 days, as stated in the frozen definition); in the analysis cohort, the lower quartile of follow-up among patients without an observed death was 1,808 days (Table 1), so at least three quarters of them were followed beyond τ. The stability of the censoring weights was not assessed directly.
  5. Within-fold ΔC with refit-inclusive uncertainty (prompted by a third review). In the same 1,000 resamples and grouped cross-validation as item 3, each held-out fold's C and number of comparable pairs were kept, and the pair-weighted within-fold ΔC was computed in every resample. In this summary, both patients of every pair are scored by the same fitted model, so it is not affected by differences in score scale between folds. The pooled C of every resample reproduced item 3 exactly. The within-fold estimate with the grouped splitter in the original cohort is reported beside the pooled estimate.
- **Comparable pairs:** As in the C implementation, a patient with an event at time t~i~ was compared with patient j if t~j~ > t~i~, or if t~j~ = t~i~ and j was censored; risk-score ties counted one half. Copies of one patient in a bootstrap sample therefore never form a pair with each other.
- **Interpretation of resampling summaries:** The share of resamples with ΔC ≥ 0.01 is reported descriptively. It is not a probability that the true gain exceeds 0.01.
- **Recomputation:** We saved the out-of-fold predictions and recomputed C and ΔC with a separately written implementation.

### 2.8 Measurement validity (outcome-free)

To separate "the index does not measure the intended property" from "the property does not carry prognostic information", we ran four outcome-free checks. None changed an index definition or processing setting.

1. **Ties and peak refinement in the whole analysed cohort.**
   - Every analysis window was rebuilt with the pipeline's own functions; the recomputed values matched the saved ones for all 563 patients.
   - We counted windows and patients containing ties. The tie rate of a window is the share of its length-3 patterns that contain equal values.
   - We counted R peaks whose time after refinement lay on the 200 Hz sample grid. This on-grid indicator is computed from the detector output; the refinement step does not record whether it was applied.
   - A subsample (82 patients with a non-zero window-median tie rate and 40 without) was additionally re-detected without refinement.
2. **Generic synthetic controls.** Single windows of 600, 1,000 and 1,400 beats (MUSIC median 979), continuous and quantised to the 200 Hz grid, 200 replicates each.
   - Negative (time-reversible) controls: white noise and linear Gaussian AR(2).
   - Positive controls: a nonlinear asymmetric process and a weaker 30:70 mixture of it with AR(2).
   - Generator equations are given with Supplementary Table S5.
3. **Window-matched surrogates.** For each analysis window, three IAAFT surrogates were generated [Schreiber 1996].
   - Each surrogate has exactly the values of the window and approximately its power spectrum. The algorithm alternates spectral matching and rank ordering, for at most 100 iterations; diagnostics of the surrogates actually used are in Supplementary Table S18.
   - PFC and OTIA of the surrogates were summarised with the analysis rule: for each window, the surrogate reference is the mean of the index over its three surrogates; for each patient, the observed value is the median over the patient's analysis windows and the surrogate reference is the median of the window references.
   - We report the share of patients and windows whose observed value exceeded this reference. This is a descriptive contrast, not a formal test: with three surrogates per window no rejection rate is defined, and no p-values are reported. Differences can arise from nonlinearity, irreversibility, nonstationarity or imperfect spectral matching. We therefore also report the contrast in windows with close spectral matching, with converged surrogates and without ties.
4. **Within-recording agreement.** Agreement between the summaries of odd- and even-numbered night windows of the same recording, in patients with ≥ 4 windows, as ICC(2,1) [Shrout 1979]. This is not test–retest reliability across nights. We also computed correlations with the comparator indices.

**Software and reproduction.** Analyses used Python 3.12 with NumPy, pandas, SciPy, scikit-learn and the WFDB package. Exact package versions are listed in `requirements-lock.txt`, and one script (`scripts/reproduce_music.sh`) runs every MUSIC step in order from the raw files (<https://github.com/mkuntalp-ops/nocturnal-hrv-music>). In a clean checkout, the script regenerated every saved MUSIC result, intermediate file and manuscript table without numerical differences. The only differences were a logging column added to the code after the primary runs and the recorded code digests; the submitted version, environment and file digests are recorded in the Supplement; the run also exposed, and we fixed, a digest check that failed once a result log had been appended to a frozen definition [source: docs/music_r3_ek_analizler_tanim.md].

### 2.9 Ethics

This is a secondary analysis of publicly available, de-identified databases distributed by PhysioNet (MUSIC version 1.0.1, and nsr2db, chf2db and fantasia for the development work), used under the terms of their public releases. No new data were collected and no identifiable information was accessed; ethical approval was therefore not required. According to the dataset documentation, the original MUSIC study protocol was approved by the institutional investigation committees of the participating hospitals, and all patients signed informed consent [MUSIC dataset].

Patient and public involvement: patients and the public were not involved in the design, conduct or reporting of this study, which used only publicly available datasets.

## 3. Results

### 3.1 Participants

Baseline characteristics of the analysis cohort are given in Table 1, and participant flow in Table 2 and Supplementary Table S3.
- **Holter recordings:** 936 of 992 enrolled patients had one.
- **Largest losses:**
  - The sinus-rhythm requirement excluded 285 patients, including a disproportionate share of deaths: 100 of 253.
  - The night-window rule excluded 71 patients.
- **Outcome coding:** Of the 563 patients with sufficient night windows, 126 died. The remaining 437 comprised 424 survivors with a blank exit code, 7 patients lost to follow-up and 6 transplant recipients.
- **Missing data:** 55 of the 563 signal-eligible patients had at least one missing covariate, mostly NT-proBNP (Supplementary Table S17).
- **Analysis cohort:** 508 patients with 116 deaths (88 cardiac). The 392 patients without an observed death comprised 382 alive at the administrative end of follow-up, 4 lost to follow-up and 6 transplant recipients. The 122 events of the composite outcome are the 116 deaths plus 6 transplantations.

In the analysis cohort (Table 1), median age was 63 years and median LVEF 35%; 29.5% were women and 19.1% were in NYHA class III. Patients who died were older, had lower LVEF and higher NT-proBNP, and were more often in NYHA class III. Median PFC and OTIA were similar in patients who died and in those without an observed death.

### 3.2 Primary analysis

The model hierarchy had moderate discrimination (Table 3):

| Model | Cross-validated C |
|-------|-----------------|
| M0 | 0.698 |
| M1 | 0.702 |

Neither index met the prespecified criterion (Table 4):

| Comparison | ΔC (95% CI) | C of M3 |
|---------------|---------------------------|-------|
| M1 + PFC vs M1 | −0.0019 (−0.0042 to 0.0001) | 0.700 |
| M1 + OTIA vs M1 | 0.0033 (−0.0032 to 0.0088) | 0.705 |

These intervals are conditional on the fitted out-of-fold predictions.

### 3.3 Supportive analyses

All supportive estimates had confidence intervals that included zero (Table 4):

| Analysis | PFC ΔC (95% CI) | OTIA ΔC (95% CI) |
|-----------------------------------------|---------------------------|---------------------------|
| Multiple imputation (n = 563, 126 deaths) | −0.0021 (−0.0076 to 0.0035) | 0.0008 (−0.0062 to 0.0078) |
| Cardiac death | 0.0018 (−0.0093 to 0.0141) | 0.0013 (−0.0115 to 0.0138) |
| Death or transplantation | 0.0018 (−0.0069 to 0.0095) | −0.0018 (−0.0106 to 0.0054) |
| Index added to M0 | −0.0016 (−0.0042 to 0.0009) | −0.0015 (−0.0117 to 0.0070) |

In the descriptive Cox models (Table 5):

| Index | HR per SD of log(index) | Wald 95% CI | Bootstrap 95% CI |
|-------|-----------------------|------------|----------------|
| PFC | 1.02 | 0.80 to 1.31 | 0.75 to 1.37 |
| OTIA | 0.85 | 0.69 to 1.05 | 0.65 to 1.05 |

The global Schoenfeld tests did not indicate a departure from proportional hazards (p = 0.59 and 0.72).

### 3.4 Post hoc sensitivity analyses

- **Extended penalty grid:** α = 100 was selected in every outer fold of M1 and M3, and all estimates were unchanged (Supplementary Table S1).
- **Recomputation:** Recomputing from the saved out-of-fold predictions with a separate implementation reproduced every C and ΔC exactly (Supplementary Table S2).
- **Within-fold ΔC, primary split** (Supplementary Table S8):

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
- **Pooled and within-fold ΔC from three sources** (Table 6, Figure 2; Supplementary Tables S8, S10, S15 and S16). The sources are (A) the primary split of the original cohort, with the fixed-prediction 95% CI for the pooled estimate; (B) a single run of the grouped splitter on the original cohort, point estimates only; and (C) the refit-inclusive bootstrap, median and approximate 2.5th–97.5th percentile range. The median in C is not the estimate in B.

  | Comparison | Aggregation | A. Primary split: ΔC (95% CI) | B. Grouped split, single run: ΔC | C. Refit bootstrap: median (2.5th–97.5th percentile) |
  |---|---|---|---|---|
  | M1 + PFC vs M1 | Pooled | −0.0019 (−0.0042 to 0.0001) | −0.0034 | −0.0018 (−0.0098 to 0.0081) |
  | M1 + PFC vs M1 | Within-fold | −0.0004 (no interval) | −0.0045 | −0.0018 (−0.0106 to 0.0071) |
  | M1 + OTIA vs M1 | Pooled | 0.0033 (−0.0032 to 0.0088) | 0.0013 | 0.0012 (−0.0083 to 0.0141) |
  | M1 + OTIA vs M1 | Within-fold | 0.0039 (no interval) | −0.0007 | 0.0014 (−0.0073 to 0.0144) |

  - For PFC, the within-fold refit range (C) ended below 0.01, also when its Monte Carlo error is considered (bounds of the upper end 0.0052 to 0.0089). The upper end of the pooled range was less certain (0.0058 to 0.0119). Both are approximate ranges for this procedure and do not correct the bias of the cross-validation estimate, so we do not treat either as a firm exclusion of 0.01.
  - For OTIA, both refit ranges (C) extended above 0.01 (pooled 0.0141, within-fold 0.0144).
  - Point estimates for OTIA in the original cohort (A and B) ranged from −0.0007 to 0.0039, depending on the splitter and on pooled vs within-fold aggregation. For M0 + OTIA vs M0, the single grouped run changed the sign of the pooled estimate (0.0011 vs −0.0015 with the primary split).
  - ΔC ≥ 0.01 occurred in 1.0% (PFC) and 9.0% (OTIA) of within-fold resamples; these shares are descriptive.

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
- A median of 0.4% of R peaks per patient lay on the 200 Hz sample grid after refinement; more than 1% did so in 246 patients. This share correlated with the window-median tie rate (ρ = 0.60).
- OTIA's tie encoding therefore affected a minority of windows, and its result mainly concerns ordinal transition irreversibility in general. The analysis does not isolate any prognostic contribution of the tie encoding.

**Generic synthetic controls (Figure 1; Supplementary Table S5).**

- Single windows of a time-reversible AR(2) process of 1,000 beats gave a median PFC of 0.109; the median in the analysis cohort is 0.0966 (Table 1; 0.0962 in the 563-patient cohort shown in Figure 1).
- For OTIA the corresponding AR(2) value was 0.0055 continuous and 0.016 quantised; the median in the analysis cohort is 0.0201 (Table 1; 0.0206 in the 563-patient cohort).
- Both indices detected the strong positive control (AUC ≈ 1.0). Neither separated the weak asymmetric control (30% asymmetric process, 70% AR(2)) from AR(2).
- PFC separated the two reversible controls: it was higher for white noise than for AR(2), and it decreased with window length. Its value for a reversible process therefore depends on the spectrum and the window length.
- Because these generic controls do not match the patients' spectra, and single windows are compared with medians over several windows, they do not show what produced the patient values.

**Window-matched IAAFT surrogates (Supplementary Tables S13 and S14).**

| Index | Observed, median of patient medians | Surrogate reference, median | Patients with observed > surrogate reference |
|-------|-------------------------------|------------------------|--------------------------------------|
| PFC | 0.0962 | 0.0620 | 96% |
| OTIA | 0.0206 | 0.0067 | 99% |

- At the window level, observed values exceeded the surrogates in 88% (PFC) and 86% (OTIA) of windows. This held in every window-length band.
- These are shares of patients or windows whose observed value exceeded the surrogate reference (window: mean of three surrogates; patient: median of the window references), not rejection rates of a formal test.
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
- **OTIA:** The fixed-prediction interval lay below the benchmark. However, the approximate refit-inclusive ranges, pooled and within-fold, did not exclude it, and one of 20 split seeds gave ΔC ≥ 0.01. The way ΔC was aggregated also mattered: in a single run of the grouped splitter, the pooled ΔC was 0.0013 and the within-fold ΔC −0.0007. The data are compatible with no gain and with a small gain. They do not show a gain.

Inner cross-validation selected a strong ridge penalty: α = 100 in every outer fold of M1 and M3, and in three of five outer folds of M0 and M0 + index (α = 10 in the other two; median 100 for all models; Table 3 and Supplementary Table S1; per-fold selections for all models in the repository file `results/music_sens_alpha_models.csv`). This is consistent with strong shrinkage at roughly five events per predictor in M1 and M3 (116 deaths across 22–23 predictors; fewer for cardiac death). The unpenalised Cox models adjusted for the M0 covariates (Table 5) gave a similar picture: hazard ratios per SD of the log-transformed index were close to unity, with confidence intervals crossing 1.0 (1.02 for PFC and 0.85 for OTIA). These models did not include the M1 nonlinear indices, so they do not show directly how the penalty affected the M3 comparison.

### 4.2 What the indices measured

The measurement checks separate two questions: whether the indices capture something in the signal, and whether that something is prognostic.
- **Contrast with surrogates:** Against window-matched IAAFT surrogates, both indices were higher in nearly all patients. The indices therefore respond to features of the recordings that the surrogates do not reproduce. This is a descriptive contrast, not a test, and it does not identify which feature is responsible.
- **What the structure is:** The surrogate comparison cannot identify this structure as time irreversibility specifically. The generic AR(2) and white-noise controls showed that, in single windows of this length, a reversible process can produce PFC values of the same size as the patient medians. The weak positive control was detected by neither index. PFC also tracked short-term variability (RMSSD). Its values are therefore not evidence of time irreversibility on their own.
- **OTIA ties:** OTIA's tie encoding affected a minority of windows. Its inverse correlation with DFA α1 suggests overlap with complexity measures already in M1.

### 4.3 Interpretation

Other explanations are possible, and our design cannot fully separate them:
1. The information may overlap with asymmetry and complexity indices in M1.
2. Within an HF population, between-patient variation in these indices may be unrelated to mortality risk; in Table 1, medians and interquartile ranges of both PFC and OTIA already overlapped closely between patients who died and those without an observed death, consistent with weak marginal separation in this cohort.
3. Nocturnal windows without sleep staging may add noise.

Adding the nonlinear HRV indices to clinical covariates and linear HRV also changed C little (M0 0.698 vs M1 0.702; not a prespecified test). M1 is a comprehensive prespecified comparator, not an established best-performing clinical benchmark, and this change does not show how much room remains for a different marker. Markers not included here, such as heart rate turbulence [Cygankiewicz 2008] or Holter arrhythmia variables used in the original MUSIC score [Vázquez 2009], may behave differently.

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
- **Outcome adjudication:** Causes of death come from the original MUSIC study. The dataset documentation defines sudden cardiac death (a witnessed death within 60 min of new symptoms unless a non-cardiac cause was obvious, an unwitnessed death within 24 h without preexisting progressive circulatory failure or another cause, or a death during attempted resuscitation) and pump failure death (an in-hospital death from refractory progressive end-stage heart failure), with follow-up visits every 6 months [MUSIC dataset]. It does not describe who classified the deaths or whether they were blinded to baseline data, so we cannot report outcome-assessor blinding; we used the distributed cause codes as given. This is separate from the blinding of our own feature extraction (Section 2.2).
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

MUSIC is available from PhysioNet (doi:10.13026/z3m7-rf58). Code, frozen protocols and post hoc definitions with SHA-256 digests, dated deviation logs, the environment lockfile, the regeneration script and aggregate results are available at <https://github.com/mkuntalp-ops/nocturnal-hrv-music>. No patient-level MUSIC data (derived tables or out-of-fold predictions) are posted, and the repository contains no record-level data. The PhysioNet development databases (`nsr2db`, `chf2db`, `fantasia`) are available from PhysioNet under the Open Data Commons Attribution License v1.0 [Goldberger 2000].

## Funding, competing interests, author contributions

**Funding.** This research did not receive any specific grant from funding agencies in the public, commercial, or not-for-profit sectors.

**Competing interests.** The authors declare no known competing financial interests or personal relationships that could have appeared to influence the work reported in this paper.

**Author contributions (CRediT).** Mehmet Kuntalp: Conceptualization, Methodology, Validation, Investigation, Data curation, Supervision, Project administration. Damla Gürkan Kuntalp: Formal analysis, Visualization, Writing – review & editing.

**Declaration of generative AI and AI-assisted technologies.** During the preparation of this work the authors used Claude Code (Anthropic; model Claude Opus 5.5) to write the analysis code (signal processing, index computation, model evaluation, sensitivity analyses, and table and figure generation), to recompute reported values independently, to check references against bibliographic databases, and to assist in drafting and editing the text from the authors' protocols and results. The code was reviewed with Antigravity (Google; Gemini 4 Carbon), and drafts of the manuscript were reviewed with Perplexity (GPT-6.2 Sol) and Antigravity (Google; Gemini 4 Carbon). The authors defined the research questions, approved and froze the protocols, made all methodological and interpretive decisions, executed all code locally and checked all outputs and statements against the stored results. After using these tools, the authors reviewed and edited the content as needed and take full responsibility for the content of the published article.

## References

The bibliographic record of each reference was verified at DOI level (Crossref/PubMed/DataCite). For each reference, `docs/music_kaynakca_dogrulama.md` (section 6) gives its verification status, where it is cited, the claim it supports, and whether that support was checked against the full text, the abstract or only against the bibliographic record. Retraction and correction notices were queried in Crossref on 28 November 2026: none of the cited works has been retracted, and the only notice (for the TRIPOD+AI statement) corrects author affiliations. Reference style is to be set for the target journal.

1. Bauer A, et al. Deceleration capacity of heart rate as a predictor of mortality after myocardial infarction: cohort study. Lancet. 2006;367(9523):1674–1681. doi:10.1016/S0140-6736(06)68735-7
2. Bian C, et al. Modified permutation-entropy analysis of heartbeat dynamics. Phys Rev E. 2012. doi:10.1103/physreve.85.021906
3. Collins GS, et al. TRIPOD+AI statement: updated guidance for reporting clinical prediction models that use regression or machine learning methods. BMJ. 2024;385:e078378. doi:10.1136/bmj-2023-078378
4. Cygankiewicz I, et al. Heart rate turbulence predicts all-cause mortality and sudden death in congestive heart failure patients. Heart Rhythm. 2008;5(8):1095–1102. doi:10.1016/j.hrthm.2008.04.017
5. Dubnov S. Generalization of spectral flatness measure for non-Gaussian linear processes. IEEE Signal Process Lett. 2004;11(8):698–701. doi:10.1109/LSP.2004.831663
6. Goldberger AL, et al. PhysioBank, PhysioToolkit, and PhysioNet. Circulation. 2000. doi:10.1161/01.CIR.101.23.e215
7. Guzik P, et al. Heart rate asymmetry by Poincaré plots of RR intervals. Biomed Tech. 2006. doi:10.1515/bmt.2006.054
8. Harrell FE, et al. Evaluating the yield of medical tests. JAMA. 1982. doi:10.1001/jama.1982.03320430047030
9. Karmakar CK, et al. Complex Correlation Measure: a novel descriptor for Poincaré plot. BioMed Eng OnLine. 2009;8:17. doi:10.1186/1475-925X-8-17
10. Martínez JH, et al. Detection of time reversibility in time series by ordinal patterns analysis. Chaos. 2018. doi:10.1063/1.5055855
11. Martín-Yebra A, et al. The MUSIC database: sudden cardiac death in heart failure patients. Computing in Cardiology. 2024. doi:10.22489/CinC.2024.355
12. McCullough M, et al. Time lagged ordinal partition networks for capturing dynamics of continuous dynamical systems. Chaos. 2015;25:053101. doi:10.1063/1.4919075
13. MUSIC (Sudden Cardiac Death in Chronic Heart Failure), version 1.0.1. PhysioNet. doi:10.13026/z3m7-rf58
14. Peng CK, et al. Quantification of scaling exponents and crossover phenomena in nonstationary heartbeat time series. Chaos. 1995;5(1):82–87. doi:10.1063/1.166141
15. Porta A, et al. Assessment of cardiovascular regulation through irreversibility analysis of heart period variability. Phil Trans R Soc A. 2009. doi:10.1098/rsta.2008.0265
16. Richman JS, Moorman JR. Physiological time-series analysis using approximate entropy and sample entropy. Am J Physiol Heart Circ Physiol. 2000;278(6):H2039–H2049. doi:10.1152/ajpheart.2000.278.6.H2039
17. Schreiber T, Schmitz A. Improved surrogate data for nonlinearity tests. Phys Rev Lett. 1996;77:635. doi:10.1103/PhysRevLett.77.635
18. Shao S, et al. Obstructive sleep apnea recognition based on multi-bands spectral entropy analysis of short-time heart rate variability. Entropy. 2019;21(8):812. doi:10.3390/e21080812
19. Shrout PE, Fleiss JL. Intraclass correlations: uses in assessing rater reliability. Psychol Bull. 1979. doi:10.1037/0033-2909.86.2.420
20. Uno H, et al. On the C-statistics for evaluating overall adequacy of risk prediction procedures with censored survival data. Stat Med. 2011. doi:10.1002/sim.4154
21. Vázquez R, et al. The MUSIC Risk score: a simple method for predicting mortality in ambulatory patients with chronic heart failure. Eur Heart J. 2009;30(9):1088–1096. doi:10.1093/eurheartj/ehp032
22. Verweij PJM, van Houwelingen HC. Cross-validation in survival analysis. Stat Med. 1993. doi:10.1002/sim.4780122407
23. Voss A, et al. Short-term vs. long-term heart rate variability in ischemic cardiomyopathy risk stratification. Front Physiol. 2013;4:364. doi:10.3389/fphys.2013.00364
24. Yao W, et al. Equal heartbeat intervals and their effects on the nonlinearity of permutation-based time irreversibility. Phys Lett A. 2019. doi:10.1016/j.physleta.2019.03.002
25. Zanin M, et al. Assessing time series reversibility through permutation patterns. Entropy. 2018. doi:10.3390/e20090665
26. Zanin M, Papo D. Algorithmic approaches for assessing irreversibility in time series: review and comparison. Entropy. 2021. doi:10.3390/e23111474

## Figures

![Figure 1. Median PFC and OTIA in single synthetic windows of 600, 1,000 and 1,400 beats (continuous sampling, 200 replicates per cell): two time-reversible controls (white noise, linear AR(2)), a strongly asymmetric process (G3) and a weak mixture (30% G3, 70% AR(2)). Solid line: median of the patient medians (median over windows) in the 563-patient signal-eligible cohort; dashed line: the corresponding median of the patient-level IAAFT surrogate references (mean of three surrogates per window, median over windows). Values and 95th percentiles are in Supplementary Table S5.](figures/fig1_synthetic_controls.png)

![Figure 2. ΔC for M1 + index vs M1 by source, from the same result files as Table 6. A, primary split of the original cohort: pooled ΔC with its fixed-prediction 95% CI (filled circle with line; the prespecified analysis) and within-fold ΔC (open circle; no interval). B, grouped splitter run once on the original cohort: pooled and within-fold point estimates (open diamonds; no interval). C, refit-inclusive bootstrap (1,000 resamples): median (filled diamond) and approximate 2.5th–97.5th percentile range (line). Bottom rows: Uno's C at three years with its fixed-prediction 95% CI, and the median and range over 20 split seeds (square with dotted line; not an interval). Solid vertical line: zero; dashed vertical line: prespecified benchmark of 0.01. All rows other than the pooled row in A are post hoc.](figures/fig2_delta_c_sources.png)

## Supplement

The TRIPOD+AI checklist mapping is in docs/manuscript/tripod_ai_checklist_music.md. Supplementary Tables S1–S18 are in docs/manuscript/music_manuscript_tables.md. The code version, reproduction command, environment lockfile and SHA-256 digests of the submitted files are in docs/manuscript/submission_record_v0.6.md.

## Tables and supplementary tables

### Table 1. Baseline characteristics of the analysis cohort

Creatinine and NT-proBNP entered the models on the log scale; back-transformed medians are shown. 'No observed death': 382 patients alive at the administrative end of follow-up (blank exit code), 4 lost to follow-up and 6 who underwent cardiac transplantation (censored at transplantation for the primary outcome).

| Characteristic | All | No observed death | Died |
|-----------------------------------|---------------------|----------------------|----------------------|
| n | 508 | 392 | 116 |
| Age, years, median (IQR) | 63.0 (54.0–71.0) | 61.0 (53.0–70.2) | 68.0 (62.5–73.0) |
| LVEF, %, median (IQR) | 35.0 (26.0–44.0) | 37.0 (29.8–45.0) | 30.0 (25.0–39.0) |
| Creatinine, µmol/L, median (IQR) | 97.0 (87.0–118) | 97.0 (86.0–115) | 106 (89.0–137) |
| Sodium, mEq/L, median (IQR) | 140 (138–141) | 140 (138–141) | 139 (137–141) |
| NT-proBNP, ng/L, median (IQR) | 648 (268–1537) | 521 (209–1145) | 1427 (544–3297) |
| Mean RR, ms, median (IQR) | 920 (820–1037) | 928 (823–1042) | 914 (810–1016) |
| SDNN, ms, median (IQR) | 43.6 (30.3–59.0) | 44.2 (32.2–59.5) | 38.2 (26.4–55.9) |
| RMSSD, ms, median (IQR) | 25.0 (17.2–35.3) | 25.6 (17.9–35.2) | 22.6 (16.7–35.8) |
| PFC (pfc_rms_multi), median (IQR) | 0.0966 (0.0717–0.126) | 0.096 (0.0713–0.124) | 0.0985 (0.0726–0.13) |
| OTIA (otia_jsd), bits, median (IQR) | 0.0201 (0.0127–0.036) | 0.0196 (0.0126–0.0349) | 0.0225 (0.0132–0.0381) |
| Follow-up, days, median (IQR) | 1839 (1652–1945) | 1875 (1808–1960) | 724 (338–1058) |
| Female, n (%) | 150 (29.5) | 120 (30.6) | 30 (25.9) |
| NYHA class III, n (%) | 97 (19.1) | 58 (14.8) | 39 (33.6) |
| Ischaemic aetiology, n (%) | 270 (53.1) | 195 (49.7) | 75 (64.7) |
| Diabetes, n (%) | 194 (38.2) | 136 (34.7) | 58 (50.0) |
| Beta-blocker, n (%) | 361 (71.1) | 294 (75.0) | 67 (57.8) |
| Amiodarone, n (%) | 46 (9.1) | 27 (6.9) | 19 (16.4) |

### Table 2. Participant flow

| Step | Patients | All-cause deaths |
|-----------------------------------|----------|----------------|
| Enrolled in MUSIC | 992 | 266 |
| Holter recording available | 936 | 253 |
| Sinus rhythm on Holter | 651 | 153 |
| No pacemaker, CRT or unknown device | 635 | 149 |
| 00:00–06:00 span within recording | 634 | 149 |
| ≥ 2 clean 15-min night windows | 563 | 126 |
| Consistent outcome coding | 563 | 126 |
| Complete data (analysis cohort) | 508 | 116 |

No inconsistent outcome records; 424 blank exit codes read as survivors (cause of death = 0).

### Table 3. Discrimination of the model hierarchy (all-cause death, complete case)

Ridge Cox models, nested 5-fold cross-validation (outer folds stratified on the event, seed 42). C: Harrell's C of out-of-fold (OOF) linear predictors.

| Index | Model | Features | C (pooled OOF) | C (mean of folds) | Median selected ridge α |
|-------|-------------------------|----------|--------------|-----------------|-----------------------|
| PFC | M0: clinical + linear HRV | 15 | 0.6981 | 0.7036 | 100 |
| PFC | M1: M0 + nonlinear HRV | 22 | 0.7019 | 0.7027 | 100 |
| PFC | M0 + index | 16 | 0.6965 | 0.7027 | 100 |
| PFC | M1 + index | 23 | 0.7000 | 0.7023 | 100 |
| OTIA | M0: clinical + linear HRV | 15 | 0.6981 | 0.7036 | 100 |
| OTIA | M1: M0 + nonlinear HRV | 22 | 0.7019 | 0.7027 | 100 |
| OTIA | M0 + index | 16 | 0.6965 | 0.7041 | 100 |
| OTIA | M1 + index | 23 | 0.7052 | 0.7066 | 100 |

### Table 4. Incremental discrimination of PFC and OTIA

ΔC: difference in Harrell's C (pooled OOF). 95% CI: paired, event-stratified subject bootstrap (1,000 resamples) on fixed OOF predictions; multiple-imputation rows pooled with Rubin's rules. The CIs do not include model-refitting variability.

| Index | Analysis | Comparison | n | Events | ΔC | 95% CI |
|-------|------------------------------|----------------|-----|--------|---------|-----------------|
| PFC | All-cause death (primary) | M1 + index vs M1 | 508 | 116 | −0.0019 | −0.0042 to 0.0001 |
| PFC | Multiple imputation, m = 20 | M1 + index vs M1 | 563 | 126 | −0.0021 | −0.0076 to 0.0035 |
| PFC | Cardiac death | M1 + index vs M1 | 508 | 88 | 0.0018 | −0.0093 to 0.0141 |
| PFC | Death or heart transplantation | M1 + index vs M1 | 508 | 122 | 0.0018 | −0.0069 to 0.0095 |
| PFC | Index added to M0 | M0 + index vs M0 | 508 | 116 | −0.0016 | −0.0042 to 0.0009 |
| OTIA | All-cause death (primary) | M1 + index vs M1 | 508 | 116 | 0.0033 | −0.0032 to 0.0088 |
| OTIA | Multiple imputation, m = 20 | M1 + index vs M1 | 563 | 126 | 0.0008 | −0.0062 to 0.0078 |
| OTIA | Cardiac death | M1 + index vs M1 | 508 | 88 | 0.0013 | −0.0115 to 0.0138 |
| OTIA | Death or heart transplantation | M1 + index vs M1 | 508 | 122 | −0.0018 | −0.0106 to 0.0054 |
| OTIA | Index added to M0 | M0 + index vs M0 | 508 | 116 | −0.0015 | −0.0117 to 0.0070 |

### Table 5. Descriptive association (Cox model adjusted for M0 covariates)

HR per SD of the log-transformed index; Wald CI and subject-level percentile bootstrap CI (2,000 resamples). The SD used for scaling was computed once in the 508-patient analysis cohort and kept fixed in all bootstrap resamples.

| Index | HR per SD of log(index) | Wald 95% CI | Bootstrap 95% CI | Schoenfeld p (term) | Schoenfeld p (global) |
|-------|-----------------------|------------|----------------|-------------------|---------------------|
| PFC | 1.02 | 0.80 to 1.31 | 0.75 to 1.37 | 0.21 | 0.59 |
| OTIA | 0.85 | 0.69 to 1.05 | 0.65 to 1.05 | 0.99 | 0.72 |

### Table 6. Incremental discrimination from three sources, by aggregation (post hoc except column A, pooled)

Three sources, not interchangeable. A: the 508-patient analysis cohort with the primary splitter (StratifiedKFold, 5 outer folds, seed 42). Pooled row: the prespecified analysis, with the paired event-stratified bootstrap 95% CI on fixed out-of-fold predictions (Table 4), which does not include refitting variability; within-fold row: post hoc point estimate from the same predictions (Supplementary Table S8), no interval. B: the same cohort with the grouped splitter (StratifiedGroupKFold, each patient its own group), run once without resampling; point estimates only (Supplementary Tables S15 and S16). C: 1,000 subject-level bootstrap samples, in each of which the whole nested cross-validation was rerun with the grouped splitter; median and 2.5th–97.5th percentiles, an approximate percentile range that does not correct the bias of the cross-validation estimate (pooled: Supplementary Table S10; within-fold: Supplementary Table S16). The median in C is not the point estimate in B. Pooled: Harrell's C of all out-of-fold predictions together. Within-fold: ΔC inside each held-out fold, where both patients of every pair are scored by the same fitted model, averaged with weights equal to the number of comparable pairs.

| Index | Comparison | Aggregation | A. Primary split, original cohort: ΔC (fixed-prediction 95% CI) | B. Grouped split, original cohort, single run: ΔC | C. Refit-inclusive bootstrap: median ΔC (2.5th–97.5th percentile) |
|-------|-------------|-------------|--------------------------|-----------------|------------------------|
| PFC | M1 + index vs M1 | Pooled | −0.0019 (−0.0042 to 0.0001) | −0.0034 | −0.0018 (−0.0098 to 0.0081) |
| PFC | M1 + index vs M1 | Within-fold | −0.0004 (no interval) | −0.0045 | −0.0018 (−0.0106 to 0.0071) |
| PFC | M0 + index vs M0 | Pooled | −0.0016 (−0.0042 to 0.0009) | −0.0014 | −0.0017 (−0.0130 to 0.0114) |
| PFC | M0 + index vs M0 | Within-fold | −0.0009 (no interval) | −0.0027 | −0.0019 (−0.0132 to 0.0100) |
| OTIA | M1 + index vs M1 | Pooled | 0.0033 (−0.0032 to 0.0088) | 0.0013 | 0.0012 (−0.0083 to 0.0141) |
| OTIA | M1 + index vs M1 | Within-fold | 0.0039 (no interval) | −0.0007 | 0.0014 (−0.0073 to 0.0144) |
| OTIA | M0 + index vs M0 | Pooled | −0.0015 (−0.0117 to 0.0070) | 0.0011 | 0.0007 (−0.0112 to 0.0145) |
| OTIA | M0 + index vs M0 | Within-fold | 0.0005 (no interval) | 0.0029 | 0.0008 (−0.0102 to 0.0152) |

### Supplementary Table S1. Post hoc sensitivity analysis: extended ridge penalty grid

| Index | Penalty grid | Selected α per fold | ΔC (M3 − M1) | 95% CI |
|-------|-----------------------|---------------------|------------|-----------------|
| PFC | 0.01–100 (prespecified) | 100;100;100;100;100 | −0.0019 | −0.0042 to 0.0001 |
| PFC | 0.01–10,000 (post hoc) | 100;100;100;100;100 | −0.0019 | −0.0042 to 0.0001 |
| OTIA | 0.01–100 (prespecified) | 100;100;100;100;100 | 0.0033 | −0.0032 to 0.0088 |
| OTIA | 0.01–10,000 (post hoc) | 100;100;100;100;100 | 0.0033 | −0.0032 to 0.0088 |

### Supplementary Table S2. Recomputation from saved OOF predictions using a separate implementation

Second calculation by the same analyst (separate implementation of Harrell's C; unstratified bootstrap, different seed); not an independent review. `M2_Sensitivity` (PFC row only) is the sensitivity model of the protocol panel used by protocol v2: M0 + PFC + LH-PAC robust modulation index (`lhpac_robust_mi`); it is not part of protocol v3 and is shown only so that every saved C is recomputed. The two CIs use different bootstrap schemes, so they are not expected to match.

| Analysis | Model | Quantity | Saved | Separate implementation | Absolute difference | Saved 95% CI | Separate 95% CI |
|----------|-----------------|---------------|----------|----------------|------------|----------|----------|
| PFC (v2) | M0_ClinLinear | c_index_pooled | 0.69810 | 0.69810 | 0.00000 |  |  |
| PFC (v2) | M1_ClinLinNonlin | c_index_pooled | 0.70188 | 0.70188 | 0.00000 |  |  |
| PFC (v2) | M2_ClinLinProposed | c_index_pooled | 0.69649 | 0.69649 | 0.00000 |  |  |
| PFC (v2) | M3_FullCombined | c_index_pooled | 0.69996 | 0.69996 | 0.00000 |  |  |
| PFC (v2) | M2_Sensitivity | c_index_pooled | 0.69561 | 0.69561 | 0.00000 |  |  |
| PFC (v2) | M3_FullCombined | delta_c_vs_M1_ClinLinNonlin | −0.00192 | −0.00192 | 0.00000 | −0.00422 to 0.00012 | −0.00414 to 0.00016 |
| PFC (v2) | M2_ClinLinProposed | delta_c_vs_M0_ClinLinear | −0.00161 | −0.00161 | 0.00000 | −0.00417 to 0.00086 | −0.00424 to 0.00096 |
| OTIA (v3) | M0_ClinLinear | c_index_pooled | 0.69810 | 0.69810 | 0.00000 |  |  |
| OTIA (v3) | M1_ClinLinNonlin | c_index_pooled | 0.70188 | 0.70188 | 0.00000 |  |  |
| OTIA (v3) | M2_ClinLinProposed | c_index_pooled | 0.69655 | 0.69655 | 0.00000 |  |  |
| OTIA (v3) | M3_FullCombined | c_index_pooled | 0.70517 | 0.70517 | 0.00000 |  |  |
| OTIA (v3) | M3_FullCombined | delta_c_vs_M1_ClinLinNonlin | 0.00329 | 0.00329 | 0.00000 | −0.00315 to 0.00884 | −0.00303 to 0.00877 |
| OTIA (v3) | M2_ClinLinProposed | delta_c_vs_M0_ClinLinear | −0.00155 | −0.00155 | 0.00000 | −0.01168 to 0.00697 | −0.01200 to 0.00673 |

### Supplementary Table S3. Outcome coding audit and reconciliation

Generated from the raw exit and cause-of-death codes by `scripts/music_outcome_audit.py`. The two `invalid_run` rows reconstruct the invalid first PFC run, in which blank exit codes (survivors) were read as missing outcomes.

| stage | n | deaths | death_or_tx | cardiac_deaths | exit_blank_survivor | lost_to_followup | transplant |
|------------------------|-----|--------|----------|------------|----------------|--------------|------------|
| 1_all_992 | 992 | 266 | 286 | 205 | 695 | 11 | 20 |
| 2_min2windows_563 | 563 | 126 | 132 | 97 | 424 | 7 | 6 |
| 3_complete_case_508 | 508 | 116 | 122 | 88 | 382 | 4 | 6 |
| invalid_run_consistent_outcome | 139 | 126 | 132 | 97 | 0 | 7 | 6 |
| invalid_run_complete_case | 126 | 116 | 122 | 88 | 0 | 4 | 6 |

### Supplementary Table S4. Equal-RR (tie) audit for OTIA

Subsample, not the whole cohort: all 82 analysed patients whose window-median tie rate was non-zero and 40 randomly selected patients whose window-median tie rate was zero (whole-cohort counts: Supplementary Table S12). `grid`: R peaks on the 200 Hz sample grid; `refined`: with parabolic refinement (analysis setting); `saved`: window medians after ectopic cleaning and interpolation. `frac_rr_on_grid`: share of RR intervals that are exact multiples of 5 ms (RR-level on-grid indicator; peak-level on-grid indicator in S12). Tie rate: share of length-3 patterns containing an equal pair.

| group | n | grid_triplet_tie_rate_median | refined_frac_rr_on_grid_median | refined_frac_rr_on_grid_q3 | refined_triplet_tie_rate_median | saved_window_median_tie_rate_median | saved_window_median_tie_rate_max |
|----------|----|--------------|--------------|-------------|---------------|---------------|--------------|
| saved_tie_rate=0 | 40 | 0.1988 | 0.0001 | 0.0034 | 0.0000 | 0.0000 | 0.0000 |
| saved_tie_rate>0 | 82 | 0.1843 | 0.3079 | 0.5040 | 0.0525 | 0.0221 | 0.5616 |

### Supplementary Table S5. Synthetic negative and positive controls

200 replicates per cell. Negative controls are time-reversible (white noise, linear Gaussian AR(2)); positive controls are a nonlinear asymmetric process (G3) and a 30:70 mixture of G3 and AR(2). AUC versus AR(2) of the same length and sampling. Values are single synthetic windows; they are not directly comparable with patient medians over several windows (window-matched comparison: Supplementary Tables S13–S14). Generators: G1 RRₙ = 850 + 40·εₙ; G2 xₙ = 1.1·xₙ₋₁ − 0.45·xₙ₋₂ + εₙ (300-beat burn-in), rescaled to mean 850, SD 45 ms; G3 asymmetric process with random abrupt shortenings and slower recoveries and state-dependent damping (code: `hrv_dynamics.synthetic.gen_asymmetric_autonomic`), rescaled to mean 850, SD 50 ms; MIX30: 0.3·z(G3) + 0.7·z(G2), rescaled to mean 850, SD 45 ms; εₙ ∼ N(0,1); quantisation: rounding to multiples of 5 ms (200 Hz). Seeds fixed per cell.

| generator | n_beats | sampling | pfc_median | pfc_p95 | pfc_auc_vs_AR2 | otia_median | otia_p95 | otia_auc_vs_AR2 |
|----------------------|-------|------------|---------|--------|------------|----------|--------|------------|
| G1_white_noise (negative) | 600 | continuous | 0.1680 | 0.2120 | 0.8087 | 0.0093 | 0.0204 | 0.5132 |
| G1_white_noise (negative) | 600 | 200Hz_grid | 0.1686 | 0.2120 | 0.8084 | 0.0275 | 0.0421 | 0.4525 |
| G1_white_noise (negative) | 1000 | continuous | 0.1329 | 0.1604 | 0.7884 | 0.0054 | 0.0147 | 0.5144 |
| G1_white_noise (negative) | 1000 | 200Hz_grid | 0.1331 | 0.1600 | 0.7921 | 0.0155 | 0.0286 | 0.4769 |
| G1_white_noise (negative) | 1400 | continuous | 0.1113 | 0.1315 | 0.8337 | 0.0041 | 0.0092 | 0.4958 |
| G1_white_noise (negative) | 1400 | 200Hz_grid | 0.1119 | 0.1318 | 0.8326 | 0.0121 | 0.0178 | 0.4714 |
| G2_linear_AR2 (negative) | 600 | continuous | 0.1351 | 0.1958 | 0.5000 | 0.0086 | 0.0235 | 0.5000 |
| G2_linear_AR2 (negative) | 600 | 200Hz_grid | 0.1348 | 0.1963 | 0.5000 | 0.0286 | 0.0450 | 0.5000 |
| G2_linear_AR2 (negative) | 1000 | continuous | 0.1087 | 0.1484 | 0.5000 | 0.0055 | 0.0122 | 0.5000 |
| G2_linear_AR2 (negative) | 1000 | 200Hz_grid | 0.1087 | 0.1491 | 0.5000 | 0.0163 | 0.0265 | 0.5000 |
| G2_linear_AR2 (negative) | 1400 | continuous | 0.0892 | 0.1236 | 0.5000 | 0.0042 | 0.0099 | 0.5000 |
| G2_linear_AR2 (negative) | 1400 | 200Hz_grid | 0.0883 | 0.1246 | 0.5000 | 0.0124 | 0.0201 | 0.5000 |
| MIX30_G3_AR2 (weak positive) | 600 | continuous | 0.1339 | 0.1810 | 0.4748 | 0.0096 | 0.0238 | 0.5243 |
| MIX30_G3_AR2 (weak positive) | 600 | 200Hz_grid | 0.1345 | 0.1810 | 0.4735 | 0.0284 | 0.0491 | 0.4986 |
| MIX30_G3_AR2 (weak positive) | 1000 | continuous | 0.1070 | 0.1497 | 0.4688 | 0.0060 | 0.0143 | 0.5441 |
| MIX30_G3_AR2 (weak positive) | 1000 | 200Hz_grid | 0.1066 | 0.1481 | 0.4656 | 0.0169 | 0.0312 | 0.5432 |
| MIX30_G3_AR2 (weak positive) | 1400 | continuous | 0.0902 | 0.1316 | 0.5121 | 0.0046 | 0.0100 | 0.5460 |
| MIX30_G3_AR2 (weak positive) | 1400 | 200Hz_grid | 0.0904 | 0.1319 | 0.5087 | 0.0128 | 0.0208 | 0.5206 |
| G3_asymmetric (positive) | 600 | continuous | 0.3055 | 0.3803 | 0.9994 | 0.0884 | 0.1290 | 1.0000 |
| G3_asymmetric (positive) | 600 | 200Hz_grid | 0.3049 | 0.3783 | 0.9994 | 0.1199 | 0.1612 | 1.0000 |
| G3_asymmetric (positive) | 1000 | continuous | 0.2996 | 0.3540 | 1.0000 | 0.0881 | 0.1221 | 1.0000 |
| G3_asymmetric (positive) | 1000 | 200Hz_grid | 0.2974 | 0.3531 | 1.0000 | 0.1125 | 0.1509 | 1.0000 |
| G3_asymmetric (positive) | 1400 | continuous | 0.2853 | 0.3301 | 1.0000 | 0.0846 | 0.1133 | 1.0000 |
| G3_asymmetric (positive) | 1400 | 200Hz_grid | 0.2843 | 0.3286 | 1.0000 | 0.1047 | 0.1339 | 1.0000 |

### Supplementary Table S6. Within-patient reproducibility across night windows

Patients with ≥ 4 windows; odd vs even windows, patient medians. ICC(2,1): two-way random, absolute agreement.

| metric | n_patients | icc_2_1 | spearman_rho | icc_2_1_log |
|-------------|----------|-------|------------|-----------|
| pfc_rms_multi | 541 | 0.762 | 0.736 | 0.748 |
| otia_jsd | 541 | 0.794 | 0.755 | 0.790 |
| mean_rr | 541 | 0.980 | 0.980 | 0.981 |
| sdnn | 541 | 0.833 | 0.853 | 0.856 |
| rmssd | 541 | 0.817 | 0.931 | 0.922 |
| dfa_alpha1 | 541 | 0.897 | 0.872 | 0.908 |

### Supplementary Table S7. Spearman correlations of PFC and OTIA with comparator indices

Patient level (analysed patients with ≥ 2 windows); `n_beats` at window level.

| index | level | comparator | n | spearman_rho |
|-------------|---------|-------------|------|------------|
| pfc_rms_multi | window | n_beats | 6126 | -0.213 |
| pfc_rms_multi | patient | mean_rr | 563 | 0.215 |
| pfc_rms_multi | patient | sdnn | 563 | 0.277 |
| pfc_rms_multi | patient | rmssd | 563 | 0.692 |
| pfc_rms_multi | patient | lf_hf_ratio | 563 | -0.351 |
| pfc_rms_multi | patient | ccm | 563 | 0.645 |
| pfc_rms_multi | patient | porta_pi | 563 | 0.232 |
| pfc_rms_multi | patient | guzik_gi | 563 | 0.228 |
| pfc_rms_multi | patient | sampen | 563 | 0.354 |
| pfc_rms_multi | patient | dfa_alpha1 | 563 | -0.462 |
| pfc_rms_multi | patient | dc | 563 | 0.477 |
| pfc_rms_multi | patient | sf_lf | 563 | 0.486 |
| pfc_rms_multi | patient | otia_jsd | 563 | 0.418 |
| otia_jsd | window | n_beats | 6126 | -0.069 |
| otia_jsd | patient | mean_rr | 563 | 0.082 |
| otia_jsd | patient | sdnn | 563 | -0.002 |
| otia_jsd | patient | rmssd | 563 | 0.330 |
| otia_jsd | patient | lf_hf_ratio | 563 | -0.569 |
| otia_jsd | patient | ccm | 563 | 0.525 |
| otia_jsd | patient | porta_pi | 563 | 0.160 |
| otia_jsd | patient | guzik_gi | 563 | 0.097 |
| otia_jsd | patient | sampen | 563 | 0.252 |
| otia_jsd | patient | dfa_alpha1 | 563 | -0.519 |
| otia_jsd | patient | dc | 563 | 0.138 |
| otia_jsd | patient | sf_lf | 563 | 0.245 |
| otia_jsd | patient | pfc_rms_multi | 563 | 0.418 |

### Supplementary Table S8. Within-fold ΔC (post hoc)

From the saved out-of-fold predictions; outer folds reconstructed with the analysis splitter (StratifiedKFold, 5 folds, seed 42) and checked against the saved fold-mean C (identical). Pair-weighted ΔC = Σ (pairs~k~ / Σ pairs) · ΔC~k~.

| Index | Comparison | Pooled ΔC (primary) | Pair-weighted within-fold ΔC | Folds with ΔC > 0 (of 5) |
|-------|----------------|-------------------|----------------------------|------------------------|
| PFC | M0 + index vs M0 | −0.0016 | −0.0009 | 1 |
| PFC | M1 + index vs M1 | −0.0019 | −0.0004 | 2 |
| OTIA | M0 + index vs M0 | −0.0015 | 0.0005 | 4 |
| OTIA | M1 + index vs M1 | 0.0033 | 0.0039 | 4 |

Per fold:

| Index | Comparison | Fold | n | Deaths | Comparable pairs | C base | C with index | ΔC |
|-------|----------------|------|-----|--------|----------------|--------|------------|---------|
| PFC | M1 + index vs M1 | 1 | 102 | 23 | 2032 | 0.6821 | 0.6826 | 0.0005 |
| PFC | M1 + index vs M1 | 2 | 102 | 23 | 2034 | 0.7940 | 0.7940 | 0.0000 |
| PFC | M1 + index vs M1 | 3 | 102 | 24 | 2110 | 0.7137 | 0.7133 | −0.0005 |
| PFC | M1 + index vs M1 | 4 | 101 | 23 | 1971 | 0.6499 | 0.6504 | 0.0005 |
| PFC | M1 + index vs M1 | 5 | 101 | 23 | 2016 | 0.6736 | 0.6711 | −0.0025 |
| PFC | M0 + index vs M0 | 1 | 102 | 23 | 2032 | 0.6796 | 0.6777 | −0.0020 |
| PFC | M0 + index vs M0 | 2 | 102 | 23 | 2034 | 0.7950 | 0.7920 | −0.0029 |
| PFC | M0 + index vs M0 | 3 | 102 | 24 | 2110 | 0.7199 | 0.7223 | 0.0024 |
| PFC | M0 + index vs M0 | 4 | 101 | 23 | 1971 | 0.6398 | 0.6383 | −0.0015 |
| PFC | M0 + index vs M0 | 5 | 101 | 23 | 2016 | 0.6835 | 0.6830 | −0.0005 |
| OTIA | M1 + index vs M1 | 1 | 102 | 23 | 2032 | 0.6821 | 0.6944 | 0.0123 |
| OTIA | M1 + index vs M1 | 2 | 102 | 23 | 2034 | 0.7940 | 0.7965 | 0.0025 |
| OTIA | M1 + index vs M1 | 3 | 102 | 24 | 2110 | 0.7137 | 0.7199 | 0.0062 |
| OTIA | M1 + index vs M1 | 4 | 101 | 23 | 1971 | 0.6499 | 0.6585 | 0.0086 |
| OTIA | M1 + index vs M1 | 5 | 101 | 23 | 2016 | 0.6736 | 0.6637 | −0.0099 |
| OTIA | M0 + index vs M0 | 1 | 102 | 23 | 2032 | 0.6796 | 0.6855 | 0.0059 |
| OTIA | M0 + index vs M0 | 2 | 102 | 23 | 2034 | 0.7950 | 0.7999 | 0.0049 |
| OTIA | M0 + index vs M0 | 3 | 102 | 24 | 2110 | 0.7199 | 0.7227 | 0.0028 |
| OTIA | M0 + index vs M0 | 4 | 101 | 23 | 1971 | 0.6398 | 0.6474 | 0.0076 |
| OTIA | M0 + index vs M0 | 5 | 101 | 23 | 2016 | 0.6835 | 0.6647 | −0.0188 |

### Supplementary Table S9. Repeated nested cross-validation, 20 split seeds (post hoc)

Split sensitivity only; the spread across repeats is not a confidence interval.

| Index | Comparison | Median ΔC | IQR | Range | Repeats with ΔC > 0 | Repeats with ΔC ≥ 0.01 |
|-------|---------------|---------|----------------|----------------|-----------------|--------------------|
| PFC | M1 + index vs M1 | −0.0010 | −0.0020 to −0.0002 | −0.0051 to 0.0062 | 4/20 | 0 |
| PFC | M0 + index vs M0 | −0.0013 | −0.0035 to 0.0008 | −0.0053 to 0.0054 | 9/20 | 0 |
| OTIA | M1 + index vs M1 | 0.0027 | 0.0013 to 0.0035 | −0.0047 to 0.0148 | 17/20 | 1 |
| OTIA | M0 + index vs M0 | 0.0025 | 0.0018 to 0.0037 | −0.0013 to 0.0066 | 18/20 | 0 |

### Supplementary Table S10. Refit-inclusive bootstrap of the whole nested-CV procedure (post hoc)

Approximate bootstrap percentile range. 1,000 subject-level bootstrap samples (unstratified, seed 20261126); in each, the full nested CV was rerun: outer 5 folds and inner 3 folds both by StratifiedGroupKFold (stratified on the event, groups = original patient; outer seed 42, inner seed 42 + fold, as in the analysis), standardisation, inner penalty selection and fitting refitted in every training partition. The code checked every outer and inner split (no patient in both training and test partitions; every row tested exactly once in the outer CV) and would have stopped otherwise. Harrell's C on the pooled out-of-fold predictions of the bootstrap sample; duplicated patients count with their multiplicity. Each 2.5% tail rests on about 25 replicates. MC 99% bounds: order-statistic bounds reflecting only the finite number of replicates. The range does not correct the bias of the cross-validation estimate. The first 200 samples are identical to an earlier 200-replicate run, whose values were reproduced exactly (earlier ranges: PFC M1 + index vs M1: −0.0094 to 0.0072; PFC M0 + index vs M0: −0.0133 to 0.0115; OTIA M1 + index vs M1: −0.0079 to 0.0140; OTIA M0 + index vs M0: −0.0110 to 0.0129).

| Index | Comparison | Successful replicates | Median ΔC | 2.5th–97.5th percentile | MC 99% bounds, lower end | MC 99% bounds, upper end | Replicates with ΔC ≥ 0.01 |
|-------|-------------|--------------|---------|----------------|-------------|-------------|---------------|
| PFC | M1 + index vs M1 | 1000 | −0.0018 | −0.0098 to 0.0081 | −0.0126 to −0.0086 | 0.0058 to 0.0119 | 1.7% |
| PFC | M0 + index vs M0 | 1000 | −0.0017 | −0.0130 to 0.0114 | −0.0159 to −0.0121 | 0.0091 to 0.0165 | 3.6% |
| OTIA | M1 + index vs M1 | 1000 | 0.0012 | −0.0083 to 0.0141 | −0.0113 to −0.0067 | 0.0124 to 0.0166 | 7.2% |
| OTIA | M0 + index vs M0 | 1000 | 0.0007 | −0.0112 to 0.0145 | −0.0127 to −0.0088 | 0.0123 to 0.0198 | 8.4% |

### Supplementary Table S11. Uno's C truncated at τ = 1,095 days (post hoc)

Censoring distribution by Kaplan–Meier; paired event-stratified bootstrap on fixed OOF predictions (1,000 resamples), which does not include refitting variability.

| Index | Comparison | Uno C, base | Uno C, with index | ΔUno C | 95% CI (fixed OOF) | Harrell ΔC (primary) |
|-------|----------------|-----------|-----------------|---------|------------------|--------------------|
| PFC | M1 + index vs M1 | 0.7098 | 0.7074 | −0.0024 | −0.0052 to −0.0001 | −0.0019 |
| PFC | M0 + index vs M0 | 0.7117 | 0.7097 | −0.0020 | −0.0048 to 0.0008 | −0.0016 |
| OTIA | M1 + index vs M1 | 0.7098 | 0.7127 | 0.0029 | −0.0044 to 0.0090 | 0.0033 |
| OTIA | M0 + index vs M0 | 0.7117 | 0.7080 | −0.0037 | −0.0164 to 0.0063 | −0.0015 |

### Supplementary Table S12. Ties and on-grid R peaks in the whole analysed cohort (n = 563)

Recomputed by `scripts/music_r2_measurement_checks.py`, which rebuilt every analysis window with the pipeline functions (all 563 patients reproduced the saved window values exactly). `share_peaks_on_grid`: share of R peaks whose time after parabolic refinement lies on the 200 Hz sample grid (|t·fs − round(t·fs)| < 10⁻⁶ samples). It is an on-grid indicator computed from the detector output; the refinement step does not record whether it was applied. Named `*_unrefined` in the archived output file.

| Quantity | Value |
|------------------------------|--------|
| patients | 563 |
| patients_any_window_with_tie | 173 |
| patients_median_tie_rate_gt_0 | 82 |
| windows | 6126 |
| windows_with_tie | 872 |
| mean_window_triplet_tie_rate | 0.0144 |
| median_share_peaks_on_grid | 0.0043 |
| q3_share_peaks_on_grid | 0.0795 |
| patients_share_on_grid_gt_1pct | 246 |
| spearman_on_grid_vs_median_tie | 0.5964 |
| patients_windows_reproduced | 563 |

### Supplementary Table S13. Observed indices versus window-matched IAAFT surrogates (descriptive)

Three IAAFT surrogates per analysis window, with exactly the values of the window and approximately its power spectrum (diagnostics: Supplementary Table S18). Window level: surrogate reference = mean of the index over the three surrogates of the window. Patient level: observed value = median over the patient's analysis windows, as in the analysis, and surrogate reference = median over the same windows of the three-surrogate means. Descriptive contrast, not a test; differences can reflect nonlinearity, irreversibility, nonstationarity or imperfect spectral matching.

| Index | Level | n | Observed, median | Surrogate reference, median | Median of observed − surrogate | Observed > surrogate | Median ratio observed / surrogate |
|-------|--------------|------|------------|----------------|---------------|-------------|----------------|
| PFC | patient (median over windows) | 563 | 0.0962 | 0.0620 | 0.0330 | 96.3% | 1.58 |
| PFC | window | 6126 | 0.0968 | 0.0607 | 0.0328 | 88.1% | 1.61 |
| OTIA | patient (median over windows) | 563 | 0.0206 | 0.0067 | 0.0126 | 98.9% | 2.79 |
| OTIA | window | 6126 | 0.0199 | 0.0067 | 0.0123 | 86.3% | 2.83 |

### Supplementary Table S14. Window-level comparison with IAAFT surrogates by window length (descriptive)

Window level; surrogate reference = mean over the three surrogates of each window.

| Index | Beats per window | Windows | Observed, median | Surrogate reference, median | Observed > surrogate |
|-------|----------------|---------|----------------|---------------------------|--------------------|
| OTIA | [0, 800) | 769 | 0.0226 | 0.0089 | 84.0% |
| OTIA | [800, 1000) | 2562 | 0.0207 | 0.0073 | 85.3% |
| OTIA | [1000, 1200) | 2003 | 0.0192 | 0.0061 | 87.8% |
| OTIA | [1200, 1400) | 617 | 0.0167 | 0.0053 | 87.0% |
| OTIA | [1400, 10000) | 175 | 0.0179 | 0.0042 | 90.9% |
| PFC | [0, 800) | 769 | 0.1199 | 0.0836 | 85.7% |
| PFC | [800, 1000) | 2562 | 0.1012 | 0.0653 | 87.4% |
| PFC | [1000, 1200) | 2003 | 0.0893 | 0.0535 | 90.9% |
| PFC | [1200, 1400) | 617 | 0.0698 | 0.0438 | 87.0% |
| PFC | [1400, 10000) | 175 | 0.0655 | 0.0448 | 82.9% |

### Supplementary Table S15. Grouped splitter applied to the original analysis cohort (post hoc)

The nested CV of Supplementary Table S10 run once on the 508 patients without resampling (each patient its own group, seed 42), beside the saved primary results. Pooled out-of-fold Harrell's C. With single-patient groups the two splitters still form different folds, so the difference shows split dependence only. No intervals.

| Quantity | Primary split (StratifiedKFold) | Grouped split (StratifiedGroupKFold) | Penalties chosen, grouped split |
|--------------|---------------------------|--------------------------------|---------------------------|
| M0 | 0.6981 | 0.7069 | 10;10;100;100;100 |
| M1 | 0.7019 | 0.7062 | 100;10;100;100;100 |
| M2, PFC | 0.6965 | 0.7055 | 10;10;100;100;100 |
| M3, PFC | 0.7000 | 0.7028 | 100;10;100;100;100 |
| M2, OTIA | 0.6965 | 0.7079 | 10;10;100;100;10 |
| M3, OTIA | 0.7052 | 0.7075 | 100;100;100;100;100 |
| ΔC, PFC: M3 − M1 | −0.0019 | −0.0034 |  |
| ΔC, PFC: M2 − M0 | −0.0016 | −0.0014 |  |
| ΔC, OTIA: M3 − M1 | 0.0033 | 0.0013 |  |
| ΔC, OTIA: M2 − M0 | −0.0015 | 0.0011 |  |

### Supplementary Table S16. Refit-inclusive bootstrap of the within-fold, pair-weighted ΔC (post hoc)

Same 1,000 bootstrap samples, grouped nested cross-validation and split checks as Supplementary Table S10; the pooled rows reproduce S10 exactly. Within-fold ΔC per sample: Σ~k~ n~k~ (C~ext,k~ − C~base,k~) / Σ~k~ n~k~ over the five held-out folds, n~k~ = comparable pairs in fold k (identical for both models). Pair rule as in the analysis: a patient with an event at time t~i~ is compared with j if t~j~ > t~i~, or t~j~ = t~i~ and j is censored; copies of the same patient therefore never form a pair with each other. MC 99% bounds reflect only the finite number of replicates.

| Index | Comparison | Aggregation | Successful replicates | Median ΔC | 2.5th–97.5th percentile | MC 99% bounds, upper end | Replicates with ΔC ≥ 0.01 |
|-------|-------------|-----------------|-------------|---------|---------------|-----------|--------------|
| PFC | M1 + index vs M1 | within-fold, pair-weighted | 1000 | −0.0018 | −0.0106 to 0.0071 | 0.0052 to 0.0089 | 1.0% |
| PFC | M1 + index vs M1 | pooled | 1000 | −0.0018 | −0.0098 to 0.0081 | 0.0058 to 0.0119 | 1.7% |
| PFC | M0 + index vs M0 | within-fold, pair-weighted | 1000 | −0.0019 | −0.0132 to 0.0100 | 0.0080 to 0.0148 | 2.6% |
| PFC | M0 + index vs M0 | pooled | 1000 | −0.0017 | −0.0130 to 0.0114 | 0.0091 to 0.0165 | 3.6% |
| OTIA | M1 + index vs M1 | within-fold, pair-weighted | 1000 | 0.0014 | −0.0073 to 0.0144 | 0.0135 to 0.0175 | 9.0% |
| OTIA | M1 + index vs M1 | pooled | 1000 | 0.0012 | −0.0083 to 0.0141 | 0.0124 to 0.0166 | 7.2% |
| OTIA | M0 + index vs M0 | within-fold, pair-weighted | 1000 | 0.0008 | −0.0102 to 0.0152 | 0.0135 to 0.0184 | 8.8% |
| OTIA | M0 + index vs M0 | pooled | 1000 | 0.0007 | −0.0112 to 0.0145 | 0.0123 to 0.0198 | 8.4% |

### Supplementary Table S17. Missing values before complete-case selection (signal-eligible cohort, n = 563)

Outcome-free (outcomes not read). Model variables of M0–M3; NT-proBNP entered M0 because its missing fraction was ≤ 10% (protocol v2 section 7). The 55 patients with any missing model variable are the difference between the 563-patient signal-eligible cohort and the 508-patient complete-case cohort; they are included only in the multiple-imputation sensitivity analysis.

| Group | Variable | n | Missing, n | Missing, % |
|-----------------------|------------------|-----|----------|----------|
| Clinical covariate (M0) | age | 563 | 0 | 0.0 |
| Clinical covariate (M0) | female | 563 | 0 | 0.0 |
| Clinical covariate (M0) | nyha3 | 563 | 0 | 0.0 |
| Clinical covariate (M0) | lvef | 563 | 2 | 0.4 |
| Clinical covariate (M0) | ischemic | 563 | 0 | 0.0 |
| Clinical covariate (M0) | diabetes | 563 | 0 | 0.0 |
| Clinical covariate (M0) | log_creatinine | 563 | 1 | 0.2 |
| Clinical covariate (M0) | sodium | 563 | 1 | 0.2 |
| Clinical covariate (M0) | beta_blocker | 563 | 0 | 0.0 |
| Clinical covariate (M0) | amiodarone | 563 | 0 | 0.0 |
| Clinical covariate (M0) | log_ntprobnp | 563 | 54 | 9.6 |
| Linear HRV (M0) | mean_rr | 563 | 0 | 0.0 |
| Linear HRV (M0) | sdnn | 563 | 0 | 0.0 |
| Linear HRV (M0) | rmssd | 563 | 0 | 0.0 |
| Linear HRV (M0) | lf_hf_ratio | 563 | 0 | 0.0 |
| Nonlinear HRV (M1) | ccm | 563 | 0 | 0.0 |
| Nonlinear HRV (M1) | porta_pi | 563 | 0 | 0.0 |
| Nonlinear HRV (M1) | guzik_gi | 563 | 0 | 0.0 |
| Nonlinear HRV (M1) | sampen | 563 | 0 | 0.0 |
| Nonlinear HRV (M1) | dfa_alpha1 | 563 | 0 | 0.0 |
| Nonlinear HRV (M1) | dc | 563 | 0 | 0.0 |
| Nonlinear HRV (M1) | sf_lf | 563 | 0 | 0.0 |
| Index | pfc_rms_multi | 563 | 0 | 0.0 |
| Index | otia_jsd | 563 | 0 | 0.0 |
| Any model variable | (any of the above) | 563 | 55 | 9.8 |

### Supplementary Table S18. Diagnostics of the window-matched IAAFT surrogates

The surrogates of Supplementary Tables S13–S14 regenerated (same seeds and draw order; regenerated values matched the saved ones). IAAFT: random permutation start, alternating Fourier-amplitude matching and rank ordering onto the observed values, at most 100 iterations, stopping when the rank order no longer changes; the last step is the rank ordering, so the value distribution is exact and the spectrum approximate. Spectral mismatch: ||(|F~s~| − |F~x~|)||~2~ / ||F~x~||~2~ over rFFT magnitudes without the DC term, averaged over the three surrogates of a window. Adjacent tie: two successive equal RR values; triplet tie: a length-3 pattern containing equal values (the OTIA tie rate). Outcome-free.

| Quantity | Value |
|------------------------------------------------------------|----------|
| windows | 6126 |
| patients | 563 |
| windows reproducing saved R2 surrogate values | 6126 |
| spectral mismatch, median | 0.00624 |
| spectral mismatch, 25th percentile | 0.004693 |
| spectral mismatch, 75th percentile | 0.0111 |
| spectral mismatch, 99th percentile | 0.1085 |
| spectral mismatch, maximum single surrogate | 0.3571 |
| iterations, median of window means | 53.67 |
| share of windows with all surrogates converged before 100 iterations | 0.752 |
| share of windows with value distribution preserved exactly | 1.000 |
| windows with any triplet tie (observed) | 872 |
| adjacent-tie rate, observed, mean over windows | 0.005705 |
| adjacent-tie rate, surrogate, mean over windows | 0.004547 |
| triplet tie rate, observed, mean over windows | 0.01438 |
| triplet tie rate, surrogate, mean over windows | 0.01186 |
| triplet tie rate in windows with ties, observed, median | 0.04681 |
| triplet tie rate in windows with ties, surrogate, median | 0.02812 |
| share of tied windows where surrogate tie rate < observed | 0.7408 |

Observed-versus-surrogate contrast by matching quality (window level; descriptive, not a test):

| Windows | n | PFC: observed > surrogate | OTIA: observed > surrogate | PFC: median difference | OTIA: median difference |
|-----------------------|------|------------------|-------------------|-----------------|------------------|
| all windows | 6126 | 88.1% | 86.3% | 0.0328 | 0.0123 |
| spectral mismatch <= median | 3063 | 92.1% | 87.4% | 0.0368 | 0.0118 |
| spectral mismatch <= 0.01 | 4420 | 90.4% | 87.0% | 0.0350 | 0.0118 |
| all three surrogates converged | 4607 | 90.9% | 87.1% | 0.0368 | 0.0128 |
| no triplet tie in observed window | 5254 | 87.4% | 85.8% | 0.0319 | 0.0114 |

## Supplement: TRIPOD+AI checklist

**Source:** Collins GS et al. TRIPOD+AI statement. BMJ 2024;385:e078378. doi:10.1136/bmj-2023-078378 (PMC11019967, Table 2, read 25 Nov 2026). The item wording below is a short paraphrase; use the official checklist for submission.
**Status labels:** *Not done (stated)* = deliberately not done and said so in the manuscript; *Open – authors* = information only the authors can supply; *Open – unverified* = not yet checked. Section numbers refer to draft v0.6 (unchanged from v0.5); page numbers must be added on the official checklist at submission.
**Study type:** Development (penalised Cox models with nested cross-validation) to evaluate the incremental discrimination of two predictors within one cohort. Items marked D apply; E-only items (12f, 12g, 20c, 24) are not applicable.

| Item | Topic (paraphrase) | Where / status |
|-------|--------------------------------------------|-------------------------------------------------|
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
| 17 | Ethics | Methods 2.9 (secondary analysis of public de-identified data; original MUSIC approval and consent per dataset documentation) |
| 18a–b | Funding, conflicts | Funding, competing interests (none declared) |
| 18c | Protocol access | Methods 2.2; protocols, post hoc definitions and SHA-256 digests in the public code repository (<https://github.com/mkuntalp-ops/nocturnal-hrv-music>) |
| 18d | Registration | Methods 2.2: not registered |
| 18e | Data availability | PhysioNet DOI |
| 18f | Code availability | Public repository <https://github.com/mkuntalp-ops/nocturnal-hrv-music> (snapshot without history of the development repository); `requirements-lock.txt`, `scripts/reproduce_music.sh` (Methods 2.8, Data and code availability). Code under the MIT licence; licences of documents and results in the repository README (author names in the copyright line to be added by the authors) |
| 19 | Patient and public involvement | Methods 2.9 (none; public datasets only) |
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
|------|---------------------------------------|----------------------------------------|---------------|
| 1 | Title: evaluation of a multivariable prediction model, target population, outcome | Title (incremental discrimination, chronic heart failure, all-cause mortality; title revised by the authors on 2026-11-28) | Reported |
| 2 | Healthcare context and rationale | Background | Reported |
| 3 | Objectives, including development and/or evaluation | Background, last sentence (internal cross-validated evaluation; no model for clinical use) | Reported |
| 4 | Sources of data | Methods (MUSIC, PhysioNet version 1.0.1) | Reported |
| 5 | Eligibility criteria and setting | Methods (ambulatory NYHA II–III, eight Spanish university hospital HF clinics, 2003–2004, sinus rhythm, no pacing device, two clean night windows, complete data) | Reported |
| 6 | Outcome and time horizon | Methods (all-cause death over the whole follow-up, median 1,839 days) | Reported |
| 7 | Model type, building steps, internal validation | Methods (ridge Cox, nested 5-fold cross-validation, M1 composition) | Reported |
| 8 | Performance measures | Methods (Harrell's C and ΔC; calibration not assessed) | Reported |
| 9 | Participants and outcome events | Results (508 patients, 116 deaths) | Reported |
| 10 | Predictors in the final model (development studies) | Methods (11 clinical covariates, 4 linear and 7 nonlinear HRV indices) | Reported (summary) |
| 11 | Performance estimates with confidence intervals | Results (ΔC with 95% CI; refit-inclusive ranges) | Reported |
| 12 | Overall interpretation | Conclusions | Reported |
| 13 | Registration | Registration line (not registered; frozen protocols with SHA-256 digests in the public repository) | Reported |

## Supplementary notes

### Supplementary Note 1. Worked OTIA example with ties

Take the series 1, 2, 3, 3, 1, 2, 3, 3, 1, 2, 3, 3 (a rising ramp with a plateau, then a drop). Its ten overlapping triplets are the weak-order patterns A = (0,1,2) rising, B = (0,1,1) rise then plateau, C = (1,1,0) plateau then drop, D = (2,0,1) drop then rise, in the order A, B, C, D, A, B, C, D, A, B. Patterns B and C contain a tie, so the tie rate is 5/10 = 0.5.

The nine transitions are A→B (3), B→C (2), C→D (2) and D→A (2). Under time reversal each pattern is reversed (A becomes (2,1,0), B and C swap, D becomes (1,0,2)) and each transition changes direction, so A→B maps to C→(2,1,0), B→C maps to itself, C→D maps to (1,0,2)→B and D→A maps to (2,1,0)→(1,0,2). Only B→C occurs in both directions. The Jensen–Shannon divergence between the forward and reversed transition distributions is therefore 0.5 × (7/9 + 7/9) = 7/9 ≈ 0.778 bits, and the reversed series gives the same value. A reversible counterpart, 1, 2, 2 repeated, whose reversal is a shifted copy of itself, gives 0 with every triplet tied. Both cases are unit tests of the implementation.
