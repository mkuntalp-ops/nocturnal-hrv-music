# Evaluating the incremental value of two nocturnal heart rate variability indices for all-cause mortality discrimination in chronic heart failure: a secondary analysis of the multicentre MUSIC cohort


Mehmet Kuntalp (ORCID 0000-0002-3381-9026), Damla Gürkan Kuntalp

Department of Electrical and Electronics Engineering, Dokuz Eylül University, İzmir, Türkiye

Corresponding author: Mehmet Kuntalp (mehmet.kuntalp@deu.edu.tr)

## Abstract

**Objectives.** Two RR-interval time-irreversibility indices were proposed from exploratory comparisons in open data, but whether they add prognostic information to established predictors is unknown. We evaluated, by internal cross-validation, whether Poincaré flow curl (PFC) and ordinal transition irreversibility asymmetry (OTIA), measured at night, improve the discrimination of all-cause death beyond clinical and heart rate variability (HRV) predictors in chronic heart failure (HF). No model was developed for clinical use.

**Design.** Secondary analysis of a prospective multicentre cohort (MUSIC, PhysioNet version 1.0.1) under protocols frozen with SHA-256 digests: for PFC before data access, for OTIA after the PFC results but before any OTIA–outcome analysis. One outcome-coding error in the PFC analysis was corrected afterwards and is disclosed. Signal processing was blind to outcomes.

**Setting.** HF outpatient clinics of eight university hospitals in Spain; enrolment 2003–2004.

**Participants.** 508 of 992 ambulatory patients with NYHA class II–III HF (29.5% women) in sinus rhythm, without pacing devices, with at least two clean nocturnal Holter windows and complete data.

**Primary and secondary outcome measures.** The primary outcome was all-cause death (median follow-up 1,839 days). The criterion was a lower 95% confidence limit above zero for the change in Harrell's C (ΔC) when each index was added to a ridge Cox model with 11 clinical and 11 HRV predictors (M1), by nested 5-fold cross-validation. Cardiac death was the secondary outcome; calibration was not assessed.

**Results.** There were 116 deaths, and M1 had a C of 0.702. ΔC was −0.0019 (95% CI −0.0042 to 0.0001) for PFC and 0.0033 (−0.0032 to 0.0088) for OTIA; neither met the criterion, and the confidence intervals of the secondary and supportive analyses included zero. In post hoc refit-inclusive bootstrap analyses, approximate 2.5th–97.5th percentile ranges for ΔC were −0.0098 to 0.0081 (PFC) and −0.0083 to 0.0141 (OTIA). Both indices exceeded window-matched surrogate references in most of the 563 signal-eligible patients (96% and 99%).

**Conclusions.** In this selected cohort, neither index met the prespecified criterion for improved mortality discrimination, although refit-inclusive sensitivity analyses did not rule out a ΔC of 0.01 for OTIA. The surrogate contrast does not establish that either index measures physiological time irreversibility.

**Registration.** Not registered. The protocols were frozen with SHA-256 digests and are available with the code at <https://github.com/mkuntalp-ops/nocturnal-hrv-music>.

**Keywords (MeSH):** Heart Failure; Heart Rate; Electrocardiography, Ambulatory; Prognosis; Mortality

## Strengths and limitations of this study

- Both analysis protocols, including the comparison model and the primary criterion, were written and frozen with SHA-256 digests before the relevant outcome analyses, but neither was publicly registered and the OTIA protocol was frozen only after the PFC results were known.
- Cohort construction, signal processing and feature extraction were performed blind to outcomes, and this was enforced in code.
- The comparison model contained 11 clinical covariates and 11 established linear and nonlinear HRV indices, with penalties selected by nested cross-validation and out-of-fold predictions saved for independent recomputation.
- The evaluation was internal, by cross-validation within one cohort recruited in 2003–2004 in one country; there was no external validation and calibration was not assessed.
- Restriction to sinus rhythm, no pacing device and adequate night recordings excluded a large share of enrolled patients and deaths, so the findings apply only to this selected population.

## Introduction

Autonomic markers derived from ambulatory ECG carry prognostic information in chronic heart failure (HF). In the MUSIC (MUerte Súbita en Insuficiencia Cardiaca) study, heart rate turbulence independently predicted all-cause mortality in patients in sinus rhythm [1]. In patients with ischaemic HF, nonlinear HRV indices discriminated high-risk patients [2]. Separating patients with HF from controls is a different task from ranking patients with HF by their future risk of death. A new index therefore has to be tested against a model that already contains established clinical and HRV predictors.

Time irreversibility of heart period dynamics is one candidate source of additional information. Established measures include the Porta and Guzik asymmetry indices [3, 4] and ordinal-pattern approaches that compare forward and time-reversed pattern statistics [5, 6], reviewed in [7]. At typical Holter sampling rates, equal successive RR values ("ties") are common, and how they are handled affects permutation-based measures: permutation entropy [8] and permutation-based irreversibility [9].

We developed two indices. Poincaré flow curl (PFC) compares the curl of the forward and time-reversed displacement fields in a standardised Poincaré embedding. Ordinal transition irreversibility asymmetry (OTIA) is a Jensen–Shannon divergence between forward ordinal transitions and their time-reversed conjugates on an alphabet that encodes ties. OTIA is an incremental combination of existing elements: transitions between successive ordinal patterns, as in ordinal partition transition networks [10]; an alphabet in which equal values form patterns of their own [8]; and a Jensen–Shannon comparison of forward and time-reversed ordinal statistics, as in TiROP [5].

Both indices were specified before accessing MUSIC using synthetic benchmarks and exploratory comparisons in three open-access PhysioNet databases, distributed under the Open Data Commons Attribution License v1.0 [11]. We used their published beat-annotation files (RR intervals; no ECG waveforms were processed): 54 healthy and 29 HF 24-h Holter recordings with 128 Hz annotation resolution in `nsr2db` and `chf2db`, and 20 young and 20 older supine recordings with 250 Hz resolution in `fantasia` (118 recordings passing quality control). Two window selections were compared: up to 12 clean windows across the 24 h, and the three lowest-heart-rate windows among those with an absolute linear RR trend of at most 15 ms/min (all windows were ranked if fewer than three met this limit). With Benjamini–Hochberg false-discovery-rate adjustment across the 10 candidate metrics within each window selection and comparison (repository file `results/physionet_refinement_univariate.csv`), OTIA was lower in HF than in healthy recordings across the 24 h (q = 0.017) but not in the low-heart-rate windows (q = 0.53), and lower in older than in young recordings in the low-heart-rate windows (q = 0.022; q = 0.053 across the 24 h). PFC (`pfc_rms_multi`) separated HF from healthy recordings in the low-heart-rate windows (q < 0.001) but not clearly across the 24 h (q = 0.067), and did not separate older from young recordings in either selection (q = 0.17). The low-heart-rate selection was post hoc and exploratory. These mixed results motivated testing fixed nocturnal windows in an independent HF cohort.

We asked whether PFC and OTIA, computed from nocturnal Holter recordings, improve the discrimination of all-cause death beyond clinical covariates and established linear and nonlinear HRV indices. The question concerns discrimination only. We did not aim to develop a model for absolute risk prediction or clinical use.

## Methods

### Data source and study design

We used MUSIC version 1.0.1, distributed by PhysioNet under the Open Database License [11, 12]. The study enrolled 992 consecutive ambulatory patients with chronic HF (NYHA class II–III) from the HF clinics of eight Spanish university hospitals between April 2003 and December 2004, and followed them up until November 2008 [12-14]. The baseline assessment comprised a 24-h Holter recording (3 leads in 96% of patients, according to the dataset documentation) and clinical, echocardiographic and laboratory assessment.

This is a secondary analysis of incremental discrimination. All index definitions and hyperparameters (grid size, kernel bandwidth, lags 1 and 2 for PFC, length-3 13-state alphabet for OTIA, and three-point parabolic R-peak refinement) were fixed in that earlier synthetic and open-PhysioNet development work before MUSIC was accessed. Prediction models were fitted and evaluated within MUSIC by nested cross-validation; there is no external validation of a fixed model. Reporting follows TRIPOD+AI [15]; the checklist is in Supplementary File 1.

### Protocols, blinding and evidence status

The two analyses have different evidence status. We report them separately and do not describe them as two independent validations.

The PFC analysis followed protocol v2, which was approved and frozen, with a SHA-256 digest and timestamp, before MUSIC was downloaded. A first analysis run was invalid: survivors, whose exit code is blank in the data file, were treated as having missing outcomes, which excluded 424 patients (reconstruction in Supplementary Table S3). The primary estimate of this invalid run was seen before the valid run: ΔC −0.0024 (95% CI −0.0064 to 0.0017) in a biased cohort of 126 patients, as recorded in the dated implementation log of protocol v2. The coding was then corrected according to the data dictionary, without changing any model or parameter.

The OTIA analysis followed protocol v3, which was written and frozen after the PFC results and the performance of M1 were known. At that point, no association between OTIA and outcome had been examined in any dataset. Protocol v3 limited further confirmatory testing in MUSIC to this single index.

Neither protocol was registered in a public registry. Both are provided exactly as frozen, in Turkish (Supplementary Files 2 and 3), with English translations (Supplementary Files 4 and 5). Each set of post hoc analyses (penalty grid; reviewer rounds R1, R2 and R3) was defined in writing and frozen with a SHA-256 digest before it was run. The protocols, digests and dated deviation logs are part of the code repository.

Blinding to outcomes applies to cohort construction, signal processing and feature extraction, and it was enforced in code. The cohort manifest was built without loading outcome columns; processing outputs were frozen with SHA-256 digests, which the analysis stage verified before reading outcomes; and the rule for including NT-proBNP was applied to the outcome-free cohort. The model comparisons themselves necessarily used outcomes.

### Participants

Patients were eligible if a Holter recording was available and showed dominant sinus rhythm; permanent atrial fibrillation, atrial flutter, pacemaker rhythm and one undocumented rhythm code (four patients) were excluded. Patients with a prior pacemaker, cardiac resynchronisation device or device of unknown type were also excluded, whereas patients with an implantable cardioverter-defibrillator were retained. Eligible patients further needed at least two clean night windows (see ECG processing and index definitions) and complete data for outcome, covariates and HRV indices. The target population is therefore patients with chronic HF in sinus rhythm, without pacing devices, who have adequate nocturnal Holter quality.

### Outcomes and follow-up

The primary outcome was all-cause death. Time zero was enrolment, and patients were censored at the end of follow-up, at last contact if lost to follow-up, or at heart transplantation. The secondary outcome was cardiac death (sudden cardiac death or pump failure death), analysed as a cause-specific hazard with non-cardiac deaths censored; we report discrimination for this hazard only and do not estimate absolute cardiac-death risk under competing risks. No deaths had a missing cause. Causes of death were taken from the original MUSIC study; the dataset documentation defines sudden cardiac death (a witnessed death within 60 min of new symptoms unless a non-cardiac cause was obvious, an unwitnessed death within 24 h without preexisting progressive circulatory failure or another cause, or a death during attempted resuscitation) and pump failure death (an in-hospital death from refractory progressive end-stage heart failure), with follow-up visits every 6 months [12]. Death or heart transplantation was a supportive outcome. The mapping from the raw exit and cause codes to event indicators is shown at each cohort stage in Supplementary Table S3.

Median follow-up in the analysis cohort was 1,839 days observed and 1,875 days by reverse Kaplan–Meier. Both are longer than the 44-month median follow-up reported in 2008 for the MUSIC sinus-rhythm cohort [1], in 2009 for all 992 patients [13] and in the dataset documentation [12]. The reason for this difference is unknown: neither the reports' abstracts nor the dataset documentation explains it. The earlier analyses may have used a different data cut or definition of follow-up; we did not examine this further. Event counts also differ slightly: the PhysioNet distribution (version 1.0.1) contains 266 deaths among the 992 patients, 205 of them cardiac (Supplementary Table S3), consistent with the dataset documentation (94 sudden cardiac, 111 pump failure and 61 non-cardiac deaths), whereas the risk-score report gives 267 and 213 [13]. The source of this difference is not documented.

### ECG processing and index definitions

**Night windows.** The 00:00–06:00 span was located from the documented Holter start time. R peaks were detected with the WFDB XQRS detector (with a band-pass fallback detector) and refined by three-point parabolic interpolation; where the local maximum was not a strict peak (for example, a flat top), no refinement was applied and the peak stayed on the 200 Hz sample grid. RR series within each gap-free stretch were divided into consecutive 15-min (900-s) windows, and a trailing window at the end of a stretch was accepted if it spanned at least 810 s (90% of 15 min).

A beat was flagged as an artefact or ectopic beat if its RR interval was outside 300–2000 ms or deviated by more than 20% from a 21-beat running median. Internal runs of up to three flagged beats were interpolated with shape-preserving piecewise cubic interpolation, and up to two uninterpolated flagged beats at the start or end of a window were trimmed. A window was retained if ≤ 5% of its initial beats were flagged, no internal flagged run remained uninterpolated, and the trimmed window contained ≥ 550 beats. If more than 12 windows were clean, 12 were selected at evenly spaced positions.

Lead X was used by default. Leads Y and then Z were used only if lead X yielded fewer than two clean windows; this choice depended on signal quality only. Indices were computed per window, and the patient-level value was the median across windows. No processing setting was changed after outcomes were seen.

**Comparator indices.** The linear indices were mean RR, SDNN, RMSSD and the LF/HF ratio (Welch power spectral density of the 4-Hz shape-preserving piecewise-cubic resampled and linearly detrended RR series, using Hann segments of up to 1,024 samples [256 s] with 50% overlap; LF 0.04–0.15 Hz, HF 0.15–0.40 Hz). The nonlinear indices were the complex correlation measure [16], the Porta and Guzik asymmetry indices [3, 4], sample entropy (embedding dimension m = 2, Chebyshev tolerance r = 0.2 × SD, self-matches excluded) [17], the detrended fluctuation analysis short-term scaling exponent DFA α1 (non-overlapping boxes of 4 to 16 beats) [18], deceleration capacity (four-point phase-rectified signal averaging at deceleration anchors RRₙ > RRₙ₋₁ with relative step |RRₙ − RRₙ₋₁| / RRₙ₋₁ < 25%, adapted from the 5% filter of Bauer et al. [19]), and LF spectral flatness (Wiener flatness, the ratio of geometric to arithmetic mean of the Welch power spectrum across 0.04–0.15 Hz [20], included in M1 as a band-limited spectral-shape baseline; related sub-band spectral entropy features of short-term HRV were used by Shao et al. [21]).

The Porta and Guzik indices were implemented as follows. With Δₙ = RRₙ₊₁ − RRₙ and points on the line of identity (|Δₙ| ≤ 10⁻¹² ms) excluded, the Porta index is the share of the remaining points with Δₙ < 0 (below the line of identity), and the Guzik index is the share of the summed squared distances to the line of identity (Δₙ²/2) contributed by points with Δₙ > 0 (above the line). Both are uncentred proportions between 0 and 1 (0.5 when the two sides balance), not percentages; a window without off-line points is assigned 0.5. All predictors were standardised before model entry, so this scale does not affect the models.

**PFC (`pfc_rms_multi`).** PFC was computed in eight steps:

1. Each window's RR series is standardised to z (mean 0, SD 1).
2. For lag m, points (zₙ, zₙ₊ₘ) carry displacement vectors (zₙ₊ₘ − zₙ, zₙ₊₂ₘ − zₙ₊ₘ).
3. The displacement field is estimated on a fixed 12 × 12 grid spanning ±2.5 SD in both coordinates, by Nadaraya–Watson regression with a separable Gaussian kernel (bandwidth 0.55 SD; denominator regularised by 10⁻¹²).
4. The same estimate is made for the time-reversed series, on the same grid and in the same coordinates.
5. Curl (∂v~y~/∂x − ∂v~x~/∂y) is computed for both fields by second-order central finite differences at interior grid points and first-order one-sided differences at the grid boundary (`numpy.gradient`).
6. Grid cells are retained if the kernel occupancy of both fields is at least max(0.5, 2% of the maximum occupancy).
7. PFC is the square root of the occupancy-weighted mean squared difference between forward and reversed curl, with weights equal to the normalised mean of the two occupancies.
8. The values for lags 1 and 2 are averaged.

Subtracting the reversed field is intended to remove the curl that a time-reversible process produces in expectation. In a finite window, however, estimation error leaves a non-zero value, which we quantified with synthetic controls (see Measurement validity).

**OTIA (`otia_jsd`).** Each overlapping triplet of RR intervals is encoded as one of the 13 weak orderings of three values; two values count as equal if they differ by ≤ 10⁻⁹ ms. OTIA is the base-2 Jensen–Shannon divergence between the joint distribution of successive symbol transitions and its exact time-reversed conjugate (each symbol reversed, transition direction reversed).

Because R-peak times were refined to sub-sample resolution, we expected ties to arise mainly from peaks that remain on the 200 Hz grid (for example, where a flat-topped or non-strict local maximum leaves the peak unrefined); an RR value can also fall on a 5-ms multiple by chance after refinement. Consistent with this expectation, the share of on-grid peaks correlated with the tie rate across patients (Spearman ρ = 0.60; Supplementary Table S12), which does not establish the source of individual ties. We therefore report the share of peaks on the sample grid separately from RR-level ties (see Measurement validity).

**What the two indices add.** Both indices are unsigned magnitudes of a forward–reverse difference: reversing the series leaves each unchanged (verified in unit tests), so neither indicates the direction of temporal asymmetry. The Porta and Guzik indices in M1, by contrast, are directional proportions of successive increments: values above or below 0.5 show which side of the line of identity dominates. PFC is intended to register a difference in the local rotation of the Poincaré displacement field between forward and reversed time, which need not appear as an imbalance of accelerations and decelerations. OTIA uses transitions between successive ordinal patterns rather than pattern frequencies alone, and it treats equal values as patterns of their own instead of breaking ties arbitrarily. Two properties of the estimators matter for interpretation. PFC has a non-zero expected value for time-reversible processes in finite windows; this value falls with window length and depends on the spectrum of the process (white noise and AR(2) differ; Figure 1). OTIA's tie encoding, in turn, is active only in windows that contain ties. A worked example of the OTIA computation with ties is given in Supplementary Note 1.

### Covariates

The clinical covariates were age, sex, NYHA class III (vs II), left ventricular ejection fraction, ischaemic aetiology, diabetes, log creatinine, sodium, beta-blocker use, amiodarone use and log NT-proBNP. NT-proBNP was included because its missingness in the outcome-free cohort (9.6%) was below the prespecified threshold of 10%. We fitted this prespecified clinical covariate set within nested cross-validation rather than entering the published MUSIC Risk Score [13], because that score's variable selection and weights were derived on the same MUSIC cohort and applying them as fixed weights would introduce in-sample optimism.

### Statistical analysis

**Prespecified analyses.** The model hierarchy was M0 (clinical covariates and linear HRV; 15 predictors), M1 (M0 plus nonlinear HRV; 22 predictors), M2 (M0 plus the index; 16 predictors) and M3 (M1 plus the index; 23 predictors). All predictors entered linearly after standardisation. We fitted ridge-penalised Cox models by nested cross-validation with 5 outer folds stratified on the event (seed 42); the penalty was selected in inner folds by cross-validated partial likelihood [22] from the grid 0.01, 0.1, 1, 10 and 100. Imputation and standardisation were fitted on training partitions only. Discrimination was measured by Harrell's C [23] of the pooled out-of-fold linear predictors. Confidence intervals for ΔC came from a paired, event-stratified subject bootstrap (1,000 resamples) on the fixed out-of-fold predictions; these intervals do not include model-refitting variability.

The primary comparison was M3 vs M1 for all-cause death, and the success criterion was a lower 95% confidence limit of ΔC > 0. A point estimate of ΔC ≥ 0.01 was prespecified as a benchmark. The protocol called it a "clinical relevance" threshold, but it is not linked to a clinical decision, so we refer to it as a prespecified benchmark. Each index had one primary test, and no multiplicity correction was applied. The protocol panel used by protocol v2 also contained a sensitivity model, M0 + PFC + LH-PAC robust modulation index. LH-PAC is not part of the present question, and its result is shown only in Supplementary Table S2.

Supportive analyses had no success criteria. They comprised multiple imputation in the 563 signal-eligible patients, cardiac death, death or transplantation, M2 vs M0, and a descriptive Cox model of the log-transformed index per SD adjusted for M0 covariates, with Wald CI, subject-level bootstrap CI (2,000 resamples) and a Schoenfeld test. The log transformation was chosen before outcomes were examined: for PFC after an earlier exploratory cohort, and for OTIA from its outcome-free skewness.

Multiple imputation was triggered because complete-case loss (9.8%) exceeded 5%. Missing values occurred in four covariates: NT-proBNP (54 patients), LVEF (2), creatinine (1) and sodium (1) (Supplementary Table S17). In each of m = 20 imputations, a chained-equations imputer with posterior sampling (scikit-learn IterativeImputer) was fitted on the predictor matrix of each training partition only and applied to the corresponding held-out partition. This was done for the inner partitions used for penalty selection and for the outer training partitions used for the final fit. Outcomes and follow-up times were not used by the imputer, and outer folds were the same across imputations. Within each imputation, the variance of the paired ΔC was the squared standard error from a paired bootstrap (500 resamples) on that imputation's fixed out-of-fold predictions. Estimates and variances were combined with Rubin's rules.

**Post hoc analyses.** All post hoc analyses were defined and frozen in writing before they were run. Because all selected penalties were at the upper limit of the grid, we repeated the primary analysis with the grid extended to 10,000. An external review prompted five further analyses: ΔC within each outer fold, with a summary weighted by the number of comparable pairs; repeated nested cross-validation with 20 split seeds, which shows split sensitivity and is not a confidence interval; a refit-inclusive bootstrap; Uno's C truncated at three years; and, after a third review, the within-fold ΔC with refit-inclusive uncertainty.

The refit-inclusive bootstrap drew 1,000 unstratified subject-level resamples and reran the whole nested cross-validation in each. Outer (5) and inner (3) folds were formed by stratified group k-fold, with the original patient as the group, so that copies of a patient never fall in both training and test partitions; seeds were as in the analysis. The code checked every outer and inner split (no patient in both partitions; every row tested once in the outer cross-validation) and would have stopped on any violation. C was computed on the pooled out-of-fold predictions, counting duplicated patients with their multiplicity. We report the 2.5th–97.5th percentiles as an approximate bootstrap percentile range; each tail rests on about 25 replicates. We also report order-statistic bounds that reflect only the finite number of resamples. The range does not correct the bias of the cross-validation estimate. The grouped splitter was also run once on the original cohort without resampling, beside the primary split. For the within-fold ΔC with refit-inclusive uncertainty, each held-out fold's C and number of comparable pairs were kept in the same 1,000 resamples and grouped cross-validation, and the pair-weighted within-fold ΔC was computed in every resample. In this summary, both patients of every pair are scored by the same fitted model, so it is not affected by differences in score scale between folds. The pooled C of every resample reproduced the refit-inclusive bootstrap exactly, and the within-fold estimate with the grouped splitter in the original cohort is reported beside the pooled estimate.

Uno's C was truncated at τ = 1,095 days [24]. τ was chosen below the 5th percentile of survivors' follow-up in the full MUSIC cohort (1,405 days, as stated in the frozen definition); in the analysis cohort, the lower quartile of follow-up among patients without an observed death was 1,808 days (see Results, Participants), so at least three quarters of them were followed beyond τ. The stability of the censoring weights was not assessed directly.

As in the C implementation, a patient with an event at time t~i~ was compared with patient j if t~j~ > t~i~, or if t~j~ = t~i~ and j was censored; risk-score ties counted one half. Copies of one patient in a bootstrap sample therefore never form a pair with each other. The share of resamples with ΔC ≥ 0.01 is reported descriptively; it is not a probability that the true gain exceeds 0.01. We saved the out-of-fold predictions and recomputed C and ΔC with a separately written implementation.

### Measurement validity (outcome-free)

To separate "the index does not measure the intended property" from "the property does not carry prognostic information", we ran four outcome-free checks. None changed an index definition or processing setting.

**Ties and peak refinement in the whole analysed cohort.** Every analysis window was rebuilt with the pipeline's own functions; the recomputed values matched the saved ones for all 563 patients. We counted windows and patients containing ties, defining the tie rate of a window as the share of its length-3 patterns that contain equal values. We also counted R peaks whose time after refinement lay on the 200 Hz sample grid. This on-grid indicator is computed from the detector output, because the refinement step does not record whether it was applied. A subsample (82 patients with a non-zero window-median tie rate and 40 without) was additionally re-detected without refinement.

**Generic synthetic controls.** We generated single windows of 600, 1,000 and 1,400 beats (MUSIC median 979), continuous and quantised to the 200 Hz grid, with 200 replicates each. White noise and linear Gaussian AR(2) served as negative (time-reversible) controls, and a nonlinear asymmetric process and a weaker 30:70 mixture of it with AR(2) as positive controls. Generator equations are given with Supplementary Table S5.

**Window-matched surrogates.** For each analysis window, three IAAFT surrogates were generated [25]. Each surrogate has exactly the values of the window and approximately its power spectrum; the algorithm alternates spectral matching and rank ordering, for at most 100 iterations, and diagnostics of the surrogates actually used are in Supplementary Table S18. PFC and OTIA of the surrogates were summarised with the analysis rule: for each window, the surrogate reference is the mean of the index over its three surrogates; for each patient, the observed value is the median over the patient's analysis windows and the surrogate reference is the median of the window references. We report the share of patients and windows whose observed value exceeded this reference. This is a descriptive contrast, not a formal test: with three surrogates per window no rejection rate is defined, and no p-values are reported. Differences can arise from nonlinearity, irreversibility, nonstationarity or imperfect spectral matching. We therefore also report the contrast in windows with close spectral matching, with converged surrogates and without ties.

**Within-recording agreement.** We assessed agreement between the summaries of odd- and even-numbered night windows of the same recording, in patients with ≥ 4 windows, as ICC(2,1) [26]. This is not test–retest reliability across nights. We also computed correlations with the comparator indices.

**Software and reproduction.** Analyses used Python 3.12 with NumPy, pandas, SciPy, scikit-learn and the WFDB package. Exact package versions are listed in `requirements-lock.txt`, and one script (`scripts/reproduce_music.sh`) runs every MUSIC step in order from the raw files (<https://github.com/mkuntalp-ops/nocturnal-hrv-music>). In a clean checkout, the script regenerated every saved MUSIC result, intermediate file and manuscript table without numerical differences. The only differences were a logging column added to the code after the primary runs and the recorded code digests; the submitted code version, environment and file digests are recorded in the repository. The run also exposed, and we fixed, a digest check that failed once a result log had been appended to a frozen definition.

### Ethics

This is a secondary analysis of publicly available, de-identified databases distributed by PhysioNet (MUSIC version 1.0.1, and nsr2db, chf2db and fantasia for the development work), used under the terms of their public releases. No new data were collected and no identifiable information was accessed; ethical approval was therefore not required. According to the dataset documentation, the original MUSIC study protocol was approved by the institutional investigation committees of the participating hospitals, and all patients signed informed consent [12].

### Patient and public involvement

Patients and the public were not involved in the design, conduct, reporting or dissemination plans of this study, which used only publicly available datasets.

## Results

### Participants

Baseline characteristics of the analysis cohort are given in Table 1, and participant flow in Table 2 and Supplementary Table S3. Of the 992 enrolled patients, 936 had a Holter recording. The largest losses came from the sinus-rhythm requirement, which excluded 285 patients, including a disproportionate share of deaths (100 of 253), and from the night-window rule, which excluded 71 patients. Of the 563 patients with sufficient night windows, 126 died; the remaining 437 comprised 424 survivors with a blank exit code, 7 patients lost to follow-up and 6 transplant recipients. Of these 563 signal-eligible patients, 55 had at least one missing covariate, mostly NT-proBNP (Supplementary Table S17).

**Table 1. Baseline characteristics of the analysis cohort**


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

**Table 2. Participant flow**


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

The analysis cohort comprised 508 patients with 116 deaths (88 cardiac). The 392 patients without an observed death comprised 382 alive at the administrative end of follow-up, 4 lost to follow-up and 6 transplant recipients, and the 122 events of the composite outcome are the 116 deaths plus 6 transplantations. Median age was 63 years and median LVEF 35%; 29.5% were women and 19.1% were in NYHA class III (Table 1). Patients who died were older, had lower LVEF and higher NT-proBNP, and were more often in NYHA class III. Median PFC and OTIA were similar in patients who died and in those without an observed death.

### Primary analysis

The model hierarchy had moderate discrimination: the cross-validated C was 0.698 for M0 and 0.702 for M1 (Table 3). Neither index met the prespecified criterion (Table 4). ΔC was −0.0019 (95% CI −0.0042 to 0.0001) for M1 + PFC vs M1 and 0.0033 (−0.0032 to 0.0088) for M1 + OTIA vs M1. These intervals are conditional on the fitted out-of-fold predictions.

**Table 3. Discrimination of the model hierarchy (all-cause death, complete case)**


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

**Table 4. Incremental discrimination of PFC and OTIA**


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

### Supportive analyses

All supportive estimates had confidence intervals that included zero: multiple imputation (n = 563, 126 deaths), cardiac death, death or transplantation, and each index added to M0 (Table 4). In the descriptive Cox models, the hazard ratio per SD of log(index) was 1.02 for PFC (Wald 95% CI 0.80 to 1.31) and 0.85 for OTIA (0.69 to 1.05); bootstrap intervals are in Table 5. The global Schoenfeld tests did not indicate a departure from proportional hazards (p = 0.59 and 0.72).

**Table 5. Descriptive association (Cox model adjusted for M0 covariates)**


HR per SD of the log-transformed index; Wald CI and subject-level percentile bootstrap CI (2,000 resamples). The SD used for scaling was computed once in the 508-patient analysis cohort and kept fixed in all bootstrap resamples.

| Index | HR per SD of log(index) | Wald 95% CI | Bootstrap 95% CI | Schoenfeld p (term) | Schoenfeld p (global) |
|-------|-----------------------|------------|----------------|-------------------|---------------------|
| PFC | 1.02 | 0.80 to 1.31 | 0.75 to 1.37 | 0.21 | 0.59 |
| OTIA | 0.85 | 0.69 to 1.05 | 0.65 to 1.05 | 0.99 | 0.72 |

### Post hoc sensitivity analyses

With the extended penalty grid, α = 100 was selected in every outer fold of M1 and M3, and all estimates were unchanged (Supplementary Table S1). Recomputing from the saved out-of-fold predictions with a separate implementation reproduced every C and ΔC exactly (Supplementary Table S2).

In the primary split, the pair-weighted within-fold ΔC was −0.0004 for M1 + PFC vs M1 (positive in 2 of 5 folds), 0.0039 for M1 + OTIA vs M1 (4 of 5) and 0.0005 for M0 + OTIA vs M0 (4 of 5; Supplementary Table S8). For M0 + OTIA vs M0, the sign was opposite to the pooled estimate of −0.0015. Over 20 split seeds of repeated cross-validation, the median ΔC was −0.0010 for PFC (range −0.0051 to 0.0062; ΔC ≥ 0.01 in 0 of 20) and 0.0027 for OTIA (−0.0047 to 0.0148; 1 of 20), and OTIA's ΔC was positive in 17 of 20 repeats (Supplementary Table S9).

In the refit-inclusive bootstrap, all 1,000 resamples were successful (Supplementary Table S10). The median ΔC was −0.0018 for PFC, with an approximate 2.5th–97.5th percentile range of −0.0098 to 0.0081, and 0.0012 for OTIA (−0.0083 to 0.0141). These ranges are wider than the fixed-prediction intervals, about 4.1 times for PFC and 1.9 times for OTIA, and for OTIA the upper end exceeds the 0.01 benchmark. Because of the finite number of resamples, the upper end is uncertain: its 99% bounds were 0.0058 to 0.0119 for PFC and 0.0124 to 0.0166 for OTIA. ΔC ≥ 0.01 occurred in 1.7% of resamples for PFC and 7.2% for OTIA. The first 200 resamples reproduced an earlier 200-replicate run exactly.

Table 6 and Figure 2 bring together the pooled and within-fold ΔC from three sources (Supplementary Tables S8, S10, S15 and S16): (A) the primary split of the original cohort, with the fixed-prediction 95% CI for the pooled estimate; (B) a single run of the grouped splitter on the original cohort, point estimates only; and (C) the refit-inclusive bootstrap, median and approximate 2.5th–97.5th percentile range. The median in C is not the estimate in B. For PFC, the within-fold refit range ended below 0.01, also when its Monte Carlo error is considered (bounds of the upper end 0.0052 to 0.0089), whereas the upper end of the pooled range was less certain (0.0058 to 0.0119). Both are approximate ranges for this procedure and do not correct the bias of the cross-validation estimate, so we do not treat either as a firm exclusion of 0.01. For OTIA, both refit ranges extended above 0.01 (pooled 0.0141, within-fold 0.0144), and the point estimates in the original cohort (A and B) ranged from −0.0007 to 0.0039, depending on the splitter and on pooled vs within-fold aggregation. For M0 + OTIA vs M0, the single grouped run changed the sign of the pooled estimate (0.0011 vs −0.0015 with the primary split). ΔC ≥ 0.01 occurred in 1.0% (PFC) and 9.0% (OTIA) of within-fold resamples; these shares are descriptive.

**Table 6. Incremental discrimination from three sources, by aggregation (post hoc except column A, pooled)**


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

With Uno's C at three years, ΔUno C was −0.0024 (95% CI −0.0052 to −0.0001) for PFC and 0.0029 (−0.0044 to 0.0090) for OTIA (Supplementary Table S11). The PFC interval is a fixed-prediction interval and is not evidence of harm.

### Measurement validity

**Ties and refinement in the signal-eligible cohort (n = 563; Supplementary Tables S4 and S12).** Ties occurred in at least one analysis window in 173 of 563 patients, and the window-median tie rate was non-zero in 82. Ties occurred in 872 of 6,126 windows, with a mean triplet tie rate of 0.014; without parabolic refinement (subsample), about 0.19 of triplets contained a tie. A median of 0.4% of R peaks per patient lay on the 200 Hz sample grid after refinement, more than 1% did so in 246 patients, and this share correlated with the window-median tie rate (ρ = 0.60). OTIA's tie encoding therefore affected a minority of windows, and its result mainly concerns ordinal transition irreversibility in general. The analysis does not isolate any prognostic contribution of the tie encoding.

**Generic synthetic controls (Figure 1; Supplementary Table S5).** Single windows of a time-reversible AR(2) process of 1,000 beats gave a median PFC of 0.109, whereas the median in the analysis cohort is 0.0966 (Table 1; 0.0962 in the 563-patient cohort shown in Figure 1). For OTIA the corresponding AR(2) value was 0.0055 continuous and 0.016 quantised, against an analysis-cohort median of 0.0201 (Table 1; 0.0206 in the 563-patient cohort). Both indices detected the strong positive control (AUC ≈ 1.0), but neither separated the weak asymmetric control (30% asymmetric process, 70% AR(2)) from AR(2). PFC separated the two reversible controls: it was higher for white noise than for AR(2), and it decreased with window length, so its value for a reversible process depends on the spectrum and the window length. Because these generic controls do not match the patients' spectra, and single windows are compared with medians over several windows, they do not show what produced the patient values.

**Window-matched IAAFT surrogates (Supplementary Tables S13 and S14).** The median of the patient medians was 0.0962 for observed PFC and 0.0620 for its surrogate reference, and 0.0206 and 0.0067 for OTIA. The observed value exceeded the surrogate reference in 96% of patients for PFC and 99% for OTIA. At the window level, observed values exceeded the surrogates in 88% (PFC) and 86% (OTIA) of windows, and this held in every window-length band. These are shares of patients or windows whose observed value exceeded the surrogate reference (window: mean of three surrogates; patient: median of the window references), not rejection rates of a formal test.

The regenerated surrogates matched the saved ones in all 6,126 windows, and their values were exactly those of the windows (Supplementary Table S18). Median spectral mismatch was 0.6% (interquartile range 0.5% to 1.1%; 99th percentile 10.9%). In 25% of windows at least one surrogate reached the 100-iteration cap, and the surrogates contained fewer ties than the observed windows (mean triplet tie rate 0.012 vs 0.014). The share of windows with observed > surrogate was similar or higher in windows with close spectral matching (mismatch ≤ median: PFC 92%, OTIA 87%), in windows whose surrogates had all converged (91%, 87%) and in windows without ties (87%, 86%). The contrast shows that both indices respond to features of the recordings that the surrogates do not reproduce. These features may include nonlinearity, irreversibility or nonstationarity; the comparison cannot tell them apart.

**Reproducibility and correlations (Supplementary Tables S6 and S7).** Agreement between odd- and even-window summaries of the same recording gave an ICC of 0.76 for PFC and 0.79 for OTIA, compared with 0.82 (RMSSD) to 0.98 (mean RR) for the comparators. PFC correlated with RMSSD (ρ = 0.69) and inversely with DFA α1 (ρ = −0.46), and OTIA correlated inversely with DFA α1 (ρ = −0.52).

## Discussion

### Principal findings

In ambulatory patients with chronic HF in sinus rhythm, neither index showed a demonstrated incremental improvement in mortality discrimination beyond clinical covariates and established HRV indices. All supportive intervals included zero, but point estimates varied in sign across analyses. For PFC, the estimated gains were small in every sensitivity analysis. The upper ends of its refit-inclusive ranges stayed below 0.01, but these are approximate ranges for this procedure and we do not interpret them as a firm exclusion of 0.01; the post hoc Uno interval lying just below zero does not establish harm. For OTIA, the fixed-prediction interval lay below the benchmark, but the approximate refit-inclusive ranges did not exclude it, one of 20 split seeds reached it, and the estimate depended on the splitter and on pooled vs within-fold aggregation (Table 6). The data are compatible with no gain and with a small gain. They do not show a gain.

### What the indices measured

The measurement checks separate two questions: whether the indices capture something in the signal, and whether that something is prognostic. Against window-matched IAAFT surrogates, both indices were higher in nearly all patients, so they respond to features of the recordings that the surrogates do not reproduce. This is a descriptive contrast, not a test; it does not identify which feature is responsible, nor that the feature is time irreversibility specifically. The generic AR(2) and white-noise controls showed that, in single windows of this length, a reversible process can produce PFC values of the same size as the patient medians; the weak positive control was detected by neither index; and PFC also tracked short-term variability (RMSSD). PFC values are therefore not evidence of time irreversibility on their own. OTIA's tie encoding affected a minority of windows, and its inverse correlation with DFA α1 suggests overlap with complexity measures already in M1.

### Interpretation

Other explanations are possible, and our design cannot fully separate them. First, the information may overlap with asymmetry and complexity indices in M1. Second, within an HF population, between-patient variation in these indices may be unrelated to mortality risk; in Table 1, medians and interquartile ranges of both PFC and OTIA already overlapped closely between patients who died and those without an observed death, consistent with weak marginal separation in this cohort. Third, nocturnal windows without sleep staging may add noise. Fourth, the models were strongly penalised: with roughly five events per predictor in M1 and M3 (116 deaths across 22–23 predictors; fewer for cardiac death), inner cross-validation selected α = 100 in every outer fold of M1 and M3 (Table 3 and Supplementary Table S1). The unpenalised Cox models adjusted for the M0 covariates gave a similar picture, with hazard ratios per SD of the log-transformed index close to unity (Table 5), but they did not include the M1 nonlinear indices, so they do not show directly how the penalty affected the M3 comparison. Adding the nonlinear HRV indices to clinical covariates and linear HRV also changed C little (M0 0.698 vs M1 0.702; not a prespecified test). M1 is a comprehensive prespecified comparator, not an established best-performing clinical benchmark, and this change does not show how much room remains for a different marker. Markers not included here, such as heart rate turbulence [1] or Holter arrhythmia variables used in the original MUSIC score [13], may behave differently.

### Strengths and limitations

The study's strengths are its prespecified protocols with a comprehensive prespecified comparison model, nested penalty selection, outcome-blind signal processing enforced in code, saved predictions with a separate recomputation, explicit measurement-validity checks and open reporting of deviations. Its limitations begin with the protocols: they were not publicly registered, the OTIA protocol was written after the PFC results and M1's performance were known, the invalid first PFC run was seen before the valid run, and all reviewer-prompted analyses were post hoc. The primary intervals do not capture refitting variability and were narrower than the refit-inclusive ranges in this study; those ranges are approximate, based on 1,000 replicates, and their endpoints still carry Monte Carlo error, and the choice of splitter and pooled vs within-fold aggregation shifted ΔC by a few thousandths (Table 6). No formal sample size calculation or precision target was set, and the data do not resolve increments of the size discussed here (about 0.01 in C) precisely. The cohort was selected: the rhythm and device exclusions removed 104 of the 253 deaths among patients with a Holter recording (rhythm 100, device 4), and all eligibility steps together removed 150 of 266 deaths. The results apply to patients in sinus rhythm without pacing devices who have adequate night recordings, and imputation does not address this selection. Causes of death were used as distributed by the original MUSIC study (definitions in Methods, Outcomes and follow-up); the dataset documentation does not describe who classified the deaths or whether they were blinded to baseline data, so we cannot report outcome-assessor blinding, which is separate from the blinding of our own feature extraction. Finally, calibration and decision-curve analysis were not done, because the question is limited to ranking; no usable risk model was developed or validated, and no absolute risk predictions are reported. Heterogeneity across centres, subgroups and fairness were not examined, no sleep staging was available, and the cohort was recruited in 2003–2004 in one country.

### Implications

New HRV indices should be shown to measure their target property at realistic window lengths, against reversible and irreversible synthetic controls, before their prognostic value is tested. Group differences in development data are not sufficient. Incremental value should then be judged against strong baselines, with uncertainty that includes model refitting.

## Conclusions

In this selected MUSIC cohort, adding PFC or OTIA to a prespecified clinical and HRV model did not meet the criterion for improved all-cause mortality discrimination. The refit-inclusive sensitivity analyses did not rule out a ΔC of 0.01 for OTIA. Both indices were generally higher in observed recordings than in matched IAAFT surrogates, but this comparison does not establish that either index specifically measures physiological time irreversibility.

## Author contributions, funding and declarations

**Contributors (CRediT).** Mehmet Kuntalp: Conceptualization, Methodology, Software, Validation, Investigation, Data curation, Writing – original draft, Supervision, Project administration. Damla Gürkan Kuntalp: Formal analysis, Visualization, Writing – review & editing.

**Funding.** This research received no specific grant from any funding agency in the public, commercial or not-for-profit sectors.

**Competing interests.** The authors declare no known competing financial interests or personal relationships that could have appeared to influence the work reported in this paper.

**Patient and public involvement.** Patients and the public were not involved in the design, conduct, reporting or dissemination plans of this research (see Methods).

**Patient consent for publication.** Not applicable.

**Ethics approval.** Not required for this secondary analysis of publicly available, de-identified data; the original MUSIC study protocol was approved by the institutional investigation committees of the participating hospitals (see Methods, Ethics).

**Declaration of generative AI and AI-assisted technologies.** During the preparation of this work the authors used Claude Code (Anthropic; model Claude Opus 5.5) to write the analysis code (signal processing, index computation, model evaluation, sensitivity analyses, and table and figure generation), to cross-check reported values by recomputing them from the saved outputs, to check references against bibliographic databases, and to assist in drafting and editing the text from the authors' protocols and results. The code was reviewed with Antigravity (Google; Gemini 4 Carbon), and drafts of the manuscript were reviewed with Perplexity (GPT-6.2 Sol) and Antigravity (Google; Gemini 4 Carbon). The authors defined the research questions, approved and froze the protocols, made all methodological and interpretive decisions, executed all code locally and checked all outputs and statements against the stored results. After using these tools, the authors reviewed and edited the content as needed and take full responsibility for the content of the published article.

## Data availability statement

MUSIC version 1.0.1 is available from PhysioNet [12]. Code, frozen protocols and post hoc definitions with SHA-256 digests, dated deviation logs, the environment lockfile, the regeneration script and aggregate results are available at <https://github.com/mkuntalp-ops/nocturnal-hrv-music>. No patient-level MUSIC data (derived tables or out-of-fold predictions) are posted, and the repository contains no record-level data. The PhysioNet development databases (`nsr2db`, `chf2db`, `fantasia`) are available from PhysioNet under the Open Data Commons Attribution License v1.0 [11].

## References

1. Cygankiewicz I, Zareba W, Vázquez R, et al. Heart rate turbulence predicts all-cause mortality and sudden death in congestive heart failure patients. Heart Rhythm 2008;5(8):1095–1102. doi:10.1016/j.hrthm.2008.04.017
2. Voss A, Schroeder R, Vallverdú M, et al. Short-term vs. long-term heart rate variability in ischemic cardiomyopathy risk stratification. Front Physiol 2013;4:364. doi:10.3389/fphys.2013.00364
3. Porta A, D'Addio G, Bassani T, et al. Assessment of cardiovascular regulation through irreversibility analysis of heart period variability: a 24 hours Holter study in healthy and chronic heart failure populations. Philos Trans A Math Phys Eng Sci 2009;367(1892):1359–1375. doi:10.1098/rsta.2008.0265
4. Guzik P, Piskorski J, Krauze T, et al. Heart rate asymmetry by Poincaré plots of RR intervals. Biomed Tech (Berl) 2006;51(4):272–275. doi:10.1515/bmt.2006.054
5. Martínez JH, Herrera-Diestra JL, Chavez M. Detection of time reversibility in time series by ordinal patterns analysis. Chaos 2018;28(12):123111. doi:10.1063/1.5055855
6. Zanin M, Rodríguez-González A, Menasalvas Ruiz E, et al. Assessing time series reversibility through permutation patterns. Entropy 2018;20(9):665. doi:10.3390/e20090665
7. Zanin M, Papo D. Algorithmic approaches for assessing irreversibility in time series: review and comparison. Entropy 2021;23(11):1474. doi:10.3390/e23111474
8. Bian C, Qin C, Ma QDY, et al. Modified permutation-entropy analysis of heartbeat dynamics. Phys Rev E 2012;85(2):021906. doi:10.1103/physreve.85.021906
9. Yao W, Yao W, Wang J. Equal heartbeat intervals and their effects on the nonlinearity of permutation-based time irreversibility in heart rate. Phys Lett A 2019;383(15):1764–1771. doi:10.1016/j.physleta.2019.03.002
10. McCullough M, Small M, Stemler T, et al. Time lagged ordinal partition networks for capturing dynamics of continuous dynamical systems. Chaos 2015;25(5):053101. doi:10.1063/1.4919075
11. Goldberger AL, Amaral LAN, Glass L, et al. PhysioBank, PhysioToolkit, and PhysioNet. Circulation 2000;101(23):e215. doi:10.1161/01.CIR.101.23.e215
12. Martín-Yebra A, Martínez JP, Laguna P. MUSIC (Sudden Cardiac Death in Chronic Heart Failure) (version 1.0.1). PhysioNet [dataset]. 2025. doi:10.13026/z3m7-rf58
13. Vázquez R, Bayes-Genis A, Cygankiewicz I, et al. The MUSIC Risk score: a simple method for predicting mortality in ambulatory patients with chronic heart failure. Eur Heart J 2009;30(9):1088–1096. doi:10.1093/eurheartj/ehp032
14. Martín-Yebra A, Bayés de Luna A, Vázquez R, et al. The MUSIC database: sudden cardiac death in heart failure patients. Comput Cardiol 2024;51. doi:10.22489/CinC.2024.355
15. Collins GS, Moons KGM, Dhiman P, et al. TRIPOD+AI statement: updated guidance for reporting clinical prediction models that use regression or machine learning methods. BMJ 2024;385:e078378. doi:10.1136/bmj-2023-078378
16. Karmakar CK, Khandoker AH, Gubbi J, et al. Complex Correlation Measure: a novel descriptor for Poincaré plot. Biomed Eng Online 2009;8(1):17. doi:10.1186/1475-925X-8-17
17. Richman JS, Moorman JR. Physiological time-series analysis using approximate entropy and sample entropy. Am J Physiol Heart Circ Physiol 2000;278(6):H2039–H2049. doi:10.1152/ajpheart.2000.278.6.H2039
18. Peng CK, Havlin S, Stanley HE, et al. Quantification of scaling exponents and crossover phenomena in nonstationary heartbeat time series. Chaos 1995;5(1):82–87. doi:10.1063/1.166141
19. Bauer A, Kantelhardt JW, Barthel P, et al. Deceleration capacity of heart rate as a predictor of mortality after myocardial infarction: cohort study. Lancet 2006;367(9523):1674–1681. doi:10.1016/S0140-6736(06)68735-7
20. Dubnov S. Generalization of spectral flatness measure for non-Gaussian linear processes. IEEE Signal Process Lett 2004;11(8):698–701. doi:10.1109/LSP.2004.831663
21. Shao S, Wang T, Song C, et al. Obstructive sleep apnea recognition based on multi-bands spectral entropy analysis of short-time heart rate variability. Entropy 2019;21(8):812. doi:10.3390/e21080812
22. Verweij PJM, van Houwelingen HC. Cross-validation in survival analysis. Stat Med 1993;12(24):2305–2314. doi:10.1002/sim.4780122407
23. Harrell FE, Califf RM, Pryor DB, et al. Evaluating the yield of medical tests. JAMA 1982;247(18):2543–2546. doi:10.1001/jama.1982.03320430047030
24. Uno H, Cai T, Pencina MJ, et al. On the C-statistics for evaluating overall adequacy of risk prediction procedures with censored survival data. Stat Med 2011;30(10):1105–1117. doi:10.1002/sim.4154
25. Schreiber T, Schmitz A. Improved surrogate data for nonlinearity tests. Phys Rev Lett 1996;77(4):635–638. doi:10.1103/PhysRevLett.77.635
26. Shrout PE, Fleiss JL. Intraclass correlations: uses in assessing rater reliability. Psychol Bull 1979;86(2):420–428. doi:10.1037/0033-2909.86.2.420

## Figure legends

Figure 1. Median PFC and OTIA in single synthetic windows of 600, 1,000 and 1,400 beats (continuous sampling, 200 replicates per cell): two time-reversible controls (white noise, linear AR(2)), a strongly asymmetric process (G3) and a weak mixture (30% G3, 70% AR(2)). Solid line: median of the patient medians (median over windows) in the 563-patient signal-eligible cohort; dashed line: the corresponding median of the patient-level IAAFT surrogate references (mean of three surrogates per window, median over windows). Values and 95th percentiles are in Supplementary Table S5.

Figure 2. ΔC for M1 + index vs M1 by source, from the same result files as Table 6. A, primary split of the original cohort: pooled ΔC with its fixed-prediction 95% CI (filled circle with line; the prespecified analysis) and within-fold ΔC (open circle; no interval). B, grouped splitter run once on the original cohort: pooled and within-fold point estimates (open diamonds; no interval). C, refit-inclusive bootstrap (1,000 resamples): median (filled diamond) and approximate 2.5th–97.5th percentile range (line). Bottom rows: Uno's C at three years with its fixed-prediction 95% CI, and the median and range over 20 split seeds (square with dotted line; not an interval). Solid vertical line: zero; dashed vertical line: prespecified benchmark of 0.01. All rows other than the pooled row in A are post hoc.
