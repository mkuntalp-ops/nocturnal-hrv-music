<!--
DRAFT v0.1 (2026-11-25). Not reviewed. Target journal not chosen: no journal-specific format, word
limit or reference style has been applied. All numbers come from docs/manuscript/music_manuscript_tables.md
(generated from saved outputs by scripts/make_music_manuscript_tables.py) unless marked otherwise.
Items in [square brackets] must be completed by the authors.
-->

# Two novel nocturnal heart rate variability indices do not improve mortality discrimination in chronic heart failure: a prespecified, outcome-blind evaluation in the MUSIC cohort

[Authors, affiliations, corresponding author]

## Abstract

**Background.** Novel heart rate variability (HRV) indices are often proposed on the basis of group differences in small development datasets, while their incremental prognostic value over established clinical and HRV predictors is rarely tested. We evaluated two time-irreversibility indices derived from nocturnal Holter RR series: Poincaré flow curl (PFC) and a tie-aware ordinal transition irreversibility asymmetry (OTIA).

**Methods.** We analysed ambulatory patients with chronic heart failure (NYHA II–III) in the publicly available MUSIC cohort. The analyses followed written protocols that were frozen before outcome data were accessed (PFC) or before the outcome association of the index had been examined (OTIA). Signal processing was performed blind to outcomes. Patients in sinus rhythm without pacemaker or cardiac resynchronisation devices and with ≥ 2 clean 15-min windows between 00:00 and 06:00 were included. The primary outcome was all-cause death. Ridge Cox models were evaluated by nested 5-fold cross-validation. The primary criterion was a lower 95% confidence limit of the difference in Harrell's C (ΔC) above zero when the index was added to a model containing 11 clinical covariates, 4 linear and 7 nonlinear HRV indices (M1).

**Results.** Of 992 enrolled patients, 508 (116 deaths) formed the analysis cohort. M1 had a cross-validated C of 0.702. Adding PFC gave ΔC −0.0019 (95% CI −0.0042 to 0.0001) and adding OTIA gave ΔC 0.0033 (−0.0032 to 0.0088); neither met the prespecified criterion, and both upper limits were below the prespecified clinical threshold of 0.01. Results were similar with multiple imputation, for cardiac death, for death or transplantation, and with an extended penalty grid.

**Conclusions.** In this cohort, neither index added discrimination for mortality beyond established clinical and HRV predictors. Group differences in development data did not translate into incremental prognostic value.

**Keywords:** heart rate variability; time irreversibility; heart failure; prognosis; incremental value; Holter

## 1. Introduction

Autonomic markers derived from ambulatory ECG carry prognostic information in chronic heart failure (HF). In the MUSIC (MUerte Súbita en Insuficiencia Cardiaca) study, heart rate turbulence independently predicted all-cause mortality in patients in sinus rhythm [Cygankiewicz 2008], and nonlinear HRV indices discriminated high-risk patients with ischaemic HF [Voss 2013]. Whether newer HRV indices add information to such established predictors is a separate and more demanding question than whether they differ between groups.

Time irreversibility of heart period dynamics is one candidate source of additional information. Established measures include the Porta and Guzik asymmetry indices [Porta 2009; Guzik 2006], and ordinal-pattern approaches compare forward and time-reversed pattern statistics [Martínez 2018; Zanin 2018; reviewed in Zanin 2021]. At typical Holter sampling rates, equal successive RR values ("ties") can bias permutation-based irreversibility estimates [Bian 2012; Yao 2019].

We developed two indices. PFC quantifies the difference between the curl of the forward and time-reversed flow fields in a standardised Poincaré embedding; subtracting the reversed flow removes the curl that a linear, time-reversible process produces. OTIA is a Jensen–Shannon divergence between the forward ordinal transition distribution and its time-reversed conjugate on a 13-state weak-order alphabet that encodes ties explicitly. OTIA is an incremental modification of existing ordinal irreversibility measures, in particular TiROP [Martínez 2018]. In a development dataset, both indices differed between patients with HF and controls [internal report; not peer reviewed].

We therefore asked whether PFC and OTIA, computed from nocturnal Holter recordings, improve the discrimination of all-cause death beyond clinical covariates and established linear and nonlinear HRV indices in patients with chronic HF. To limit analytic flexibility, the analyses followed written, frozen protocols and signal processing was done blind to outcomes.

## 2. Methods

### 2.1 Data source and study design

We used MUSIC version 1.0.1, distributed by PhysioNet under the Open Database License [MUSIC dataset; Goldberger 2000]. MUSIC prospectively enrolled 992 consecutive ambulatory patients with chronic HF (NYHA class II–III) from the HF clinics of eight Spanish university hospitals between April 2003 and December 2004, with follow-up until November 2008 [Vázquez 2009; Martín-Yebra 2024; dataset documentation]. At enrolment, patients underwent a 24-h Holter recording (3 leads in 96% of patients, according to the dataset documentation) and clinical, echocardiographic and laboratory assessment.

This is a secondary analysis of incremental prognostic value. The HRV index definitions were fixed in earlier development work; the prediction models were fitted and evaluated within MUSIC by nested cross-validation. The study is reported with reference to TRIPOD [reporting checklist to be completed; see Supplementary checklist notes].

### 2.2 Protocols, blinding and order of analyses

The PFC analysis followed protocol v2, which was approved by the investigators and frozen (SHA-256 digest with timestamp) before MUSIC was downloaded. The OTIA analysis followed protocol v3, which was written and frozen after the PFC results were known but before any association between OTIA and outcome had been examined in any dataset. Protocol v3 restricted further confirmatory testing in MUSIC to this single index. The protocols were not registered in a public registry.

Outcome-blind steps were enforced in code:

- The cohort manifest was built without loading the outcome columns.
- Signal processing used only the manifest and the Holter files, and its outputs were frozen with SHA-256 digests.
- The rule for including NT-proBNP as a covariate (missingness ≤ 10%) was applied to the outcome-free cohort.
- The analysis stage verified all digests before reading outcomes.

A first PFC analysis run was invalid because survivors, whose exit code is left blank in the data file, were treated as having missing outcomes. This excluded 424 patients. The coding was corrected according to the data dictionary, without changing any model or parameter, and the analysis was rerun. The invalid run's primary estimate was seen before the valid run (ΔC −0.0024, 95% CI −0.0064 to 0.0017, in a biased cohort of 126 patients; reported for transparency only) [source: protocol v2 implementation log §13.4].

### 2.3 Participants

Eligibility criteria:

1. A Holter recording available.
2. Dominant sinus rhythm on Holter. Permanent atrial fibrillation, atrial flutter, pacemaker rhythm and one undocumented rhythm code were excluded.
3. No prior pacemaker, cardiac resynchronisation device or device of unknown type. Patients with an implantable cardioverter-defibrillator were retained.
4. At least two clean night windows (Section 2.5).
5. Complete data for outcome, covariates and HRV indices.

### 2.4 Outcomes

- **Primary outcome:** All-cause death. Time zero was enrolment. Patients were censored at the end of follow-up, at last contact if lost to follow-up, or at heart transplantation.
- **Secondary outcome:** Cardiac death (sudden cardiac death or pump failure death), analysed as a cause-specific hazard with non-cardiac deaths censored. No deaths had a missing cause, so the prespecified sensitivity analyses for unknown causes were identical to the main analysis.
- **Supportive outcome:** Death or heart transplantation.

The median follow-up in the data file is longer than the 44 months reported in early MUSIC publications. A 44-month median was reported in 2008, before the November 2008 closing date [Cygankiewicz 2008], so it probably reflects an earlier data cut. This explanation is our inference; it is not stated in the dataset documentation. Follow-up times were taken from the data file.

### 2.5 ECG processing and HRV indices

The 00:00–06:00 span of each recording was located from the documented Holter start time. R peaks were detected with the WFDB XQRS detector, with a band-pass fallback detector, followed by parabolic sub-sample refinement.

RR series were divided into consecutive 15-min windows. A beat was flagged as an artefact or ectopic beat if:

- the RR interval was outside 300–2000 ms; or
- it deviated by more than 20% from a 21-beat running median.

Runs of up to three flagged beats were interpolated with shape-preserving piecewise cubic interpolation. A window was retained if ≤ 5% of beats were flagged, no flagged run remained uninterpolated, and it contained ≥ 550 beats. If more than 12 windows were clean, 12 were selected at evenly spaced positions. Lead X was used by default; leads Y and then Z were used only if lead X yielded fewer than two clean windows. This choice was based on signal quality alone. Indices were computed per window, and the patient-level value was the median across windows.

- **Linear HRV:** mean RR, SDNN, RMSSD, and the LF/HF ratio (Welch spectrum of the 4-Hz resampled series; LF 0.04–0.15 Hz, HF 0.15–0.40 Hz).
- **Nonlinear HRV:** complex correlation measure, Porta and Guzik asymmetry indices, sample entropy, DFA α1, deceleration capacity and LF spectral flatness.
- **PFC (`pfc_rms_multi`):** The RR series was standardised and embedded as (RRₙ, RRₙ₊ₘ). Displacement vector fields were estimated on a 12 × 12 grid with Gaussian kernel regression (bandwidth 0.55 SD) for the series and its time reversal. PFC is the occupancy-weighted root mean square of the difference between the forward and reversed curl fields, averaged over lags m = 1 and 2.
- **OTIA (`otia_jsd`):** Successive triplets of RR intervals were encoded into the 13 weak orderings of three values, so that equal values form their own symbols. OTIA is the base-2 Jensen–Shannon divergence between the joint distribution of successive symbol transitions and its exact time-reversed conjugate.

### 2.6 Covariates

Clinical covariates were age, sex, NYHA class III (vs II), left ventricular ejection fraction, ischaemic aetiology, diabetes, log creatinine, sodium, beta-blocker use, amiodarone use and log NT-proBNP. NT-proBNP was included because its missingness in the outcome-free cohort was 9.6%, below the prespecified 10% threshold.

### 2.7 Statistical analysis

**Model hierarchy:**

| Model | Predictors |
|---|---|
| M0 | Clinical covariates + linear HRV (15 predictors) |
| M1 | M0 + nonlinear HRV (22 predictors) |
| M2 | M0 + the index |
| M3 | M1 + the index |

**Model fitting:**

- Models were ridge-penalised Cox models.
- They were evaluated by nested cross-validation: 5 outer folds stratified on the event indicator (seed 42), with the penalty selected in inner folds by cross-validated partial likelihood [Verweij 1993] from the grid 0.01, 0.1, 1, 10 and 100.
- Imputation (where applicable) and standardisation were fitted on training partitions only.

**Discrimination and ΔC:**

- Discrimination was measured with Harrell's C [Harrell 1982] of the pooled out-of-fold linear predictors.
- ΔC confidence intervals were obtained by a paired, event-stratified subject bootstrap (1,000 resamples) on the fixed out-of-fold predictions. These intervals do not include model-refitting variability.

**Prespecified criteria:**

- The primary comparison was M3 vs M1 for all-cause death.
- Success required the lower 95% confidence limit of ΔC to exceed 0. A point estimate of ΔC ≥ 0.01 was prespecified as the threshold for clinical relevance.
- Each index had one primary test, and no multiplicity correction was applied. The two tests are reported together.

**Supportive analyses** (prespecified, without success criteria):

- Multiple imputation by chained equations (m = 20, outcome not in the imputation model), triggered because complete-case loss was 9.8%, above the 5% threshold.
- Cardiac death.
- Death or transplantation.
- M2 vs M0.
- A descriptive Cox model, adjusted for M0 covariates, of the log-transformed index per SD, with a Wald CI, a subject-level bootstrap CI (2,000 resamples) and a Schoenfeld test. The log transformation was chosen before outcomes were examined: for PFC after an earlier exploratory cohort, and for OTIA on the basis of its outcome-free skewness.

**Post hoc analyses:**

- All selected penalties were at the upper limit of the prespecified grid. We therefore defined, froze and ran a post hoc sensitivity analysis with the grid extended to 10,000.
- We saved the out-of-fold predictions and recomputed C and ΔC with a separately written implementation and a different bootstrap scheme. This is a second calculation by the same analyst, not an independent review.

**Software:** Analyses used Python 3.12 with NumPy, pandas, SciPy, scikit-learn and the WFDB package [versions in the code repository; repository link to be added].

### 2.8 Ethics

[To be completed: MUSIC was approved by the ethics committees of the participating hospitals and patients gave informed consent according to the original publications; confirm wording against the dataset documentation and the target journal's policy for secondary analysis of de-identified open data.]

## 3. Results

### 3.1 Participants

Participant flow is shown in Table 2.

- Of 992 enrolled patients, 936 had a Holter recording.
- The largest losses were from the sinus-rhythm requirement (285 patients) and the night-window rule (71 patients).
- Rhythm exclusion removed a disproportionate share of deaths: 100 of 253.
- The analysis cohort comprised 508 patients with 116 deaths, of which 88 were cardiac. Six transplantations occurred among the 563 patients with sufficient night windows.

Baseline characteristics are given in Table 1:

- Median age 63 years.
- 29.5% women.
- Median LVEF 35%.
- 19.1% in NYHA class III.

Patients who died were older, had lower LVEF and higher NT-proBNP, and were more often in NYHA class III. Median PFC and OTIA were similar in patients who died and those who survived.

Lead X was used in 545 of 563 patients with sufficient windows.

### 3.2 Primary analysis

The model hierarchy had moderate discrimination (Table 3):

| Model | Cross-validated C |
|---|---|
| M0 | 0.698 |
| M1 | 0.702 |

Neither index met the prespecified criterion (Table 4):

| Comparison | ΔC (95% CI) | M3 C |
|---|---|---|
| M1 + PFC vs M1 | −0.0019 (−0.0042 to 0.0001) | 0.700 |
| M1 + OTIA vs M1 | 0.0033 (−0.0032 to 0.0088) | 0.705 |

The upper confidence limits for both were below the clinical relevance threshold of 0.01.

### 3.3 Supportive and sensitivity analyses

All supportive estimates had confidence intervals including zero (Table 4):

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

The global Schoenfeld tests did not indicate departure from proportional hazards (p = 0.59 and 0.72).

With the penalty grid extended to 10,000, the inner cross-validation selected α = 100 in every outer fold of M1 and M3, and all estimates were unchanged (Supplementary Table S1). Recomputation from the saved out-of-fold predictions reproduced every C and ΔC exactly (Supplementary Table S2). Confidence intervals from an unstratified bootstrap with a different seed were close to the reported ones: PFC −0.0041 to 0.0002; OTIA −0.0030 to 0.0088.

## 4. Discussion

### 4.1 Principal findings

In ambulatory patients with chronic HF in sinus rhythm, neither index improved the discrimination of all-cause death beyond clinical covariates and established HRV indices.

- Both confidence intervals excluded the prespecified clinically relevant improvement of 0.01 in C.
- The finding was consistent across supportive outcomes, multiple imputation and an extended penalty grid.
- Both indices had previously differed between HF patients and controls in development data. Separating diagnostic groups therefore did not translate into incremental prognostic value within a HF population.

### 4.2 Interpretation

Several explanations are possible, and our design cannot distinguish between them:

1. The irreversibility captured by PFC and OTIA may overlap with established asymmetry and complexity measures already in M1, such as the Porta and Guzik indices, deceleration capacity and DFA α1.
2. Within a population that already has HF, the between-patient variation in these indices may be dominated by factors unrelated to mortality risk.
3. Nocturnal 15-min windows without sleep staging may add measurement noise.

Adding the established nonlinear HRV indices to clinical covariates and linear HRV also changed C little in our hierarchy (M0 0.698 vs M1 0.702; not a prespecified test). A clinical-only model was not fitted, so the contribution of linear HRV itself was not estimated. The room for an additional autonomic index appeared small in this cohort. Other ECG-derived markers in MUSIC that were not included here, for example heart rate turbulence [Cygankiewicz 2008], may behave differently.

### 4.3 Strengths

- Protocols were frozen before the relevant outcome associations were examined.
- Outcome blinding was enforced in code, and inputs were frozen with digests.
- Each index had a single primary test against a strong baseline.
- Penalty selection was nested.
- Supportive analyses were prespecified.
- Deviations were disclosed, including the invalid first run.
- Out-of-fold predictions were saved and the metrics recomputed independently.

### 4.4 Limitations

- **Unregistered protocols:** The protocols were frozen locally and were not publicly registered.
- **Sequential testing in one dataset:** The OTIA protocol was written after the PFC results and the performance of M1 were known. OTIA's outcome association had not been examined, but the dataset was no longer untouched.
- **First run seen:** The primary estimate of the invalid first run was seen before the valid run.
- **Selected cohort:** The rhythm and device exclusions removed most deaths. The results apply to patients in sinus rhythm without pacing devices.
- **Confidence intervals:** The bootstrap intervals for ΔC are conditional on the fitted out-of-fold predictions and may be too narrow.
- **No sleep staging:** Night windows only approximate sleep.
- **Data age and setting:** The cohort was recruited in 2003–2004 in one country, and treatment has changed since.
- **Penalty grid:** The extended grid showed that α = 100 was preferred over larger values, but values between 100 and 300 were not tested.
- **Rhythm code 4:** One undocumented rhythm code (four patients) was excluded by the protocol's rule that any non-sinus code is excluded.

### 4.5 Implications

New HRV indices should be evaluated for incremental value against strong clinical and HRV baselines, in independent cohorts and with prespecified criteria, before they are proposed as prognostic markers. Group differences in development data are not sufficient.

## 5. Conclusions

In the MUSIC cohort, two novel nocturnal time-irreversibility indices did not improve mortality discrimination beyond clinical covariates and established HRV indices in chronic HF.

## Data and code availability

MUSIC is available from PhysioNet (doi:10.13026/z3m7-rf58). [Repository with code, frozen protocols, digests and aggregate results to be added; the project is not yet under version control.]

## Funding, competing interests, author contributions

[To be completed by the authors.]

## References

Each reference was verified at DOI level (Crossref/PubMed/DataCite; see docs/music_kaynakca_dogrulama.md). Retraction status was not checked. Reference style is to be set for the target journal.

1. Bian C, et al. Modified permutation-entropy analysis of heartbeat dynamics. Phys Rev E. 2012. doi:10.1103/physreve.85.021906
2. Cygankiewicz I, et al. Heart rate turbulence predicts all-cause mortality and sudden death in congestive heart failure patients. Heart Rhythm. 2008;5(8):1095–1102. doi:10.1016/j.hrthm.2008.04.017
3. Goldberger AL, et al. PhysioBank, PhysioToolkit, and PhysioNet. Circulation. 2000. doi:10.1161/01.CIR.101.23.e215
4. Guzik P, et al. Heart rate asymmetry by Poincaré plots of RR intervals. Biomed Tech. 2006. doi:10.1515/bmt.2006.054
5. Harrell FE, et al. Evaluating the yield of medical tests. JAMA. 1982. doi:10.1001/jama.1982.03320430047030
6. Martínez JH, et al. Detection of time reversibility in time series by ordinal patterns analysis. Chaos. 2018. doi:10.1063/1.5055855
7. Martín-Yebra A, et al. The MUSIC database: sudden cardiac death in heart failure patients. Computing in Cardiology. 2024. doi:10.22489/CinC.2024.355
8. MUSIC (Sudden Cardiac Death in Chronic Heart Failure), version 1.0.1. PhysioNet. doi:10.13026/z3m7-rf58
9. Porta A, et al. Assessment of cardiovascular regulation through irreversibility analysis of heart period variability. Phil Trans R Soc A. 2009. doi:10.1098/rsta.2008.0265
10. Vázquez R, et al. The MUSIC Risk score: a simple method for predicting mortality in ambulatory patients with chronic heart failure. Eur Heart J. 2009;30(9):1088–1096. doi:10.1093/eurheartj/ehp032
11. Verweij PJM, van Houwelingen HC. Cross-validation in survival analysis. Stat Med. 1993. doi:10.1002/sim.4780122407
12. Voss A, et al. Short-term vs. long-term heart rate variability in ischemic cardiomyopathy risk stratification. Front Physiol. 2013;4:364. doi:10.3389/fphys.2013.00364
13. Yao W, et al. Equal heartbeat intervals and their effects on the nonlinearity of permutation-based time irreversibility. Phys Lett A. 2019. doi:10.1016/j.physleta.2019.03.002
14. Zanin M, et al. Assessing time series reversibility through permutation patterns. Entropy. 2018. doi:10.3390/e20090665
15. Zanin M, Papo D. Algorithmic approaches for assessing irreversibility in time series: review and comparison. Entropy. 2021. doi:10.3390/e23111474

## Supplementary note: TRIPOD items requiring author completion

The TRIPOD items listed here are from general knowledge of the guideline. The current checklist text was not retrieved and must be checked against the official checklist before submission.

- **Title and abstract:** State the study type. This is incremental value of new predictors, with models developed and internally validated by nested cross-validation in one cohort.
- **Sample size:** The number of events was not prespecified by a formal sample size calculation. Events per candidate predictor: 116 / 23 ≈ 5. Penalised regression partly addresses this.
- **Missing data:** Reported (Table 2, multiple imputation analysis).
- **Model specification:** Coefficients of the final models are not reported. The aim was incremental discrimination, not a deployable model. Calibration was not assessed.
- **Calibration:** Not assessed. This is a gap relative to TRIPOD and should be addressed or justified.
