# Protocol v2 — confirmatory analysis in MUSIC (chronic heart failure)

> **English translation, prepared on 28 November 2026 for submission.** This translation is not part of the frozen
> record. The authoritative text is the Turkish original, `protocol_v2_pfc_frozen.md` (SHA-256
> 54526015b41d23b342a8f308d6351fcfa52470e7b56e9beae4f2ab1a59c777a3, frozen 2026-11-24T17:54:56Z). The translation
> follows the original section by section; code identifiers, column names and file names are kept as written.
> It was drafted with AI assistance (Claude Code) and checked by the authors against the original on 28 November 2026. Dated change and implementation
> records added after freezing (original §13) are not part of the frozen text and are not translated here.
>
> Translator's clarifications (wording only; no rule, code set or criterion is changed):
> ¹ §4: the original says literally that "the follow-up time is the day of transplantation"; the preceding
> definition of time (days from enrolment) and the rule of censoring on the day of transplantation give the meaning
> translated here. This remains an assumption, not a verified fact, as the original states.
> ² §5, item 3: the original says "only ICD carriers (code 5) remain in the analysis"; in context the sentence refers
> to patients with a device. Patients without a prior device are not excluded by this step.
> ³ §7: the column name is reproduced exactly as in the distributed MUSIC file and in the frozen original, where the
> unit is written with a question mark; the unit is µmol/L, as reported in Table 1 of the article.

**Status:** Approved and frozen. On 24 November 2026 the researcher approved all 7 decisions in §12 within the session ("I approve all of them"). This approval covers the content of the protocol; downloading, code, signal processing and analysis each require separate permission. Any later change will be added to this file as a dated change record; the frozen text will not be changed.
**Date:** 24 November 2026.
**Rationale:** The researcher chose not to take the HIPAA training required by the NSRR for SHHS (24 November 2026). SHHS protocol v1 and Appendix 1 remain unchanged in the archive; if SHHS becomes accessible later, it can be used as a separate validation.

## 1. What was seen and what was not

- **The MUSIC data were not downloaded.** No patient's outcome, HRV or clinical value was seen.
- **What was read (PhysioNet, 24 November 2026):**
  - The project page.
  - `subject-info_definitions.csv` and `subject-info_codes.csv`. These are variable definitions and codes and contain no patient data.
  - **Only the header row** of `subject-info.csv`. No rows were read.
  - One Holter header file (`P0001.hea`).
- **Earlier findings were seen before this date.** These are the PhysioNet pilot (lower PFC in the CHF group) and the MIMIC-IV exploratory analysis (opposite direction, skewed distribution). Every choice in this protocol influenced by MIMIC is marked in §10.

## 2. Data

| Property | Value (according to the PhysioNet page) |
|---|---|
| Source | MUSIC v1.0.1, DOI 10.13026/z3m7-rf58, open access, ODbL v1.0 licence |
| Population | 992 ambulatory patients with chronic heart failure, NYHA II–III, 8 Spanish university hospitals, 2003–2004 |
| Follow-up | Median 44 months. 94 sudden cardiac deaths, 111 pump failure deaths, 61 non-cardiac deaths, 20 heart transplantations, 695 alive, 11 lost to follow-up |
| Holter | 936 recordings, 24 hours. `P0001.hea`: 3 leads (X, Y, Z), 200 Hz, 16 bit, 100 adu/mV |
| Clinical table | `subject-info.csv` (`;`-separated). Outcome, demographics, NYHA, echocardiography, laboratory, Holter summary, medications, `Holter onset (hh:mm:ss)` |
| Size | ZIP 43.5 GB; 90.2 GB unpacked. The KIOXIA disk has 700 GB free |

The independent unit is the patient; each patient has one Holter recording. Time zero is study entry. Because the Holter recording was made at entry, only entry data are used at prediction time.

## 3. Research question

In chronic heart failure, does `pfc_rms_multi` (PFC), computed from the night-time Holter ECG, improve the discrimination of all-cause death in addition to clinical variables and established linear and nonlinear HRV measures?

## 4. Outcomes

**Primary outcome:** All-cause death.
- Event: `Exit of the study` = 3 (death).
- Time: `Follow-up period from enrollment (days)`.
- Censoring:
  - Survivors (`Exit` = 0) are censored at the end of follow-up.
  - Patients lost to follow-up (`Exit` = 1) are censored at last contact.
  - Heart transplant recipients (`Exit` = 2) are censored on the day of transplantation. For transplant recipients, the recorded follow-up time is assumed to be the time elapsed from enrolment to transplantation.¹ This assumption cannot be verified without looking at outcomes; at the analysis stage the follow-up times of transplant recipients are reported.
- The meaning of the `days_4years` column is not documented; it will not be used.

**Sensitivity analysis D1:** Composite outcome of death or heart transplantation. Urgent transplantation can be regarded as an event that replaces death.

**Secondary outcome:** Cardiac death.
- Event: `Cause of death` ∈ {3, 6, 7}, that is, sudden cardiac death or pump failure.
- A cause-specific hazard is used: non-cardiac death (code 1) is censored on the day of death.
- If the cause of death is missing, the rule in Appendix 1 applies:
  - In the main analysis these patients are censored.
  - S1: these patients are counted as events.
  - S2: these patients are excluded.
  - If the lower limit of ΔC is on the same side in all three, the result is reported as "insensitive".

**Exploratory analysis (descriptive only):** Sudden cardiac death and pump failure death separately. The ΔC success criterion is not applied to these.

**Code consistency:**
- Inconsistent records are excluded and counted. An inconsistent record is one with `Exit` = 3 and `Cause of death` = 0, or with `Exit` ≠ 3 and `Cause of death` ≠ 0.
- If inconsistent records exceed 1% of the cohort, the analysis stops.
- If unexpected codes are found, the code raises an error.

## 5. Eligibility flow

1. `Holter available` = 1 and a readable recording exists under `Holter_ECG/`.
2. **Rhythm exclusion:** Patients with `Holter rhythm` ≠ 0 are excluded; these are permanent AF, atrial flutter and pacemaker rhythm. HRV is not defined outside sinus rhythm.
3. **Device exclusion:** Patients with `Prior implantable device` ∈ {1, 2, 3, 4, 6, 8} are excluded; these are pacemaker, CRT and unknown device. Among patients with a prior implantable device, only those with an ICD (code 5) remain in the analysis.²
4. **Window rule:** At least 2 clean night windows are required (§6).
5. **Complete case:** Outcome, covariates and HRV measures must be complete. If this step removes more than 5% of the data, the multiple-imputation sensitivity analysis of protocol v1 §13 is run with the same settings (m = 20; the outcome does not enter the imputation model).

The numbers of patients and events at each step are reported in the flow table.

## 6. Signal processing (before outcomes are seen)

**Night interval:**
- Starting from the Holter start time (`Holter onset`), the segment corresponding to 00:00–06:00 is read. There is no sleep staging; night hours are the choice closest to the N2/N3 window in SHHS and independent of the outcome.
- If the recording does not cover part of this interval, the covered part is used.

**Lead:**
- The default lead is X.
- If X yields fewer than 2 clean windows, Y and then Z are tried. The selected lead is recorded in the QC table.
- This rule is based only on signal quality and does not look at outcomes.

**Windows:**
- The existing pipeline is used: 15-minute windows, artefact fraction at most 5%, at least 550 beats, parabolic sub-sample interpolation of the R peak.
- If there are more than 12 clean windows, 12 are selected at equal spacing across the night (existing rule).
- The patient-level value is the median over windows (existing rule).

**HRV measures computed:** The same panel as protocol v1.
- Linear: `mean_rr`, `sdnn`, `rmssd`, `lf_hf_ratio`.
- Nonlinear: `ccm`, `porta_pi`, `guzik_gi`, `sampen`, `dfa_alpha1`, `dc`, `sf_lf`.
- Proposed: `pfc_rms_multi`.
- Sensitivity: `lhpac_robust_mi`.
- Ready-made values in the MUSIC table, such as 24-hour SDNN and RMSSD, are not used in the models; all HRV measures are computed from the same night windows.

**Outcome blinding:**
- The manifest is built from `subject-info.csv` with the outcome columns removed. Removed columns: `Follow-up period…`, `days_4years`, `Exit of the study`, `Cause of death`.
- The SHA256 digests of the manifest and the processed outputs are frozen.
- The analysis stage does not run without verifying the digests. This is the same arrangement as in the MIMIC analysis.

**Code change required:** Segment reading (`read_start_sec`) and lead fallback must be added to the single-frequency WFDB reader (the `rdsamp` path). This will be verified with synthetic tests.

## 7. Covariates (clinical part of M0)

| Covariate | Source column and coding |
|---|---|
| Age | `Age` |
| Female | `Gender (male=1)` = 0 |
| NYHA III | `NYHA class` = 3; reference II |
| LVEF | `LVEF (%)`, continuous |
| Ischaemic aetiology | `HF etiology - Diagnosis` ∈ {2, 6}; ischaemic and post-infarction dilated cardiomyopathy |
| Diabetes | `Diabetes (yes=1)` |
| Creatinine | `Creatinine (?mol/L)`, log-transformed³ |
| Sodium | `Sodium (mEq/L)` |
| Beta-blocker | `Betablockers (yes=1)` |
| Amiodarone | `Amiodarone (yes=1)` |
| NT-proBNP | `Pro-BNP (ng/L)`, log-transformed. **Conditional:** enters M0 if the missingness rate, counted without looking at outcomes, is ≤ 10%; otherwise it is used only in a sensitivity analysis (D2) |

Covariate missingness rates are computed and recorded without the outcome columns ever being read. The NT-proBNP decision is made from this record and before the analysis.

## 8. Models and primary criterion

The model hierarchy is the same as in protocol v1 (`build_model_hierarchy`, `protocol_v1` panel):
- **M0:** Clinical covariates + linear HRV.
- **M1:** M0 + nonlinear HRV.
- **M2:** M0 + PFC.
- **M3:** M1 + PFC.

Analysis method:
- Ridge Cox model, nested 5-fold cross-validation. Outer folds are stratified on the event indicator; seed 42.
- The penalty parameter, imputation and scaling are fitted only in the training partitions.
- ΔC is computed with Harrell's C; the CI is obtained by paired bootstrap (1,000 replicates).

**Primary criterion (M3 compared with M1):**
- **Statistical success:** Lower limit of the 95% CI of ΔC > 0.
- **Clinical relevance:** Point estimate ΔC ≥ 0.01; reported separately.
- The bootstrap does not include the uncertainty from refitting the model; this is reported as a limitation.

## 9. Secondary and sensitivity analyses

To keep the scope limited, only these are performed:
- **Secondary outcome:** Cardiac death (§4), same M3 vs M1 comparison.
- **D1:** Composite outcome of death or transplantation.
- **D2:** If NT-proBNP was not included in M0, repeat with it included.
- **Multiple imputation:** If the complete-case loss exceeds 5%.
- **Size of association (descriptive):** HR per SD of log(PFC) in a Cox model adjusted for the M0 covariates. The Wald CI and a patient-level bootstrap CI (2,000 replicates) are reported together. The Schoenfeld test is diagnostic. There is no directional hypothesis; the test is two-sided.
- **Not performed:** A sensitivity analysis excluding beta-blocker users. Because beta-blocker use is common in heart failure, the cohort would become very small after exclusion.

No correction for multiple comparisons is made. The confirmatory claim rests only on the primary criterion; the other analyses are presented as supportive.

## 10. Choices influenced by MIMIC (explicit declaration)

- **log(PFC) transformation (§9):** Used only in the descriptive HR analysis. It was chosen after it was seen in MIMIC that the PFC distribution was highly skewed (2.82) and that the Wald and bootstrap CIs disagreed on the raw scale. The primary ΔC analysis stays as in protocol v1: raw scale, standardised within the ridge model.
- **Reporting the Wald and bootstrap CIs together:** Added for the same reason.
- No other choice was made on the basis of MIMIC results. The exclusion rules and covariates were chosen from the MUSIC variable list and the heart failure literature.

## 11. Known limitations

- **Previous literature:** Studies on HRV in MUSIC have been published (listed on the PhysioNet page). The result should therefore be interpreted in terms of whether PFC adds information to established measures.
- **No sleep staging:** The night window represents sleep only approximately. The results cannot be compared directly with the N2/N3 design in SHHS.
- **Rhythm selection:** Excluding patients with AF and pacemakers shifts the cohort towards less severely ill patients in sinus rhythm.
- **Number of events:** The number of deaths after exclusions is unknown. The estimate is ~200 events; this has not been verified.
- **One country, 2003–2008:** Treatment standards differ from today's.

## 12. Items requiring approval

1. That the dataset is MUSIC instead of SHHS, and the research question (§3).
2. That the primary outcome is all-cause death; censoring at transplantation and the D1 composite-outcome analysis (§4).
3. Rhythm and device exclusions (§5).
4. The 00:00–06:00 night window and the X→Y→Z lead fallback (§6).
5. The covariate list and the 10% missingness rule for NT-proBNP (§7).
6. That the primary criterion is the same as in protocol v1 (§8).
7. The limited list of secondary, sensitivity and descriptive analyses; the MIMIC-influenced log(PFC) choice (§9–10).

To be done after approval, each with separate permission:
- Downloading MUSIC (43.5 GB) and SHA256 verification.
- Writing and testing the reader and manifest code.
- Signal processing before outcomes are seen.
- Running the analysis.
