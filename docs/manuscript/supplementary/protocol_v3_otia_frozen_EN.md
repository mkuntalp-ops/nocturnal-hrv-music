# Protocol v3 — confirmatory analysis of OTIA in MUSIC

> **English translation, prepared on 28 November 2026 for submission.** This translation is not part of the frozen
> record. The authoritative text is the Turkish original, `protocol_v3_otia_frozen.md` (SHA-256
> a8f54b93b5c538c4bfe01c5545f6ecea38faf496705a57103676db5986554b5e, frozen 2026-11-25T13:17:30Z). The translation
> follows the original section by section; code identifiers, column names, file names and the numbers known at the
> time of writing are kept as written. It was drafted with AI assistance (Claude Code) and checked by the authors against the original on 28 November 2026.
> Dated records added after freezing are not part of the frozen text and are not translated here.
>
> Translator's clarifications (wording only; no rule, model or criterion is changed):
> ¹ §1: the original says literally "that PFC did not provide an additional contribution"; in context this refers to
> the primary criterion of protocol v2, which was not met. The interpretation rule quoted in §8 is translated
> literally.
> ² §6: the original says literally "PFC enters no model"; §10 of the same protocol states that the code also
> produces an `M2_Sensitivity` row containing PFC and LH-PAC, which is not reported in v3. The translation separates
> the models evaluated in v3 from that unreported code output.

**Status:** Approved and frozen. On 25 November 2026 the researcher approved the four decisions in §11 within the session ("I approve"). This approval covers the content of the protocol and the coding and synthetic tests in §10; running on real data requires separate approval. Any later change will be added at the end of the file as a dated record; the frozen text will not be changed.
**Date:** 25 November 2026.
**Context:** The primary criterion of protocol v2 (`pfc_rms_multi`, M3 vs M1) was not met in MUSIC (`docs/music_protokol_v2.md` §13.5). The researcher asked whether the other candidate indices in the project could be tested. This draft proposes testing a single index, OTIA, in the same framework.

## 1. What was seen and what was not (explicit declaration)

**Seen before this draft:**
- The MUSIC outcomes and all results of protocol v2 (§13.4–13.5): the cohort (508 patients, 116 deaths), the C index of M1 (0.703), the HRs of the clinical covariates, and that PFC did not meet the prespecified criterion for incremental discrimination.¹
- The diagnostic group comparison for OTIA in the PhysioNet pilot: `otia_jsd` was lower in the CHF group than in the NSR group (`docs/physionet_pilot_raporu.md`). This is not a survival or prognostic analysis.
- The **outcome-free** distribution of OTIA in MUSIC (563 patients with ≥ 2 windows, 25 November 2026): no missing values; minimum 0.0037, median 0.0206, maximum 0.2593; skewness 3.13. Median equal-RR rate (`otia_tie_rate`) 0; 0 in 481 patients. Spearman correlations: 0.26 with the equal-RR rate, 0.33 with RMSSD, 0.10 with Guzik GI, 0.16 with Porta PI.

**Not seen:**
- The association of OTIA with outcome in any dataset. OTIA was not in the models of protocol v2 (`PANELS["protocol_v1"]`: the nonlinear set of M1 is `ccm`, `porta_pi`, `guzik_gi`, `sampen`, `dfa_alpha1`, `dc`, `sf_lf`; the sensitivity model `pfc_rms_multi` and `lhpac_robust_mi`). OTIA is also absent from the result tables of the MIMIC exploratory analysis.

## 2. Why only OTIA

| Candidate | Decision | Rationale |
|---|---|---|
| OTIA (`otia_jsd`) | **Proposed** | Its association with outcome has never been seen; in synthetic tests it is approximately 0 for a time-reversible process, and the equal-RR bias at 200 Hz is small |
| SBF (`sbf_contrast`) | Not proposed | It had been removed from the analysis by a prespecified rule because prior art exists (`docs/metodolojik_duzeltmeler_raporu.md` §9). Its component `sf_lf` is already in M1 |
| LH-PAC (`lhpac_robust_mi`) | Not proposed | It failed 4 of the synthetic criteria (same report, §8). It was already seen in MUSIC in the protocol v2 sensitivity model |
| ERT (`ert_median`) | Not proposed | In synthetic validation it did not separate from the IAAFT null distribution under any condition |
| Other forms of PFC (`pfc_rms_lag2` etc.) | Not proposed | Variants of the same index; choosing one after the negative result of v2 creates a garden-of-forking-paths problem |

The purpose of proposing a single index is to prevent testing indices one after another on the same data. If this protocol is approved, no confirmatory analysis of another index should be performed in MUSIC.

## 3. Novelty and prior work

OTIA is the Jensen–Shannon divergence between the transition matrix and its time-reversed conjugate in a 13-state weak-order alphabet of dimension `d = 3` that codes equal RR intervals with separate symbols (`docs/sentetik_dogrulama_raporu.md` §2.3).

Close prior work (`docs/sistematik_yenilik_taramasi.md` §5):
- Martínez et al. (2018), TiROP: Jensen–Shannon divergence between forward and backward ordinal pattern distributions. The method closest to OTIA.
- Zanin et al. (2018): irreversibility with permutation patterns.
- Bian et al. (2012), Yao et al. (2019): the problem of equal RR intervals in HRV.

OTIA differs in treating equal values as separate symbols and in using transitions instead of the pattern distribution. This is an incremental methodological refinement, not a new concept, and it should be presented as such in the article. The references must be re-verified at DOI level before they enter the article.

## 4. Research question

In chronic heart failure, does `otia_jsd`, computed from the night-time Holter ECG, improve the discrimination of all-cause death in addition to clinical variables and established linear and nonlinear HRV measures?

## 5. Data, cohort and outcomes

- **Data:** The same frozen inputs as protocol v2: the manifest (`data/derived/music/manifest.csv`) and the processing outputs (`data/derived/music/process/`). No new signal processing is done; `otia_jsd` was already computed from the same night windows.
- **Eligibility and complete case:** Protocol v2 §5 and the §13 implementation rules, unchanged. Because OTIA has no missing values, the cohort should be the same as the v2 complete-case cohort (508 patients, 116 deaths; these numbers are known in advance).
- **Outcomes:** The coding in protocol v2 §4 and §13.4, unchanged.

## 6. Models and primary criterion

- **Comparison base (M1):** The same M1 as in protocol v2: clinical covariates (including NT-proBNP), linear HRV (`mean_rr`, `sdnn`, `rmssd`, `lf_hf_ratio`) and nonlinear HRV (`ccm`, `porta_pi`, `guzik_gi`, `sampen`, `dfa_alpha1`, `dc`, `sf_lf`).
- **Test model (M3_OTIA):** M1 + `otia_jsd`. PFC is not included in the OTIA model comparisons; see §10 for the unreported `M2_Sensitivity` output.²
- **Method:** Same as protocol v2 §8: ridge Cox, nested 5-fold cross-validation, outer folds stratified on the event, seed 42; Harrell's C; paired bootstrap with 1,000 replicates. `otia_jsd` enters on the raw scale, standardised within the model (the same rule as for PFC in v2).
- **Statistical success:** Lower limit of the 95% CI for ΔC (M3_OTIA − M1) > 0.
- **Clinical relevance:** Point estimate ΔC ≥ 0.01; reported separately.

Because there is a single primary test, no correction for multiple comparisons is made. However, this is the second confirmatory test performed in MUSIC; the article reports both tests together.

## 7. Secondary, sensitivity and descriptive analyses

The same limited list as protocol v2 §9; only the index changes:
- **Cardiac death** (main analysis; because there are no deaths of unknown cause, S1 and S2 are identical to the main analysis and only this fact is reported).
- **D1:** Death or transplantation.
- **Multiple imputation:** The complete-case loss exceeds 5% (9.8% in v2); run with the same settings (m = 20).
- **M2_OTIA vs M0:** OTIA added only to clinical + linear HRV; descriptive.
- **Descriptive HR:** HR per SD of log(`otia_jsd`) in a Cox model adjusted for M0; Wald CI and bootstrap CI with 2,000 replicates; Schoenfeld test. The log transformation was chosen in this draft on the basis of the skewness of the outcome-free distribution (3.13) and all values being > 0; outcomes were not looked at.
- **Not performed:** Exploratory analyses of sudden cardiac death and pump failure. Additional adjustment for, or subgroup analysis by, the equal-RR rate (not considered necessary because the median equal-RR rate is 0).

## 8. Interpretation rules

- If the success criterion is met, the result is reported as "showed incremental discrimination in MUSIC". Because the same dataset was used earlier for PFC, it must be replicated in an independent cohort before any clinical claim.
- If it is not met, the result is reported together with the PFC result as "the two new indices did not add information to established measures".
- Whatever the result, no confirmatory analysis of a new index will be performed in MUSIC after this protocol.

## 9. Known limitations

- **Reuse of the data:** Written after the MUSIC outcomes and the performance of M1 were seen. The association of OTIA with outcome was not seen, but this is not the same as a fully independent validation.
- **Novelty:** Incremental (§3).
- **Preregistration:** The protocol will be frozen locally (SHA256 and date). Uploading it to a public registry is recommended but is the researcher's decision.
- **Other limitations:** Protocol v2 §11 applies (no sleep staging, rhythm selection, one country).

## 10. Implementation plan (after approval)

- `src/hrv_dynamics/music_analysis.py`: a parameter of `run_music_analysis` that selects the proposed index (`proposed_features=["otia_jsd"]`) and a descriptive HR that changes with the index name. The existing `evaluate_cohort_hierarchy(proposed_features=...)` is used; the default behaviour of the v2 code does not change.
- `scripts/run_music_cohort.py`: a `--protocol v3` option; outputs `results/music_v3_*.csv` and `data/derived/music/analysis_v3/`; v2 outputs are not overwritten.
- The `M2_Sensitivity` row produced by the hierarchy (PFC + LH-PAC) is the same as in v2 and is not reported in v3.
- Synthetic tests; running on real data requires separate approval.

## 11. Items requiring approval

1. Testing only OTIA; leaving out SBF, LH-PAC and ERT (§2).
2. That the research question, the M1 base and the primary criterion are the same as in v2 (§4, §6).
3. The limited list of secondary and descriptive analyses and the log(OTIA) choice (§7).
4. The interpretation rules and that no new index will be tested in MUSIC after this protocol (§8).
