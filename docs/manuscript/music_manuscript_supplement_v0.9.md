# Online supplementary material

*Evaluating the incremental value of two nocturnal heart rate variability indices for all-cause mortality discrimination in chronic heart failure: a secondary analysis of the multicentre MUSIC cohort*

This online supplementary material (Supplementary File 1) contains Supplementary Tables S1–S18, the TRIPOD+AI checklist and Supplementary Note 1. The two original study protocols are supplied as separate supplementary files, each exactly as frozen (written in Turkish; Supplementary Files 2 and 3) and with an English translation (Supplementary Files 4 and 5): protocol v2 for PFC (frozen 24 November 2026; SHA-256 54526015b41d23b342a8f308d6351fcfa52470e7b56e9beae4f2ab1a59c777a3) and protocol v3 for OTIA (frozen 25 November 2026; SHA-256 a8f54b93b5c538c4bfe01c5545f6ecea38faf496705a57103676db5986554b5e). The frozen files reproduce the frozen text byte for byte; the translations are not part of the frozen record. The dated change and implementation records added after freezing, the code version, the reproduction command, the environment lockfile and the SHA-256 digests of the submitted files are in the public code repository (<https://github.com/mkuntalp-ops/nocturnal-hrv-music>).

## Supplementary tables

## Supplementary Table S1. Post hoc sensitivity analysis: extended ridge penalty grid

| Index | Penalty grid | Selected α per fold | ΔC (M3 − M1) | 95% CI |
|-------|-----------------------|---------------------|------------|-----------------|
| PFC | 0.01–100 (prespecified) | 100;100;100;100;100 | −0.0019 | −0.0042 to 0.0001 |
| PFC | 0.01–10,000 (post hoc) | 100;100;100;100;100 | −0.0019 | −0.0042 to 0.0001 |
| OTIA | 0.01–100 (prespecified) | 100;100;100;100;100 | 0.0033 | −0.0032 to 0.0088 |
| OTIA | 0.01–10,000 (post hoc) | 100;100;100;100;100 | 0.0033 | −0.0032 to 0.0088 |

## Supplementary Table S2. Recomputation from saved OOF predictions using a separate implementation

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

## Supplementary Table S3. Outcome coding audit and reconciliation

Generated from the raw exit and cause-of-death codes by `scripts/music_outcome_audit.py`. The two `invalid_run` rows reconstruct the invalid first PFC run, in which blank exit codes (survivors) were read as missing outcomes.

| stage | n | deaths | death_or_tx | cardiac_deaths | exit_blank_survivor | lost_to_followup | transplant |
|------------------------|-----|--------|----------|------------|----------------|--------------|------------|
| 1_all_992 | 992 | 266 | 286 | 205 | 695 | 11 | 20 |
| 2_min2windows_563 | 563 | 126 | 132 | 97 | 424 | 7 | 6 |
| 3_complete_case_508 | 508 | 116 | 122 | 88 | 382 | 4 | 6 |
| invalid_run_consistent_outcome | 139 | 126 | 132 | 97 | 0 | 7 | 6 |
| invalid_run_complete_case | 126 | 116 | 122 | 88 | 0 | 4 | 6 |

## Supplementary Table S4. Equal-RR (tie) audit for OTIA

Subsample, not the whole cohort: all 82 analysed patients whose window-median tie rate was non-zero and 40 randomly selected patients whose window-median tie rate was zero (whole-cohort counts: Supplementary Table S12). `grid`: R peaks on the 200 Hz sample grid; `refined`: with parabolic refinement (analysis setting); `saved`: window medians after ectopic cleaning and interpolation. `frac_rr_on_grid`: share of RR intervals that are exact multiples of 5 ms (RR-level on-grid indicator; peak-level on-grid indicator in S12). Tie rate: share of length-3 patterns containing an equal pair.

| group | n | grid_triplet_tie_rate_median | refined_frac_rr_on_grid_median | refined_frac_rr_on_grid_q3 | refined_triplet_tie_rate_median | saved_window_median_tie_rate_median | saved_window_median_tie_rate_max |
|----------|----|--------------|--------------|-------------|---------------|---------------|--------------|
| saved_tie_rate=0 | 40 | 0.1988 | 0.0001 | 0.0034 | 0.0000 | 0.0000 | 0.0000 |
| saved_tie_rate>0 | 82 | 0.1843 | 0.3079 | 0.5040 | 0.0525 | 0.0221 | 0.5616 |

## Supplementary Table S5. Synthetic negative and positive controls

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

## Supplementary Table S6. Within-patient reproducibility across night windows

Patients with ≥ 4 windows; odd vs even windows, patient medians. ICC(2,1): two-way random, absolute agreement.

| metric | n_patients | icc_2_1 | spearman_rho | icc_2_1_log |
|-------------|----------|-------|------------|-----------|
| pfc_rms_multi | 541 | 0.762 | 0.736 | 0.748 |
| otia_jsd | 541 | 0.794 | 0.755 | 0.790 |
| mean_rr | 541 | 0.980 | 0.980 | 0.981 |
| sdnn | 541 | 0.833 | 0.853 | 0.856 |
| rmssd | 541 | 0.817 | 0.931 | 0.922 |
| dfa_alpha1 | 541 | 0.897 | 0.872 | 0.908 |

## Supplementary Table S7. Spearman correlations of PFC and OTIA with comparator indices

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

## Supplementary Table S8. Within-fold ΔC (post hoc)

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

## Supplementary Table S9. Repeated nested cross-validation, 20 split seeds (post hoc)

Split sensitivity only; the spread across repeats is not a confidence interval.

| Index | Comparison | Median ΔC | IQR | Range | Repeats with ΔC > 0 | Repeats with ΔC ≥ 0.01 |
|-------|---------------|---------|----------------|----------------|-----------------|--------------------|
| PFC | M1 + index vs M1 | −0.0010 | −0.0020 to −0.0002 | −0.0051 to 0.0062 | 4/20 | 0 |
| PFC | M0 + index vs M0 | −0.0013 | −0.0035 to 0.0008 | −0.0053 to 0.0054 | 9/20 | 0 |
| OTIA | M1 + index vs M1 | 0.0027 | 0.0013 to 0.0035 | −0.0047 to 0.0148 | 17/20 | 1 |
| OTIA | M0 + index vs M0 | 0.0025 | 0.0018 to 0.0037 | −0.0013 to 0.0066 | 18/20 | 0 |

## Supplementary Table S10. Refit-inclusive bootstrap of the whole nested-CV procedure (post hoc)

Approximate bootstrap percentile range. 1,000 subject-level bootstrap samples (unstratified, seed 20261126); in each, the full nested CV was rerun: outer 5 folds and inner 3 folds both by StratifiedGroupKFold (stratified on the event, groups = original patient; outer seed 42, inner seed 42 + fold, as in the analysis), standardisation, inner penalty selection and fitting refitted in every training partition. The code checked every outer and inner split (no patient in both training and test partitions; every row tested exactly once in the outer CV) and would have stopped otherwise. Harrell's C on the pooled out-of-fold predictions of the bootstrap sample; duplicated patients count with their multiplicity. Each 2.5% tail rests on about 25 replicates. MC 99% bounds: order-statistic bounds reflecting only the finite number of replicates. The range does not correct the bias of the cross-validation estimate. The first 200 samples are identical to an earlier 200-replicate run, whose values were reproduced exactly (earlier ranges: PFC M1 + index vs M1: −0.0094 to 0.0072; PFC M0 + index vs M0: −0.0133 to 0.0115; OTIA M1 + index vs M1: −0.0079 to 0.0140; OTIA M0 + index vs M0: −0.0110 to 0.0129).

| Index | Comparison | Successful replicates | Median ΔC | 2.5th–97.5th percentile | MC 99% bounds, lower end | MC 99% bounds, upper end | Replicates with ΔC ≥ 0.01 |
|-------|-------------|--------------|---------|----------------|-------------|-------------|---------------|
| PFC | M1 + index vs M1 | 1000 | −0.0018 | −0.0098 to 0.0081 | −0.0126 to −0.0086 | 0.0058 to 0.0119 | 1.7% |
| PFC | M0 + index vs M0 | 1000 | −0.0017 | −0.0130 to 0.0114 | −0.0159 to −0.0121 | 0.0091 to 0.0165 | 3.6% |
| OTIA | M1 + index vs M1 | 1000 | 0.0012 | −0.0083 to 0.0141 | −0.0113 to −0.0067 | 0.0124 to 0.0166 | 7.2% |
| OTIA | M0 + index vs M0 | 1000 | 0.0007 | −0.0112 to 0.0145 | −0.0127 to −0.0088 | 0.0123 to 0.0198 | 8.4% |

## Supplementary Table S11. Uno's C truncated at τ = 1,095 days (post hoc)

Censoring distribution by Kaplan–Meier; paired event-stratified bootstrap on fixed OOF predictions (1,000 resamples), which does not include refitting variability.

| Index | Comparison | Uno C, base | Uno C, with index | ΔUno C | 95% CI (fixed OOF) | Harrell ΔC (primary) |
|-------|----------------|-----------|-----------------|---------|------------------|--------------------|
| PFC | M1 + index vs M1 | 0.7098 | 0.7074 | −0.0024 | −0.0052 to −0.0001 | −0.0019 |
| PFC | M0 + index vs M0 | 0.7117 | 0.7097 | −0.0020 | −0.0048 to 0.0008 | −0.0016 |
| OTIA | M1 + index vs M1 | 0.7098 | 0.7127 | 0.0029 | −0.0044 to 0.0090 | 0.0033 |
| OTIA | M0 + index vs M0 | 0.7117 | 0.7080 | −0.0037 | −0.0164 to 0.0063 | −0.0015 |

## Supplementary Table S12. Ties and on-grid R peaks in the whole analysed cohort (n = 563)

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

## Supplementary Table S13. Observed indices versus window-matched IAAFT surrogates (descriptive)

Three IAAFT surrogates per analysis window, with exactly the values of the window and approximately its power spectrum (diagnostics: Supplementary Table S18). Window level: surrogate reference = mean of the index over the three surrogates of the window. Patient level: observed value = median over the patient's analysis windows, as in the analysis, and surrogate reference = median over the same windows of the three-surrogate means. Descriptive contrast, not a test; differences can reflect nonlinearity, irreversibility, nonstationarity or imperfect spectral matching.

| Index | Level | n | Observed, median | Surrogate reference, median | Median of observed − surrogate | Observed > surrogate | Median ratio observed / surrogate |
|-------|--------------|------|------------|----------------|---------------|-------------|----------------|
| PFC | patient (median over windows) | 563 | 0.0962 | 0.0620 | 0.0330 | 96.3% | 1.58 |
| PFC | window | 6126 | 0.0968 | 0.0607 | 0.0328 | 88.1% | 1.61 |
| OTIA | patient (median over windows) | 563 | 0.0206 | 0.0067 | 0.0126 | 98.9% | 2.79 |
| OTIA | window | 6126 | 0.0199 | 0.0067 | 0.0123 | 86.3% | 2.83 |

## Supplementary Table S14. Window-level comparison with IAAFT surrogates by window length (descriptive)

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

## Supplementary Table S15. Grouped splitter applied to the original analysis cohort (post hoc)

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

## Supplementary Table S16. Refit-inclusive bootstrap of the within-fold, pair-weighted ΔC (post hoc)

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

## Supplementary Table S17. Missing values before complete-case selection (signal-eligible cohort, n = 563)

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

## Supplementary Table S18. Diagnostics of the window-matched IAAFT surrogates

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

## TRIPOD+AI checklist

**Source:** Collins GS et al. TRIPOD+AI statement. BMJ 2024;385:e078378. doi:10.1136/bmj-2023-078378 (PMC11019967, Table 2, read 25 Nov 2026). The item wording below is a short paraphrase; use the official checklist for submission.
**Status labels:** *Not done (stated)* = deliberately not done and said so in the manuscript. Locations refer to the section names of draft v0.9, which has no section numbers; page numbers must be added on the official checklist at submission.
**Study type:** Development (penalised Cox models with nested cross-validation) to evaluate the incremental discrimination of two predictors within one cohort. Items marked D apply; E-only items (12f, 12g, 20c, 24) are not applicable.

| Item | Topic (paraphrase) | Where / status |
|-------|--------------------------------------------|-------------------------------------------------|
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
|------|---------------------------------------|----------------------------------------|---------------|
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

## Supplementary notes

### Supplementary Note 1. Worked OTIA example with ties

Take the series 1, 2, 3, 3, 1, 2, 3, 3, 1, 2, 3, 3 (a rising ramp with a plateau, then a drop). Its ten overlapping triplets are the weak-order patterns A = (0,1,2) rising, B = (0,1,1) rise then plateau, C = (1,1,0) plateau then drop, D = (2,0,1) drop then rise, in the order A, B, C, D, A, B, C, D, A, B. Patterns B and C contain a tie, so the tie rate is 5/10 = 0.5.

The nine transitions are A→B (3), B→C (2), C→D (2) and D→A (2). Under time reversal each pattern is reversed (A becomes (2,1,0), B and C swap, D becomes (1,0,2)) and each transition changes direction, so A→B maps to C→(2,1,0), B→C maps to itself, C→D maps to (1,0,2)→B and D→A maps to (2,1,0)→(1,0,2). Only B→C occurs in both directions. The Jensen–Shannon divergence between the forward and reversed transition distributions is therefore 0.5 × (7/9 + 7/9) = 7/9 ≈ 0.778 bits, and the reversed series gives the same value. A reversible counterpart, 1, 2, 2 repeated, whose reversal is a shifted copy of itself, gives 0 with every triplet tied. Both cases are unit tests of the implementation.
