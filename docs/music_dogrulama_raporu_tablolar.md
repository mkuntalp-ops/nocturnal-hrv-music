# MUSIC doğrulama raporu — otomatik tablolar

Bu dosya `scripts/make_music_report_tables.py` tarafından `results/music_*.csv`, `results/music_v3_*.csv`, iki `*_primary_assessment.json` dosyası ve v2 tam vaka analiz tablosundan üretilir; elle düzenlemeyin. Kişi düzeyinde veri içermez.

## T1. Uygunluk akışı (v2 ve v3 aynı)

`n_events`: tüm nedenlere bağlı ölüm. Olay sayıları sonlanımlar birleştirildikten sonra hesaplandı; dışlama kararları sonlanım görülmeden verildi.

| step | n | n_events |
|---|---|---|
| all_subjects | 992 | 266 |
| holter_available_and_record_present | 936 | 253 |
| sinus_holter_rhythm | 651 | 153 |
| no_pacemaker_crt_unknown_device | 635 | 149 |
| night_span_in_recording | 634 | 149 |
| min_2_clean_night_windows | 563 | 126 |
| consistent_outcome | 563 | 126 |
| complete_case | 508 | 116 |

## T2. Sonlanım hücreleri (≥ 2 pencereli 563 kişi) ve nakil takip süreleri

| hücre | n |
|---|---|
| not_dead | 437 |
| dead_cardiac | 97 |
| dead_noncardiac | 29 |

- Tutarsız kayıt: 0; sonlanımı eksik: 0; 0 gün düzeltmesi: 0; boş `Exit` → hayatta: 424.
- Nakil (n = 6): takip medyanı 542 gün (Ç1–Ç3 297–880; en az 173, en çok 1080).

## T3. Eksik veri ve NT-proBNP kuralı

- NT-proBNP eksikliği (sonlanımsız 563 kişi): 9.6% → M0'a girdi (eşik %10).
- Tam vaka: 508 / 563 (kayıp 9.8%; > %5 olduğu için çoklu imputasyon çalıştı).
- Eksik değer sayıları: `lvef` 2, `log_creatinine` 1, `sodium` 1, `log_ntprobnp` 54.

## T4. Tam vaka kohortunun temel özellikleri

Kreatinin ve NT-proBNP modellerde log ölçekte; burada geri dönüştürülmüş medyanlar.

| değişken | tümü | ölüm yok | ölüm |
|---|---|---|---|
| n | 508 | 392 | 116 |
| Yaş (yıl), medyan (Ç1–Ç3) | 63.0 (54.0–71.0) | 61.0 (53.0–70.2) | 68.0 (62.5–73.0) |
| LVEF (%), medyan (Ç1–Ç3) | 35.0 (26.0–44.0) | 37.0 (29.8–45.0) | 30.0 (25.0–39.0) |
| Kreatinin (µmol/L), medyan (Ç1–Ç3) | 97.0 (87.0–118) | 97.0 (86.0–115) | 106 (89.0–137) |
| Sodyum (mEq/L), medyan (Ç1–Ç3) | 140 (138–141) | 140 (138–141) | 139 (137–141) |
| NT-proBNP (ng/L), medyan (Ç1–Ç3) | 648 (268–1537) | 521 (209–1145) | 1427 (544–3297) |
| Ortalama RR (ms), medyan (Ç1–Ç3) | 920 (820–1037) | 928 (823–1042) | 914 (810–1016) |
| SDNN (ms), medyan (Ç1–Ç3) | 43.6 (30.3–59.0) | 44.2 (32.2–59.5) | 38.2 (26.4–55.9) |
| RMSSD (ms), medyan (Ç1–Ç3) | 25.0 (17.2–35.3) | 25.6 (17.9–35.2) | 22.6 (16.7–35.8) |
| pfc_rms_multi, medyan (Ç1–Ç3) | 0.0966 (0.0717–0.126) | 0.096 (0.0713–0.124) | 0.0985 (0.0726–0.13) |
| otia_jsd, medyan (Ç1–Ç3) | 0.0201 (0.0127–0.036) | 0.0196 (0.0126–0.0349) | 0.0225 (0.0132–0.0381) |
| Takip (gün), medyan (Ç1–Ç3) | 1839 (1652–1945) | 1875 (1808–1960) | 724 (338–1058) |
| Kadın, n (%) | 150 (29.5) | 120 (30.6) | 30 (25.9) |
| NYHA III, n (%) | 97 (19.1) | 58 (14.8) | 39 (33.6) |
| İskemik etiyoloji, n (%) | 270 (53.1) | 195 (49.7) | 75 (64.7) |
| Diyabet, n (%) | 194 (38.2) | 136 (34.7) | 58 (50.0) |
| Beta-bloker, n (%) | 361 (71.1) | 294 (75.0) | 67 (57.8) |
| Amiodaron, n (%) | 46 (9.1) | 27 (6.9) | 19 (16.4) |

## T5. Kullanılan derivasyon (≥ 2 pencereli 563 kişi)

| lead | n |
|---|---|
| X | 545 |
| Y | 11 |
| Z | 7 |

## T6. Model hiyerarşisi, tüm nedenlere bağlı ölüm — önerilen indeks: pfc_rms_multi (v2)

C: Harrell; `c_index_pooled` katlar dışı doğrusal öngörücülerin birleştirilmesiyle, `c_index_fold_mean` katların ortalaması. ΔC GA: 1.000 tekrarlı eşleştirilmiş bootstrap (model yeniden fit belirsizliğini içermez).

| model | compared_vs | n | n_events | n_features | c_index_pooled | c_index_fold_mean | c_index_fold_sd | median_alpha | delta_c | delta_c_ci_low | delta_c_ci_high |
|---|---|---|---|---|---|---|---|---|---|---|---|
| M0_ClinLinear |  | 508 | 116 | 15 | 0.6981 | 0.7036 | 0.0585 | 100.0000 |  |  |  |
| M1_ClinLinNonlin |  | 508 | 116 | 22 | 0.7019 | 0.7027 | 0.0559 | 100.0000 |  |  |  |
| M2_ClinLinProposed | M0_ClinLinear | 508 | 116 | 16 | 0.6965 | 0.7027 | 0.0582 | 100.0000 | -0.0016 | -0.0042 | 0.0009 |
| M3_FullCombined | M1_ClinLinNonlin | 508 | 116 | 23 | 0.7000 | 0.7023 | 0.0561 | 100.0000 | -0.0019 | -0.0042 | 0.0001 |
| M2_Sensitivity | M0_ClinLinear | 508 | 116 | 17 | 0.6956 | 0.7004 | 0.0571 | 100.0000 | -0.0025 | -0.0121 | 0.0067 |

## T7. Model hiyerarşisi, tüm nedenlere bağlı ölüm — önerilen indeks: otia_jsd (v3)

C: Harrell; `c_index_pooled` katlar dışı doğrusal öngörücülerin birleştirilmesiyle, `c_index_fold_mean` katların ortalaması. ΔC GA: 1.000 tekrarlı eşleştirilmiş bootstrap (model yeniden fit belirsizliğini içermez).

| model | compared_vs | n | n_events | n_features | c_index_pooled | c_index_fold_mean | c_index_fold_sd | median_alpha | delta_c | delta_c_ci_low | delta_c_ci_high |
|---|---|---|---|---|---|---|---|---|---|---|---|
| M0_ClinLinear |  | 508 | 116 | 15 | 0.6981 | 0.7036 | 0.0585 | 100.0000 |  |  |  |
| M1_ClinLinNonlin |  | 508 | 116 | 22 | 0.7019 | 0.7027 | 0.0559 | 100.0000 |  |  |  |
| M2_ClinLinProposed | M0_ClinLinear | 508 | 116 | 16 | 0.6965 | 0.7041 | 0.0605 | 100.0000 | -0.0015 | -0.0117 | 0.0070 |
| M3_FullCombined | M1_ClinLinNonlin | 508 | 116 | 23 | 0.7052 | 0.7066 | 0.0560 | 100.0000 | 0.0033 | -0.0032 | 0.0088 |

## T8. Birincil ve destekleyici karşılaştırmaların özeti

Birincil başarı ölçütü: %95 GA alt sınırı > 0; klinik eşik: ΔC ≥ 0,01. Kardiyak ölümde nedeni bilinmeyen ölüm olmadığı için S1 ve S2 ana analizle aynıdır. Çoklu imputasyon satırlarında n = 563 ve GA Rubin kurallarıyla birleştirilmiştir.

| protokol | analiz | karşılaştırma | n | olay | ΔC | GA alt | GA üst |
|---|---|---|---|---|---|---|---|
| v2 PFC | Birincil: tüm nedenlere bağlı ölüm | ΔC (M3 − M1) | 508 | 116 | -0.0019 | -0.0042 | 0.0001 |
| v2 PFC | Çoklu imputasyon (m = 20) | ΔC (M3 − M1) | 563 | 126 | -0.0021 | -0.0076 | 0.0035 |
| v2 PFC | Kardiyak ölüm | ΔC (M3 − M1) | 508 | 88 | 0.0018 | -0.0093 | 0.0141 |
| v2 PFC | D1: ölüm veya nakil | ΔC (M3 − M1) | 508 | 122 | 0.0018 | -0.0069 | 0.0095 |
| v2 PFC | İndeks M0'a eklenince | ΔC (M2 − M0) | 508 | 116 | -0.0016 | -0.0042 | 0.0009 |
| v3 OTIA | Birincil: tüm nedenlere bağlı ölüm | ΔC (M3 − M1) | 508 | 116 | 0.0033 | -0.0032 | 0.0088 |
| v3 OTIA | Çoklu imputasyon (m = 20) | ΔC (M3 − M1) | 563 | 126 | 0.0008 | -0.0062 | 0.0078 |
| v3 OTIA | Kardiyak ölüm | ΔC (M3 − M1) | 508 | 88 | 0.0013 | -0.0115 | 0.0138 |
| v3 OTIA | D1: ölüm veya nakil | ΔC (M3 − M1) | 508 | 122 | -0.0018 | -0.0106 | 0.0054 |
| v3 OTIA | İndeks M0'a eklenince | ΔC (M2 − M0) | 508 | 116 | -0.0015 | -0.0117 | 0.0070 |
| v2 PFC | Keşif: ani kardiyak ölüm | ΔC (M3 − M1) | 508 | 41 | -0.0021 | -0.0093 | 0.0059 |
| v2 PFC | Keşif: pompa yetmezliği ölümü | ΔC (M3 − M1) | 508 | 47 | -0.0010 | -0.0034 | 0.0013 |
| v2 PFC | Duyarlılık: PFC + LH-PAC, M0'a eklenince | ΔC (M2_Sens − M0) | 508 | 116 | -0.0025 | -0.0121 | 0.0067 |

## T9. Önceden belirlenmiş birincil ölçütün değerlendirmesi

| protokol | delta_c | delta_c_ci_low | delta_c_ci_high | statistical_success | clinically_meaningful_point_estimate |
|---|---|---|---|---|---|
| v2 PFC | -0.0019 | -0.0042 | 0.0001 | False | False |
| v3 OTIA | 0.0033 | -0.0032 | 0.0088 | False | False |

## T10. Betimsel Cox modeli — log(pfc_rms_multi), M0 ile düzeltilmiş

HR: sürekli değişkenlerde SD başına, ikili değişkenlerde birim başına. Bootstrap GA (2.000 tekrar) yalnızca indeks terimi için. `ph_p`: Schoenfeld tanı testi.

| term | n | n_events | hr | hr_wald_low | hr_wald_high | hr_boot_low | hr_boot_high | ph_p | converged | n_boot_failed |
|---|---|---|---|---|---|---|---|---|---|---|
| age | 508 | 116 | 1.367 | 1.084 | 1.724 |  |  | 0.881 | True | 0 |
| female | 508 | 116 | 0.684 | 0.431 | 1.086 |  |  | 0.647 | True | 0 |
| nyha3 | 508 | 116 | 1.589 | 1.042 | 2.425 |  |  | 0.643 | True | 0 |
| lvef | 508 | 116 | 0.852 | 0.669 | 1.084 |  |  | 0.491 | True | 0 |
| ischemic | 508 | 116 | 1.521 | 1.002 | 2.309 |  |  | 0.146 | True | 0 |
| diabetes | 508 | 116 | 1.309 | 0.873 | 1.962 |  |  | 0.866 | True | 0 |
| log_creatinine | 508 | 116 | 0.973 | 0.795 | 1.192 |  |  | 0.032 | True | 0 |
| sodium | 508 | 116 | 0.849 | 0.707 | 1.020 |  |  | 0.242 | True | 0 |
| beta_blocker | 508 | 116 | 0.671 | 0.440 | 1.022 |  |  | 0.455 | True | 0 |
| amiodarone | 508 | 116 | 2.313 | 1.364 | 3.921 |  |  | 0.780 | True | 0 |
| log_ntprobnp | 508 | 116 | 1.736 | 1.346 | 2.240 |  |  | 0.120 | True | 0 |
| mean_rr | 508 | 116 | 1.020 | 0.808 | 1.287 |  |  | 0.459 | True | 0 |
| sdnn | 508 | 116 | 0.928 | 0.676 | 1.274 |  |  | 0.999 | True | 0 |
| rmssd | 508 | 116 | 1.082 | 0.797 | 1.471 |  |  | 0.361 | True | 0 |
| lf_hf_ratio | 508 | 116 | 1.074 | 0.880 | 1.311 |  |  | 0.478 | True | 0 |
| log_pfc_rms_multi | 508 | 116 | 1.023 | 0.796 | 1.314 | 0.745 | 1.374 | 0.211 | True | 0 |
| _global_ph | 508 | 116 |  |  |  |  |  | 0.593 | True | 0 |

## T11. Betimsel Cox modeli — log(otia_jsd), M0 ile düzeltilmiş

HR: sürekli değişkenlerde SD başına, ikili değişkenlerde birim başına. Bootstrap GA (2.000 tekrar) yalnızca indeks terimi için. `ph_p`: Schoenfeld tanı testi.

| term | n | n_events | hr | hr_wald_low | hr_wald_high | hr_boot_low | hr_boot_high | ph_p | converged | n_boot_failed |
|---|---|---|---|---|---|---|---|---|---|---|
| age | 508 | 116 | 1.371 | 1.086 | 1.730 |  |  | 0.981 | True | 0 |
| female | 508 | 116 | 0.690 | 0.436 | 1.092 |  |  | 0.762 | True | 0 |
| nyha3 | 508 | 116 | 1.625 | 1.065 | 2.482 |  |  | 0.708 | True | 0 |
| lvef | 508 | 116 | 0.838 | 0.658 | 1.067 |  |  | 0.468 | True | 0 |
| ischemic | 508 | 116 | 1.507 | 0.995 | 2.281 |  |  | 0.138 | True | 0 |
| diabetes | 508 | 116 | 1.287 | 0.858 | 1.930 |  |  | 0.844 | True | 0 |
| log_creatinine | 508 | 116 | 0.989 | 0.809 | 1.208 |  |  | 0.031 | True | 0 |
| sodium | 508 | 116 | 0.852 | 0.710 | 1.024 |  |  | 0.276 | True | 0 |
| beta_blocker | 508 | 116 | 0.675 | 0.445 | 1.023 |  |  | 0.498 | True | 0 |
| amiodarone | 508 | 116 | 2.323 | 1.372 | 3.933 |  |  | 0.756 | True | 0 |
| log_ntprobnp | 508 | 116 | 1.751 | 1.357 | 2.258 |  |  | 0.125 | True | 0 |
| mean_rr | 508 | 116 | 1.022 | 0.811 | 1.289 |  |  | 0.414 | True | 0 |
| sdnn | 508 | 116 | 0.890 | 0.642 | 1.235 |  |  | 0.906 | True | 0 |
| rmssd | 508 | 116 | 1.164 | 0.884 | 1.533 |  |  | 0.769 | True | 0 |
| lf_hf_ratio | 508 | 116 | 1.027 | 0.819 | 1.289 |  |  | 0.601 | True | 0 |
| log_otia_jsd | 508 | 116 | 0.854 | 0.692 | 1.054 | 0.654 | 1.052 | 0.992 | True | 0 |
| _global_ph | 508 | 116 |  |  |  |  |  | 0.715 | True | 0 |

## T12. Sonuç sonrası duyarlılık: genişletilmiş ceza ızgarası (tüm nedenlere bağlı ölüm)

Tanım: `docs/music_duyarlilik_ceza_izgarasi.md` (çalıştırmadan önce donduruldu). Asıl ızgara 0,01–100; genişletilmiş ızgara 0,01–10.000. `chosen_alphas`: her dış katta iç CVPL ile seçilen ceza. `original` satırları kayıtlı sonuçları birebir yeniden üretti (fark 0).

| analysis | grid | model | compared_vs | n_features | c_index_pooled | c_index_fold_mean | median_alpha | chosen_alphas | delta_c | delta_c_ci_low | delta_c_ci_high |
|---|---|---|---|---|---|---|---|---|---|---|---|
| v2_pfc | original | M1_ClinLinNonlin |  | 22 | 0.7019 | 0.7027 | 100.0000 | 100;100;100;100;100 |  |  |  |
| v2_pfc | original | M3_FullCombined | M1_ClinLinNonlin | 23 | 0.7000 | 0.7023 | 100.0000 | 100;100;100;100;100 | -0.0019 | -0.0042 | 0.0001 |
| v2_pfc | extended | M1_ClinLinNonlin |  | 22 | 0.7019 | 0.7027 | 100.0000 | 100;100;100;100;100 |  |  |  |
| v2_pfc | extended | M3_FullCombined | M1_ClinLinNonlin | 23 | 0.7000 | 0.7023 | 100.0000 | 100;100;100;100;100 | -0.0019 | -0.0042 | 0.0001 |
| v3_otia | original | M1_ClinLinNonlin |  | 22 | 0.7019 | 0.7027 | 100.0000 | 100;100;100;100;100 |  |  |  |
| v3_otia | original | M3_FullCombined | M1_ClinLinNonlin | 23 | 0.7052 | 0.7066 | 100.0000 | 100;100;100;100;100 | 0.0033 | -0.0032 | 0.0088 |
| v3_otia | extended | M1_ClinLinNonlin |  | 22 | 0.7019 | 0.7027 | 100.0000 | 100;100;100;100;100 |  |  |  |
| v3_otia | extended | M3_FullCombined | M1_ClinLinNonlin | 23 | 0.7052 | 0.7066 | 100.0000 | 100;100;100;100;100 | 0.0033 | -0.0032 | 0.0088 |

## T13. Kayıtlı kat dışı tahminlerden bağımsız yeniden hesaplama

`scripts/music_oof_crosscheck.py`: kat dışı doğrusal öngörücüler `data/derived/music/oof/` altına kaydedildi; Harrell C ayrı, vektörleştirilmiş bir uygulamayla yeniden hesaplandı. Bağımsız GA: tabakasız hasta bootstrap'ı, 1.000 tekrar, farklı tohum (kayıtlı analiz: olaya göre tabakalı). Aynı yazarın ikinci hesaplamasıdır; bağımsız inceleme değildir.

| analysis | model | quantity | saved | independent | abs_diff | saved_ci_low | saved_ci_high | independent_ci_low | independent_ci_high |
|---|---|---|---|---|---|---|---|---|---|
| v2_pfc | M0_ClinLinear | c_index_pooled | 0.69810 | 0.69810 | 0.00000 |  |  |  |  |
| v2_pfc | M1_ClinLinNonlin | c_index_pooled | 0.70188 | 0.70188 | 0.00000 |  |  |  |  |
| v2_pfc | M2_ClinLinProposed | c_index_pooled | 0.69649 | 0.69649 | 0.00000 |  |  |  |  |
| v2_pfc | M3_FullCombined | c_index_pooled | 0.69996 | 0.69996 | 0.00000 |  |  |  |  |
| v2_pfc | M2_Sensitivity | c_index_pooled | 0.69561 | 0.69561 | 0.00000 |  |  |  |  |
| v2_pfc | M3_FullCombined | delta_c_vs_M1_ClinLinNonlin | -0.00192 | -0.00192 | 0.00000 | -0.00422 | 0.00012 | -0.00414 | 0.00016 |
| v2_pfc | M2_ClinLinProposed | delta_c_vs_M0_ClinLinear | -0.00161 | -0.00161 | 0.00000 | -0.00417 | 0.00086 | -0.00424 | 0.00096 |
| v3_otia | M0_ClinLinear | c_index_pooled | 0.69810 | 0.69810 | 0.00000 |  |  |  |  |
| v3_otia | M1_ClinLinNonlin | c_index_pooled | 0.70188 | 0.70188 | 0.00000 |  |  |  |  |
| v3_otia | M2_ClinLinProposed | c_index_pooled | 0.69655 | 0.69655 | 0.00000 |  |  |  |  |
| v3_otia | M3_FullCombined | c_index_pooled | 0.70517 | 0.70517 | 0.00000 |  |  |  |  |
| v3_otia | M3_FullCombined | delta_c_vs_M1_ClinLinNonlin | 0.00329 | 0.00329 | 0.00000 | -0.00315 | 0.00884 | -0.00303 | 0.00877 |
| v3_otia | M2_ClinLinProposed | delta_c_vs_M0_ClinLinear | -0.00155 | -0.00155 | 0.00000 | -0.01168 | 0.00697 | -0.01200 | 0.00673 |

## Kaynak dosyalar (SHA256, ilk 16 karakter)

- `results/music_cardiac_main.csv`: `6bca8aa7e13a5d60…`
- `results/music_cardiac_s1.csv`: `6bca8aa7e13a5d60…`
- `results/music_cardiac_s2.csv`: `6bca8aa7e13a5d60…`
- `results/music_crosscheck.csv`: `1bf4113b50b3c82d…`
- `results/music_d1_death_or_tx.csv`: `bdfd94608006f7f5…`
- `results/music_exploratory_pfd.csv`: `d3d5edb958e9a62a…`
- `results/music_exploratory_scd.csv`: `30f8e9f1b704874b…`
- `results/music_flow.csv`: `c7cc0d458137715a…`
- `results/music_hr_log_pfc.csv`: `f60fb6dbe4d989c6…`
- `results/music_lead_used.csv`: `f7afc530ea962615…`
- `results/music_mi_pooled.csv`: `ea922d300405dc8d…`
- `results/music_primary.csv`: `d13ca8a4b361cf61…`
- `results/music_sens_alpha_models.csv`: `66360d524b3d9ea7…`
- `results/music_v3_cardiac_main.csv`: `c06c8d7a993396d7…`
- `results/music_v3_d1_death_or_tx.csv`: `206b120e9f74caa6…`
- `results/music_v3_flow.csv`: `c7cc0d458137715a…`
- `results/music_v3_hr_log_otia.csv`: `1fb9236c913d944c…`
- `results/music_v3_mi_pooled.csv`: `16ff152c2fda55ad…`
- `results/music_v3_primary.csv`: `0a0482a4bb5185a6…`
- `results/music_primary_assessment.json`: `0e5f5ea43d56706b…`
- `results/music_sens_alpha_summary.json`: `2f26fa35a31a64d9…`
- `results/music_crosscheck.json`: `74fc522756bb7366…`
- `results/music_v3_primary_assessment.json`: `c88223e14996ab7d…`
- `data/derived/music/analysis/analysis_table.csv`: `19b1087ab2b1b918…`
- `data/derived/music/analysis_v3/analysis_table.csv`: `8138cf3b67b66146…`
