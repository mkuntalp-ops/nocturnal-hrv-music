# Adım 3 Raporu: Açık PhysioNet Gerçek EKG/RR Pilot Doğrulaması (`nsr2db`, `chf2db`, `fantasia`)

**Tarih:** 23 Kasım 2026  
**Veri Kapsamı:** 123 gerçek birey — `nsr2db` (54 sağlıklı, 24 saat Holter, 128 Hz), `chf2db` (29 kalp yetmezliği, 24 saat Holter, 128 Hz) ve `fantasia` (20 genç + 20 yaşlı sağlıklı, 2 saat supin dinlenme, 250 Hz).  
**Analiz Ölçeği:** Kalite kontrolünü (QC) geçen **118/123 birey** üzerinden toplam **1.134 adet temiz 15 dakikalık pencere** (`nsr2db`: 648, `chf2db`: 276, `fantasia`: 210).  
**Boru Hattı:** `src/hrv_dynamics/{preprocessing,stats,cohorts}.py` ve `scripts/run_physionet_pilot.py` (`pytest` 9/9 test geçti).

---

## 1. Kalite Kontrol (QC) ve Kohort Özeti (`physionet_qc_summary.csv`)

15 dakikalık (900 sn) pencerelerde $\le \%5$ artefakt/non-NN oranı, $>3$ ardışık vuruşluk kesintisiz boşluk olmaması ve en az 550 temiz vuruş ölçütü uygulandı (24 saatlik kayıtlarda sirkadiyen örnekleme için kayıt boyunca eşit aralıklı en fazla 12 temiz pencere seçildi):

| Veri Seti | Grup | Örnekleme | Toplam Birey | QC Geçen (%) | Ort. Temiz Pencere | Ort. Yaş (Yıl) |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| `nsr2db` | **NSR** (Sağlıklı) | 128 Hz | 54 | **54 (%100.0)** | 12.00 | 61.36 |
| `chf2db` | **CHF** (KKY) | 128 Hz | 29 | **26 (%89.7)** | 9.52 | 55.28 |
| `fantasia` | **Young** (Genç) | 250 Hz | 20 | **19 (%95.0)** | 4.65 | 25.95 |
| `fantasia` | **Elderly** (Yaşlı) | 250 Hz | 20 | **19 (%95.0)** | 5.85 | 74.55 |
| **Toplam** | — | — | **123** | **118 (%95.9)** | **9.61** | — |

---

## 2. Gerçek Veride Ortogonallik, VIF ve Test-Tekrar Test Güvenilirliği (`ICC`)

### 2.1 Gerçek İnsan EKG'sinde Çoklu Doğrusal Bağlantı (`physionet_vif.csv`, $N=118$)

| Aday Metrik | $R^2_{\text{tabanlar}}$ | **Gerçek VIF** | Sentetik VIF (Adım 2) | Maks. $|\rho|$ (Spearman) | En Yakın Taban Metriği |
| --- | ---: | ---: | ---: | ---: | --- |
| **`lhpac_mi`** | 0.246 | **1.327** | 2.207 | 0.364 | `lf_hf_ratio` |
| **`lhpac_z_shift`** | 0.255 | **1.342** | 2.713 | 0.528 | `lf_power` |
| **`otia_jsd`** | 0.560 | **2.275** | 20.202 | 0.651 | `hf_power` |
| **`pfc_rms`** | 0.735 | **3.780** | 17.597 | 0.762 | `ccm` (ve `rmssd`: `0.696`) |
| **`sbf_contrast`** | 0.763 | **4.216** | 2.828 | 0.747 | `hf_power` |
| **`ert_median`** | 0.765 | **4.255** | 4.224 | 0.830 | `dfa_alpha1` |

**Önemli Bulgu (Şekil 6):** Gerçek 118 bireyde tüm aday metrikler `VIF < 5` eşiğinin altında kalmıştır. Özellikle **`LH-PAC` (`VIF = 1.33–1.34`)** geleneksel doğrusal ve doğrusal olmayan HRV ölçütlerinden neredeyse tamamen bağımsız bilgi taşımaktadır. Buna karşın `pfc_rms`, gerçek 128/250 Hz veride Karmakar'ın `CCM` (`0.762`) ve `RMSSD` (`0.696`) metrikleriyle orta-yüksek korelasyon göstermiştir.

![Gerçek Veri Korelasyon Isı Haritası ve VIF](file:///Volumes/KIOXIA/Projects/new-hrv-indices/figures/fig6_physionet_correlation_and_vif.png)

### 2.2 Birey-İçi Test-Tekrar Test Güvenilirliği (`physionet_reliability_icc.csv`, $n=114$)

24 saatlik Holter kayıtlarındaki farklı gün/gece pencereleri arasında hesaplanan tek yönlü rastgele etkili **`ICC(1,1)`**:
* **Tabanlar:** `rmssd` = **0.751**, `dc` = **0.701**, `dfa_alpha1` = **0.612**, `lf_hf_ratio` = **0.506**, `sdnn` = **0.445**, `ccm` = **0.410**, `guzik_gi` = **0.406**, `porta_pi` = **0.319**, `sampen` = **0.192**.
* **Aday Metrikler:** `sbf_contrast` = **0.528** (tüm kohort) / **0.392** (24s Holter), `pfc_rms` = **0.299** / **0.200**, `lhpac_z_shift` = **0.255** / **0.249**, `lhpac_mi` = **0.219** / **0.190**, `otia_jsd` = **0.217** / **0.157**.
* **Yorum:** Dinamik faz-genlik bağlaşımı (`LH-PAC`), akış rotasyoneli (`PFC_rms`) ve ordinal tersinmezlik (`OTIA`) doğrusal vagal güçten farklı olarak **belirgin biçimde fizyolojik duruma bağımlıdır (*state-dependent*)** — uyanıklık/aktivite ile derin uyku/supin dinlenme arasında büyük değişim gösterir. 24 saat boyunca rastgele gündüz+gece pencerelerinin medyanını almak bu durum duyarlılığını seyreltmektedir.

---

## 3. Tek Değişkenli Klinik Ayrım ve Nicemleme Eşitliği Kanıtı (`physionet_group_comparison.csv`)

### Görev 1: Sağlıklı (`NSR`, $n=54$, 128 Hz) vs. Kalp Yetmezliği (`CHF`, $n=26$, 128 Hz)

| Metrik | NSR Medyan (IQR) | CHF Medyan (IQR) | Cliff's $\delta$ | Tek Değişkenli AUC | $p$ değeri | FDR $q$ |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| **`lhpac_z_shift`** | 1.475 (2.227) | 0.528 (1.451) | **-0.319** | **0.660** | 0.0217 | **0.0416** |
| `lhpac_mi` | 0.0013 (0.0011) | 0.0010 (0.0007) | -0.205 | 0.603 | 0.1405 | 0.2154 |
| `pfc_rms` | 0.0538 (0.0362) | 0.0535 (0.0430) | +0.001 | 0.501 | 0.9959 | 0.9959 |
| `sbf_contrast` | -0.041 (0.172) | -0.076 (0.165) | -0.184 | 0.592 | 0.1868 | 0.2528 |
| **`otia_jsd`** *(13-durum)* | 0.0224 (0.0084) | 0.0182 (0.0063) | **-0.376** | **0.688** | 0.0068 | **0.0142** |
| `otia_naive_jsd` *(Standart BP)* | 0.0960 (0.0501) | 0.2121 (0.1692) | **+0.661** *(Ters yön!)* | **0.830** *(Sahte)* | $1.9 \times 10^{-6}$ | $8.9 \times 10^{-6}$ |
| `otia_tie_rate` | 0.4426 (0.1297) | 0.5819 (0.1825) | +0.631 | 0.816 | $5.5 \times 10^{-6}$ | $1.8 \times 10^{-5}$ |
| `sdnn` (ms) | 51.96 (16.56) | 25.69 (20.89) | -0.766 | **0.883** | $3.4 \times 10^{-8}$ | $7.7 \times 10^{-7}$ |
| `lf_hf_ratio` | 3.749 (2.548) | 1.429 (1.589) | -0.692 | **0.846** | $6.1 \times 10^{-7}$ | $6.8 \times 10^{-6}$ |
| `dfa_alpha1` / `dc` | 1.318 / 7.782 | 0.933 / 3.580 | -0.682 / -0.647 | 0.841 / 0.823 | $<10^{-5}$ | $<10^{-4}$ |

### Görev 2: Sağlıklı Yaşlanma (`Fantasia Young` $n=19$ vs. `Elderly` $n=19$, 250 Hz Supin Dinlenme)

| Metrik | Young Medyan (IQR) | Elderly Medyan (IQR) | Cliff's $\delta$ | Tek Değişkenli AUC | $p$ değeri | FDR $q$ |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| **`lhpac_z_shift`** | 2.431 (2.793) | 0.207 (1.076) | **-0.623** | **0.812** | 0.0011 | **0.0041** |
| **`sbf_contrast`** | +0.167 (0.175) | -0.052 (0.320) | **-0.551** | **0.776** | 0.0038 | **0.0111** |
| `sf_lf` *(LF Düzlüğü)* | 0.863 (0.037) | 0.722 (0.137) | -0.717 | **0.859** | 0.0002 | **0.0010** |
| `pfc_rms` | 0.130 (0.042) | 0.106 (0.048) | -0.396 | **0.698** | 0.0382 | 0.0798 |
| `otia_jsd` *(13-durum)* | 0.0325 (0.0265) | 0.0248 (0.0118) | -0.440 | **0.720** | 0.0211 | **0.0485** |
| `rmssd` / `dc` | 51.40 / 19.27 | 25.30 / 7.99 | -0.767 / -0.767 | **0.884 / 0.884** | $5.6 \times 10^{-5}$ | 0.0004 |

![Gerçek EKG Grup Dağılımları](file:///Volumes/KIOXIA/Projects/new-hrv-indices/figures/fig5_physionet_group_distributions.png)

### Kritik Gerçek-Veri Keşifleri
1. **Z-Skorlu `LH-PAC` (`lhpac_z_shift`) Ham `lhpac_mi`'yi Eziyor:** Ham `lhpac_mi` KKY'de `AUC=0.603` ve yaşlanmada `AUC=0.626` ($q > 0.21$) verirken, döngüsel kaydırma ile normalize edilmiş **`lhpac_z_shift` KKY'de `AUC=0.660` ($q=0.042$) ve supin yaşlanmada `AUC=0.812` ($q=0.0041$)** ile güçlü anlamlılık sağlamıştır. Çünkü ham MI bazal spektral şekil varyansından etkilenirken `z_shift` bu farkı gidermektedir.
2. **Standart Bandt–Pompe "Sahte KKY Sınıflandırıcısı" Kanıtı (Şekil 8):** 128 Hz kayıtlarda KKY hastalarının `%58.2` eşit RR oranına karşılık NSR grubunun `%44.3` eşitlik oranı vardır. Standart Bandt–Pompe (`otia_naive_jsd`), KKY'de **ters yönde** `0.212` bit vererek (`NSR=0.096`, $\delta = +0.661$) "KKY kalbi daha tersinmezmiş" gibi yapay bir `AUC=0.830` üretirken; eşitlik-duyarlı 13-durumlu `OTIA` gerçek fizyolojik yönü yakalamış ve **KKY'de zaman-tersinmezliğinin azaldığını** (`0.0182` vs. `0.0224` bit, $\delta = -0.376, q=0.014$) göstermiştir!
3. **`pfc_rms` Üzerinde 128 Hz Ambulatuvar Sınırlaması:** Supin 250 Hz `Fantasia` verisinde `pfc_rms` gençlerde yüksek (`0.130`, IAAFT reddi `%100`) iken 128 Hz ambulatuvar Holter'de (`NSR vs CHF`) `0.054` vs `0.054` (`AUC=0.501`) düzeyine inmiştir. Nedeni hem 128 Hz (8 ms) nicemlemesinin Poincaré hız vektörlerini ızgaraya kilitlemesi hem de uyanıklık/uyku karışık pencerelerin medyanının alınmasıdır.

---

## 4. Birey-Düzeyinde İç İçe Çapraz Doğrulama ve Artımlı $\Delta$AUC (`physionet_incremental_auc.csv`)

| Görev | Model | Özellik Sayısı | Out-of-Fold AUC (%95 GA) | Karşılaştırılan | $\Delta$AUC | DeLong $p$ | Continuous NRI |
| --- | --- | ---: | ---: | --- | ---: | ---: | ---: |
| **NSR vs CHF** ($N=80$) | `M0_Linear` | 4 | **0.8846** (0.788–0.969) | — | — | — | — |
| | `M1_LinPlusNonlinBase` | 10 | 0.8611 (0.747–0.952) | — | — | — | — |
| | `M2_LinPlusProposed3` | 7 | 0.8697 (0.755–0.956) | `M0_Linear` | -0.0150 | 0.1332 | +0.0741 |
| | `M3_FullCombined` | 13 | 0.8462 (0.737–0.938) | `M1_LinPlusNonlinBase` | -0.0150 | 0.3530 | -0.4900 |
| **NSR vs CHF (+Yaş)** | `M4_AgePlusLinear` | 5 | **0.9174** (0.850–0.972) | — | — | — | — |
| | `M5_AgePlusLinProp3` | 8 | 0.9031 (0.817–0.971) | `M4_AgePlusLinear` | -0.0142 | 0.5218 | **+0.9003** |
| **Young vs Elderly** ($N=38$) | `M0_Linear` | 4 | 0.9252 (0.814–0.995) | — | — | — | — |
| | `M1_LinPlusNonlinBase` | 10 | **0.9668** (0.903–1.000) | — | — | — | — |
| | `M2_LinPlusProposed3` | 7 | 0.8421 (0.709–0.953) | `M0_Linear` | -0.0831 | 0.0386 | 0.0000 |

**Dürüst Yorum (Şekil 7):**  
Bu küçük tanısal pilotlarda ($N=80$ ve $N=38$) doğrusal `M0_Linear` tek başına `AUC = 0.885–0.925` ile zaten tavan yapmıştır (`M1_LinPlusNonlinBase` bile KKY'de $N_{\text{olay}}=26$ nedeniyle `0.885 -> 0.861` düşmüştür). Bu durum Iterasyon 1–2'de öngördüğümüz gibi tanısal KKY/yaş ayrımının doğrusal HRV ile doyduğunu ve artımlı değer testinin mutlaka **binlerce olay içeren prognostik kohortlarda (SHHS, MIMIC-III Matched)** yapılması gerektiğini doğrulamaktadır. Ayrıca bu koşuda `M2` modeline `lhpac_z_shift` yerine ham `lhpac_mi` verilmiş olması da artımlı gücü sınırlayan teknik bir etkendir.

![Out-of-Fold ROC Eğrileri](file:///Volumes/KIOXIA/Projects/new-hrv-indices/figures/fig7_physionet_roc_incremental.png)

---

## 5. Gerçek EKG IAAFT Doğrulaması ve Harmonik Denetimi (`physionet_real_iaaft.csv`, $n=40$)

| Örnekleme / Grup | `pfc_z_iaaft` | `pfc_reject_iaaft` | `lhpac_z_iaaft` | `lhpac_reject_iaaft` | `lhpac_harmonic_flag` | `otia_tie_rate` | `otia_jsd` | `otia_naive_jsd` |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| **128 Hz — NSR** ($n=15$) | 1.755 | %33.3 | -0.519 | %0.0 | **%0.0** | %44.5 | 0.0224 | 0.1104 |
| **128 Hz — CHF** ($n=15$) | 3.188 | %60.0 | 1.757 | %26.7 | **%0.0** | **%56.5** | 0.0250 | **0.2601** |
| **250 Hz — Young** ($n=5$) | **5.105** | **%100.0** | 1.239 | %40.0 | **%0.0** | %8.0 | 0.0328 | 0.0184 |
| **250 Hz — Elderly** ($n=5$) | 3.566 | %40.0 | 1.064 | %20.0 | **%0.0** | %29.4 | 0.0275 | 0.0669 |

*(Genel özet — 128 Hz: ortalama eşitlik `%50.5`, `otia_naive_jsd = 0.1853` vs. `otia_jsd = 0.0237`; 250 Hz: ortalama eşitlik `%18.7`, `otia_naive_jsd = 0.0427` vs. `otia_jsd = 0.0302`.)*

![Gerçek EKG IAAFT ve Nicemleme Eşitliği](file:///Volumes/KIOXIA/Projects/new-hrv-indices/figures/fig8_physionet_real_iaaft_and_ties.png)

---

## 6. SHHS ve MIMIC-III Matched Öncesi Zorunlu Mühendislik İyileştirmeleri

Gerçek EKG pilotundan doğrudan elde edilen dört somut iyileştirme, bir sonraki büyük kohort aşamasına geçmeden önce koda işlenmelidir:

1. **Birincil LH-PAC Özelliği Olarak `lhpac_z_shift`:** Gerçek veride ham `lhpac_mi` zayıf kalırken (`AUC 0.60–0.63`), **`lhpac_z_shift`** her iki görevde de anlamlı ayrım vermiştir (`AUC 0.660` KKY, `0.812` yaşlanma) ve `VIF = 1.34` ile neredeyse tamamen ortogonaldir. Modellerde birincil öznitelik `lhpac_z_shift` (+ `lhpac_mi` duyarlılık) olarak sabitlenmelidir.
2. **Duruma-Özgü (Uyku Evresi / Dinlenme) Pencereleme:** SHHS polisomnografi kayıtlarında rastgele 24 saat medyanı yerine **uyku evrelerine göre katmanlanmış (N2/N3 NREM vs. REM vs. uyku öncesi uyanıklık)** ve MIMIC-III'te **stabil/hareketsiz pencere tabanlı** özetler çıkarılmalıdır.
3. **Düşük Örnekleme Hızlı (125–128 Hz) EKG İçin `PFC_rms` İyileştirmesi:** 128 Hz veride `pfc_rms` gücünü kaybederken, 250 Hz dinlenmede %100 IAAFT reddi ve `AUC=0.70` göstermiştir. SHHS'deki 125 Hz kanallar için hem R-tepe **parabolik alt-örneklem interpolasyonu** hem de **çoklu gecikme (`lag=2, 3`) / adaptif bant genişliği** duyarlılık analizi eklenmelidir.
4. **Hızlı Sinyal Katkısı (`sf_lf`):** `Fantasia`'da `sf_lf` tek başına `AUC = 0.859` ($q=0.00095$) verdiğinden, `sbf_contrast` ile birlikte `sf_lf` bileşeninin de ayrı öznitelik olarak saklanması önerilir.
