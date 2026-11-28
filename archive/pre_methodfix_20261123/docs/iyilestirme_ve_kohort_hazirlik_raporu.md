# Adım 4 Raporu: Mühendislik İyileştirmeleri, Gerçek-Veri Ablasyonu ve SHHS / MIMIC-III Boru Hattı

**Tarih:** 23 Kasım 2026  
**Kapsam:** Adım 3 PhysioNet pilotundan (`118/123` birey, 1.134 temiz 15 dk pencere) tespit edilen dört mühendislik iyileştirmesinin uygulanması, 125 Hz sentetik EKG alt-örneklem doğrulaması (`n=10` deneme), gerçek EKG çoklu gecikme (`lag`) ve durağan (*quiescent*) pencere ablasyonu (`10 × 5` katlı iç içe çapraz doğrulama), ve üretime hazır **SHHS (NSRR EDF + XML)** ile **MIMIC-III Matched (`mimic3wdb/matched`)** boru hatlarının tamamlanması.

---

## 1. Uygulanan Dört Mühendislik İyileştirmesi

1. **Çoklu Gecikme `PFC_rms` ([pfc.py](file:///Volumes/KIOXIA/Projects/new-hrv-indices/src/hrv_dynamics/pfc.py), [baselines.py](file:///Volumes/KIOXIA/Projects/new-hrv-indices/src/hrv_dynamics/baselines.py)):**
   `compute_pfc(..., lag=L)` ve `compute_pfc_multilag(..., lags=(1, 2))` eklendi. Gecikme 1–2 ortalaması olan `pfc_rms_multi` ile tekil `pfc_rms_lag2` artık her pencere çıkarımında otomatik hesaplanmaktadır.
2. **125 Hz Ham EKG İçin 3-Noktalı Parabolik R-Tepe Enterpolasyonu ([preprocessing.py](file:///Volumes/KIOXIA/Projects/new-hrv-indices/src/hrv_dynamics/preprocessing.py)):**
   `detect_rpeaks_from_ecg` ve `refine_rpeaks_parabolic` (otomatik polarite hizalamalı, 0.5 Hz üst-geçirgen taban düzeltmeli ve `wfdb.processing.xqrs_detect` + zarf destekli) SHHS ve MIMIC-III'teki 125 Hz (8 ms ızgara) örnekleme nicemlemesini alt-milisaniye düzeyine indirmektedir.
3. **Uyku Evresi (NSRR XML) ve Durağan Pencere (*Quiescent*) Seçimi ([preprocessing.py](file:///Volumes/KIOXIA/Projects/new-hrv-indices/src/hrv_dynamics/preprocessing.py), [cohorts.py](file:///Volumes/KIOXIA/Projects/new-hrv-indices/src/hrv_dynamics/cohorts.py)):**
   `read_edf_channel`, `parse_nsrr_xml_stages` (Profusion `<ScoredEvents>` ve 30 sn `<SleepStages>`), `filter_windows_by_sleep_stage` (N2/N3 saflığı $\ge \%80$) ve uyku evresi etiketi olmayan Holter/yoğun bakım kayıtları için düşük sürüklenmeli (`|trend| <= 15 ms/dk`) en yavaş kalp hızlı pencereleri seçen `select_quiescent_windows` eklendi.
4. **Sıfır-Uyarı `LogisticRegressionCV`, Sağkalım C-İndeksi ve Tekrarlı CV ([stats.py](file:///Volumes/KIOXIA/Projects/new-hrv-indices/src/hrv_dynamics/stats.py)):**
   `scikit-learn 1.9.1` uyumluluğu (`l1_ratios=(0.0,)`, `scoring="neg_log_loss"`, `use_legacy_attributes=False`), zaman-olay sağkalımı için `harrell_c_index` ve `paired_bootstrap_c_index`, katman bölme kararlılığı için `evaluate_repeated_nested_cv` eklendi.

---

## 2. 125 Hz Parabolik Alt-Örneklem R-Tepe Doğrulaması ([parabolic_125hz_validation.csv](file:///Volumes/KIOXIA/Projects/new-hrv-indices/results/parabolic_125hz_validation.csv))

Sürekli kesin R-tepe zamanlarından üretilen 10 bağımsız 15 dakikalık (1.050 vuruşluk, 1000 Hz $\to$ 8× desimasyonla **125 Hz**) gerçekçi P-QRS-T dalga formunda 10 deneme ortalaması:

| Boru Hattı | R-Tepe RMSE (ms) | RR MAE (ms) | Eşit RR Oranı (`otia_tie_rate`) | `|Δpfc_rms|` | `|Δpfc_rms_lag2|` | `|Δpfc_rms_multi|` | `|Δlhpac_z_shift|` | `|Δsf_lf|` | `|Δotia_naive_jsd|` | `|Δotia_jsd|` |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `ground_truth_continuous` | 0.0000 | 0.0000 | %0.00 | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0000 |
| `ecg_125hz_integer` *(Standart)* | 2.3626 | 2.6877 | **%37.55** | 0.0075 | 0.0111 | 0.0077 | 0.1072 | 0.0050 | 0.0254 | 0.0112 |
| **`ecg_125hz_parabolic`** *(Yeni)* | **0.3964** | **0.4193** | **%0.00** | **0.0016** | **0.0011** | **0.0010** | **0.0171** | **0.0006** | **0.0033** | **0.0033** |

**Bulgu:** Parabolik enterpolasyon 125 Hz'deki R-tepe zamanlama hatasını **6.0×** (`2.363 -> 0.396 ms`), RR mutlak hatasını **6.4×** (`2.688 -> 0.419 ms`), yapay ordinal eşitlik oranını **%37.6'dan %0.0'a** ve alt-akış `PFC` / `LH-PAC` / `sf_lf` / `OTIA` hatalarını **3.4×–10.1×** düşürmüştür.

---

## 3. Gerçek PhysioNet EKG'sinde Çoklu Gecikme, Durağan Pencere ve Ortogonallik Sonuçları

### 3.1 Tek Değişkenli Ayrım Gücü ([physionet_refinement_univariate.csv](file:///Volumes/KIOXIA/Projects/new-hrv-indices/results/physionet_refinement_univariate.csv))

| Görünüm | Görev | Metrik | Cliff's $\delta$ | Tek Değişkenli AUC | FDR $q$ |
| --- | --- | --- | ---: | ---: | ---: |
| `Step3_All12_Median` | `NSR vs CHF` ($N=80$) | `pfc_rms` *(lag 1)* | +0.0014 | 0.5007 | 0.9959 |
| `Step3_All12_Median` | `NSR vs CHF` | `pfc_rms_lag2` | -0.4672 | **0.7336** | **0.0026** |
| `Step3_All12_Median` | `NSR vs CHF` | `lhpac_z_shift` | -0.3191 | **0.6595** | **0.0434** |
| **`Step4_Quiescent_Top3`** | `NSR vs CHF` | `pfc_rms` *(lag 1)* | -0.3390 | **0.6695** | **0.0294** |
| **`Step4_Quiescent_Top3`** | `NSR vs CHF` | **`pfc_rms_lag2`** | **-0.7165** | **0.8583** | **$8.2 \times 10^{-7}$** |
| **`Step4_Quiescent_Top3`** | `NSR vs CHF` | **`pfc_rms_multi`** *(lag 1+2)* | **-0.6111** | **0.8056** | **$2.7 \times 10^{-5}$** |
| `Step4_Quiescent_Top3` | `NSR vs CHF` | `pfc_rms_lag3` / `lag4` | -0.7707 / -0.8219 | 0.8853 / 0.9110 | $< 2 \times 10^{-7}$ |
| `Step4_Quiescent_Top3` | `NSR vs CHF` | `lhpac_z_shift` | -0.1111 | 0.5556 | 0.5325 |
| `Step3_All12_Median` | `Young vs Elderly` ($N=38$) | **`lhpac_z_shift`** / **`sf_lf`** | -0.6233 / -0.7175 | **0.8116 / 0.8587** | **0.0054 / 0.0017** |
| `Step4_Quiescent_Top3` | `Young vs Elderly` | **`sf_lf`** / **`sbf_contrast`** | -0.6898 / -0.5180 | **0.8449 / 0.7590** | **0.0029 / 0.0221** |
| `Step4_Quiescent_Top3` | `Young vs Elderly` | `lhpac_z_shift` / `otia_jsd` | -0.4238 / -0.5291 | 0.7119 / **0.7645** | 0.0663 / **0.0221** |

* **Fizyolojik Yorum:** `PFC` (`lag=2` ve `lag=1+2`) duruma son derece duyarlıdır — 24 saat karma aktivitede (`AUC=0.501`) kaybolurken, durağan/gece dinlenmesi pencerelerinde **AUC 0.806–0.858** ($q < 3 \times 10^{-5}$) düzeyine sıçramaktadır. Buna karşılık `lhpac_z_shift`, gece en düşük KH'lı 3 pencere yerine daha geniş/uyanıklık içeren pencerelerde (`All12`: KKY `AUC=0.660`, Yaşlanma `AUC=0.812`) ve `sf_lf` her iki görünümde (`AUC 0.845–0.859`) yüksek ayrım göstermektedir.

### 3.2 Gerçek EKG Çoklu Gecikme IAAFT Denetimi ([physionet_multilag_iaaft.csv](file:///Volumes/KIOXIA/Projects/new-hrv-indices/results/physionet_multilag_iaaft.csv), $n=40$)

En durağan pencerede 40 gerçek birey (`15 NSR, 15 CHF, 5 Young, 5 Elderly`, 40 IAAFT vekili):
* **`pfc_rms` (lag 1):** Genel medyan $z_{\text{IAAFT}} = 2.568$, doğrusal olmayan yapı red oranı **%62.5** (Young: **%100.0**, $z_{\text{med}}=2.979$; NSR: %60.0, $z_{\text{med}}=2.646$; Elderly: %60.0, $z_{\text{med}}=2.998$; CHF: %53.3, $z_{\text{med}}=1.847$).
* **`pfc_rms_lag2` (lag 2):** Genel medyan $z_{\text{IAAFT}} = 1.653$, genel red oranı **%47.5**; sağlıklı yetişkinlerde (`NSR`) red oranı **%66.7** ($z_{\text{med}} = 2.718$) iken `CHF` grubunda **%33.3**'e ($z_{\text{med}} = 1.142$) düşmektedir — kalp yetmezliğinde gecikmeli rotasyonel tersinmezlik kaybıyla uyumludur.

### 3.3 Gerçek Veride Çoklu Doğrusal Bağlantı / VIF ([physionet_refinement_vif.csv](file:///Volumes/KIOXIA/Projects/new-hrv-indices/results/physionet_refinement_vif.csv), $N=118$)

11 geleneksel/doğrusal olmayan taban metriğine karşı gerçek `VIF < 5.0` koşulu **her iki görünümde ve tüm adaylarda sağlanmıştır**:

| Aday Metrik | VIF (`All12`) | Maks. $\|\rho\|$ (`All12`) | **VIF (`Quiescent_Top3`)** | **Maks. $\|\rho\|$ (`Quiescent_Top3`)** | En Yakın Taban (`Quiescent`) |
| --- | ---: | ---: | ---: | ---: | --- |
| **`lhpac_z_shift`** | 1.3423 | 0.5282 | **1.1727** | **0.3981** | `dc` |
| **`pfc_rms_lag2`** | 2.6791 | 0.7265 | **1.8964** | **0.6882** | `lf_power` |
| **`sf_lf`** | 2.6213 | 0.6924 | **2.1196** | **0.6139** | `hf_power` |
| **`pfc_rms_multi`** | 3.4085 | 0.7367 | **2.1842** | **0.6855** | `lf_power` |
| `sbf_contrast` | 4.2164 | 0.7474 | **3.4903** | **0.7286** | `hf_power` |

---

## 4. Adım 3 vs. Adım 4 Model Ablasyonu: Tekil ve `10 × 5` Katlı İç İçe CV ([physionet_refinement_ablation.csv](file:///Volumes/KIOXIA/Projects/new-hrv-indices/results/physionet_refinement_ablation.csv))

Aşağıdaki tablo yalnızca tek bir rastgele bölmeyi (Tohum=42) değil, aynı zamanda **10 tekrarlı × 5 katlı iç içe çapraz doğrulama** (toplam 50 dış test katı) kararlılık özetini de dürüstçe raporlar:

| Görünüm | Görev | Model | Tekil AUC (%95 GA) | Tekil $\Delta$AUC (DeLong $p$) | Tekil NRI | **10×5-CV Ort. AUC ± SS** | **10×5-CV Ort. $\Delta$AUC** | **Pozitif Kat Oranı** |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `All12` | `NSR vs CHF` | `M0_Linear` | 0.8889 (0.790–0.972) | — | — | 0.8814 ± 0.0071 | — | — |
| `All12` | `NSR vs CHF` | `M2_Step3_Old` | 0.8611 (0.746–0.954) | -0.0278 ($p=0.036$) | -0.4188 | 0.8649 ± 0.0144 | -0.0165 | %20 |
| `All12` | `NSR vs CHF` | `M2_Step4_Refined` | 0.8825 (0.788–0.962) | -0.0064 ($p=0.586$) | -0.6439 | 0.8731 ± 0.0141 | -0.0083 | %30 |
| `All12` | `NSR vs CHF (+Yaş)` | `M0_Linear` | 0.9081 (0.825–0.977) | — | — | 0.9114 ± 0.0132 | — | — |
| `All12` | `NSR vs CHF (+Yaş)` | `M2_Step4_Refined` | **0.9288** (0.864–0.981) | **+0.0207** ($p=0.192$) | **+0.6809** | **0.9197 ± 0.0154** | **+0.0083** | **%80** |
| **`Quiescent`** | `NSR vs CHF` ($N=80$) | `M0_Linear` | 0.9487 (0.898–0.986) | — | — | 0.9439 ± 0.0093 | — | — |
| **`Quiescent`** | `NSR vs CHF` | `M1_LinPlusNonlinBase` | 0.9494 (0.898–0.986) | — | — | 0.9391 ± 0.0133 | — | — |
| **`Quiescent`** | `NSR vs CHF` | `M2_Step3_Old` | 0.9530 (0.902–0.989) | +0.0043 ($p=0.669$) | -0.6040 | 0.9462 ± 0.0147 | +0.0023 | %70 |
| **`Quiescent`** | `NSR vs CHF` | **`M2_Step4_Refined`** | **0.9687** (0.929–0.994) | **+0.0199** ($p=0.101$) | **+0.7863** | **0.9601 ± 0.0101** | **+0.0162 ± 0.0058** | **%100 (10/10)** |
| **`Quiescent`** | `NSR vs CHF` | **`M2_Step4_Lag2SBF`** | **0.9722** (0.937–0.998) | **+0.0235** ($p=0.055$) | **+0.8262** | **0.9598 ± 0.0107** | **+0.0160 ± 0.0072** | **%100 (10/10)** |
| **`Quiescent`** | `NSR vs CHF` | **`M3_Step4_Full`** *(vs M1)* | 0.9566 (0.910–0.986) | +0.0071 ($p=0.521$) | +0.8946 | **0.9636 ± 0.0132** | **+0.0245 ± 0.0084** | **%100 (10/10)** |
| **`Quiescent`** | `NSR vs CHF (+Yaş)` | `M0_Linear` | 0.9416 (0.890–0.981) | — | — | 0.9449 ± 0.0090 | — | — |
| **`Quiescent`** | `NSR vs CHF (+Yaş)` | **`M2_Step4_Refined`** | **0.9573** (0.914–0.989) | **+0.0157** ($p=0.171$) | **+0.6040** | **0.9511 ± 0.0131** | **+0.0062 ± 0.0081** | **%60** |
| **`Quiescent`** | `NSR vs CHF (+Yaş)` | **`M3_Step4_Full`** *(vs M1)* | 0.9487 (0.901–0.984) | +0.0100 ($p=0.285$) | +0.3732 | **0.9571 ± 0.0164** | **+0.0182 ± 0.0125** | **%90** |
| `Quiescent` | `Young vs Elderly` ($N=38$) | `M0_Linear` | **0.9141** (0.801–0.992) | — | — | **0.9208 ± 0.0184** | — | — |
| `Quiescent` | `Young vs Elderly` | `M2_Step4_Refined` | 0.8947 (0.762–0.983) | -0.0194 ($p=0.248$) | -1.1579 | 0.9053 ± 0.0112 | -0.0155 | %30 |
| `All12` | `Young vs Elderly` | `M0_Linear` | **0.9335** (0.831–0.997) | — | — | 0.9296 ± 0.0106 | — | — |
| `All12` | `Young vs Elderly` | `M2_Step4_Lag2SBF` | **0.9391** (0.836–0.997) | +0.0055 ($p=0.763$) | -0.3158 | 0.9186 ± 0.0168 | -0.0111 | %40 |

![Adım 4 Mühendislik İyileştirmeleri ve Ablasyon Özeti](file:///Volumes/KIOXIA/Projects/new-hrv-indices/figures/fig9_refinement_ablation.png)

### Dürüst Bilimsel Çıkarımlar
1. **Durağan Pencere + Çoklu Gecikme + İyileştirilmiş Panel Etkisi Açıkça Kanıtlandı:** `NSR vs CHF` ($N=80$) ayrımında Adım 3 eski paneli (`M2_Step3_Old`) tüm 24s medyanda `-0.0165` ve durağan pencerede neredeyse sıfır (`+0.0023`) artım verirken; Adım 4 iyileştirilmiş paneli (**`M2_Step4_Refined` = `lhpac_z_shift` + `pfc_rms_multi` + `sf_lf`**) durağan pencerelerde **10 rastgele CV bölmesinin 10'unda da (%100)** artım sağlayarak ort. AUC'yi `0.9439 -> 0.9601` ($\Delta\text{AUC} = +0.0162 \pm 0.0058$, ort. $\text{NRI} = +0.763$) ve tüm klasik+doğrusal olmayan tabanların üstüne (`M3 vs M1`) `0.9391 -> 0.9636` ($\Delta\text{AUC} = +0.0245 \pm 0.0084$, %100 pozitif, ort. $\text{NRI} = +1.010$) düzeyine taşımıştır.
2. **Örneklem Boyutu ($N=38, 80$) ve DeLong Gücü:** `N=80` (26 KKY olayı) üzerinde `M0_Linear` zaten `0.944` tavanına ulaştığı için `+0.020–+0.024` gibi klinik olarak anlamlı bir $\Delta$AUC bile tek bölmede DeLong $p = 0.055–0.101$ sınırında kalmaktadır. `Young vs Elderly` ($N=38$, yalnızca 19 olumlu örnek) ise 7–13 özellikli lojistik modellere izin vermemektedir (`M2_Step4_Refined` $\Delta\text{AUC}=-0.0155$). Bu nedenle Q1 yayın düzeyi doğrulama için binlerce olay içeren **SHHS** ve **MIMIC-III Matched** kohortları zorunludur ve boru hatları artık hazırdır.

---

## 5. Sabitlenen Final Panel, Hazır Boru Hatları ve Test Kanıtları

* **Sabitlenen Birincil Öneri Paneli:** **`lhpac_z_shift` + `pfc_rms_multi` + `sf_lf`** (tümü `VIF <= 2.18`, duyarlılık kolu: `pfc_rms_lag2`, `sbf_contrast`, `otia_jsd`).
* **Üretime Hazır Kohort Scriptleri:**
  * [run_shhs_cohort.py](file:///Volumes/KIOXIA/Projects/new-hrv-indices/scripts/run_shhs_cohort.py) — EDF+XML okuyucu, N2/N3 uyku evresi seçici, parabolik R-tepe enterpolasyonu, ikili DeLong/NRI ve sağkalım Harrell C-indeksi (`--dry-run` 20/20 sentetik 125 Hz bireyde sorunsuz çalıştı: $C$-index `0.793 -> 0.786/0.821`).
  * [run_mimic3_cohort.py](file:///Volumes/KIOXIA/Projects/new-hrv-indices/scripts/run_mimic3_cohort.py) — Ham WFDB EKG (`mimic3wdb/matched`), ilk $T$ saat kısıtı, durağan pencere seçimi (`--dry-run` 20/20 bireyde sorunsuz çalıştı).
  * [shhs_mimic3_veri_erisimi_ve_kullanim.md](file:///Volumes/KIOXIA/Projects/new-hrv-indices/docs/shhs_mimic3_veri_erisimi_ve_kullanim.md) — NSRR ve PhysioNet DUA + manifest kılavuzu.
* **Birim Testleri:** `.venv/bin/pytest -v` $\to$ **13/13 test geçti** (2.35 sn, sıfır `scikit-learn` `FutureWarning` uyarısı).
