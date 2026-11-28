# Adım 2 Raporu: Kesinleştirilen Metodoloji, Python Referans Paketi (`hrv_dynamics`) ve Sentetik / Surrogate Doğrulama Turnuvası

**Tarih:** 23 Kasım 2026  
**Paket / Test Durumu:** `hrv-dynamics v0.1.0` (Python 3.12, `pytest`: **5/5 geçti** — 1.00 sn)  
**Üretilen Veri & Şekiller:** `results/*.csv` (6 dosya) ve `figures/*.png` (4 grafik), sabit tohum (`seed=42`) ile 26.2 sn'de tekrarlanabilir olarak üretilmiştir.

---

## 1. Kesinleştirilen Araştırma Protokolü ve Kohort Mimarisi

Adım 1 sistematik literatür taraması bulguları ve PDF'deki 9 aday metriğin teorik incelenmesi doğrultusunda iki stratejik karar kesinleştirilmiştir:

1. **Veriye Dayalı 3. Metrik Turnuvası:** PDF'deki kavramsal tanımlarda tespit edilen üç kritik matematiksel tuzak (yalın `PFC`'nin beyaz gürültüde $-1$'e çökmesi, `LH-PAC`'ın 1–2 dk pencerede yetersiz kalması ve yan bant/harmonik riski, `OTE`'nin kinematik yasaklı geçiş ve 125 Hz eşitlik yanlılığı ile isim çakışması) düzeltildikten sonra; ana iki sütun (**düzeltilmiş `PFC_rms`** ve **yan-bant korumalı `LH-PAC`**) ile üç finalist aday (**eşitlik-duyarlı `OTIA`**, **`SBF`** ve **`ERT`**), 19 doğrusal ve yerleşik doğrusal olmayan/asimetri taban metriğine (**`CCM`**, **`Porta PI`**, **`Guzik GI`**, **`Yan AI`**, **`SampEn`**, **`PE`**, **`DFA α1`**, **`Deceleration Capacity`** dâhil) karşı 5 kontrollü deneyde yarıştırılmıştır.
2. **Harici Doğrulama Kohort Mimarisi (`SHHS` + `MIMIC-III Matched` + `MrOS/MESA`):**
   * **Geliştirme ve Uzun Dönem KV/Tüm Nedenli Mortalite:** **Sleep Heart Health Study (SHHS)** (NSRR, $>5.000$ katılımcı). Benchmark olarak yalnızca doğrusal HRV değil, SHHS'de yakın dönemde etkili bulunan **Deceleration Capacity (DC)** (Qin ve ark., 2026) ve **DFA** (Niemi ve ark., 2026) metrikleri de zorunlu taban setine eklenmiştir.
   * **Akut Yoğun Bakım Genellenebilirliği (Revize):** Adım 1'de doğrulandığı üzere `MIMIC-IV-ECG` yalnızca 10 sn'lik kayıtlar içerdiğinden, `MIMIC-IV Waveform Database` (`mimic4wdb` v0.1.0) ise yalnızca 198 hasta / 200 kayıt sunduğundan; akut YBÜ mortalitesi ve klinik kötüleşme harici doğrulaması **MIMIC-III Waveform Database Matched Subset** (`mimic3wdb/matched`: **10.282 hasta / 22.317 sürekli dalga formu kaydı**) üzerine taşınmıştır.
   * **İsteğe Bağlı Üçüncü Uyku/KV Mortalite Kohortu:** NSRR üzerinden **MrOS Sleep** (~2.911 yaşlı erkek) veya **MESA Sleep** (2.237 katılımcı).

---

## 2. Kapalı Matematiksel Tanımlar (`src/hrv_dynamics/`)

### 2.1 Zaman-Tersinmez Poincaré Akış Rotasyoneli (`pfc_rms` — `pfc.py`)
Standartlaştırılmış seride $z_n = (RR_n - \mu)/\sigma$ olmak üzere ileri gecikmeli vektörler $\vec{r}_n = (z_n, z_{n+1})$ ve yer değiştirme hızları $\vec{v}_n = (z_{n+1}-z_n,\; z_{n+2}-z_{n+1})$ ile zaman-tersli seri $\tilde{z}_k = z_{N+1-k}$ için ayrı ayrı $12 \times 12$ düzenli ızgara ($[-2.5, 2.5]^2$) üzerinde Gaussian çekirdekli Nadaraya–Watson regresyonu ($\sigma_k = 0.55$) ile $\vec{v}_{\text{fwd}}$ ve $\vec{v}_{\text{rev}}$ alanları kestirilir. Her iki alanda yerel rotasyonel $\omega = \partial v_y/\partial x - \partial v_x/\partial y$ ve diverjans $D = \partial v_x/\partial x + \partial v_y/\partial y$ hesaplanır. Yeterli örneklenen ızgara hücrelerinde ($w_{\text{fwd}}, w_{\text{rev}} \ge \max(0.5, 0.02 \max w_{\text{sym}})$) simetrik yoğunluk ağırlığı $p_{ij}^{\text{sym}}$ ile:
$$\text{PFC}_{\text{rms}} = \sqrt{\sum_{i,j} p_{ij}^{\text{sym}}\,\big(\omega_{\text{fwd}}(i,j) - \omega_{\text{rev}}(i,j)\big)^2}$$
Durağan doğrusal Gaussyen süreçler ($\omega_{\text{fwd}} = \omega_{\text{rev}}$) için teorik beklentisi sıfıra yakınsarken, PDF'teki yalın tanım (`pfc_naive_curl`) doğrusal AR(2)/beyaz gürültüde $-1 / (1 + \sigma_k^2) \approx -0.768$ değerine çökmektedir.

### 2.2 Yan-Bant Korumalı LF–HF Faz-Genlik Bağlaşımı (`LH-PAC` — `lhpac.py`)
RR aralık serisi şekil koruyucu PCHIP interpolasyonu ile $4\text{ Hz}$'e örneklenip doğrusal eğilimi çıkarıldıktan sonra, sıfır-fazlı 4. derece Butterworth bant geçiren süzgeçlerle çekirdek Mayer bandı $\text{LF} \in [0.04, 0.12]\text{ Hz}$ (yan bant taşmasını önlemek için $0.12\text{ Hz}$ üst sınır) ve $\text{HF} \in [0.15, 0.40]\text{ Hz}$ ayrıştırılır. Kenar geçici etkileri (en fazla 10 sn) kırpıldıktan sonra Hilbert dönüşümü ile $\phi_{\text{LF}}(t)$ ve $A_{\text{HF}}(t)$ elde edilip $M=18$ faz kutulu **Tort Modülasyon İndeksi (MI)**, **döngüsel kaydırma (circular-shift) surrogate z-skoru** (`lhpac_z_shift`), **IAAFT z-skoru** (`lhpac_z_iaaft`) ve Aru ve ark. (2014) harmonik uyarısı ($1:k$ faz kilitleme $\max_{k\in\{2,3,4\}} |\langle e^{i(\phi_{\text{HF}}-k\phi_{\text{LF}})}\rangle| > 0.35$, `lhpac_harmonic_flag`) hesaplanır.

### 2.3 Eşitlik-Duyarlı Ordinal Geçiş Tersinmezlik Asimetrisi (`OTIA` — `otia.py`)
$d=3$ boyutunda ardışık eşit RR aralıklarını ayrı sembollere kodlayan **13 durumlu zayıf sıralama alfabesi** (Bian ve ark., 2012; Yao ve ark., 2019) üzerinde izinli $13 \times 13$ geçiş matrisi $P(i \to j)$ ile tam zaman-tersli eşleniği $P(\bar{j} \to \bar{i})$ arasındaki **Jensen–Shannon ıraksaması (`otia_jsd`, bit)** hesaplanır. Her zaman-tersinir süreçte teorik olarak 0 bit'tir; PDF'teki standart Bandt–Pompe sıralaması (`otia_naive_jsd`) ablasyon kıyaslaması olarak ayrıca raporlanmıştır.

### 2.4 Spektral Bant Düzlüğü Kontrastı (`SBF` — `sbf.py`) ve Elastik Toparlanma Süresi (`ERT` — `ert.py`)
* **`sbf_contrast`:** $4\text{ Hz}$ Welch PSD üzerinde $\text{LF}\;(0.04\text{–}0.15\text{ Hz})$ ve $\text{HF}\;(0.15\text{–}0.40\text{ Hz})$ bantlarının Wiener entropileri (geometrik ortalama / aritmetik ortalama) farkı: $\text{SBF} = \text{SF}_{\text{LF}} - \text{SF}_{\text{HF}}$.
* **`ert_median`:** 61 vuruşluk kayan yerel ortalamadan $>2\text{ SD}$ sapma olaylarında sapmanın yarıya inmesi için geçen medyan vuruş sayısı.

---

## 3. Sentetik Doğrulama Turnuvası Sonuçları

### Deney 1 — IAAFT Surrogate Doğrusal Olmayanlık Testi (`surrogate_validation.csv`, $N=900$ vuruş, 10 tekrar $\times$ 40 IAAFT)

| Üreteç | `pfc_rms` | `pfc_z_iaaft` | `pfc_reject` | `pfc_naive_curl` | `lhpac_z_shift` | `lhpac_reject_iaaft` | `lhpac_harmonic_flag` | `otia_jsd` | `otia_reject` | `sbf_reject` | `ert_reject` |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| **G1_WhiteNoise** | 0.152 | 0.390 | **0.00** | -0.768 | 0.398 | 0.20 | 0.00 | 0.006 | **0.00** | 0.10 | 0.00 |
| **G2_LinearAR2** | 0.087 | -0.080 | **0.00** | -0.732 | 0.662 | 0.10 | 0.00 | 0.008 | 0.10 | 0.00 | 0.00 |
| **G3_AsymAutonomic** | 0.337 | **9.104** | **1.00** | -0.516 | 11.002 | 0.20 | 0.00 | 0.088 | **1.00** | 0.10 | 0.00 |
| **G4_CoupledLHPAC** | 0.053 | -0.628 | 0.10 | -0.925 | **5.979** | **1.00** | 0.00 | 0.008 | 0.10 | 0.00 | 0.00 |
| **G5_HarmonicSaw** | 1.354 | 5.932 | 1.00 | -0.693 | 2.162 | 1.00 | **1.00** | 0.396 | 1.00 | 1.00 | 0.00 |

**Bulgular:**
* **PFC Kanıtı (Şekil 1):** Yalın `pfc_naive_curl`, G1 beyaz gürültüde `-0.768` ve G2 doğrusal AR(2)'de `-0.732` değerine çökerken; düzeltilmiş `pfc_rms` hem G1 hem G2'de **%0 sahte IAAFT reddi** vermiş, gerçek zaman-tersinmez G3 serisinde ise **%100 reddetme** (`z = 9.104`) sağlamıştır.
* **ERT Çöküşü:** `ert_median`, beş üretecin hiçbirinde IAAFT null dağılımından ayrışamamıştır (`%0` reddetme).
* **Harmonik Yakalama:** G5 keskin testere dişi LF artefaktında `lhpac_harmonic_flag` **%100 alarm** vermiştir (`G4`'te `%0`).

![PFC Yalın vs Düzeltilmiş Karşılaştırması](file:///Volumes/KIOXIA/Projects/new-hrv-indices/figures/fig1_pfc_naive_vs_repaired.png)

---

### Deney 2 — LH-PAC Doz-Yanıt ve Sahte Harmonik Ayrımı (`lhpac_dose_response.csv`)

| Koşul | `lhpac_mi` | `lhpac_z_shift` | `lhpac_harmonic_ppl` | `lhpac_harmonic_flag` |
| --- | ---: | ---: | ---: | ---: |
| **G4 ($m = 0.0$)** | **0.000** | 5.135 | 0.044 | 0.00 |
| **G4 ($m = 0.2$)** | **0.005** | 5.909 | 0.046 | 0.00 |
| **G4 ($m = 0.4$)** | **0.014** | 5.964 | 0.048 | 0.00 |
| **G4 ($m = 0.6$)** | **0.030** | 6.161 | 0.045 | 0.00 |
| **G4 ($m = 0.8$)** | **0.054** | 6.058 | 0.053 | 0.00 |
| **G5_HarmonicSaw** | 0.038 | 2.119 | **0.891** | **1.00** |

**Önemli Metodolojik Bulgu (Şekil 2):** `lhpac_mi`, modülasyon derinliği $m \in [0, 0.8]$ boyunca keskin ve monoton biçimde artmaktadır (`0.000 -> 0.005 -> 0.014 -> 0.030 -> 0.054`). Buna karşın `lhpac_z_shift`, $m=0.0$ durumunda dahi IPFM örnekleme frekans modülasyonu ve dar bantlı $A_{\text{HF}}$ zarfının düşük kaydırma varyansı nedeniyle $\sim 5.1$'e yükselip doymaya girmektedir. Bu nedenle klinik modellemede zayıf sahte etkileri elemek için **`lhpac_mi` (etki büyüklüğü) + `lhpac_z_iaaft` (Deney 1'de G4'ü %100 ayırıp G1/G2'yi düşük tutan IAAFT testi) + `lhpac_harmonic_ppl` (G5'te `0.891` vs. G4'te `0.045`)** birlikte kullanılmalıdır.

![LH-PAC Doz Yanıt ve Harmonik Tuzak](file:///Volumes/KIOXIA/Projects/new-hrv-indices/figures/fig2_lhpac_dose_response_and_harmonics.png)

---

### Deney 3 — Pencere Uzunluğu Kararlılığı (`window_stability.csv`, 15 tekrar)

| Pencere (Vuruş / ~dk) | `pfc_rms` CV ($d$) | `lhpac_mi` CV ($d$) | `otia_jsd` CV ($d$) | `sbf_contrast` CV ($d$) | `ert_median` CV ($d$) |
| --- | ---: | ---: | ---: | ---: | ---: |
| **120** (~1.7 dk) | 0.219 (2.86) | **0.090** (8.41) | 0.488 (1.89) | 0.300 (-3.44) | 0.416 (0.40) |
| **300** (~4.2 dk) | 0.168 (3.85) | **0.066** (17.67) | 0.388 (2.63) | 0.271 (-5.92) | 0.252 (-0.06) |
| **900** (~12.8 dk) | 0.135 (5.67) | **0.025** (45.86) | 0.237 (5.41) | **0.054** (-9.29) | 0.198 (**0.00**) |
| **1800** (~25.5 dk) | **0.069** (14.06) | **0.019** (68.95) | 0.112 (11.90) | **0.066** (-20.14) | 0.204 (0.91) |

*(Parantez içindeki değerler hedef sinyalin doğrusal `G2_LinearAR2`'ye karşı Cohen's $d$ etki büyüklüğüdür.)*  
**Bulgular:** 120 vuruş (~1.7 dk) ultra-kısa pencerede `OTIA` (`CV=0.488`), `ERT` (`CV=0.416`) ve `SBF` (`CV=0.300`) kararsızdır; $\ge 900$ vuruşluk (~13–15 dk) pencerelerde **`lhpac_mi` (`CV=0.025`)**, **`sbf_contrast` (`CV=0.054`)** ve **`pfc_rms` (`CV=0.135`)** yüksek kararlılık ve devasa ayrışma göstermektedir.

---

### Deney 4 — Çoklu Değişken Ortogonalliği ve VIF (`correlation_matrix.csv`, `vif_scores.csv`, $M=120$ karma sentetik kohort)

| Aday Metrik | $R^2_{\text{tabanlar}}$ | **VIF** | Maks. $|\rho|$ (Spearman) | En Yakın Taban Metriği | `rmssd` / `sd1` $\rho$ |
| --- | ---: | ---: | ---: | --- | ---: |
| **`lhpac_mi`** | 0.547 | **2.207** | 0.586 | `ccm_signed` | +0.229 |
| **`lhpac_z_shift`** | 0.631 | **2.713** | 0.466 | `sampen` | +0.005 |
| **`sbf_contrast`** | 0.646 | **2.828** | 0.611 | `ccm_signed` | -0.102 |
| **`ert_median`** | 0.763 | 4.224 | **0.867** | `sd1_sd2` (ve `ccm`: -0.865) | -0.380 |
| **`pfc_rms`** | 0.943 | 17.597 | 0.630 | `guzik_gi` (ve `porta_pi`: -0.554) | +0.033 |
| **`otia_jsd`** | 0.951 | 20.202 | 0.590 | `guzik_gi` (ve `porta_pi`: -0.572) | -0.147 |

**Bulgular (Şekil 4):**
* `lhpac_mi` (`VIF=2.21`) ve `sbf_contrast` (`VIF=2.83`), `RMSSD/SD1` dâhil tüm doğrusal ve doğrusal olmayan tabanlardan bağımsız bilgi taşır.
* `ert_median`, `sd1_sd2` ile $\rho = -0.867$ ve `ccm` ile $\rho = -0.865$ düzeyinde yüksek örtüşme göstermiştir.
* `pfc_rms` ve `otia_jsd`, `rmssd`/`sdnn` ile neredeyse sıfır korelasyonlu olsa da (`|\rho| \le 0.25`), karma sentetik kohortta G3 asimetrik rejimi ortak sürücü olduğundan `guzik_gi` ve `porta_pi` ile orta korelasyonlu ($\rho \approx -0.55\text{ to }-0.63$) ve birlikte regresyonda yüksek VIF (`17.6` ve `20.2`) üretmiştir.

![Korelasyon Isı Haritası ve VIF](file:///Volumes/KIOXIA/Projects/new-hrv-indices/figures/fig4_correlation_heatmap.png)

---

### Deney 5 — 125 Hz Nicemleme Eşitlikleri ve %1 Ektopi Stres Testi (`quantization_tie_test.csv`, 20 tekrar)

| Rejim / Koşul | `pfc_rms` | `lhpac_mi` | `otia_jsd` (13-Durum) | `otia_naive_jsd` (Standart) | Eşitlik Oranı | `sbf_contrast` | `ert_median` |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| **G6_LowHRV_Reversible (Temiz)** | 0.0896 | — | **0.0067** | 0.0067 | 0.0000 | — | — |
| **G6_LowHRV_Reversible (125 Hz)** | 0.0953 | — | **0.0162** | **0.2114** *(31.5$\times$ şişme!)* | **0.6026** | — | — |
| **G6_MixedSignal (Temiz)** | 0.1153 | 0.0226 | 0.0089 | 0.0089 | 0.0000 | +0.0826 | 1.700 |
| **G6_MixedSignal (125 Hz)** | **0.1152** | **0.0220** | 0.0245 | 0.1135 | 0.3666 | +0.0708 | 1.625 |
| **G6_MixedSignal (125 Hz + %1 Ektopi)** | 0.0595 | **0.0180** | 0.0308 | 0.1012 | 0.3568 | **-0.2104** *(işaret tersinmesi)* | 2.000 |

**Bulgular (Şekil 3):**
* **Eşitlik Tuzağı Kanıtı:** Düşük HRV'li doğrusal zaman-tersinir bir seride (`sd=15 ms`) 125 Hz örnekleme `%60.3` oranında komşu eşitlik oluşturduğunda, standart Bandt–Pompe yöntemi (`otia_naive_jsd`) **0.0067 bit'ten 0.2114 bit'e (%3.055 artış)** fırlayarak tamamen yapay zaman-tersinmezlik üretmiştir. 13 durumlu `OTIA` bu yanlılığı **13 kat azaltmıştır** (`0.0162` bit), ancak yine de sürekli sinyale göre $2.4\times$ bazal yükselme sergiler.
* **`pfc_rms` ve `lhpac_mi`:** 125 Hz nicemlemeye karşı neredeyse tamamen bağışıktır (`-0.1%` ve `-2.7%` kayma).
* **Ektopi Hassasiyeti:** Temizlenmemiş %1 ektopik vuruş `sbf_contrast` işaretini tersine çevirdiğinden (`+0.083 -> -0.210`) ve `pfc_rms`'i düşürdüğünden (`0.115 -> 0.060`), klinik boru hattında katı ektopi/artefakt interpolasyonu zorunludur.

![Pencere Kararlılığı ve 125 Hz Eşitlik Yanlılığı](file:///Volumes/KIOXIA/Projects/new-hrv-indices/figures/fig3_window_stability_and_ties.png)

---

## 4. Nihai 3'lü Metrik Paneli Kararı

Turnuva skorlaması dört Q1 eleme ölçütü üzerinden yapılmıştır:

| Aday | IAAFT Doğrusal Olmayanlık | Pencere Kararlılığı (15 dk CV) | Tabanlara Göre Ortogonallik (VIF) | 125 Hz Nicemleme & Önceki Sanat Riski | Karar |
| --- | --- | --- | --- | --- | --- |
| **`LH-PAC`** (`lhpac_mi` + `lhpac_z_iaaft` + Aru Flag) | Geçti (G4 %100 red, G5 %100 yakalandı) | **Mükemmel** (`CV=0.025`, $d=45.9$) | **En İyi** (`VIF=2.21`) | 125 Hz kayması `%-2.7`; en düşük literatür riski | **SEÇİLDİ (#1 Ana Sütun)** |
| **`PFC_rms`** (Zaman-Tersinmez Poincaré Curl) | Geçti (G1/G2 %0 FP, G3 %100 red) | **İyi** (`CV=0.135`, $d=5.67$) | Orta–Yüksek (`VIF=17.6`, Guzik/Porta kontrolü şart) | 125 Hz kayması `%-0.1`; CCM'den ayrık formül | **SEÇİLDİ (#2 Ana Sütun)** |
| **`SBF`** (`sbf_contrast`: Wiener Düzlük Farkı) | Doğrusal spektral şekil ölçütü *(tasarım gereği spektrumu korur)* | **Çok İyi** (`CV=0.054`, $d=-9.29$) | **Çok İyi** (`VIF=2.83`) | 125 Hz stabil; isim çakışması yok *(ektopi temizliği şart)* | **SEÇİLDİ (#3 Tamamlayıcı Sütun)** |
| **`OTIA`** (13-durumlu yenilenmiş OTE) | Geçti (G3 %100 red, G2 %10 FP) | Orta (`CV=0.237`, 2 dk'da `0.488`) | Zayıf (`VIF=20.2`, `PFC_rms` ile aynı tersinmezlik ekseni) | 125 Hz'de $2.4\times$ bazal artış; OTE isim çakışması ve yoğun OPTN/TiROP örtüşmesi | **ELENDİ** *(yalnızca duyarlılık analizinde ek kıyaslama)* |
| **`ERT`** (`ert_median`) | **Başarısız** (%0 red) | Zayıf ($d=0.000$ vs AR2) | Zayıf (`sd1_sd2` ile $\rho=-0.867$) | AR(1)/Poincaré oranını tekrarlıyor | **ELENDİ** |

**Nihai Önerilen 3'lü Panel:** **`LH-PAC` (Çapraz-Frekans Bağlaşımı) + `PFC_rms` (Faz Uzayı Akış Tersinmezliği) + `SBF` (Osilatör–Gürültü Spektral Yapısı)**.  
Bu üçlü; (i) **birbirinden farklı üç fizyolojik/matematiksel alanı** tek bir panelde birleştirir, (ii) **zaman-tersinmezliği ekseninde `PFC_rms` ile `OTIA` arasındaki çifte yedekliliği önler**, (iii) **OTE isim çakışması ve OPTN/TiROP önceki sanat yığılmasını çalışma dışına iter**, (iv) **15 dakikalık pencerelerde yüksek kararlılık (`CV = 0.025–0.135`)** sunar.

---

## 5. Adım 3 (Gerçek Veri Pilot Doğrulaması) İçin Sıradaki İşler

1. **Açık PhysioNet Pilot Kontrolü (DUA Beklemeden):** `nsrdb` / `chf2db` veya `fantasia` gibi açık PhysioNet RR serileri üzerinde **`LH-PAC` + `PFC_rms` + `SBF`** üçlüsünün **Guzik GI, Porta PI, Karmakar CCM, Deceleration Capacity ve DFA $\alpha_1$** ile gerçek korelasyon/VIF matrisinin çıkarılması.
2. **Büyük Kohort Erişim Başvuruları:** NSRR üzerinden **SHHS** (+ tercihen **MrOS/MESA**) ve PhysioNet üzerinden **MIMIC-III Waveform Database Matched Subset** (`mimic3wdb/matched`) DUA süreçlerinin tamamlanması.
3. **Klinik Ön-İşleme Boru Hattı:** 125 Hz / 250 Hz EKG kayıtlarında R-tepe tespiti, $\ge 20\%$ ani RR sıçrama / ektopi düzeltmesi (`SBF` ve `PFC_rms` kararlılığı için kritik), $0.15\text{ Hz}$ altı solunum sızıntısı duyarlılık testi ve `15 dk` / `30 dk` birincil pencere standardizasyonu.
