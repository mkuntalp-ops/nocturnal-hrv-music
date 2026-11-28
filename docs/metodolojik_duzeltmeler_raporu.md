# Adım 5 Raporu: Metodolojik Düzeltmeler, Önceki Raporlar İçin Düzeltme Notları ve Taslak Analiz Protokolü

**Tarih:** 23 Kasım 2026
**Hazırlayan:** Claude (devralma incelemesinin ardından, araştırmacının "Metodolojik düzeltmeler" talebiyle)
**Değişiklik öncesi yedek:** `archive/pre_methodfix_20261123/` (src, scripts, tests, docs, pyproject.toml)
**Kapsam dışı:** Gerçek PhysioNet analizleri yeniden çalıştırılmadı. Aynı verinin tekrar kullanılması seçim yanlılığını artıracağı için bilinçli olarak yapılmadı. SHHS/MIMIC verisine erişim yok.

---

## 1. Özet

| # | Sorun | Yapılan | Durum |
|---|---|---|---|
| 1 | `lhpac_z_shift`, sentetik G4'te bağlaşım yokken (m=0) z≈5 veriyor | Teşhis edildi (§2). HR-serisi kolu ve `lhpac_mi_debiased` eklendi | Kod + test tamam; birincil öznitelik kararı araştırmacıda |
| 2 | SHHS'de C-indeksi, sansürü yok sayan lojistik olasılıklardan hesaplanıyordu | Ridge-Cox iç içe CV (`survival.py`) yazıldı ve `time_col` verildiğinde zorunlu hale getirildi | Kod + test tamam |
| 3 | Durağan pencere seçimi en yavaş kalp hızına göre yapılıyordu (grup farkını seçime sızdırır) | Varsayılan sıralama "en düşük sürüklenme" oldu; eski kural yalnız `rank_by="slowest_hr"` ile | Kod + test tamam |
| 4 | Panel, gecikme ve pencere görünümü aynı PhysioNet verisinde seçilip değerlendirildi | Panel artık parametre (`proposed_features`, `--proposed-features`). Taslak protokol §5'te | Araştırmacı onayı bekliyor |
| 5 | Scriptlerde sabit `ROOT` yolu vardı | `Path(__file__).resolve().parents[1]` yapıldı | Tamam |
| 6 | SHHS'de metinsel kovaryatlar (ör. `sex = M/F`) modelde hataya yol açardı. Eksik zaman sütunu sessizce lojistik modele düşerdi | İkili metinsel kovaryatlar 0/1'e çevriliyor. Eksik kovaryat veya zaman sütunu artık hata veriyor | Tamam |

---

## 2. LH-PAC Sıfır Hipotezi Teşhisi (`scripts/run_lhpac_null_diagnostic.py` → `results/lhpac_null_diagnostic.csv`)

Her satır 200 tekrar ve 900 vuruştan oluşuyor; sabit tohumlar kullanıldı. "Red" ölçütü: döngüsel kaydırma testinde ampirik `lhpac_p_shift < 0.05`.

| Üreteç | Seri | Red oranı | z medyan | MI medyan | MI_debiased medyan |
|---|---|---:|---:|---:|---:|
| G1 beyaz gürültü | RR | 0.060 | −0.17 | 0.00058 | −0.00006 |
| G2 doğrusal AR(2) (vuruş alanında) | RR | 0.145 | 0.10 | 0.00059 | 0.00004 |
| G2 doğrusal AR(2) | **HR** | **0.605** | 2.59 | 0.00150 | 0.00092 |
| IPFM, LF ve HF bağımsız (bağlaşım yok) | RR | **1.000** | 6.63 | 0.00021 | 0.00018 |
| IPFM, bağlaşım yok | HR | 0.995 | 5.10 | 0.00002 | 0.00002 |
| IPFM, bağlaşım yok, genlik ×2 | RR | 1.000 | 6.90 | **0.00084** | 0.00071 |
| G4 m=0.0 | RR | **0.965** | 4.61 | 0.00022 | 0.00018 |
| G4 m=0.0 | HR | 0.195 | 0.40 | 0.00002 | 0.00000 |
| G4 m=0.2 / 0.4 / 0.8 | RR | 1.000 | 5.79 / 5.86 / 6.08 | 0.0046 / 0.0148 / 0.0538 | 0.0039 / 0.0126 / 0.0465 |
| G4 m=0.2 / 0.4 / 0.8 | HR | 1.000 | 5.69 / 5.83 / 6.04 | 0.0025 / 0.0109 / 0.0477 | 0.0022 / 0.0094 / 0.0412 |

**Bulgular:**

1. **Kendi devralma notumu düzeltiyorum.** Daha önce sorunu "sıfır dağılımı kalibre değil" diye tanımlamıştım; bu tam doğru değil. Doğrusal Gauss sürecinin kendi alanında test aşağı yukarı nominal düzeyde çalışıyor (beyaz gürültüde %6). AR(2)'de hafif anti-konservatif (%14.5). G4'te m=0'da çıkan z≈5 ise gerçek bir doğrusal olmama etkisinden geliyor: IPFM modelinde HR sürücüye doğrusal bağlı. Bu yüzden RR = 1/HR dönüşümü LF×HF çapraz terimleri, yani küçük ama "anlamlı" bir PAC üretiyor.
2. **Bu yapay etki hangi alanda doğrusal üretim varsayıldığına bağlı.** RR alanında üretilen AR(2), HR'ye çevrilince aynı yapay etkiyi ters yönde gösteriyor (red %60). Hangi alanın fizyolojik olarak "doğrusal" olduğu veriden bilinemez. HR kolu bu nedenle bir düzeltme değil, **duyarlılık kolu** olarak eklendi.
3. **Yapay MI, HRV genliğinin karesiyle ölçekleniyor** (genlik ×2 → MI ×4). Gerçek veride `lhpac_mi` medyanı yaklaşık 0.001 (NSR 0.0013, CHF 0.0010). Bu, yapay etkiyle aynı büyüklük mertebesinde. **Dolayısıyla PhysioNet'te görülen LH-PAC grup farklarının bir kısmı ya da tamamı, HRV genlik farkının bir yansıması olabilir.** Bu, pilot yorumunu doğrudan zayıflatıyor.
4. **`lhpac_z_shift` doz-yanıt bilgisi taşımıyor.** Değeri m=0.2–0.8 aralığında 5.7–6.1'de doyuyor; buna karşılık m=0'daki yapay etkide de ~5. Bu yüzden prognostik öznitelik olarak uygun değil. `lhpac_mi_debiased` ise dozla monoton artıyor.
5. IAAFT testi bu yapay etkiyi elemez, çünkü 1/x dönüşümünün etkisi RR serisinde gerçek bir doğrusal olmama olarak bulunuyor.

**Koddaki değişiklikler:**
- `compute_lhpac(..., series="rr"|"hr")` eklendi; varsayılan `"rr"` (geriye uyumluluk için).
- Yeni çıktı: `lhpac_mi_debiased`, yani MI eksi kaydırma vekillerinin ortalama MI'ı.
- `compute_all_metrics` artık şunları da üretiyor: `lhpac_hr_mi`, `lhpac_hr_mi_debiased`, `lhpac_hr_p_shift`, `lhpac_hr_z_shift`.

---

## 3. Sağkalım Değerlendirmesi (`src/hrv_dynamics/survival.py`)

- **Model:** Breslow bağ düzeltmeli kısmi olabilirlik ve L2 cezalı Cox modeli. Yalnızca NumPy/SciPy kullanıldı, yeni bağımlılık eklenmedi.
- **Ceza seçimi:** Her dış eğitim katının içinde, çapraz doğrulanmış kısmi log-olabilirlik ile (Verweij & van Houwelingen, 1993; bu kaynak bu oturumda ayrıca doğrulanmadı).
- **Sızıntı önleme:** İmputasyon ve standardizasyon yalnızca eğitim katında fit ediliyor.
- **Raporlanan ölçütler:**
  - `c_index_pooled`: birleştirilmiş katlar dışı (OOF) doğrusal öngörücüler; katlar arası ölçek farkından etkilenebilir.
  - `c_index_fold_mean`: kat içi C-indekslerinin ortalaması; ölçekten bağımsız.
  - Eşleştirilmiş bootstrap ile ΔC ve %95 GA. Model yeniden fit edilmediği için bu aralık model belirsizliğini içermez.
- **Doğrulama (bağımsız referans paket yok; R, lifelines ve statsmodels kurulu değil):**
  - Bağlı zamanlı veride log-olabilirlik, kaba kuvvet hesabıyla 1e-10 göreli toleransta eşleşti.
  - Analitik gradyan sayısal gradyanla eşleşti.
  - n=4000 simülasyonda β=(0.7, −0.4, 0) için tahmin (0.68, −0.38, −0.02) çıktı.
  - Bu kontroller bir öz-kontroldür; bağımsız bir yazılımla çapraz doğrulama değildir.
- `evaluate_cohort_hierarchy`: `time_col` verildiğinde Cox modeli kullanılıyor ve lojistik AUC raporlanmıyor. `time_col` verilmezse lojistik model, yalnızca sabit ufuklu ve takibi tam bir ikili sonlanım için geçerli.

---

## 4. Önceki Raporlar İçin Düzeltme Notları

Önceki raporlar tarihsel kayıt olarak değiştirilmeden bırakıldı. Düzeltmeler aşağıda.

1. **`iyilestirme_ve_kohort_hazirlik_raporu.md` §4, "Açıkça Kanıtlandı":** Gecikme 2, durağan pencere görünümü ve panel bileşenleri Adım 3'teki aynı PhysioNet bireyleri üzerinde seçildi ve yine aynı bireylerde değerlendirildi. Bildirilen ΔAUC +0.016 ("10/10 pozitif") ve +0.025 değerleri **seçim yanlılığı içeren keşif bulgularıdır, kanıt değildir**.
   - "10/10 pozitif" ifadesi aynı 80 bireyin tekrarlı bölmelerinden geliyor; birbirinden bağımsız 10 kanıt değil.
   - Yaşa göre düzeltilmiş durağan görünümde ΔAUC +0.006 (%60 pozitif). Tüm pencereler görünümündeki NSR vs CHF karşılaştırmasında panel AUC'yi düşürüyor.
2. **Aynı rapor, durağan pencere:** Pencereler en yavaş kalp hızına göre seçildi. Grupların ortanca RR değerleri farklı (CHF 696 ms, NSR 765 ms), bu da seçimin kendisini grup farkıyla ilişkili kılıyor.
3. **`physionet_pilot_raporu.md` §3 ve §6.1, "Z-skorlu LH-PAC ham MI'yı eziyor":** §2'deki bulgular nedeniyle `lhpac_z_shift` birincil öznitelik olarak savunulamaz. Ayrıca gözlenen LH-PAC farkları HRV genliğiyle karışık olabilir.
4. **`shhs_mimic3_veri_erisimi_ve_kullanim.md`:** C-indeksinin artık Cox modelinden hesaplandığı ve yeni CLI seçenekleri §6'da yer alıyor.

---

## 5. TASLAK Analiz Protokolü — ONAYLANMADI

> Bu bölüm bir öneridir. Araştırmacı onaylamadan SHHS veya MIMIC-III gerçek verisi analiz edilmemelidir. Onaylanan sürüm tarih ve kararla birlikte TASKS.md'ye kaydedilmelidir.

- **Durum:** PhysioNet pilot sonuçlarının tamamı *keşif* niteliğindedir. Doğrulayıcı (confirmatory) analiz için SHHS'e, panel ve kod donduktan sonra yalnızca bir kez bakılır.
- **Birincil sonlanım (öneri):** SHHS-1'den itibaren tüm nedenlere bağlı mortalite, takip süresiyle birlikte (Cox). Kardiyovasküler mortalite ikincil sonlanım. *Değişken adları NSRR sözlüğünden doğrulanmalı; şu an doğrulanmadı.*
- **Bağımsız birim:** Katılımcı. Pencereler katılımcı düzeyinde medyanla özetlenir.
- **Pencere:** 15 dk, N2/N3 saflığı ≥%80. REM görünümü duyarlılık analizi.
- **Önerilen panel (karar araştırmacıda):** `lhpac_mi_debiased` (RR) + `pfc_rms_multi` + `sf_lf`.
  - Duyarlılık: `lhpac_hr_mi_debiased`, `pfc_rms_lag2`, `sbf_contrast`, `otia_jsd`.
  - `lhpac_z_shift` yalnızca tanımlayıcı olarak raporlanır.
  - *Not:* `pfc_rms_multi` ve `sf_lf` da PhysioNet'te seçildi. Aynı veriye bakmadan önceden belirtilmiş bir alternatif olarak yalnızca `pfc_rms` (lag 1) da düşünülebilir.
- **Ek karıştırıcı kontrolü:** LH-PAC için M2'ye HRV genliği (ör. `sdnn`) zaten M0'da var. Ayrıca RR ve HR kollarının sonuçlarının aynı yönde çıkması raporlanır.
- **Model hiyerarşisi:** M0 (yaş, cinsiyet, BKİ, AHI, … + doğrusal HRV), M1 (+ CCM, Porta, Guzik, SampEn, DFA α1, DC), M2 (M0 + panel), M3 (M1 + panel).
- **Birincil karşılaştırma:** M3 ile M1 arasındaki ΔC (en güçlü taban). Bir birincil test; ikincil testler FDR ile raporlanır.
- **Değerlendirme:** 5 katlı iç içe ridge-Cox CV, `c_index_fold_mean` ve ΔC'nin %95 GA'sı. Bootstrap'in model yeniden fit belirsizliğini içermediği belirtilir.
- **Önceden belirtilmesi gereken açık kararlar:** kovaryat listesi, beta-bloker ve aritmi dışlama kuralları, minimum temiz pencere sayısı, eksik veri yaklaşımı (şu an medyan imputasyonu), klinik anlamlılık eşiği.

---

## 6. Kullanım Değişiklikleri

```bash
# SHHS: Cox (varsayılan --time-col time_to_event); panel açıkça verilebilir
.venv/bin/python scripts/run_shhs_cohort.py --manifest <manifest.csv> --out-dir results/shhs_n2n3 \
  --proposed-features lhpac_mi_debiased,pfc_rms_multi,sf_lf
# MIMIC-III: durağan pencere sıralaması varsayılan olarak sürüklenme; eski kural: --quiescent-rank-by slowest_hr
.venv/bin/python scripts/run_mimic3_cohort.py --manifest <manifest.csv> --quiescent-rank-by drift
# LH-PAC sıfır hipotezi teşhisi
.venv/bin/python scripts/run_lhpac_null_diagnostic.py
```

- Varsayılanlar korundu: `compute_lhpac(series="rr")`, `proposed_features=None` (eski Adım 4 paneli) ve `run_refinement_ablation.py` içindeki açık `rank_by="slowest_hr"`. Böylece eski sonuçlar aynı kodla yeniden üretilebilir. Bu yeniden üretim **bu oturumda çalıştırılmadı**.
- `compute_all_metrics` artık dört ek `lhpac_hr_*` sütunu üretiyor.

## 7. Doğrulama Kaydı

- `.venv/bin/pytest -q -W error::FutureWarning` → **20/20 PASSED**: 13 eski test ve `tests/test_methodological_fixes.py` içindeki 7 yeni test.
- `run_shhs_cohort.py --dry-run` ve `run_mimic3_cohort.py --dry-run` → 20/20 sentetik birey için hatasız çalıştı. Bu sayılar yalnızca boru hattının çalıştığını gösterir; bilimsel bir anlamı yoktur.
- `run_lhpac_null_diagnostic.py` → `results/lhpac_null_diagnostic.csv`. Aynı tohumlarla çalışan geçici bir kopyayla birebir aynı sonucu verdi.
- **NOT_RUN:** PhysioNet pilot ve ablasyon scriptlerinin yeniden çalıştırılması; şekillerin yeniden üretilmesi; Cox modelinin bağımsız bir yazılımla çapraz doğrulanması.

---

# Ek (23 Kasım 2026, aynı gün): Panel Kararı

Araştırmacı kararı: "önerdiğin yolla devam et". Bu yol şu dört adımdan oluşuyordu:
1. Alan-bağımsız LH-PAC tanımını sentetik testlerle sınamak.
2. PFC için `pfc_rms_multi` kullanmak ve PhysioNet kökenini açıkça bildirmek.
3. Spektral bileşeni öncelik taramasından sonra kesinleştirmek.
4. Birincil test olarak panel düzeyinde ΔC kullanmak.

Önceden belirlenen geri dönüş kuralları:
- LH-PAC sentetik testte başarısız olursa ikincil analize alınır.
- Spektral bileşen için önceki çalışma bulunursa, bileşen M1 tabanına taşınır.

## 8. Alan-Bağımsız LH-PAC: Sentetik Doğrulama (`scripts/run_lhpac_robust_validation.py`)

- **Tanım:**
  - `lhpac_robust_mi` = min(RR serisindeki yanlılığı düzeltilmiş MI, HR serisindeki yanlılığı düzeltilmiş MI).
  - `lhpac_robust_p` = iki ampirik p-değerinin büyüğü (kesişim-birleşim testi).
  - Fonksiyon: `compute_lhpac_robust`.
- **Koşullar:** 1050 vuruş (yaklaşık 15 dk), koşul başına 200 tekrar. Yalnızca sentetik veri kullanıldı.
- **Ölçütlerin önceden sabitlenmesi:** Yedi ölçüt, scriptin docstring'ine ilk çalıştırmadan önce yazıldı ve sonuç görüldükten sonra değiştirilmedi.
- **Çıktılar:** `results/lhpac_robust_validation{,_summary,_criteria}.csv`

| Ölçüt | Sonuç | Ayrıntı |
|---|---|---|
| C1 Tip-I hata ≤ 0.075 (tüm sıfır senaryolarında) | **BAŞARISIZ** | Bağlaşımsız IPFM'de red oranı 0.97; genlik ×2'de 1.00; ×3'te 1.00 |
| C2 Güç ≥ 0.80 (m=0.4, iki alan) | GEÇTİ | 1.00 / 1.00 |
| C3 Doz-yanıt | GEÇTİ | Her iki alanda monoton; ρ = 0.968 |
| C4 Sıfır etkisi ≤ m=0.2 etkisinin %10'u | **BAŞARISIZ** | Genlik ×3'te 0.000091; eşik 0.000073 |
| C5 Genlik karıştırıcısı \|ρ\| ≤ 0.20 | **BAŞARISIZ** | ρ(robust_mi, SDNN) = 0.908; yalnızca RR için 0.934 |
| C6 Değişkenlik katsayısı (CV) ≤ 0.30 | GEÇTİ | 0.057 / 0.095 |
| C7 125 Hz nicemleme | **BAŞARISIZ** | Bağlaşımsız IPFM'de tip-I 0.61; büyüklük değişimi ≤ %0.4 (bu kısım geçti) |

**Yorum:**
- HR serisi, RR=1/HR yapay etkisini yaklaşık 10 kat azaltıyor (bağlaşımsız IPFM'de MI 0.00012'den 0.00001'e iniyor), ama sıfırlamıyor. Kalan küçük bağlaşım, büyük olasılıkla atım zamanlarında örneklemeden (IPFM'nin düzensiz örnekleme etkisi) kaynaklanıyor. Bu yorum ayrıca test edilmedi.
- 15 dakikalık pencerede kaydırma testi bu küçük etkiyi de "anlamlı" buluyor.
- Etki büyüklüğü sıfır senaryolarında küçük (≤ 9·10⁻⁵), fakat HRV genliğiyle güçlü biçimde ölçekleniyor (C5).
- **Karar (önceden belirlenen kurala göre):** LH-PAC birincil panelden çıkarıldı. `lhpac_robust_mi` yalnızca ikincil/keşif analizlerinde raporlanacak.
- Olası bir sonraki iyileştirme, IPFM'yi tersine çeviren bir gösterim (ör. "heart timing" sinyali) olabilir. Bu bir öneridir; yapılmadı ve kaynağı doğrulanmadı.
- **Ek bulgu:** Yalnızca RR serisi için kaydırma testi, doğrusal AR(2) ve RR alanında üretilmiş bağlaşımsız sıfır senaryolarında anti-konservatif çıktı (%10–14).

## 9. Spektral Bileşen Öncelik Taraması

- **Kullanılan kaynaklar:** Consensus araması (iki sorgu) ve PubMed araması.
- **Kullanılamayan kaynak:** scite aracı abonelik gerektirdiği için kullanılamadı.
- **Kapsam:** Bu tarama sistematik değildir; amaç, önceki bir çalışmanın var olup olmadığını görmekti.

| Çalışma | Doğrulama | İçerik | SBF ile ilişkisi |
|---|---|---|---|
| Shao S, Wang T, Song C, ve ark. *Obstructive Sleep Apnea Recognition Based on Multi-Bands Spectral Entropy Analysis of Short-Time Heart Rate Variability.* Entropy 2019;21(8). doi:10.3390/e21080812 (PMID 33267526) | PubMed kaydı ve özet okundu | HRV güç spektrumunun alt bantlarında Shannon entropisi ve bantlar arası ilişkilerden elde edilen sekiz indeks | Bant bazlı spektral şekil/entropi; aynı aile |
| Martynenko A.V. ve ark. *Entropy of frequency domain of heart rate variability.* J. V.N. Karazin Kharkiv National University, Series Medicine, 2022 | Yalnızca Consensus kaydı ve özeti; DOI doğrulanmadı | LF ve HF bantlarının ayrı entropisi (eLF, eHF) ve eLF/eHF oranı; NSR, KKY ve AF | `sbf_contrast` ve `sf_lf` ile neredeyse aynı fikir; Wiener entropisi yerine Shannon entropisi kullanılmış |
| Wessel N ve ark. *Entropy Measures in Heart Rate Variability Data.* Lecture Notes in Computer Science, 2000 | Yalnızca Consensus kaydı ve özeti; DOI doğrulanmadı | Normalleştirilmiş periodogramdan spektral entropi; kalp yetmezliğinde risk değerlendirmesi | Tüm bant için spektral entropi; daha eski kök |

**Karar (önceden belirlenen kurala göre):** `sf_lf` yeni bir metrik olarak sunulmayacak, yerleşik taban metriği olarak M1'e eklenecek. `sbf_contrast` analizden çıkarıldı. Doğrulanmamış iki kaynak, makale kaynakçasına girmeden önce DOI düzeyinde doğrulanmalıdır.

## 10. Analiz Protokolü v1 (§5'teki taslağın yerini alır; §5 tarihsel kayıt olarak duruyor)

Kodda: `PANELS["protocol_v1"]`. Scriptlerde varsayılan `--panel protocol_v1`.

- **Doğrulayıcı (birincil) yeni metrik:** yalnızca `pfc_rms_multi` (gecikme 1 ve 2'nin ortalaması). Bu seçim PhysioNet geliştirme verisinden bilgi alınarak yapıldı ve makalede açıkça bildirilmeli.
- **Model hiyerarşisi:**
  - M0: klinik kovaryatlar + doğrusal HRV.
  - M1: M0 + CCM, Porta, Guzik, SampEn, DFA α1, DC ve **`sf_lf`**.
  - M2: M0 + `pfc_rms_multi`.
  - M3: M1 + `pfc_rms_multi`.
- **Birincil test:** M3 ile M1 arasındaki ΔC (tek bir test). Panel tek metriğe indiği için panel düzeyindeki test ile metrik başına test artık aynı şey.
- **İkincil ve keşif analizleri (FDR ile raporlanır):**
  - M2 ile M0 karşılaştırması.
  - `M2_Sensitivity` = M0 + `pfc_rms_multi` + `lhpac_robust_mi`.
  - Tek gecikmeli `pfc_rms`.
  - REM penceresi.
- **Yeni-metrik iddiasının kapsamı:** Bu protokol altında makalenin doğrulayıcı yenilik iddiası yalnızca PFC'ye dayanır. LH-PAC ile ilgili bulgular, yöntemsel bir bulgu (RR=1/HR yapay etkisi) ve keşif analizi olarak sunulabilir.
- **Hâlâ açık olan ve SHHS verisine bakmadan karara bağlanması gereken konular:**
  - SHHS sonlanım ve kovaryat değişken adları (NSRR veri sözlüğü).
  - Kovaryat listesi.
  - Beta-bloker ve aritmi dışlama kuralları.
  - Minimum temiz pencere sayısı.
  - Eksik veri yaklaşımı.
  - Klinik anlamlılık eşiği.
- **Durum:** Panel ve model hiyerarşisi önceden belirlenen kurallarla sabitlendi. Protokolün kalan maddeleri araştırmacı onayı bekliyor. Protokol bütünüyle onaylanmadan SHHS çalıştırılmamalıdır.

## 11. Doğrulama Kaydı (Ek)

- `pytest -q -W error::FutureWarning` → **22/22 PASSED**.
- SHHS ve MIMIC-III dry-run'ları `--panel protocol_v1` ile hatasız çalıştı; veriler sentetik.
- `run_lhpac_robust_validation.py` ~31 saniyede çalıştı; sonuçları yukarıda.
- **NOT_RUN:**
  - Gerçek veri analizi yapılmadı.
  - scite ile kaynak doğrulaması yapılamadı; Martynenko 2022 ve Wessel 2000 doğrulanmadı.

---

## 12. Protokol v1: Açık Maddelerin Kararları (23 Kasım 2026)

**Karar kaydı:** Araştırmacı, aşağıdaki dört maddede önerilen seçeneği oturum içi soru formuyla onayladı. Bu onay yalnızca protokolün içeriğini kapsar; SHHS verisinin indirilmesi veya analizin çalıştırılması için ayrıca izin gerekir.

| Madde | Karar |
|---|---|
| Kovaryatlar (M0) | Tam düzeltme: `age_s1`, kadın (`gender` = 2), `bmi_s1`, `ahi_a0h3a`, sigara (`smokstat_s1` → şu an içen / bırakmış; hiç içmemiş referans), `htnderv_s1`, `parrptdiab`, önceki KVH (`prev_mi`, `prev_chf` veya `prev_stk` > 0), beta-bloker (`beta1` veya `betad1`) |
| Dışlama | `afibprevalent` = 1 olanlar dışlanır. Beta-bloker kullananlar analizde kalır ve kovaryatla düzeltilir. Duyarlılık analizi: beta-bloker kullananlar dışlanarak model tekrarlanır |
| Pencere ve eksik veri | En az 2 temiz N2/N3 penceresi (15 dk, saflık ≥ %80) gerekir; durağan pencere yedeğine geçilmez. Sonlanım, kovaryat veya HRV verisi eksik olanlar analiz dışı kalır (tam vaka analizi). Bu yüzden veri kaybı %5'i aşarsa çoklu imputasyon duyarlılık analizi yapılır |
| Başarı ölçütü | İstatistiksel başarı: M3 ile M1 arasındaki ΔC için %95 GA alt sınırı > 0. Klinik anlamlılık ayrıca raporlanır: nokta tahmini ΔC ≥ 0.01 |

**Sonlanım:** Tüm nedenlere bağlı ölüm.
- Olay = 1 − `vital`. NSRR sözlüğünde `vital` için 0 = ölü, 1 = sağ; bu kodlama ters çevrilmelidir.
- Süre = `censdate`: SHHS1 uyku çalışmasından son temasa veya ölüme kadar geçen gün.
- NSRR sözlüğündeki değerler: CVD Outcomes veri setinde 5.802 kişi, 1.305 ölüm, `censdate` medyanı 4.311 gün.
- İkincil sonlanım `cvd_death` (359 evet, 760 bilinmiyor). Bilinmeyen sayısı yüksek olduğundan yalnızca ikincil analizde kullanılacak; bu sonlanım için analiz kuralları henüz belirlenmedi. *(24 Kasım 2026: kurallar ekte tanımlandı ve araştırmacı tarafından onaylandı: `docs/shhs_protokol_v1_ek1_cvd_death.md`.)*

**Değişken doğrulaması:**
- 23 Kasım 2026'da tarayıcıyla genel NSRR sözlük sayfaları okundu: `vital`, `censdate`, `cvd_death`, `age_s1`, `gender`, `bmi_s1`, `ahi_a0h3a`, `smokstat_s1`, `beta1`, değişken aramasında `betad1`, `prev_*`, `afibprevalent`, `htnderv_s1` ve `parrptdiab`.
- `htnderv_s1`, `parrptdiab` ve `afibprevalent` için 0/1 kodlaması varsayıldı. Kod, beklenmeyen bir değer görürse hata verip duruyor.
- SHHS1 EKG örnekleme hızı sözlükten doğrulanamadı. Boru hattı bu hızı EDF başlığından okuduğu için analiz buna bağlı değil.

**Kod:**
- `src/hrv_dynamics/shhs_protocol.py`: `derive_shhs_analysis_table`, `apply_shhs_exclusions` (dışlama akış tablosu üretir) ve `assess_primary`.
- `scripts/run_shhs_cohort.py --manifest <...> --clinical-csv <NSRR ham klinik tablo>`: protokol v1'i çalıştırır.
  - Çıktılar: dışlama akışı, analiz tablosu, birincil karşılaştırma, beta-bloker duyarlılık analizi ve `shhs_primary_assessment.json`.
  - `--protocol-dry-run`: aynı akışı sentetik EDF/XML ve NSRR kodlamalı sentetik klinik tabloyla uçtan uca çalıştırır.

**Uygulanmamış madde:** Çoklu imputasyon duyarlılık analizi henüz kodlanmadı. Kod şimdilik yalnızca gerekip gerekmediğini (`requires_mi_sensitivity`) işaretliyor. Bu bayrak gerçek veride açılırsa, imputasyon analizi sonuçlara bakılmadan önce yazılmalı.

**Doğrulama:**
- `pytest` → 26/26 geçti (yeni `tests/test_shhs_protocol.py` içindeki 4 test dahil).
- `--protocol-dry-run` hatasız çalıştı: 20 sentetik kişiden 1'i AF nedeniyle dışlandı, 19 kişi ve 10 olay kaldı.
- Sentetik sayıların bilimsel bir anlamı yoktur.
- Gerçek SHHS verisine erişim yok; hiçbir gerçek analiz çalıştırılmadı.

---

## 13. Çoklu İmputasyon Duyarlılık Analizi (§12'deki eksik madde kapatıldı)

Bu bölümün yöntemi SHHS verisi görülmeden yazıldı.

- **Ne zaman çalışır:** Tam vaka kuralı, uygunluk adımlarından geçen katılımcıların %5'inden fazlasını eliyorsa (`requires_mi_sensitivity`). Bu durumda `run_shhs_cohort.py` analizi kendiliğinden çalıştırır. Birincil sonuç her durumda tam vaka analizidir; imputasyon analizi yalnızca duyarlılık sonucu olarak raporlanır.
- **Veri:** AF dışlaması ve "en az 2 N2/N3 penceresi" adımlarından geçen katılımcılar. Sonlanımı veya takip süresi eksik olanlar imputasyona girmez, dışlanır.
- **Yöntem:**
  - Zincirleme denklemlerle imputasyon: `IterativeImputer(sample_posterior=True, max_iter=10)`, m = 20 imputasyon, her biri ayrı tohumla.
  - İmputasyon modeli her eğitim bölmesinde (iç ve dış) yalnızca o bölmenin verisiyle fit edilir.
  - **Sonlanım imputasyon modeline bilinçli olarak alınmadı.** Alınsaydı, test katındaki sonlanım bilgisi test katındaki öngörücülere sızabilirdi. Bunun bedeli var: imputasyon modeli sonlanımı içermediği için, eksik değişkenlerin etkisi sıfıra doğru çekilebilir. Bu bir sınırlılık olarak raporlanacak.
  - Dış katlar tüm imputasyonlarda aynı tutulur. Her imputasyonda ΔC ve eşleştirilmiş bootstrap standart hatası (500 tekrar) hesaplanır.
  - Sonuçlar Rubin kurallarıyla birleştirilir: t dağılımı, Rubin (1987) serbestlik derecesi ve eksik bilgi oranı raporlanır.
  - Bootstrap standart hatası model yeniden fit belirsizliğini içermez; birleştirilmiş GA bu nedenle biraz dar olabilir.
- **Kod:**
  - `survival.py`: `rubin_pool`, `evaluate_mi_sensitivity_cox`; `evaluate_nested_cv_cox` ve `select_alpha_cvpl` fonksiyonlarına `imputer="median"|"iterative"` seçeneği eklendi.
  - `cohorts.py`: `build_model_hierarchy`.
  - `shhs_protocol.py`: `exclusions_before_complete_case`.
  - Çıktılar: `shhs_mi_sensitivity_pooled.csv`, `shhs_mi_sensitivity_per_imputation.csv`.
- **Performans değişikliği:** Ceza seçiminde ön işleme (imputasyon + ölçekleme) artık her iç bölmede bir kez fit ediliyor, her ceza değeri için ayrı ayrı değil. Bu bölmeler arasındaki ayrımı değiştirmiyor; imputasyon sayısını 16'dan 4'e indiriyor. Rastgele imputasyonda her `transform` çağrısı yeni bir çekiliş yaptığı için, iç eğitim satırlarının imputasyonu artık tek ve tutarlı. Bu yüzden önceki sürümle aynı tohumda imputasyon sonuçları birebir aynı değil. Medyan imputasyonlu birincil analiz bu değişiklikten etkilenmiyor.
- **Süre tahmini (yalnızca sentetik kıyaslama):** n=4000 ve 25 öznitelikle bir imputasyondaki çapraz doğrulama yaklaşık 21 saniye sürdü (10 bootstrap tekrarıyla). 500 bootstrap tekrarıyla imputasyon başına yaklaşık 2 dakika, m=20 için yaklaşık 45 dakika bekleniyor. Bu, ölçülmüş değil, ekstrapole edilmiş bir tahmin.
- **Doğrulama:**
  - `pytest` → 28/28 geçti (yeni testler: Rubin birleştirmesi elle hesapla eşleşiyor; %20 rastgele eksiklik altında sinyal geri kazanılıyor).
  - `--protocol-dry-run`: kovaryatların yaklaşık %15'i eksik bırakıldı ve imputasyon dalı uçtan uca çalıştı (19 kişi, m=5, yaklaşık 58 saniye). Sentetik sayıların anlamı yok.
