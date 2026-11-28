# Protokol v3 — MUSIC'te OTIA doğrulayıcı analizi

**Durum:** Onaylandı ve donduruldu. Araştırmacı §11'deki dört kararı 25 Kasım 2026'da oturum içinde ("Onaylıyorum") onayladı. Bu onay protokolün içeriğini ve §10'daki kodlama ile sentetik testleri kapsar; gerçek veriyle çalıştırma ayrı onay gerektirir. Bundan sonraki her değişiklik dosyanın sonuna tarihli bir kayıt olarak eklenecek; dondurulmuş metin değiştirilmeyecek.
**Tarih:** 25 Kasım 2026.
**Bağlam:** Protokol v2'nin birincil ölçütü (`pfc_rms_multi`, M3 ile M1) MUSIC'te karşılanmadı (`docs/music_protokol_v2.md` §13.5). Araştırmacı, projedeki diğer aday indekslerin denenip denenemeyeceğini sordu. Bu taslak tek bir indeksi, OTIA'yı, aynı çerçevede test etmeyi önerir.

## 1. Ne görüldü, ne görülmedi (açık beyan)

**Bu taslaktan önce görülenler:**
- MUSIC sonlanımları ve protokol v2'nin bütün sonuçları (§13.4–13.5): kohort (508 kişi, 116 ölüm), M1'in C indeksi (0,703), klinik kovaryatların HR'leri, PFC'nin ek katkı sağlamadığı.
- PhysioNet pilotunda OTIA için tanısal grup karşılaştırması: KKY grubunda `otia_jsd` NSR grubundan düşüktü (`docs/physionet_pilot_raporu.md`). Bu bir sağkalım veya prognoz analizi değildir.
- MUSIC'te OTIA'nın **sonlanımsız** dağılımı (≥ 2 pencereli 563 kişi, 25 Kasım 2026): eksik değer yok; en düşük 0,0037, medyan 0,0206, en yüksek 0,2593; çarpıklık 3,13. Eşit RR oranı (`otia_tie_rate`) medyanı 0; 481 kişide 0. Spearman korelasyonları: eşit RR oranıyla 0,26, RMSSD ile 0,33, Guzik GI ile 0,10, Porta PI ile 0,16.

**Görülmeyenler:**
- OTIA'nın herhangi bir veri setindeki sonlanımla ilişkisi. Protokol v2'nin modellerinde OTIA yoktu (`PANELS["protocol_v1"]`: M1'in doğrusal olmayan seti `ccm`, `porta_pi`, `guzik_gi`, `sampen`, `dfa_alpha1`, `dc`, `sf_lf`; duyarlılık modeli `pfc_rms_multi` ve `lhpac_robust_mi`). MIMIC keşif analizinin sonuç tablolarında da OTIA yok.

## 2. Neden yalnızca OTIA

| Aday | Karar | Gerekçe |
|---|---|---|
| OTIA (`otia_jsd`) | **Önerilen** | Sonlanımla ilişkisi hiç görülmedi; sentetik testlerde zaman tersinir süreçte yaklaşık 0, 200 Hz'de eşit RR yanlılığı küçük |
| SBF (`sbf_contrast`) | Önerilmez | Önceki sanat bulunduğu için önceden belirlenmiş kuralla analizden çıkarılmıştı (`docs/metodolojik_duzeltmeler_raporu.md` §9). Bileşeni `sf_lf` zaten M1'de |
| LH-PAC (`lhpac_robust_mi`) | Önerilmez | Sentetik ölçütlerin 4'ünü geçemedi (aynı rapor §8). MUSIC'te protokol v2 duyarlılık modelinde zaten görüldü |
| ERT (`ert_median`) | Önerilmez | Sentetik doğrulamada hiçbir koşulda IAAFT sıfır dağılımından ayrışmadı |
| PFC'nin diğer biçimleri (`pfc_rms_lag2` vb.) | Önerilmez | Aynı indeksin varyantları; v2'nin olumsuz sonucundan sonra seçmek çatallanan yollar sorunu yaratır |

Tek indeks önerilmesinin amacı, aynı veride sırayla indeks denemeyi önlemektir. Bu protokol onaylanırsa MUSIC'te başka bir indeks için doğrulayıcı analiz yapılmamalıdır.

## 3. Yenilik ve önceki çalışmalar

OTIA, `d = 3` boyutunda eşit RR aralıklarını ayrı sembollerle kodlayan 13 durumlu zayıf sıralama alfabesinde, geçiş matrisi ile zamanda tersine çevrilmiş eşleniği arasındaki Jensen–Shannon ıraksamasıdır (`docs/sentetik_dogrulama_raporu.md` §2.3).

Yakın önceki çalışmalar (`docs/sistematik_yenilik_taramasi.md` §5):
- Martínez ve ark. (2018), TiROP: ileri ve geri zaman ordinal desen dağılımları arasındaki Jensen–Shannon ıraksaması. OTIA'ya en yakın yöntem.
- Zanin ve ark. (2018): permütasyon desenleriyle tersinmezlik.
- Bian ve ark. (2012), Yao ve ark. (2019): HRV'de eşit RR aralıkları sorunu.

OTIA'nın farkı, eşit değerleri ayrı semboller olarak ele alması ve desen dağılımı yerine geçişleri kullanmasıdır. Bu, yeni bir kavram değil, artımsal bir yöntem iyileştirmesidir ve makalede böyle sunulmalıdır. Kaynaklar makaleye girmeden önce DOI düzeyinde yeniden doğrulanmalıdır.

## 4. Araştırma sorusu

Kronik kalp yetmezliğinde, gece Holter EKG'sinden hesaplanan `otia_jsd`, klinik değişkenlere ve doğrusal ile doğrusal olmayan yerleşik HRV ölçütlerine ek olarak tüm nedenlere bağlı ölümün ayırt edilmesini iyileştiriyor mu?

## 5. Veri, kohort ve sonlanımlar

- **Veri:** Protokol v2 ile aynı dondurulmuş girdiler: manifest (`data/derived/music/manifest.csv`) ve işleme çıktıları (`data/derived/music/process/`). Yeni sinyal işleme yapılmaz; `otia_jsd` zaten aynı gece pencerelerinden hesaplandı.
- **Uygunluk ve tam vaka:** Protokol v2 §5 ve §13 uygulama kuralları değişmeden. OTIA'da eksik değer olmadığı için kohort v2'nin tam vaka kohortuyla aynı olmalıdır (508 kişi, 116 ölüm; bu sayılar önceden biliniyor).
- **Sonlanımlar:** Protokol v2 §4 ve §13.4'teki kodlama değişmeden.

## 6. Modeller ve birincil ölçüt

- **Karşılaştırma tabanı (M1):** Protokol v2'deki M1'in aynısı: klinik kovaryatlar (NT-proBNP dahil), doğrusal HRV (`mean_rr`, `sdnn`, `rmssd`, `lf_hf_ratio`) ve doğrusal olmayan HRV (`ccm`, `porta_pi`, `guzik_gi`, `sampen`, `dfa_alpha1`, `dc`, `sf_lf`).
- **Test modeli (M3_OTIA):** M1 + `otia_jsd`. PFC hiçbir modele girmez.
- **Yöntem:** Protokol v2 §8 ile aynı: ridge Cox, iç içe 5 katlı çapraz doğrulama, dış katlar olaya göre tabakalı, tohum 42; Harrell C; 1.000 tekrarlı eşleştirilmiş bootstrap. `otia_jsd` ham ölçekte, model içinde standartlaştırılarak girer (v2'deki PFC ile aynı kural).
- **İstatistiksel başarı:** ΔC (M3_OTIA − M1) için %95 GA alt sınırı > 0.
- **Klinik anlamlılık:** Nokta tahmini ΔC ≥ 0,01; ayrıca raporlanır.

Tek birincil test olduğu için çoklu karşılaştırma düzeltmesi yapılmaz. Ancak bu, MUSIC'te yapılan ikinci doğrulayıcı testtir; makalede iki test birlikte raporlanır.

## 7. İkincil, duyarlılık ve betimsel analizler

Protokol v2 §9'un aynı sınırlı listesi; yalnızca indeks değişir:
- **Kardiyak ölüm** (ana analiz; nedeni bilinmeyen ölüm olmadığından S1 ve S2 ana analizle aynıdır ve yalnızca bu bilgi raporlanır).
- **D1:** Ölüm veya nakil.
- **Çoklu imputasyon:** Tam vaka kaybı %5'i aşıyor (v2'de %9,8); aynı ayarlarla çalışır (m = 20).
- **M2_OTIA ile M0:** OTIA'nın yalnızca klinik + doğrusal HRV'ye eklenmesi; betimsel.
- **Betimsel HR:** M0 ile düzeltilmiş Cox modelinde log(`otia_jsd`) için SD başına HR; Wald GA ve 2.000 tekrarlı bootstrap GA; Schoenfeld testi. Log dönüşümü, sonlanımsız dağılımın çarpıklığına (3,13) ve tüm değerlerin > 0 olmasına dayanarak bu taslakta seçildi; sonlanıma bakılmadı.
- **Yapılmayacak:** Keşif amaçlı ani kardiyak ölüm ve pompa yetmezliği analizleri. Eşit RR oranına göre ayrıca düzeltme veya alt grup analizi (eşit oranı medyanı 0 olduğu için gerekli görülmedi).

## 8. Yorum kuralları

- Başarı ölçütü karşılanırsa sonuç "MUSIC'te ek ayırt edicilik gösterdi" diye raporlanır. Aynı veri seti daha önce PFC için kullanıldığından, klinik bir iddiadan önce bağımsız bir kohortta tekrar gösterilmesi gerekir.
- Karşılanmazsa sonuç, PFC sonucuyla birlikte "iki yeni indeks yerleşik ölçütlere ek bilgi katmadı" diye raporlanır.
- Sonuç ne olursa olsun bu protokolden sonra MUSIC'te yeni bir indeks için doğrulayıcı analiz yapılmaz.

## 9. Bilinen sınırlılıklar

- **Verinin yeniden kullanılması:** MUSIC sonlanımları ve M1'in performansı görüldükten sonra yazıldı. OTIA'nın sonlanımla ilişkisi görülmedi, ama bu, tamamen bağımsız bir doğrulama ile aynı değildir.
- **Yenilik:** Artımsal (§3).
- **Ön kayıt:** Protokol yerel olarak dondurulacak (SHA256 ve tarih). Herkese açık bir kayıt sistemine yüklenmesi önerilir ama araştırmacının kararıdır.
- **Diğer sınırlılıklar:** Protokol v2 §11 geçerlidir (uyku evresi yok, ritim seçimi, tek ülke).

## 10. Uygulama planı (onaydan sonra)

- `src/hrv_dynamics/music_analysis.py`: `run_music_analysis` fonksiyonuna önerilen indeksi seçen bir parametre (`proposed_features=["otia_jsd"]`) ve indeks adına göre değişen betimsel HR. Mevcut `evaluate_cohort_hierarchy(proposed_features=...)` kullanılır; v2 kodunun varsayılan davranışı değişmez.
- `scripts/run_music_cohort.py`: `--protocol v3` seçeneği; çıktılar `results/music_v3_*.csv` ve `data/derived/music/analysis_v3/`; v2 çıktılarının üzerine yazılmaz.
- Hiyerarşinin ürettiği `M2_Sensitivity` satırı (PFC + LH-PAC) v2'dekiyle aynıdır ve v3'te raporlanmaz.
- Sentetik testler; gerçek veriyle çalıştırma ayrı onay gerektirir.

## 11. Onaylanması gerekenler

1. Yalnızca OTIA'nın test edilmesi; SBF, LH-PAC ve ERT'nin dışarıda bırakılması (§2).
2. Araştırma sorusu, M1 tabanı ve birincil ölçütün v2 ile aynı olması (§4, §6).
3. İkincil ve betimsel analizlerin sınırlı listesi ve log(OTIA) seçimi (§7).
4. Yorum kuralları ve bu protokolden sonra MUSIC'te yeni indeks testi yapılmaması (§8).

---

## 12. Değişiklik ve uygulama kaydı

Bu bölüm dondurulmuş metinden sonra eklenmiştir; §1–11 değiştirilmedi. Dondurulmuş metnin SHA256 özeti `docs/frozen/music_protokol_v3_otia.sha256` dosyasındadır ve bu bölüm eklenmeden önceki dosyaya aittir.

### 12.1 Kod ve sentetik testler (25 Kasım 2026)

**Kod:**
- `src/hrv_dynamics/music_analysis.py`:
  - `run_music_analysis_v3`: §6–7'deki analizler. Her hiyerarşi tablosunda `M3_FullCombined` = M1 + `otia_jsd`, `M2_ClinLinProposed` = M0 + `otia_jsd`; `M2_Sensitivity` satırı çıkarılır (§10).
  - `outcome_free_cohort` ve `complete_case` fonksiyonlarına `extra_features` parametresi; `descriptive_hr` fonksiyonuna `focus` parametresi. v2'nin varsayılan davranışı değişmedi.
- `scripts/run_music_cohort.py`: `--protocol v3` seçeneği. Çıktılar `results/music_v3_*.csv`, `results/music_v3_primary_assessment.json` ve `data/derived/music/analysis_v3/`; v2 çıktılarına dokunulmaz, var olan v3 çıktılarının üzerine yazılmaz.

**Uygulama açıklamaları:**
1. **Kardiyak ölüm S1/S2:** Tam vaka kohortunda nedeni bilinmeyen ölüm yoksa yalnızca ana analiz çalışır ve "S1 ve S2 ana analizle aynı" diye kaydedilir. Beklenmedik biçimde böyle ölüm varsa v2'deki S1/S2 kuralı uygulanır.
2. **D1:** M3_OTIA ile M1 için ΔC ve GA raporlanır; başarı ölçütü uygulanmaz (destekleyici).
3. **Çoklu imputasyon:** v2 ile aynı ayarlar (m = 20, iç bootstrap 500, tohum 42); yalnızca birincil sonlanım; `M2_Sensitivity` modeli çıkarılır.
4. **M1 aynılığı:** M1 v2 ile aynı özellikler, katlar ve tohumla fit edilir; M1'in C indeksi v2 ile aynı çıkmalıdır. Bu, sentetik testte doğrulandı.

**Doğrulama (yalnızca sentetik):** `tests/test_music_analysis.py` dosyasına 2 test eklendi: v2 ve v3 çıktılarının yan yana yazılması ve v2 dosyalarının değişmemesi; M3_OTIA'nın M1'den tam bir özellik fazla olması; M1 C indeksinin v2 ile aynı olması; `M2_Sensitivity`'nin tablolarda olmaması; log(OTIA) HR satırı; S1/S2 dalı; üzerine yazmanın reddi; `otia_jsd` sütunu yoksa hata. `pytest -q -W error::FutureWarning` → 66/66 geçti.

**Çalıştırılmayanlar:** Gerçek MUSIC verisiyle v3 analizi çalıştırılmadı; ayrı onay gerektirir.

### 12.2 Analiz çalışması (25 Kasım 2026; araştırmacı onayı: "Çalıştır")

**Çalıştırma:** `scripts/run_music_cohort.py --stage analyze --protocol v3`, 317 saniye, çıkış kodu 0. Girdi özetleri doğrulandı. Analiz modülü SHA256: `a290718e2f60bab85a383b5a37f3ae7baae939eebc9f5c6d120533d04075cd05`. Sayılar `results/music_v3_*.csv` ve `results/music_v3_primary_assessment.json` dosyalarından alındı.

**Kohort:** v2 ile aynı: 508 kişi, 116 ölüm. Tam vaka kaybı %9,8, çoklu imputasyon kendiliğinden çalıştı. M1'in C indeksi v2 ile birebir aynı (birleştirilmiş 0,701879), yani aynı katlar ve özellikler kullanıldı.

**Birincil ölçüt (tüm nedenlere bağlı ölüm, M3_OTIA ile M1):** ΔC = 0,0033; %95 GA −0,0032 ile 0,0088. İstatistiksel başarı ölçütü **karşılanmadı**; nokta tahmini klinik eşiğin (0,01) altında. C indeksi (birleştirilmiş): M1 0,702, M3_OTIA 0,705.

**Destekleyici ve betimsel (ΔC, %95 GA):**
- Çoklu imputasyon (n = 563, 126 ölüm): 0,0008 (−0,0062 ile 0,0078).
- Kardiyak ölüm (88 olay): 0,0013 (−0,0115 ile 0,0138). Nedeni bilinmeyen ölüm yok; S1/S2 çalıştırılmadı (§12.1, açıklama 1).
- D1, ölüm veya nakil: −0,0018 (−0,0106 ile 0,0054).
- M2_OTIA ile M0: −0,0015 (−0,0117 ile 0,0070).
- Betimsel HR, log(OTIA) SD başına (M0 ile düzeltilmiş): 0,85; Wald GA 0,69–1,05; bootstrap GA 0,65–1,05 (2.000 tekrarın hepsi başarılı). Schoenfeld p = 0,99 (genel p = 0,72). Model yakınsadı.

**Yorum (§8):** OTIA, PFC gibi, yerleşik ölçütlere ek ayırt edicilik göstermedi. Sonuç "iki yeni indeks yerleşik ölçütlere ek bilgi katmadı" olarak raporlanır. §8 gereği MUSIC'te başka bir indeks için doğrulayıcı analiz yapılmayacak.

### 12.3 Sonuç sonrası duyarlılık analizi (25 Kasım 2026)

Genişletilmiş ridge ceza ızgarası (0,01–10.000) ile birincil hiyerarşi yeniden çalıştırıldı. Tanım ve sonuç: `docs/music_duyarlilik_ceza_izgarasi.md`. Seçilen ceza yine 100; ΔC değişmedi. Bu analiz protokolde önceden belirlenmemişti.
