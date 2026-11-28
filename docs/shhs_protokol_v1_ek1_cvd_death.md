# SHHS Protokol v1 — Ek 1: İkincil Sonlanım `cvd_death`

**Durum:** Onaylandı. Araştırmacı §7'deki dört kararı 24 Kasım 2026'da oturum içinde ("Onaylıyorum") onayladı. Bu onay yalnızca tanımı ve kodlanmasını kapsar; SHHS'in indirilmesi veya çalıştırılması için ayrı izin gerekir.
**Tarih:** 24 Kasım 2026.
**Bağlam:** `docs/metodolojik_duzeltmeler_raporu.md` §12, ikincil sonlanımın analiz kurallarını açık bırakmıştı. Bu ek o boşluğu doldurur.

## 1. Açıklama: ne görüldü, ne görülmedi

- **SHHS verisi indirilmedi.** Bu ek SHHS sonlanımlarına, HRV özelliklerine veya ikisinin ilişkisine bakılmadan yazıldı.
- **Kullanılan tek SHHS bilgisi**, NSRR'nin herkese açık veri sözlüğündeki toplu sayılardır (aşağıda).
- **MIMIC-IV keşif sonuçları bu tarihten önce görüldü.** Bu ekteki kurallar PFC bulgularına göre seçilmedi; sonlanım tanımı ve veri kodlamasıyla ilgilidir, PFC'nin ölçeği veya modeliyle ilgili değildir. Yine de bu sıralama raporlanacaktır.

## 2. Değişkenler (NSRR sözlüğü, 24 Kasım 2026)

| Değişken | Sözlükteki tanım | Doğrulama |
|---|---|---|
| `cvd_death` | "Fatal Cardiovascular Disease (CVD) Since Baseline?"; 0 = Hayır, 1 = Evet; etiket: *adjudicated* (karar kuruluyla belirlenmiş), ana kohort veri setlerinden alınmış | Sayfa okundu. CVD Outcomes veri seti: 5.802 kişi; 4.683 Hayır, 359 Evet, 760 Bilinmiyor |
| `cvd_dthdt` | "Days to Fatal Cardiovascular Disease (CVD) Since Baseline" | Yalnızca değişken aramasındaki etiket okundu. Değişken sayfası istek sınırı (HTTP 429) nedeniyle açılamadı; birimi ve eksik değer kodlaması **doğrulanmadı** |
| `vital`, `censdate` | Birincil sonlanımda kullanılanlar (§12) | 23 Kasım 2026'da doğrulandı |

Toplam ölüm sayısı 1.305'tir. 359'u KVH ölümü olarak işaretli. Geri kalan 946 ölümün kaçının "Hayır" (KVH dışı neden), kaçının "Bilinmiyor" olduğu sözlükten çıkarılamıyor. 760 "Bilinmiyor" kaydının ne kadarının hayatta olan kişilere ait olduğu da bilinmiyor. Bu dağılım veriyi gördükten sonra raporlanır, ama kurallar aşağıda önceden sabitlenir.

## 3. Önerilen tanım

**Tahmin edilen nicelik (estimand):** Nedene özgü (cause-specific) KVH ölüm hazardı. KVH dışı ölümler rekabet eden olaydır ve ölüm gününde sansürlenir.

**Kişi düzeyinde kodlama (`vital` × `cvd_death`):**

| `vital` | `cvd_death` | Ana analiz | Gerekçe |
|---|---|---|---|
| 0 (ölü) | 1 | Olay; süre = `cvd_dthdt` | KVH ölümü |
| 0 (ölü) | 0 | Sansür; süre = `censdate` | KVH dışı ölüm, rekabet eden olay |
| 0 (ölü) | eksik | Sansür; süre = `censdate` (**varsayım**, §4'te test edilir) | Ölüm nedeni bilinmiyor |
| 1 (sağ) | 0 veya eksik | Sansür; süre = `censdate` | Son temasta hayatta olan biri KVH nedeniyle ölmüş olamaz |
| 1 (sağ) | 1 | Tutarsız kayıt; dışlanır ve sayısı akış tablosunda raporlanır | Kodlama hatası |

**Süre kuralları:**
- Olaylarda `cvd_dthdt` eksikse `censdate` kullanılır ve sayısı raporlanır (ölüm gününde `censdate` ölüm tarihine eşittir).
- `cvd_dthdt` > `censdate` ise kayıt tutarsızdır.
- **Durdurma kuralı:** Tutarsız kayıtlar (`vital` = 1 ve `cvd_death` = 1, ya da `cvd_dthdt` > `censdate`) kohortun %1'ini aşarsa analiz durur. Bu durumda kodlama yeniden incelenir ve bu ek güncellenip yeniden onaylanır.
- `cvd_dthdt` sıfır veya negatifse kod hata verir (birincil sonlanımdaki `censdate` kontrolü ile aynı).
- Kod, `cvd_death` için yalnızca {0, 1, eksik} değerlerini kabul eder; başka bir değer görürse durur.

## 4. Nedeni bilinmeyen ölümler için duyarlılık analizleri

Ana analizdeki "nedeni bilinmeyen ölüm = KVH dışı" varsayımı KVH olay sayısını azaltabilir. Bu nedenle iki sınır analizi her durumda çalıştırılır:

- **S1 — üst sınır:** Nedeni bilinmeyen tüm ölümler KVH ölümü sayılır; süre = `censdate`.
- **S2 — dışlama:** Nedeni bilinmeyen ölümler analizden çıkarılır. Bu yaklaşım sonlanıma göre seçim yaptığı için yanlıdır; yalnızca karşılaştırma için raporlanır.

**Yorum kuralı:** Ana analiz, S1 ve S2'de ΔC'nin %95 GA alt sınırı aynı tarafta kalıyorsa (hepsi > 0 ya da hepsi ≤ 0), sonuç "nedeni bilinmeyen ölümlere duyarsız" diye raporlanır. Aksi halde "nedeni bilinmeyen ölümlere duyarlı; yorumlanamaz" diye raporlanır.

## 5. Modeller ve raporlama

- **Kohort:** Birincil sonlanımla aynı uygunluk akışı (AF dışlama, en az 2 N2/N3 penceresi, tam vaka). Kohort ve dış katlar birincil analizle aynıdır; yalnızca olay ve süre sütunları değişir.
- **Modeller:** Aynı hiyerarşi ve kovaryatlar (M1_ClinLinNonlin karşısında M3_FullCombined), aynı iç içe çapraz doğrulama, aynı eşleştirilmiş bootstrap (1.000 tekrar).
- **Raporlama:**
  - ΔC ve %95 GA. Birincil başarı ölçütü bu sonlanıma uygulanmaz; sonuç yalnızca ikincil ve tanımlayıcı olarak raporlanır. Bu analizden doğrulayıcı bir iddia çıkarılmaz.
  - Akış tablosu: her `vital` × `cvd_death` hücresinin sayısı, tutarsız kayıtlar, eksik `cvd_dthdt` sayısı.
- **Çoklu imputasyon:** Birincil analizde imputasyon tetiklenirse, aynı ayarlarla bu sonlanım için de çalıştırılır.
- **Beta-bloker duyarlılık analizi:** Bu sonlanım için çalıştırılmaz; birincil analizle sınırlı kalır. Analiz sayısını sınırlamak için öneriliyor.

## 6. Sınırlılıklar (önceden kabul edilen)

- **Harrell C ve rekabet eden riskler:** Nedene özgü modelde Harrell C, rekabet eden riskler altında yanlı olabilir; KVH dışı ölenler, kendi sansür sürelerinin ötesinde düşük riskli sayılır. Kurulu bir rekabet eden risk paketi yoktur (`lifelines`, `scikit-survival`, `statsmodels` kurulu değil). Bu nedenle Fine–Gray modeli ve zamana bağlı rekabet eden risk C indeksi önerilmiyor.
- **Ölüm nedeni sınıflandırması:** `cvd_death`, SHHS'in ana kohortlarının kendi karar kurulu kararlarına dayanır. Kohortlar arasında sınıflandırma farkı olabilir.
- **Az olay:** 359 KVH ölümünün dışlamalardan sonra azalması bekleniyor. Bu nedenle ΔC'nin GA'sı birincil sonlanımdakinden geniş olacaktır.

## 7. Onaylanması gerekenler

1. Nedene özgü hazard tahmin edilen nicelik olarak.
2. Nedeni bilinmeyen ölümler için ana analizde "sansür" varsayımı ve S1/S2 sınır analizleri.
3. Tutarsız kayıtlar için %1 durdurma eşiği.
4. Beta-bloker duyarlılık analizinin bu sonlanımda çalıştırılmaması.

Onaydan sonra yapılacaklar (ayrı iş):
- `derive_shhs_analysis_table` fonksiyonuna `event_cvd` ve `time_cvd` sütunlarının eklenmesi, testlerin yazılması.
- `run_shhs_cohort.py` içinde ikincil analizin eklenmesi ve dry-run ile uçtan uca denenmesi.
- `cvd_dthdt` değişken sayfasının doğrulanması.

## 8. Uygulama kaydı (24 Kasım 2026)

**Kod:**
- `src/hrv_dynamics/shhs_protocol.py`:
  - `derive_cvd_outcomes`: §3'teki kodlama. Her kişiye bir `cvd_cell` sınıfı atar (`dead_cvd`, `dead_noncvd`, `dead_unknown_cause`, `alive`, `inconsistent`, `vital_missing`) ve şu sütunları üretir: `event_cvd`, `time_cvd`, `event_cvd_s1`, `time_cvd_s1`, `cvd_time_from_censdate`.
  - `apply_cvd_secondary`: Birincil tam vaka kohortuna bağlanır, %1 durdurma kuralını uygular ve ana, S1, S2 tablolarını kurar.
  - `assess_cvd_robustness`: §4'teki yorum kuralı.
- `scripts/run_shhs_cohort.py`: Klinik tabloda `cvd_death` ve `cvd_dthdt` varsa ikincil analiz kendiliğinden çalışır; yoksa "NOT RUN" uyarısı verir ve özet JSON'a gerekçe yazılır.
  - Yeni çıktılar: `shhs_cvd_outcome_cells.csv`, `shhs_cvd_{main,s1,s2}_model_comparison.csv`, gerekirse `shhs_cvd_mi_sensitivity_pooled.csv`; özet `shhs_primary_assessment.json` içinde `secondary_cvd_death` anahtarında.

**Onaylı metinden sapma (uygulama açıklaması):** §5'te "dış katlar birincil analizle aynıdır" yazıyordu. Mevcut çapraz doğrulama kodu dış katları analiz edilen olay göstergesine göre tabakalandırıyor (`StratifiedKFold`, aynı tohum 42). Bu nedenle KVH analizinde katlar KVH olayına göre tabakalanır ve tüm nedenlere bağlı ölüm analizinin katlarından farklıdır. S2 analizinde zaten kişi kümesi farklıdır. Seyrek bir olay için olaya göre tabakalandırma her katta olay bulunmasını sağladığından bu davranış korundu. Kohort (kişi kümesi) birincil analizle aynıdır.

**Doğrulama:**
- `pytest -q -W error::FutureWarning` → 47/47 geçti. Yeni `tests/test_shhs_cvd_outcome.py`: elle hesaplanmış 8 kişilik kodlama, geçersiz kodlarda hata, eksik sütunda hata, %1 eşiğinde geçip %1,5'te durma, yorum kuralı.
- `--protocol-dry-run` hatasız çalıştı (yaklaşık 97 saniye): 13 kişilik sentetik kohort; 2 KVH ölümü, 3 KVH dışı ölüm, 2 nedeni bilinmeyen ölüm, 6 sağ kişi. Ana, S1, S2 ve imputasyon dalı uçtan uca çalıştı. Sentetik sayıların bilimsel anlamı yoktur.
- **Çalıştırılmayanlar:** Gerçek SHHS verisiyle hiçbir analiz yapılmadı. `cvd_dthdt` değişken sayfası hâlâ doğrulanmadı; kod bu değişkenin gün cinsinden olduğunu varsayar ve sıfır/negatif değerde durur.
