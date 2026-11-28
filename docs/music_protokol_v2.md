# Protokol v2 — MUSIC (kronik kalp yetmezliği) doğrulayıcı analizi

**Durum:** Onaylandı ve donduruldu. Araştırmacı §12'deki 7 kararın tamamını 24 Kasım 2026'da oturum içinde ("Hepsini onaylıyorum") onayladı. Bu onay protokolün içeriğini kapsar; indirme, kod, sinyal işleme ve analiz için ayrı izin gerekir. Bundan sonraki her değişiklik bu dosyada tarihli bir değişiklik kaydı olarak eklenecek; dondurulmuş metin değiştirilmeyecek.
**Tarih:** 24 Kasım 2026.
**Gerekçe:** SHHS için NSRR'nin istediği HIPAA eğitimini araştırmacı almak istemedi (24 Kasım 2026). SHHS protokol v1 ve Ek 1 değiştirilmeden arşivde kalır; ileride SHHS'e erişilirse ayrı bir doğrulama olarak kullanılabilir.

## 1. Ne görüldü, ne görülmedi

- **MUSIC verisi indirilmedi.** Hiçbir hastanın sonlanımı, HRV'si veya klinik değeri görülmedi.
- **Okunanlar (PhysioNet, 24 Kasım 2026):**
  - Proje sayfası.
  - `subject-info_definitions.csv` ve `subject-info_codes.csv`. Bunlar değişken tanımları ve kodlarıdır, hasta verisi içermez.
  - `subject-info.csv` dosyasının **yalnızca başlık satırı**. Satırlar okunmadı.
  - Bir Holter başlık dosyası (`P0001.hea`).
- **Önceki bulgular bu tarihten önce görüldü.** Bu bulgular PhysioNet pilotu (CHF grubunda PFC daha düşük) ve MIMIC-IV keşif analizidir (ters yön, çarpık dağılım). Bu protokoldeki her MIMIC'ten etkilenmiş seçim §10'da işaretlidir.

## 2. Veri

| Özellik | Değer (PhysioNet sayfasına göre) |
|---|---|
| Kaynak | MUSIC v1.0.1, DOI 10.13026/z3m7-rf58, açık erişim, ODbL v1.0 lisansı |
| Popülasyon | 992 ayaktan kronik kalp yetmezliği hastası, NYHA II–III, 8 İspanyol üniversite hastanesi, 2003–2004 |
| Takip | Ortanca 44 ay. 94 ani kardiyak ölüm, 111 pompa yetmezliği ölümü, 61 kardiyak olmayan ölüm, 20 kalp nakli, 695 sağ, 11 takipten çıkan |
| Holter | 936 kayıt, 24 saat. `P0001.hea`: 3 derivasyon (X, Y, Z), 200 Hz, 16 bit, 100 adu/mV |
| Klinik tablo | `subject-info.csv` (`;` ayraçlı). Sonlanım, demografi, NYHA, ekokardiyografi, laboratuvar, Holter özeti, ilaçlar, `Holter onset (hh:mm:ss)` |
| Boyut | ZIP 43,5 GB; açılmış hali 90,2 GB. KIOXIA diskinde 700 GB boş yer var |

Bağımsız birim hastadır; her hastanın bir Holter kaydı var. Zaman sıfırı çalışmaya giriştir. Holter girişte çekildiği için tahmin anında yalnızca giriş verileri kullanılır.

## 3. Araştırma sorusu

Kronik kalp yetmezliğinde, gece Holter EKG'sinden hesaplanan `pfc_rms_multi` (PFC), klinik değişkenlere ve doğrusal ile doğrusal olmayan yerleşik HRV ölçütlerine ek olarak tüm nedenlere bağlı ölümün ayırt edilmesini iyileştiriyor mu?

## 4. Sonlanımlar

**Birincil sonlanım:** Tüm nedenlere bağlı ölüm.
- Olay: `Exit of the study` = 3 (ölüm).
- Süre: `Follow-up period from enrollment (days)`.
- Sansür:
  - Sağ kalanlar (`Exit` = 0) takip sonunda sansürlenir.
  - Takipten çıkanlar (`Exit` = 1) son temasta sansürlenir.
  - Kalp nakli olanlar (`Exit` = 2) nakil gününde sansürlenir. Takip süresinin nakil günü olduğu varsayılıyor. Bu varsayım sonlanıma bakmadan doğrulanamaz; analiz aşamasında nakil olanların takip süreleri raporlanır.
- `days_4years` sütununun anlamı belgelenmemiş; kullanılmayacak.

**Duyarlılık analizi D1:** Ölüm veya kalp nakli birleşik sonlanımı. Acil nakil, ölümün yerine geçen bir olay sayılabilir.

**İkincil sonlanım:** Kardiyak ölüm.
- Olay: `Cause of death` ∈ {3, 6, 7}, yani ani kardiyak ölüm veya pompa yetmezliği.
- Nedene özgü hazard kullanılır: kardiyak olmayan ölüm (kod 1) ölüm gününde sansürlenir.
- Ölümün nedeni eksikse, Ek 1'deki kural uygulanır:
  - Ana analizde bu kişiler sansürlenir.
  - S1: bu kişiler olay sayılır.
  - S2: bu kişiler dışlanır.
  - Üçünde ΔC alt sınırı aynı taraftaysa sonuç "duyarsız" diye raporlanır.

**Keşif analizi (yalnızca betimsel):** Ani kardiyak ölüm ile pompa yetmezliği ölümü ayrı ayrı. Bunlar için ΔC başarı ölçütü uygulanmaz.

**Kod tutarlılığı:**
- Tutarsız kayıtlar dışlanır ve sayılır. Tutarsız kayıt: `Exit` = 3 olup `Cause of death` = 0 olan, ya da `Exit` ≠ 3 olup `Cause of death` ≠ 0 olan.
- Tutarsız kayıtlar kohortun %1'ini aşarsa analiz durur.
- Beklenmeyen kodlar görülürse kod hata verir.

## 5. Uygunluk akışı

1. `Holter available` = 1 ve `Holter_ECG/` altında okunabilir bir kayıt var.
2. **Ritim dışlaması:** `Holter rhythm` ≠ 0 olanlar dışlanır; bunlar kalıcı AF, atriyal flutter ve pacemaker ritmidir. HRV, sinüs ritmi dışında tanımlı değildir.
3. **Cihaz dışlaması:** `Prior implantable device` ∈ {1, 2, 3, 4, 6, 8} olanlar dışlanır; bunlar pacemaker, CRT ve bilinmeyen cihazdır. Yalnızca ICD taşıyanlar (kod 5) analizde kalır.
4. **Pencere kuralı:** En az 2 temiz gece penceresi gerekir (§6).
5. **Tam vaka:** Sonlanım, kovaryatlar ve HRV ölçütleri eksiksiz olmalıdır. Bu adım verinin %5'inden fazlasını eliyorsa, protokol v1 §13'teki çoklu imputasyon duyarlılık analizi aynı ayarlarla çalışır (m = 20, sonlanım imputasyon modeline girmez).

Her adımın kişi ve olay sayısı akış tablosunda raporlanır.

## 6. Sinyal işleme (sonlanım görülmeden)

**Gece aralığı:**
- Holter başlangıç saatinden (`Holter onset`) yola çıkılarak saat 00:00–06:00 arasına karşılık gelen kesit okunur. Uyku evresi yok; gece saatleri, SHHS'teki N2/N3 penceresine en yakın ve sonuçtan bağımsız seçimdir.
- Kayıt bu aralığın bir kısmını kapsamıyorsa, kapsanan kısım kullanılır.

**Derivasyon:**
- Varsayılan derivasyon X'tir.
- X'te 2'den az temiz pencere çıkarsa, sırayla Y ve Z denenir. Seçilen derivasyon QC tablosuna yazılır.
- Bu kural yalnızca sinyal kalitesine dayanır, sonlanıma bakmaz.

**Pencereler:**
- Mevcut boru hattı kullanılır: 15 dakikalık pencereler, artefakt oranı en fazla %5, en az 550 atım, R tepesi için parabolik alt-örnek interpolasyonu.
- 12'den fazla temiz pencere varsa, gece boyunca eşit aralıkla 12 tanesi seçilir (mevcut kural).
- Hasta düzeyindeki değer, pencerelerin medyanıdır (mevcut kural).

**Hesaplanan HRV ölçütleri:** Protokol v1 ile aynı panel.
- Doğrusal: `mean_rr`, `sdnn`, `rmssd`, `lf_hf_ratio`.
- Doğrusal olmayan: `ccm`, `porta_pi`, `guzik_gi`, `sampen`, `dfa_alpha1`, `dc`, `sf_lf`.
- Önerilen: `pfc_rms_multi`.
- Duyarlılık: `lhpac_robust_mi`.
- MUSIC tablosundaki 24 saatlik SDNN, RMSSD gibi hazır değerler modelde kullanılmaz; tüm HRV ölçütleri aynı gece pencerelerinden hesaplanır.

**Sonlanım körlüğü:**
- Manifest, `subject-info.csv` dosyasından sonlanım sütunları çıkarılarak kurulur. Çıkarılan sütunlar: `Follow-up period…`, `days_4years`, `Exit of the study`, `Cause of death`.
- Manifest ve işlenmiş çıktıların SHA256 özetleri dondurulur.
- Analiz aşaması özetleri doğrulamadan çalışmaz. Bu, MIMIC analizindeki düzenin aynısıdır.

**Kod değişikliği gerekecek:** Tek frekanslı WFDB okuyucusuna (`rdsamp` yolu) kesit okuma (`read_start_sec`) ve derivasyon yedeği eklenmeli. Bu, sentetik testlerle doğrulanacak.

## 7. Kovaryatlar (M0 klinik kısmı)

| Kovaryat | Kaynak sütun ve kodlama |
|---|---|
| Yaş | `Age` |
| Kadın | `Gender (male=1)` = 0 |
| NYHA III | `NYHA class` = 3; referans II |
| LVEF | `LVEF (%)`, sürekli |
| İskemik etiyoloji | `HF etiology - Diagnosis` ∈ {2, 6}; iskemik ve infarktüs sonrası dilate kardiyomiyopati |
| Diyabet | `Diabetes (yes=1)` |
| Kreatinin | `Creatinine (?mol/L)`, log dönüşümlü |
| Sodyum | `Sodium (mEq/L)` |
| Beta-bloker | `Betablockers (yes=1)` |
| Amiodaron | `Amiodarone (yes=1)` |
| NT-proBNP | `Pro-BNP (ng/L)`, log dönüşümlü. **Koşullu:** sonlanıma bakmadan sayılan eksiklik oranı ≤ %10 ise M0'a girer; değilse yalnızca duyarlılık analizinde (D2) kullanılır |

Kovaryat eksiklik oranları, sonlanım sütunları hiç okunmadan hesaplanıp kaydedilir. NT-proBNP kararı bu kayda göre ve analizden önce verilir.

## 8. Modeller ve birincil ölçüt

Model hiyerarşisi protokol v1 ile aynıdır (`build_model_hierarchy`, `protocol_v1` paneli):
- **M0:** Klinik kovaryatlar + doğrusal HRV.
- **M1:** M0 + doğrusal olmayan HRV.
- **M2:** M0 + PFC.
- **M3:** M1 + PFC.

Analiz yöntemi:
- Ridge Cox modeli, iç içe 5 katlı çapraz doğrulama. Dış katlar olay göstergesine göre tabakalandırılır; tohum 42.
- Ceza parametresi, imputasyon ve ölçekleme yalnızca eğitim bölmelerinde fit edilir.
- Harrell C ile ΔC hesaplanır; GA, eşleştirilmiş bootstrap ile (1.000 tekrar) bulunur.

**Birincil ölçüt (M3 ile M1 karşılaştırması):**
- **İstatistiksel başarı:** ΔC'nin %95 GA alt sınırı > 0.
- **Klinik anlamlılık:** Nokta tahmini ΔC ≥ 0,01; ayrıca raporlanır.
- Bootstrap, modelin yeniden fit edilmesinden gelen belirsizliği içermez; bu bir sınırlılık olarak raporlanır.

## 9. İkincil ve duyarlılık analizleri

Kapsamı sınırlı tutmak için yalnızca bunlar yapılır:
- **İkincil sonlanım:** Kardiyak ölüm (§4), aynı M3 ile M1 karşılaştırması.
- **D1:** Ölüm veya nakil birleşik sonlanımı.
- **D2:** NT-proBNP M0'a alınmadıysa, alınarak tekrar.
- **Çoklu imputasyon:** Tam vaka kaybı %5'i aşarsa.
- **İlişki büyüklüğü (betimsel):** M0 kovaryatlarıyla düzeltilmiş Cox modelinde log(PFC) için SD başına HR. Wald GA ve hasta düzeyinde bootstrap GA (2.000 tekrar) birlikte raporlanır. Schoenfeld testi tanı amaçlıdır. Yön hipotezi yoktur; test çift yönlüdür.
- **Yapılmayacak:** Beta-bloker dışlama duyarlılık analizi. Kalp yetmezliğinde beta-bloker kullanımı yaygın olduğu için dışlama sonrası kohort çok küçülür.

Çoklu karşılaştırma düzeltmesi yapılmaz. Doğrulayıcı iddia yalnızca birincil ölçüte dayanır; diğer analizler destekleyici olarak sunulur.

## 10. MIMIC'ten etkilenen seçimler (açık beyan)

- **log(PFC) dönüşümü (§9):** Yalnızca betimsel HR analizinde kullanılır. MIMIC'te PFC dağılımının çok çarpık (2,82) olduğu ve ham ölçekte Wald ile bootstrap GA'larının uyuşmadığı görüldükten sonra seçildi. Birincil ΔC analizi protokol v1'deki gibi kalır: ham ölçek, ridge modeli içinde standartlaştırılmış.
- **Wald ve bootstrap GA'larının birlikte raporlanması:** Aynı nedenle eklendi.
- Başka hiçbir seçim MIMIC sonuçlarına göre yapılmadı. Dışlama kuralları ve kovaryatlar MUSIC'in değişken listesine ve kalp yetmezliği literatürüne göre seçildi.

## 11. Bilinen sınırlılıklar

- **Önceki literatür:** MUSIC'te HRV üzerine yayımlanmış çalışmalar var (PhysioNet sayfasında listeleniyor). Bu nedenle sonuç, PFC'nin yerleşik ölçütlere ek bilgi katıp katmadığı açısından yorumlanmalı.
- **Uyku evresi yok:** Gece penceresi uykuyu yalnızca yaklaşık olarak temsil eder. Sonuçlar SHHS'teki N2/N3 tasarımıyla doğrudan karşılaştırılamaz.
- **Ritim seçimi:** AF ve pacemaker hastalarının dışlanması kohortu, sinüs ritmindeki daha az ağır hastalara kaydırır.
- **Olay sayısı:** Dışlamalardan sonraki ölüm sayısı bilinmiyor. Tahmin ~200 olay; bu doğrulanmadı.
- **Tek ülke, 2003–2008:** Tedavi standartları bugünden farklıdır.

## 12. Onaylanması gerekenler

1. Veri setinin SHHS yerine MUSIC olması ve araştırma sorusu (§3).
2. Birincil sonlanımın tüm nedenlere bağlı ölüm olması; nakilde sansürleme ve D1 birleşik sonlanım analizi (§4).
3. Ritim ve cihaz dışlamaları (§5).
4. Gece 00:00–06:00 penceresi ve X→Y→Z derivasyon yedeği (§6).
5. Kovaryat listesi ve NT-proBNP için %10 eksiklik kuralı (§7).
6. Birincil ölçütün protokol v1 ile aynı olması (§8).
7. İkincil, duyarlılık ve betimsel analizlerin sınırlı listesi; MIMIC'ten etkilenen log(PFC) seçimi (§9–10).

Onaydan sonra ayrı izinle yapılacaklar:
- MUSIC'in indirilmesi (43,5 GB) ve SHA256 doğrulaması.
- Okuyucu ve manifest kodunun yazılması ve test edilmesi.
- Sonlanım görülmeden sinyal işleme.
- Analizin çalıştırılması.

---

## 13. Değişiklik ve uygulama kaydı

Bu bölüm dondurulmuş metinden sonra eklenmiştir. §1–12 değiştirilmedi. Dondurulmuş metnin SHA256 özeti `docs/frozen/music_protokol_v2.sha256` dosyasındadır; o özet bu bölüm eklenmeden önceki dosyaya aittir.

### 24 Kasım 2026: indirme ve kod (araştırmacı izni: "Başla")

**İndirme:**
- PhysioNet'in açık S3 aynasından (`physionet-open.s3.amazonaws.com`) paralel olarak `Holter_ECG/` klasörü ve üst düzey dosyalar indiriliyor.
- `High-resolution_ECG/` klasörü (687 kısa kayıt) protokolde kullanılmadığı için indirilmiyor. Önce başlatılan `wget` indirmesi bu klasörden birkaç dosya indirmişti; bunlar diskte kaldı ve kullanılmayacak.
- Bütünlük, `SHA256SUMS.txt` ile `scripts/verify_physionet_sha256.py` üzerinden kontrol edilecek.

**Kod:**
- `src/hrv_dynamics/music_protocol.py`:
  - `read_subject_info_without_outcomes`: Sonlanım sütunlarını hiç yüklemeden okur.
  - `derive_covariates`: §5 bayrakları ve §7 kovaryatları üretir.
  - `night_window`, `parse_onset_sec`.
  - `ntprobnp_rule`: Sonlanım sütunu görürse durur.
  - `derive_music_outcomes`: §4'teki sonlanımları türetir; yalnızca analiz aşamasında çağrılır.
- `src/hrv_dynamics/cohorts.py`, `process_wfdb_cohort`: `ecg_channel = "X|Y|Z"` biçiminde derivasyon yedeği eklendi. Tek derivasyonlu kullanım (MIMIC) değişmedi; ilgili testler yine geçiyor.
- `scripts/build_music_manifest.py`: Sonlanım içermeyen manifesti kurar, SHA256 özetini yazar ve mevcut bir manifestin üzerine yazmayı reddeder.
- `tests/test_music_protocol.py`: 9 test.

**Uygulama açıklamaları** (protokolün açık bıraktığı noktalar; hiçbiri sonlanım verisine bakılarak seçilmedi):
1. **Gece kesiti:** Kayıt içindeki ilk 00:00–06:00 kesitidir. Holter başlangıç saati eksik veya okunamıyorsa gece kesiti belirlenemez; bu hastalar pencere adımında elenir ve sayıları raporlanır.
2. **Derivasyon yedeği:** Hiçbir derivasyon 2 temiz pencereye ulaşmazsa X derivasyonu kaydedilir; hasta pencere kuralında elenir.
3. **NT-proBNP eksiklik oranı:** §5'in 1–4. adımlarından geçen kohortta, tam vaka adımından önce ve sonlanımlar birleştirilmeden önce hesaplanır. Manifest aşamasında ayrıca ritim ve cihaz dışlamasından sonraki oran bilgi amaçlı kaydedilir.
4. **Kod kontrolleri:** NYHA için yalnızca 2 ve 3 kabul edilir (protokolün popülasyon tanımı); başka bir değer görülürse kod durur ve araştırmacıya sorulur. Kreatinin ve NT-proBNP sıfır veya negatifse kod durur.
5. **Takip süresi:** 0 gün olan takip süreleri 0,5 gün olarak alınır ve sayıları raporlanır (MIMIC analizindeki kural).
6. **Tutarsız kayıt tanımı:** §4'teki tanım uygulandı. Ölüm dışı bir çıkışta ölüm nedeni 0 değilse kayıt tutarsız sayılır; ölüm nedeni eksikse tutarsız sayılmaz.

**Doğrulama:** `pytest -q -W error::FutureWarning` → 56/56 geçti.

**Çalıştırılmayanlar:** Gerçek MUSIC kayıtlarıyla manifest kurulmadı, sinyal işlenmedi, analiz yapılmadı.

### 13.1 İndirme doğrulaması ve manifest kurulumu (24 Kasım 2026)

**İndirme:** 1.877 dosya S3 aynasından indirildi, indirme günlüğünde hata yok. `verify_physionet_sha256.py` sonucu: listelenen 3.251 dosyadan 1.948'i doğru, 0'ı bozuk, 1.303'ü eksik. Eksiklerin hepsi kullanılmayan `High-resolution_ECG/` dosyaları; indirilmesi istenen dosyalardan hiçbiri eksik değil.

**Manifest kurulurken bulunan veri biçimi sorunları ve çözümleri** (sonlanıma bakılmadan; yalnızca sütun adları, kod sözlüğü ve toplu sayılar görüldü):
7. **Sütun adlarındaki boşluklar:** Ham başlıkta `Holter  rhythm ` (iki boşluk, sonda bir boşluk) gibi düzensiz boşluklar var. Sütun adlarındaki ardışık boşluklar tek boşluğa indirilir; sonlanım sütunları da bu biçimde normalleştirildikten sonra filtrelenir. Sonlanım sütunlarının adlarında düzensiz boşluk yoktu; filtre bu sorundan etkilenmedi.
8. **`Holter rhythm` = 4:** Kod sözlüğünde (`subject-info_codes.csv`) yalnızca 0–3 tanımlı; 4 kaydın değeri 4. §5'teki "≠ 0 dışlanır" kuralı gereği bu kayıtlar dışlanır. Ritim değeri eksik olanlar (59; bunların 4'ünün Holter kaydı var) sinüs ritmi doğrulanamadığı için dışlanır.
9. **Başlangıç saati biçimi:** Değerler tırnak içinde ve sıfırla doldurulmamış (`'9:5:30'` biçiminde). `parse_onset_sec` tırnakları siler. İlk kurulumda bu yapılmadığı için 992 kaydın hiçbirinde başlangıç saati okunamadı ve tüm gece kesitleri 0 çıktı. Bu geçersiz manifest silinmedi; `data/derived/music_invalid_20261124_onset_unparsed/` klasörüne taşındı (`INVALID.txt`). WFDB başlıklarında başlangıç zamanı yok; tek kaynak CSV'dir.

**Uygunluk akışı (manifest, SHA256 `94deabacdfbf070e0edd96234fb974edd63515ec525969836878606faa635e6b`):**

| Adım | n |
|---|---|
| Tüm hastalar | 992 |
| Holter var ve kayıt dosyası mevcut | 936 |
| Sinüs ritmi | 651 |
| Pacemaker/CRT/bilinmeyen cihaz yok | 635 |
| Gece kesiti kayıt içinde | 634 |

- Uygun 635 hastadan 1'inde başlangıç saati yok. 627'sinde 6 saatlik gecenin tamamı kayıtta.
- Kovaryat eksikliği (ritim ve cihaz dışlamasından sonra): LVEF %0,3; kreatinin %0,2; sodyum %0,3; diğer çekirdek kovaryatlar %0; NT-proBNP %9,1. Bu oran bilgi amaçlıdır; §7'deki %10 kuralı analiz aşamasında, uygulama açıklaması 3'teki kohortta yeniden hesaplanır.

**Doğrulama:** `pytest -q -W error::FutureWarning` → 57/57 geçti (tırnaklı başlangıç saati için yeni test).

**Çalıştırılmayanlar:** Sinyal işleme ve analiz yapılmadı; ikisi de ayrı onay gerektirir.

### 13.2 Sinyal işleme (25 Kasım 2026; araştırmacı onayı: "başla")

**Kod:** `scripts/run_music_cohort.py --stage process`. Yalnızca sonlanımsız manifesti (özeti doğrulanarak) ve Holter kayıtlarını okur. Parametreler §6'dan alınmıştır, bu veride ayarlanmamıştır: 15 dakikalık pencere, artefakt ≤ %5, ≥ 550 atım, parabolik interpolasyon, en fazla 12 pencere (`np.linspace` ile eşit aralıklı), X→Y→Z derivasyon yedeği. Yalnızca §5'in 1–3. adımlarını geçen ve gece kesiti olan 634 kayıt işlendi. Yeni test: `test_runner_eligible_entries_filter`; `pytest` → 58/58 geçti.

**Deneme:** İlk 8 kayıtla yazmadan deneme yapıldı (kayıt başına yaklaşık 5 saniye). Deneme yalnızca okunan süreyi ve QC özetini doğrulamak içindi; hiçbir parametre değiştirilmedi.

**Sonuç (toplu QC):**
- 634 kayıt, hepsi 200 Hz; tam çalışma 7,9 dakika.
- Okunan gece süresi: medyan 6,00 saat, en az 3,28 saat.
- Kullanılan derivasyonun 12 sınırından önceki temiz pencere sayısı: medyan 20 (IQR 9–23).
- Kullanılan derivasyon: X 616, Y 11, Z 7. 71 kayıtta hiçbir derivasyon 2 temiz pencereye ulaşmadı (63'ünde 0, 8'inde 1 pencere); bunlar §5'in pencere kuralıyla elenir.
- ≥ 2 pencere: **563 / 634**.
- 563 kişide birincil ölçüt `pfc_rms_multi` ve diğer kontrol edilen ölçütlerde (`mean_rr`, `sdnn`, `rmssd`, `lhpac_robust_mi`, `dfa_alpha1`, `sampen`) eksik veya sonsuz değer yok.
- Not: `n_clean_windows` sütunu 12 sınırından sonraki sayıdır; sınırdan önceki sayılar `lead_clean_windows` sütunundadır.

**Dondurulmuş çıktılar:** `data/derived/music/process/` (`windows.csv`, `subjects.csv`, `qc.csv`; her birinin `.sha256` dosyası ve `process_run.json`). `subjects.csv` SHA256: `938bb67e65407214662a85aa785f68732365923caa128fcb8d9430f89f9e7f8d 4f2b00a6515bda77cf0443afa5d1c2ef9e6f50c7f68f2aee2245a16d40800b62`; betik SHA256: ``.

**Çalıştırılmayanlar:** Sonlanımlar birleştirilmedi, analiz yapılmadı; analiz aşaması henüz kodlanmadı ve ayrı onay gerektirir.

### 13.3 Analiz aşaması kodu (25 Kasım 2026; araştırmacı talimatı: "Kodla, çalıştırma")

**Durum:** Kod yazıldı ve yalnızca sentetik veriyle test edildi. Gerçek MUSIC sonlanımları okunmadı, analiz çalıştırılmadı. Gerçek çalıştırma ayrı onay gerektirir.

**Kod:**
- `src/hrv_dynamics/music_analysis.py`: `outcome_free_cohort` (§5 adım 1–4), `merge_outcomes` (§4; %1 durdurma kuralı), `complete_case` (§5 adım 5), `descriptive_hr`, `run_music_analysis`.
- `src/hrv_dynamics/music_protocol.py`: `read_subject_outcomes` (yalnızca analiz aşamasında; kimlik ve 4 sonlanım sütunu).
- `src/hrv_dynamics/mimic4wdb_analysis.py`: `fit_cox_model` ve `_standardise` fonksiyonlarına isteğe bağlı `binary` parametresi eklendi. Varsayılan davranış değişmedi.
- `scripts/run_music_cohort.py --stage analyze`: manifest ve işleme çıktılarının SHA256 özetlerini doğrular, sonlanımları ilk kez okur, kişi düzeyindeki tabloları `data/derived/music/analysis/`, toplu tabloları `results/music_*.csv` dosyalarına yazar, `results/music_primary_assessment.json` özetini oluşturur ve üzerine yazmayı reddeder.

**Uygulama açıklamaları** (protokolün açık bıraktığı noktalar; sonlanım verisi görülmeden belirlendi):
10. **Sıra:** NT-proBNP kuralı, §5'in 1–4. adımlarından geçen sonlanımsız kohortta, sonlanımlar birleştirilmeden önce uygulanır. Kod, bu aşamada bir sonlanım sütunu görürse durur.
11. **Tutarsız kayıt paydası:** §5'in 1–4. adımlarından geçen kohort. Sonlanımı eksik kayıtlar da dışlanır ve sayılır.
12. **Tam vaka:** Süre, olay, M0 kovaryatları ve 13 HRV ölçütünün tamamı (protokol v1 paneli, `lhpac_robust_mi` dahil). Kayıp oranı tam vaka adımından önceki kohorta göre hesaplanır.
13. **Çoklu imputasyon:** Tetiklenirse yalnızca birincil sonlanım için çalışır (m = 20, iç bootstrap 500, tohum 42). Sonlanım imputasyon modeline girmez.
14. **Kardiyak ölüm S2:** Nedeni bilinmeyen ölümler dışlanır; diğer kişiler ana analizle aynıdır.
15. **Keşif analizi (ani kardiyak ölüm, pompa yetmezliği):** Olay sayısı 10'dan azsa çalışmaz ve gerekçesi yazılır. Başarı ölçütü uygulanmaz.
16. **D1:** `assess_primary` ile aynı ölçütler raporlanır, ancak sonuç destekleyicidir; doğrulayıcı iddiaya girmez.
17. **Betimsel HR modeli:** M0 = klinik kovaryatlar + doğrusal HRV (`mean_rr`, `sdnn`, `rmssd`, `lf_hf_ratio`) + log(PFC). Sürekli terimler SD başına, ikili kovaryatlar birim başına. Wald GA, hasta düzeyinde 2.000 tekrarlı bootstrap GA ve Schoenfeld testi. PFC ≤ 0 olursa kod durur.
18. **Akış tablosu:** Her adımın kişi ve tüm nedenlere bağlı ölüm sayısı. Olay sayıları sonlanımlar birleştirildikten sonra hesaplanır; dışlama kararları bundan önce verilmiştir.
19. **Nakil:** Nakil olanların takip süreleri (n, medyan, IQR, min, max) özet dosyasında raporlanır (§4).

**Doğrulama (yalnızca sentetik):** `tests/test_music_analysis.py`, 5 test: elle hesaplanmış akış sayıları; sonlanım sütunu erken görülürse durma; %1 eşiğinin altında geçme, üstünde durma; dosya düzeyinde uçtan uca çalıştırma (NT-proBNP %13,7 eksik → M0 dışı, D2 çalışır; MI zorla çalıştırılır; kişi düzeyindeki tablolar `results/` dışında kalır; üzerine yazma reddedilir); değiştirilmiş işleme çıktısında SHA256 hatası. `pytest -q -W error::FutureWarning` → 63/63 geçti. Aynı büyüklükte (n = 563) sentetik veride bir model hiyerarşisi 1.000 bootstrap ile yaklaşık 12 saniye, betimsel HR 2.000 bootstrap ile yaklaşık 100 saniye sürdü. Sentetik sayıların bilimsel anlamı yoktur.

### 13.4 Geçersiz ilk analiz çalışması ve düzeltme (25 Kasım 2026)

**Ne oldu:** Araştırmacının "Çalıştır" onayıyla analiz gerçek veriyle çalıştırıldı (çıkış kodu 0). Akış tablosunda 563 uygun kişiden yalnızca 139'u "tutarlı sonlanım" adımından geçti; analiz kohortu 126 kişi ve 116 ölümdü. Bu, PhysioNet sayfasındaki sayılarla (992 kişide 266 ölüm) uyuşmuyor.

**Neden:** MUSIC v1.0.1'de hayatta kalanların `Exit of the study` değeri boş bırakılmış. Kod sözlüğü 0 = survivor diyor, ancak dosyada 0 hiç yok. Boş `Exit`, yalnızca `Cause of death` = 0 ile birlikte görülüyor ve sayısı (695) sayfadaki hayatta kalan sayısına eşit. `derive_music_outcomes` boş değeri eksik sonlanım saydığı için 424 kişi dışlandı. Kohort neredeyse yalnızca ölenlerden oluştu.

**Görülenler (açık beyan):** Geçersiz çalışmanın toplu çıktıları görüldü. Bunlar akış tablosu, NT-proBNP kuralı (563 kişide %9,6 eksik; M0'a girer), tam vaka kaybı (%9,4) ve birincil ΔC'dir: −0,0024, %95 GA −0,0064 ile 0,0017, n = 126. Bu sayılar seçilmiş ve yanlı bir kohorttan geldiği için yorumlanamaz ve sonuç olarak raporlanmayacak. Diğer tablolar (kardiyak, D1, keşif, HR, MI) dosyaya yazıldı ama incelenmedi.

**Düzeltme:** `derive_music_outcomes` artık `Exit` boş ve `Cause of death` = 0 olduğunda kişiyi hayatta kalan (0) sayıyor ve `exit_blank_read_as_survivor` bayrağını yazıyor. `Exit` boş ama neden 0 değilse veya neden de eksikse sonlanım eksik kalıyor. Düzeltme yalnızca kod sözlüğüne ve veri biçimine dayanıyor; geçersiz çalışmanın ΔC sonucuna bakılarak seçilmedi. Hiçbir analiz parametresi, kovaryat veya model değiştirilmedi. Düzeltmeden sonra 992 kişinin dağılımı: 726 ölmemiş, 205 kardiyak ölüm, 61 kardiyak dışı ölüm; nedeni bilinmeyen ölüm ve tutarsız kayıt yok. Bu sayılar PhysioNet sayfasıyla uyuşuyor (94 + 111 kardiyak, 61 kardiyak dışı; 695 + 11 + 20 ölmemiş).

**Sonuç:** Nedeni bilinmeyen ölüm olmadığı için kardiyak ölüm S1 ve S2 analizleri ana analizle aynı olacak. Bu durum sonuçlarda belirtilecek.

**Geçersiz çıktılar:** Silinmedi. Toplu dosyalar `results/invalid_20261125_music_exit_blank/` klasöründe (`INVALID.txt` ile), kişi düzeyindeki dosyalar `data/derived/music/analysis_invalid_20261125_exit_blank/` klasöründe.

**Doğrulama:** Yeni test `test_blank_exit_with_cause_zero_is_survivor`; `pytest -q -W error::FutureWarning` → 64/64 geçti.

**Yeniden çalıştırma:** Henüz yapılmadı. Doğrulayıcı analiz bir kez görüldüğü için yeniden çalıştırma araştırmacının ayrı onayını gerektirir. Raporda ilk çalışmanın geçersizliği ve görülen sayılar açıklanacak.

### 13.5 Geçerli analiz çalışması (25 Kasım 2026; araştırmacı onayı: "Yeniden çalıştır")

**Çalıştırma:** `scripts/run_music_cohort.py --stage analyze`, düzeltilmiş kodla (§13.4), 395 saniye. Girdi özetleri doğrulandı. Analiz modülü SHA256: `d7aea2514edb9c4ea95642ac84b1978145b366ef7f520f0e88dc09526d43df99`. Bütün sayılar `results/music_*.csv` ve `results/music_primary_assessment.json` dosyalarından alındı.

**Akış:** 992 → Holter ve kayıt 936 → sinüs ritmi 651 → cihaz 635 → gece kesiti 634 → ≥ 2 pencere 563 (126 ölüm) → tutarlı sonlanım 563 → tam vaka **508 (116 ölüm)**. Tutarsız kayıt yok; 424 kişide boş `Exit` hayatta kalan olarak okundu. NT-proBNP eksikliği %9,6 (M0'a girdi; D2 çalışmadı). Tam vaka kaybı %9,8 olduğu için çoklu imputasyon kendiliğinden çalıştı.

**Birincil ölçüt (tüm nedenlere bağlı ölüm, M3 ile M1):** ΔC = −0,0019; %95 GA −0,0042 ile 0,0001. İstatistiksel başarı ölçütü (alt sınır > 0) **karşılanmadı**; nokta tahmini klinik eşiğin (0,01) altında. C indeksi (katların ortalaması): M1 0,703, M3 0,702.

**Destekleyici analizler (M3 ile M1, ΔC ve %95 GA):**
- Çoklu imputasyon (n = 563, 126 ölüm, m = 20): −0,0021 (−0,0076 ile 0,0035).
- Kardiyak ölüm (88 olay): 0,0018 (−0,0093 ile 0,0141). Nedeni bilinmeyen ölüm olmadığından S1 ve S2 ana analizle aynı; kural gereği "duyarsız".
- D1, ölüm veya nakil (122 olay): 0,0018 (−0,0069 ile 0,0095).
- Keşif: ani kardiyak ölüm (41 olay) −0,0021 (−0,0093 ile 0,0059); pompa yetmezliği ölümü (47 olay) −0,0010 (−0,0034 ile 0,0013).
- M2 ile M0 (PFC'nin klinik + doğrusal HRV'ye eklenmesi): −0,0016 (−0,0042 ile 0,0009).

**Betimsel HR (log PFC, SD başına, M0 ile düzeltilmiş; 508 kişi, 116 ölüm):** 1,02; Wald GA 0,80–1,31; bootstrap GA 0,75–1,37 (2.000 tekrarın hepsi başarılı). Schoenfeld p = 0,21 (genel p = 0,59). Model yakınsadı.

**Yorum sınırları:** Bu, protokol v2'nin önceden belirlenmiş doğrulayıcı analizidir. Ancak ilk geçersiz çalışmanın birincil ΔC'si (§13.4) bu çalışmadan önce görüldü. Düzeltme yalnızca sonlanım kodlamasıydı, model veya parametre değişmedi; yine de bu sıralama raporlanmalıdır. Bootstrap GA model yeniden fit belirsizliğini içermez (§8).

### 13.6 Kayıt düzeltmesi (25 Kasım 2026)

§13.2'deki "Dondurulmuş çıktılar" satırında iki özet yanlış yere yazıldı (kabuk komutundaki bir hata). Doğrusu, `process_run.json` dosyasından: `subjects.csv` SHA256 `938bb67e65407214662a85aa785f68732365923caa128fcb8d9430f89f9e7f8d`; `run_music_cohort.py` (işleme anındaki) SHA256 `4f2b00a6515bda77cf0443afa5d1c2ef9e6f50c7f68f2aee2245a16d40800b62`. Çıktı dosyaları değişmedi.

### 13.7 Sonuç sonrası duyarlılık analizi (25 Kasım 2026)

Genişletilmiş ridge ceza ızgarası (0,01–10.000) ile birincil hiyerarşi yeniden çalıştırıldı. Tanım ve sonuç: `docs/music_duyarlilik_ceza_izgarasi.md`. Seçilen ceza yine 100; ΔC değişmedi. Bu analiz protokolde önceden belirlenmemişti.
