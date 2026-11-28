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
