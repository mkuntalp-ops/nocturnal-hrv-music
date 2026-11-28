# Hakem raporu R2 — yorum → değişiklik → kanıt matrisi (taslak v0.3; R2.2c için v0.4)

**Girdi:** `bu_son_versiyon_2026-11-25.docx` — araştırmacının yüklediği ikinci tur değerlendirme. Raporda v0.2, v0.1 ve R1 ile karşılaştırılıyor. Karar: hedefli majör revizyon.
**Raporun kaynak bağlantıları** (1–17) doğrulanmadı ve makaleye kaynak olarak alınmadı. Tek istisna Schreiber ve Schmitz (1996): Crossref ile ayrıca doğrulandı.

| No | Yorum | Değerlendirme | Değişiklik | Kanıt |
|---|---|---|---|---|
| R2.1a | PFC: AR(2) ile beyaz gürültü, hasta PFC'sinin tahmin hatası olduğunu göstermez; tek sentetik pencere hasta medyanıyla karşılaştırılmış | **Haklı.** v0.2'deki "mainly reflects", "captured little irreversibility" ve "PFC values overlapped" ifadeleri fazla güçlüydü | Pencere eşleşmeli IAAFT vekil serileri (sonlanım kullanmaz) eklendi. **Sonuç tersine döndü:** gözlenen PFC, vekil seriden hastaların %96'sında yüksek. İfadeler kaldırıldı, yerine "doğrusal-tersinir referansın ötesinde yapı var; tersinmezliğe özgü olduğu gösterilmedi" yazıldı | S13, S14; `scripts/music_r2_measurement_checks.py`; v0.3 §3.5, §4.2 |
| R2.1b | OTIA "above its synthetic floor" ifadesi tablodan çıkmıyor | **Haklı.** Kuantize AR(2)'nin 95. yüzdeliği (0,0265) hasta medyanının (0,0201) üstündeydi | İfade kaldırıldı. Eşleşmeli vekil serilere göre OTIA hastaların %99'unda yüksek; aynı yorum sınırıyla raporlandı | S13; v0.3 §3.5 |
| R2.1c | "Tie handling applied in only 82 of 563" yanlış olabilir; pencere medyanı 0 olsa da tek tek pencerelerde eşitlik olabilir | **Haklı; benim hatam.** En az bir pencerede eşitlik 173 hastada var; 82, pencere medyanı > 0 olan hasta sayısı | Özet ve sonuçlar düzeltildi; tüm kohort sayıları eklendi | S12; v0.3 Abstract, §3.5 |
| R2.1d | "Izgarada kalan RR" ile "iyileştirilmemiş R tepesi" aynı değişken değil | **Haklı** | Tepe düzeyinde bayrak eklendi (iyileştirilmiş zaman tam olarak örnek ızgarasında). S4'teki RR ölçüsü "proxy" olarak etiketlendi | S12 (`share_peaks_unrefined`); S4 açıklaması |
| R2.1e | Sentetik üreteçlerin denklemleri, parametreleri ve kuantizasyon belgelenmeli | **Haklı** | S5 açıklamasına denklemler ve parametreler eklendi | S5 |
| R2.2a | 200 tekrarda her kuyruk yaklaşık 5 tekrara dayanıyor; aralık 0,01 çevresinde kesin sınır gibi kullanılmamalı | **Haklı** | "Approximate bootstrap percentile range" adı verildi; kuyruk sınırlılığı yazıldı | v0.3 §2.7, §3.4, S10 |
| R2.2b | Gruplu bölmenin iç ve dış katlarda uygulanışı ve kopyaların ağırlığı yeniden üretilebilir biçimde yazılmalı | **Haklı** | Yöntem ayrıntıları eklendi | v0.3 §2.7; S10 |
| R2.2c | Kodda iddiaları doğrulayan kontroller, tekrar başına benzersiz hasta sayısı, 1.000 tekrar, gruplu bölücünün asıl 508 hastadaki sonucu | **Haklı.** Araştırmacı onayıyla (26 Kasım 2026) önce tanım yazılıp donduruldu, sonra çalıştırıldı | B = 1.000; her dış ve iç bölmede kod içi kontrol; tekrar başına kayıt; yüzdelik sınırları için Monte Carlo sınırları; gruplu bölücü asıl kohortta. İlk 200 tekrar eski çalışmayı birebir verdi, başarısız tekrar yok. Aralıklar: PFC −0,0098 ile 0,0081; OTIA −0,0083 ile 0,0141. Uyum kuralına göre sonuç değişmedi. PFC'nin üst sınırının Monte Carlo belirsizliği 0,01'i içeriyor; metinde belirtildi | S10, S15; `docs/music_r2_yeniden_egitimli_bootstrap_tanim.md`; `scripts/run_music_r2_refit_bootstrap.py`; v0.4 §2.7, §3.4, §4.1, §4.4 |
| R2.2d | Metin önerileri: "estimated gains were small…"; "do not capture refitting variability and were narrower than…" | **Katılıyorum** | Uygulandı | v0.3 §4.1, §4.4 |
| R2.3a | "Rhythm and device exclusions removed most deaths" yanlış | **Haklı; benim hatam.** Bu iki adım 253 ölümün 104'ünü (ritim 100, cihaz 4), bütün adımlar 266 ölümün 150'sini çıkarıyor | Düzeltildi | Tablo 2; v0.3 §4.4 |
| R2.3b | "Supportive analyses agreed" ve "PFC null across all analyses" fazla geniş; Uno ΔC −0,0024'ün GA'sı sıfırın hemen altında | **Haklı** | "No demonstrated incremental improvement" çerçevesi kullanıldı; nokta tahminlerinin işaretinin değiştiği ve Uno sonucunun zarar kanıtı olmadığı yazıldı | v0.3 §4.1, §3.4 |
| R2.3c | S2'deki M2_Sensitivity tanımsız | **Haklı** | Tanımlandı: v2 protokol panelindeki duyarlılık modeli, M0 + PFC + LH-PAC. Yöntemlerde ve S2 açıklamasında yer alıyor | v0.3 §2.7; S2 |
| R2.3d | Kod deposu, dondurulmuş protokoller, etik metni ve TRIPOD+AI kaydı gönderimden önce tamamlanmalı | Katılıyorum | **Açık.** Etik metni, finansman ve yazar bilgileri araştırmacıdan; depo için `git init` onayı gerekiyor | `tripod_ai_checklist_music.md` |
| R2.4 | Önerilen sonuç metni | **Büyük ölçüde katılıyorum.** Ancak PFC cümlesi yeni vekil seri sonucuyla çelişiyor | Sonuç, vekil seri bulgusuna göre uyarlanarak yazıldı | v0.3 Abstract, §5 |
| R2.5 | S8'e kat başına ΔC ve karşılaştırılabilir çift sayısı eklenmeli | **Katılıyorum** | Eklendi | S8 |

**Sonlanım kullanmayan yeni analizlerin doğrulaması:**
- 563 hastanın hepsinde yeniden kurulan pencereler, kayıtlı PFC ve OTIA değerlerini birebir verdi (`patients_windows_reproduced` = 563).
- IAAFT vekil serileri hasta başına sabit tohumla üretildi.
