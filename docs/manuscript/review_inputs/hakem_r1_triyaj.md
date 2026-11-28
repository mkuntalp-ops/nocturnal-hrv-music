# Hakem raporu R1 — triyaj (taslak v0.1)

**Tarih:** 25 Kasım 2026
**Girdi:** `review_q1_2026-11-25.pdf` ve `review_q1_b_2026-11-25.docx` (aynı metin). Araştırmacının yüklediği, Q1 dergi hakemi tarzında yazılmış dış değerlendirme. Karar: majör revizyon.
**Raporun kendi beyanı:** Rapor yalnızca `music_manuscript_draft_v0.1.docx` üzerinden yazılmış; kod, protokoller ve hasta düzeyi çıktılar incelenmemiş. Kod maddeleri doğrulanmış hata değil, denetim talebi.
**Bu belgenin durumu:** Benim (analizi yapan tarafın) değerlendirmem. Bağımsız bir doğrulama değil.
**Raporun kaynak listesi:** Rapordaki bağlantılar (1–31) doğrulanmadı; makaleye kaynak olarak girmeden önce ayrıca kontrol edilmeli.

**Sınıflar:**
- **A** — Yalnızca metin değişikliği; analiz yok.
- **B** — Denetim, test veya sonlanım kullanmayan ölçüm analizi.
- **C** — Sonlanım kullanan yeni, sonuç sonrası analiz. Çalıştırmadan önce yazılı tanım ve dondurma gerekir; araştırmacı onayı gerekir.

## 1. Rapordaki olgusal iddiaların kontrolü (25 Kasım 2026)

| İddia | Kontrol | Sonuç |
|---|---|---|
| 563 kişide 126 ölüm, 437 ölmeyen; 424 boş çıkış kodu; kalan 13 kaydın dağılımı belirsiz | 563 kohortta çıkış kodu × sonlanım hücresi çapraz tablosu | 13 kayıt = 7 takipten çıkan (çıkış 1) + 6 nakil (çıkış 2). Çelişki yok |
| Geçersiz ilk çalışmadaki n = 126'nın hangi aşamaya ait olduğu belirsiz | v2 §13.4 kaydı | Geçersiz çalışmada "tutarlı sonlanım" adımında 139 kişi kaldı, tam vaka sonrası 126 (116 ölüm). Geçerli çalışmadaki 563 → 126 ölüm ile karıştırılabilir; makalede açıkça ayrılmalı |
| Bileşik sonlanımda 122 olay | 508 tam vaka kohortunda çıkış kodları | 116 ölüm + 6 nakil = 122; 6 naklin hepsi tam vaka kohortunda. Ayrıca 4 takipten çıkan, 382 boş kod (hayatta) |
| OTIA'da M2 ile M0: havuzlanmış fark ≈ −0,0016, kat ortalaması farkı ≈ +0,0005 | Kayıtlı sonuçlar | Doğru: havuzlanmış −0,0015, kat ortalaması +0,0005. Birincil karşılaştırmalarda yön aynı: PFC havuzlanmış −0,0019 / kat ortalaması −0,0004; OTIA +0,0033 / +0,0039 |
| OTIA'nın eşitlik kodlaması parabolik iyileştirme ve PCHIP sonrası anlamını yitirebilir | `otia.py`: `tie_tol = 1e-9` (mutlak, ms); 563 kişide `otia_tie_rate` | **Rapor haklı ve bu önemli.** Eşitlik oranı 563 kişinin 481'inde 0, medyan 0, en yüksek 0,56; yalnızca 82 kişide sıfırdan büyük. OTIA'nın ayırt edici özelliği bu veride çoğu hastada etkin değil. 82 kişideki eşitliklerin kaynağı (ör. parabolik iyileştirmenin uygulanamadığı vuruşlar) bilinmiyor; denetlenmeli |

## 2. Yorumlar ve değerlendirme

| No | Yorum (özet) | Değerlendirmem | Sınıf | Önerilen iş |
|---|---|---|---|---|
| R1.1 | GA'lar sabit kat dışı tahminlere dayanıyor; "klinik açıdan önemli iyileşme dışlandı" ifadesi bu kanıtı aşıyor | **Katılıyorum.** Discussion §4.1'de "Both confidence intervals excluded the prespecified clinically relevant improvement" yazıyor; bu, model yeniden fit belirsizliğini içermeyen bir aralık için fazla güçlü | A + C | A: İfadeyi daralt. C: Yeniden eğitimli belirsizlik analizi (R1.3) |
| R1.2 | Havuzlanmış C, katlar arası skor kaymasına duyarlı; kat içi ve çift ağırlıklı ΔC raporlanmalı | **Katılıyorum.** Kayıtlı kat dışı tahminlerden hesaplanabilir; yeni model fit gerekmez | C (hafif) | Kat içi ΔC, karşılaştırılabilir çift sayıları ve çift ağırlıklı özet; sentetik skor kayması testi |
| R1.3 | Tekrarlı iç içe CV ile bölme duyarlılığı; ayrıca yeniden eğitimli belirsizlik analizi, önce tahmin edilen nicelik tanımlanarak | **Katılıyorum.** Tekrar yüzdelikleri GA diye sunulmamalı | C | Önce tasarım notu (tohum listesi, tekrar sayısı, tahmin edilen nicelik, raporlama kuralı), dondurma, sonra çalıştırma. Tahmini süre: tekrar başına yaklaşık 12 saniye × 2 indeks |
| R1.4 | 0,01 eşiği klinik karara bağlanmamış; "clinical relevance threshold" yerine "prespecified benchmark" denmeli | **Kısmen katılıyorum.** Protokolde "klinik anlamlılık" eşiği olarak geçiyor; ancak klinik gerekçesi belgelenmemiş | A | "Prespecified benchmark (ΔC ≥ 0.01)" de; protokoldeki adın bu olduğunu ve gerekçelendirilmediğini belirt |
| R1.5 | OTIA eşitlik kuralı; ham ızgara, alt örnek iyileştirmesi ve interpolasyon sonrasında eşitlik oranları; tersinir serilerde JSD'nin sonlu örneklem tabanı | **Katılıyorum** (yukarıdaki kontrol) | B | Eşitlik oranlarını işleme aşamasına göre raporla; 82 kişinin kaynağını denetle; sentetik tersinir serilerde JSD tabanı. Makalede OTIA'nın eşitlik kodlamasının bu veride çoğunlukla etkin olmadığını yaz |
| R1.6 | PFC tanımının ayrıntıları (koordinatlar, ızgara sınırları, curl operatörü, doluluk ağırlığı); tersinir serilerde kalan PFC'nin pencere uzunluğuyla değişimi | **Katılıyorum.** Ayrıntılar kodda var, metinde eksik; sentetik raporda tek koşul var | A + B | A: Yöntemi kodla birebir tanımla. B: Pencere uzunluğu × tersinir süreç sentetik deneyi |
| R1.7 | Pozitif ve negatif kontroller; hasta içi pencere tekrarlanabilirliği; işleme ayarlarını sonuca göre seçmeme | **Katılıyorum.** Tekrarlanabilirlik `windows.csv` ile sonlanım kullanmadan hesaplanabilir | B | Pencereler arası ICC veya ikiye bölme güvenilirliği (PFC, OTIA ve karşılaştırma için SDNN/RMSSD). Ayar değişikliği yok |
| R1.8 | Ham koddan olay göstergesine uzanan denetim tablosu; 563/126, 424, 13, geçersiz 126, 508/116, 508/122 uzlaştırması | **Katılıyorum.** Uzlaştırma yukarıda yapıldı; koddan üretilen bir tablo olarak eklenmeli | B | `cohort/outcome audit` tablosunu betikle üret; analiz tablosuna kimlik benzersizliği, birleştirme kardinalitesi ve süre kontrolleri ekle |
| R1.9 | v2 ve v3 aynı kanıt düzeyinde sunulmamalı; "outcome-blind" yalnızca sinyal işleme ve özellik çıkarımı için; S2 başlığı | **Katılıyorum.** Abstract'ta "frozen before outcome data were accessed (PFC)" yazıyor; doğru ama ilk geçersiz çalışma nedeniyle eksik | A | Kanıt düzeylerini ayrı yaz; S2: "recomputation using a separate implementation" |
| R1.10 | Seçilmiş kohort; hedef popülasyon sinüs ritmi ve yeterli gece Holter'ı olanlar | **Katılıyorum** | A | Başlık, abstract ve sonuçta popülasyonu açıkça daralt |
| R1.11 | Kalibrasyon: araştırma sorusu ayırt edicilikle sınırlanırsa şart değil; mutlak risk iddiası olmamalı | **Katılıyorum.** Taslakta mutlak risk iddiası yok; TRIPOD notunda "gap" olarak duruyor | A | Soruyu açıkça ayırt edicilikle sınırla; kalibrasyonu yapma (ayrı soru olmadıkça) |
| R1.12 | Kardiyak ölümde nedene özgü Cox ayrımını, rakip riskli mutlak olasılıkla karıştırmama | **Katılıyorum.** Taslakta nedene özgü olduğu yazıyor; mutlak olasılık yok | A | Bir cümleyle açıklığa kavuştur |
| R1.13 | Genel TRIPOD notları yerine güncel TRIPOD+AI kontrol listesi | **Katılıyorum.** Kontrol listesi metni henüz alınmadı; kaynak doğrulanmalı | A/B | TRIPOD+AI yayınını ve kontrol listesini doğrula; maddeleri doldur |
| R1.14 | Başlık ve abstract sonucu önerisi | **Büyük ölçüde katılıyorum** | A | Önerilen başlık ve sonuç cümlesini temel al |
| R1.15 | Harrell C birim testleri (skor yönü, bağlı skorlar, eşit süreler, sansür) | **Kısmen yapıldı.** El hesabı örneği ve bağlı değerli rastgele veri testi mevcut | B | Skor yönü ve eşit süre/sansür kombinasyonları için açık testler ekle |
| R1.16 | Çoklu imputasyon hattının denetimi (katların sabit tutulması, Rubin havuzlaması, sonlanımın imputasyona girmemesi) | **Katılıyorum.** Kod katları sabit tutuyor; sonlanımın imputasyon modeline girmediği kodla belgelenmeli | B | Kod incelemesi ve küçük bir test; raporda açıklama |
| R1.17 | Her katta α, optimizasyon yakınsaması ve skorların kaydı | **Kısmen yapıldı.** `chosen_alphas` kaydediliyor; yakınsama sağlanmazsa fit hata veriyor (sessiz başarısızlık yok) | B | Yakınsama bilgisini çıktıya yaz |
| R1.18 | Eksiklik ve dışlama nedenleri; ters Kaplan–Meier takibi; belirli bir τ'da Uno C | Eksiklik ve dışlama zaten raporlanıyor. Ters KM betimsel; Uno C yeni bir analiz | B (ters KM) + C (Uno C) | Ters KM medyan takibini ekle; Uno C'yi yalnızca onaylanırsa ve τ önceden sabitlenirse yap |
| R1.19 | Hasta düzeyi veri ve kat dışı skorlar genel depoya konmasın | **Katılıyorum.** MUSIC açık veri (ODbL), ancak türetilmiş hasta düzeyi tablolar yine de depo dışında tutulmalı | — | `git init` yapılırsa `data/derived/` hariç tutulur |

## 3. Kendi ek bulgum

- **OTIA'nın ayırt edici özelliği etkin değil:** OTIA'nın eşitlik kodlaması 563 kişinin yalnızca 82'sinde etkin. Diğerlerinde OTIA, eşitliksiz bir ordinal geçiş tersinmezlik ölçüsüne indirgeniyor; yani TiROP benzeri bir ölçüye çok yaklaşıyor. Bu, olumsuz sonucun yorumunu değiştirir. Test edilen şey, pratikte eşitlik kodlamasının katkısı değil, ordinal geçiş tersinmezliğinin katkısı. Makalede açıkça yazılmalı.

## 4. Önerilen sıra

1. **A (hemen yapılabilir):** R1.1, R1.4, R1.6 metin kısmı, R1.9, R1.10, R1.11, R1.12, R1.14 ve OTIA eşitlik bulgusu → taslak v0.2.
2. **B (sonlanım kullanmaz):** R1.5, R1.6 sentetik, R1.7, R1.8, R1.15, R1.16, R1.17, ters KM.
3. **C (onay gerekir):** R1.2, R1.3 ve isteğe bağlı Uno C. Her biri için önce yazılı tanım ve dondurma; sonuç sonrası olarak etiketlenir.

## 5. Uygulama durumu (25 Kasım 2026; araştırmacı onayı: "Hepsi")

| No | Durum | Kanıt |
|---|---|---|
| R1.1 | Yapıldı: çıkarım daraltıldı; yeniden eğitimli bootstrap çalıştırıldı (C3). OTIA için ölçüt düzeyinde bir artış dışlanamıyor | v0.2 Abstract, §4.1; S10 |
| R1.2 | Yapıldı (C1) | S8 |
| R1.3 | Yapıldı (C2, C3); tekrar dağılımı GA diye sunulmadı | S9, S10 |
| R1.4 | Yapıldı: "prespecified benchmark" | v0.2 §2.7 |
| R1.5 | Yapıldı: eşitlik denetimi; eşitlikler, parabolik iyileştirmenin uygulanamadığı vuruşlardan geliyor | S4; `scripts/music_otia_tie_audit.py` |
| R1.6 | Yapıldı: PFC tanımı ayrıntılandırıldı; sentetik kontroller. PFC'nin sonlu örneklem tabanı MUSIC değerleriyle örtüşüyor | v0.2 §2.5; S5 |
| R1.7 | Yapıldı: pozitif ve negatif kontroller, pencere tekrarlanabilirliği, korelasyonlar | S5–S7 |
| R1.8 | Yapıldı: sonlanım denetim tablosu; birleştirme kardinalitesi, kimlik, süre ve iç içe olay kontrolleri koda eklendi | S3; `music_analysis.merge_outcomes` |
| R1.9 | Yapıldı | v0.2 §2.2; S2 başlığı |
| R1.10 | Yapıldı | v0.2 başlık, §2.3, sonuç |
| R1.11 | Yapıldı: soru ayırt edicilikle sınırlandı; kalibrasyon yapılmadı | v0.2 §1, §4.4 |
| R1.12 | Yapıldı | v0.2 §2.4 |
| R1.13 | Yapıldı: TRIPOD+AI doğrulandı, kontrol listesi eşlemesi hazırlandı; açık maddeler işaretli | `tripod_ai_checklist_music.md` |
| R1.14 | Yapıldı: önerilen başlık ve sonuç cümlesi temel alındı | v0.2 |
| R1.15 | Yapıldı: skor yönü, eş zamanlı olay ve sansür testleri | `tests/test_music_analysis.py` |
| R1.16 | Yapıldı: imputasyon modelinin yalnızca öngörücüleri gördüğünü doğrulayan test | aynı dosya |
| R1.17 | Kısmen: seçilen α kaydediliyor; yakınsamazsa fit hata veriyor. Yakınsama bilgisi ayrıca kaydedilmedi | — |
| R1.18 | Yapıldı: ters Kaplan–Meier ve Uno C (C4) | S11; §2.4 |
| R1.19 | Kural kaydedildi | — |
