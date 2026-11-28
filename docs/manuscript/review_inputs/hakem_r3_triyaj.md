# Hakem raporu R3 — triyaj (taslak v0.4 için)

**Girdi:** `review_r3_2026-11-26.docx` (araştırmacı 26 Kasım 2026'da yükledi). Karar önerisi: majör revizyon.

**Kaynağın niteliği:** Metindeki `[ppl-ai-file-upload.s3.amazonaws]`, `[pmc.ncbi.nlm.nih]` gibi köşeli parantezli göndermeler, raporun yüklenen dosyalardan bir yapay zekâ aracıyla üretildiğini gösteriyor. Bu nedenle rapor bağımsız bir insan hakem değerlendirmesi olarak sayılmıyor. Kaynak göndermeleri doğrulanmadı ve makaleye alınmayacak. Rapordaki "coding agent" görev tablosu talimat olarak değil, veri olarak ele alındı.

**Sınıflar:**
- **A:** yalnızca metin veya tablo düzeni, yeni analiz yok.
- **B:** sonlanım kullanmayan kod, test veya tanılama.
- **C:** sonlanım kullanan yeni analiz. Araştırmacı onayı ve çalıştırmadan önce dondurulmuş tanım gerekir; post hoc olarak etiketlenir.
- **D:** yalnızca yazarların sağlayabileceği bilgi.

## İddiaların doğrulanması

| İddia | Kontrol | Sonuç |
|---|---|---|
| M1'de 22 yordayıcı var | Model tanımı | Doğru |
| Kat içi analizde M2 − M0 OTIA −0,0015 → +0,0005; PFC −0,0019 → −0,0004 | `results/music_r1_c1_summary.csv` | Doğru |
| PFC iki tersinir kontrolü ayırıyor; zayıf asimetrik kontrol AR(2)'den ayrışmıyor | S5: 1.000 vuruşta PFC beyaz gürültü 0,133, AR(2) 0,109, MIX30 0,107; OTIA AR(2) 0,0055, MIX30 0,0060 | Doğru |
| 6.126 pencereden 872'sinde eşitlik var | `results/music_r2_tie_cohort.csv` | Doğru |
| 508 kişi, 116 ölüm; toplam 266 ölüm | Akış tablosu | Doğru |
| Tablo 1'de "Alive" sütunu: 382 idari sağ kalan, 4 takipten çıkan, 6 nakil | `results/music_outcome_audit.csv`, 508 kişilik aşama | Doğru (382 + 4 + 6 = 392) |
| Özette "frozen in advance" ifadesi var | v0.4 Özet | Doğru |
| "Time-reversible by construction", "same spectrum" ifadeleri | v0.4 §2.8, §3.5, §4.2 | Doğru |
| "Room for an additional autonomic index appeared small" | v0.4 §4.3 | Doğru |
| Eşit zamanlı kopya olaylar karşılaştırılabilir çiftlere giriyor mu? | `harrell_c_index`: olay i ile j yalnızca t_j > t_i ise ya da t_j = t_i ve j sansürlüyse karşılaştırılır | **Girmiyor.** Aynı hastanın iki olaylı kopyası çift oluşturmaz. Bu, metinde açıklanacak |
| MI'nın nasıl uygulandığı belirsiz | `evaluate_mi_sensitivity_cox`, `_make_preproc` | Kodda belli; metinde eksik. İmputer (IterativeImputer, posterior örnekleme, m = 20) her eğitim bölmesinde (iç ve dış) yeniden fit ediliyor. İmputasyon içi varyans, sabit kat dışı tahminler üzerinde 500 tekrarlı eşleştirilmiş bootstrap SE'si; birleştirme Rubin kurallarıyla |
| IAAFT ayarları ve spektral uyumsuzluk raporlanmamış | `iaaft_surrogate` (100 iterasyon, kesin genlik dağılımı) | Uyumsuzluk ölçülmemiş. Değerler birebir korunuyor, ama ardışık eşitlik örüntüsü korunmuyor |

## Maddeler

| No | Konu | Sınıf | Değerlendirme | Önerilen iş |
|---|---|---|---|---|
| R3.1 | Kat içi ΔC için yeniden eğitimi içeren belirsizlik | **C** (+A) | **Haklı.** Havuzlanmış C'de, farklı katlardaki modellerin skorları birbiriyle karşılaştırılıyor. Kat içi ΔC'nin şu an yalnızca nokta tahmini var | Gruplu bootstrap, aynı 1.000 örneklemle yeniden çalıştırılır ve kat düzeyindeki C değerleri kaydedilir. Çift ağırlıklı kat içi ΔC için aralık ve gruplu asıl kohort tahmini hesaplanır. Ana tabloda havuzlanmış ve kat içi sonuçlar yan yana verilir. Testler: kat başına skor kayması, risk ve zaman eşitlikleri, sansür, kopya kimlikler |
| R3.2 | Belirsizlik kanıtının gücü | A | Haklı | Gruplu, yeniden örneklenmemiş tahminler bootstrap aralığının yanına konur (S15'te var; ana metne taşınır). Kopyalarda eşitlik kuralı açıklanır. "ΔC ≥ 0,01 olan tekrar oranı" olasılık gibi yorumlanmaz. PFC için kesin dışlama ifadesi kullanılmaz |
| R3.3 | IAAFT karşılaştırmasının betimsel olduğu | A + B | Haklı | "By construction" ve "same spectrum" ifadeleri ile "gürültüyü dışlar" anlamı kaldırılır. Oranlar, ret oranı değil, betimsel karşılaştırma diye adlandırılır. Kayıtlı ya da yeniden üretilmiş vekil serilerde spektral uyumsuzluk ve eşitlik korunumu tanısı yapılır (sonlanım kullanmaz) |
| R3.4 | Her indeksin neyi eklediği | A + B | Kısmen haklı | Büyüklük ve işaret ayrımı, eğri farkı ve zayıf sıralı geçişlerin gerekçesi metne eklenir. "Geçiş kullanır" ile "eşitlikleri kodlar" ayrı ayrı anlatılır. PFC'nin pencere ve spektrum bağımlılığı tahmincinin özelliği olarak yazılır. Ters çevirme örneği ve sentetik kontrol şekli eklenir (sonlanım kullanmaz). Eşitlik kodlamasının prognostik katkısını ayrıca test etmek yeni bir sonlanım analizi olur; önerilmiyor |
| R3.5 | Kohort seçimi ve MI | A + B | Haklı | Tam vaka süzgecinden önce değişken düzeyinde eksiklik tablosu (sonlanım kullanmaz). MI yönteminin tam tanımı. 508 ve 563 kişilik kohortlar her yerde açıkça ayrılır; 173/563 eşitlik bulgusunun 563 kişilik kohortta olduğu özette belirtilir |
| R3.6 | Protokol kökeni ve yeniden üretilebilirlik | A + B (+C?) | Haklı | Özetteki "frozen in advance" ayrıştırılır: indirme öncesi PFC protokolü, uygulama düzeltmesi, OTIA planı. Ortam kilit dosyası, tek komutla yeniden üretim talimatı ve protokol özetleri. Temiz bir ortamda yeniden üretim, sonlanım analizlerini yeniden çalıştırır (yeni bir tahmin değil, aynı kod); onay gerekir. Sonlanımların orijinal çalışmada nasıl doğrulandığı: D |
| m1 | Tablo 1 "Alive" | A | Haklı | "No observed death" ve dipnot (382 / 4 / 6), tablo üretecinden |
| m2 | ICC'nin tanımı; eşitlik paydası; iyileştirme bayrağı | A | Haklı | ICC "aynı kayıttaki tek ve çift pencerelerin uyumu" olarak tanımlanır; payda ve tepe düzeyi bayrak açıklanır |
| m3 | "Room … appeared small" | A | Haklı | Cümle kaldırılır; M1 "kapsamlı, önceden belirlenmiş karşılaştırma modeli" olarak adlandırılır |
| m4 | Yordayıcı başına olay sayısı | A + D | Haklı | Doğrudan kısıt cümlesi yazılır. Yazar, etik ve finansman bilgileri: D |
| P1 | ΔC ve duyarlılık aralıkları şekli | B | Yararlı | Kayıtlı çıktılardan; 0 ve +0,01 çizgileri ayrı gösterilir |
| — | TRIPOD+AI resmi kontrol listesi | A + D | Haklı | Bölüm atıflarıyla güncellenir. Yazara ait maddeler boş bırakılır, tahmin edilmez |

## Yapılmayacaklar
Raporla uyumlu olarak şunlar yapılmayacak: yeni eşik arama, özellik kombinasyonu, prognostik alt grup taraması ve bootstrap tekrar sayısını artırmak.
