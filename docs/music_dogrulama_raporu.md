# MUSIC Doğrulama Raporu: PFC ve OTIA'nın Kalp Yetmezliğinde Ek Prognostik Değeri

**Tarih:** 25 Kasım 2026
**Protokoller:**
- `docs/music_protokol_v2.md`: PFC (`pfc_rms_multi`). 24 Kasım 2026'da onaylandı ve donduruldu.
- `docs/music_protokol_v3_otia.md`: OTIA (`otia_jsd`). 25 Kasım 2026'da onaylandı ve donduruldu.

**Tür:** Önceden belirlenmiş doğrulayıcı analiz. §5'teki açık beyanlar yorumun parçasıdır.
**Tablolar:** Tüm tablolar [`docs/music_dogrulama_raporu_tablolar.md`](music_dogrulama_raporu_tablolar.md) dosyasında (T1–T13).
**Kaynakça:** Doğrulanmış kaynaklar ve DOI'leri [`docs/music_kaynakca_dogrulama.md`](music_kaynakca_dogrulama.md) dosyasında. Bu dosya `scripts/make_music_report_tables.py` ile kayıtlı sonuç dosyalarından üretiliyor. Aşağıdaki sayılar o tablolardan alındı.

---

## 1. Özet

- **Soru:** Gece Holter EKG'sinden hesaplanan iki yeni HRV indeksi, kronik kalp yetmezliğinde tüm nedenlere bağlı ölümün ayırt edilmesini iyileştiriyor mu? İndeksler PFC ve OTIA. Karşılaştırma tabanı, klinik değişkenler ile doğrusal ve doğrusal olmayan yerleşik HRV ölçütlerinden oluşan M1 modeli.
- **Kohort:** MUSIC v1.0.1'den 508 hasta ve 116 ölüm (T1). Ritim, cihaz, gece penceresi ve tam vaka kuralları uygulandıktan sonra kalanlar bunlar.
- **Sonuç:** İki indeks de önceden belirlenmiş başarı ölçütünü karşılamadı (T9). Ölçüt, ΔC'nin %95 GA alt sınırının 0'ın üzerinde olmasıydı.
  - PFC: ΔC = −0,0019 (%95 GA −0,0042 ile 0,0001).
  - OTIA: ΔC = 0,0033 (%95 GA −0,0032 ile 0,0088).
- **Klinik eşik:** İki GA'nın üst sınırı da önceden belirlenen klinik eşiğin (ΔC ≥ 0,01) altında. Bu veride iki indeksin anlamlı bir katkı sağladığı dışlanabiliyor; ancak bootstrap GA'nın model yeniden fit belirsizliğini içermediği unutulmamalı (§6).
- **Destekleyici analizler:** Çoklu imputasyon, kardiyak ölüm, ölüm veya nakil ve indeksin M0'a eklenmesi. Hepsinin GA'sı 0'ı içeriyor (T8).
- **Betimsel HR:** Log ölçekte, SD başına, M0 ile düzeltilmiş.
  - PFC: 1,02 (Wald GA 0,80–1,31).
  - OTIA: 0,85 (Wald GA 0,69–1,05).
  - İki GA da 1'i içeriyor (T10, T11).

## 2. Ne çalıştırıldı

| Adım | Komut | Çıktı |
|---|---|---|
| İndirme doğrulaması | `python -I scripts/verify_physionet_sha256.py /Volumes/KIOXIA/Datasets/music/1.0.1 <rapor>` | 1.948 dosya doğru, 0 bozuk; eksikler yalnızca kullanılmayan yüksek çözünürlüklü EKG'ler |
| Manifest (sonlanım içermez) | `python scripts/build_music_manifest.py --music-dir … --out-dir data/derived/music` | `manifest.csv` + `.sha256`, `manifest_build.json` |
| Sinyal işleme (sonlanım görülmeden) | `python scripts/run_music_cohort.py --stage process --workers 8` | `data/derived/music/process/` (`windows`, `subjects`, `qc` + `.sha256`, `process_run.json`) |
| Analiz v2 (PFC) | `python scripts/run_music_cohort.py --stage analyze` | `results/music_*.csv`, `results/music_primary_assessment.json` |
| Analiz v3 (OTIA) | `python scripts/run_music_cohort.py --stage analyze --protocol v3` | `results/music_v3_*.csv`, `results/music_v3_primary_assessment.json` |
| Duyarlılık: ceza ızgarası (sonuç sonrası) | `python scripts/run_music_alpha_sensitivity.py` | `results/music_sens_alpha_models.csv`, `results/music_sens_alpha_summary.json` |
| Kat dışı tahminler ve bağımsız C hesabı | `python scripts/music_oof_crosscheck.py` | `data/derived/music/oof/oof_*.csv` + `.sha256`, `results/music_crosscheck.csv`, `results/music_crosscheck.json` |
| Rapor tabloları | `python scripts/make_music_report_tables.py` | `docs/music_dogrulama_raporu_tablolar.md` |

- Her analiz başlamadan önce manifestin ve dondurulmuş işleme çıktılarının SHA256 özetlerini doğruladı.
- Bootstrap tekrar sayıları: ΔC için 1.000, HR için 2.000. Çoklu imputasyonda m = 20; her imputasyonda iç bootstrap 500 tekrar.
- Çalışma süreleri: v2 395 saniye, v3 317 saniye.
- İlk v2 çalışması geçersizdi (§5.1). Çıktıları `results/invalid_20261125_music_exit_blank/` klasöründe duruyor.

## 3. Yöntem özeti

Ayrıntılar protokollerde. Burada yalnızca yorumu etkileyen noktalar var.

- **Veri:** MUSIC v1.0.1 (PhysioNet, açık erişim, ODbL). Ayaktan izlenen NYHA II–III kalp yetmezliği hastaları; 24 saatlik, 3 derivasyonlu, 200 Hz Holter kayıtları.
- **Gece penceresi:** Holter başlangıç saatinden hesaplanan 00:00–06:00 kesiti. Pencereler 15 dakikalık; artefakt oranı en fazla %5, en az 550 atım. Hasta başına en fazla 12 pencere eşit aralıkla seçildi; en az 2 pencere gerekti. Derivasyon sırası X → Y → Z; yalnızca sinyal kalitesine göre seçildi.
- **Dışlamalar:** Sinüs dışı Holter ritmi; pacemaker, CRT ya da türü bilinmeyen cihaz. ICD taşıyanlar analizde kaldı.
- **Sonlanım:** Birincil sonlanım tüm nedenlere bağlı ölüm. Kalp nakli olanlar nakil gününde, takipten çıkanlar son temasta sansürlendi.
- **Modeller:** Ridge Cox, iç içe 5 katlı çapraz doğrulama. Dış katlar olaya göre tabakalı, tohum 42. Harrell C ve eşleştirilmiş bootstrap ile ΔC hesaplandı.
  - M1: 11 klinik kovaryat (NT-proBNP dahil), 4 doğrusal HRV ölçütü ve 7 doğrusal olmayan HRV ölçütü (T6: 22 özellik).
  - M3: M1 + önerilen indeks (23 özellik).
- **Kör tasarım:** Manifest ve sinyal işleme, sonlanım sütunları hiç yüklenmeden yapıldı. NT-proBNP'nin modele girip girmeyeceği (eksiklik %9,6, eşik %10) sonlanımlar birleştirilmeden önce karara bağlandı (T3).

## 4. Bulgular

### 4.1 Kohort (T1–T5)

- **Akış (T1):** 992 hasta → Holter kaydı olan 936 → sinüs ritmi 651 → cihaz dışlaması sonrası 635 → gece penceresi 634 → en az 2 temiz pencere 563 → tam vaka 508.
- **En büyük kayıplar:** Ritim dışlaması (285 hasta) ve pencere kuralı (71 hasta).
- **Olay sayısı:** Ölümler 266'dan 116'ya indi. Sinüs ritmi kuralı ölümlerin orantısız bir kısmını dışladı: 253 ölümden 100'ü bu adımda çıktı (T1).
- **Sonlanım kodlaması (T2):** Tutarsız kayıt, eksik sonlanım ve nedeni bilinmeyen ölüm yok. Analiz edilen 563 hastadaki 6 nakil, 173 ile 1.080 gün arasında gerçekleşti.
- **Kohort özellikleri (T4):** Ölenler daha yaşlıydı; LVEF'leri daha düşük, NT-proBNP değerleri daha yüksekti; NYHA III oranları daha yüksekti. Bu, beklenen klinik örüntü.
- **Ham değerler (T4):** Ölen ve ölmeyenlerde PFC ve OTIA medyanları birbirine yakın: PFC 0,0985 ile 0,096; OTIA 0,0225 ile 0,0196.
- **Derivasyon (T5):** 563 hastanın 545'inde X derivasyonu kullanıldı.

### 4.2 Birincil ölçüt (T6, T7, T9)

| | PFC (v2) | OTIA (v3) |
|---|---|---|
| C, M1 (birleştirilmiş) | 0,7019 | 0,7019 |
| C, M3 (birleştirilmiş) | 0,7000 | 0,7052 |
| ΔC (M3 − M1) | −0,0019 | 0,0033 |
| %95 GA | −0,0042 ile 0,0001 | −0,0032 ile 0,0088 |
| İstatistiksel başarı (alt sınır > 0) | Hayır | Hayır |
| Klinik eşik (ΔC ≥ 0,01) | Hayır | Hayır |

- M1'in C indeksi iki protokolde birebir aynı. Bu, iki karşılaştırmanın aynı katlar ve aynı taban modelle yapıldığını gösteriyor.
- Klinik modelin ayırt ediciliği orta düzeyde (C yaklaşık 0,70).
- Yerleşik HRV ölçütleri de klinik modele çok az şey ekliyor: M0 0,6981, M1 0,7019 (T6). Bu yalnızca betimsel bir karşılaştırma; önceden test olarak belirlenmedi.

### 4.3 Destekleyici analizler (T8)

- **Çoklu imputasyon:** 563 hasta, 126 ölüm. Sonuçlar tam vaka analiziyle aynı yönde: PFC −0,0021; OTIA 0,0008. GA'ların ikisi de 0'ı içeriyor.
- **Kardiyak ölüm (88 olay):** PFC 0,0018; OTIA 0,0013. GA'lar geniş ve 0'ı içeriyor.
  - Nedeni bilinmeyen ölüm olmadığı için S1 ve S2 analizleri ana analizle aynı. v2'nin yorum kuralına göre sonuç "nedeni bilinmeyen ölümlere duyarsız".
- **Ölüm veya nakil (122 olay):** PFC 0,0018; OTIA −0,0018.
- **İndeks klinik + doğrusal HRV modeline (M0) eklendiğinde:** PFC −0,0016; OTIA −0,0015.
- **Yalnızca v2'de, keşif amaçlı:**
  - Ani kardiyak ölüm (41 olay): −0,0021.
  - Pompa yetmezliği ölümü (47 olay): −0,0010.
  - PFC + LH-PAC duyarlılık modeli: −0,0025.

  Hepsinin GA'sı 0'ı içeriyor.

### 4.4 Betimsel ilişki (T10, T11)

- **PFC, log ölçekte:** SD başına HR 1,02. Wald GA 0,80–1,31; bootstrap GA 0,75–1,37. Schoenfeld p = 0,21.
- **OTIA, log ölçekte:** SD başına HR 0,85. Wald GA 0,69–1,05; bootstrap GA 0,65–1,05. Schoenfeld p = 0,99.
  - Nokta tahmini, OTIA'nın daha yüksek olmasının daha düşük riskle ilişkili olabileceğini gösteriyor, ama GA 1'i içeriyor.
  - Hipotez yönsüzdü. Bu bulgu kanıt sayılmaz.
- **Klinik kovaryatlar:** Beklenen yönde ve iki modelde benzer. Örneğin NT-proBNP SD başına 1,74; amiodaron 2,31; NYHA III 1,59; yaş SD başına 1,37 (T10).
- **Kreatinin:** Schoenfeld p = 0,03. Bu, orantısız hazard olasılığına işaret eden tek tanı bulgusu. Genel testte sorun görülmedi (p = 0,59 ve 0,72).

### 4.5 Sonuç sonrası duyarlılık: ceza ızgarası (T12)

- **Neden yapıldı:** Bütün modellerde seçilen medyan ridge cezası, önceden belirlenen ızgaranın üst sınırındaydı (α = 100).
- **Ne yapıldı:** Izgara 10.000'e kadar genişletilip v2 ve v3 birincil hiyerarşileri yeniden çalıştırıldı.
  - Analizin tanımı çalıştırmadan önce yazıldı ve donduruldu (`docs/music_duyarlilik_ceza_izgarasi.md`).
  - Bu, sonuç sonrası tanımlanmış bir analizdir ve yalnızca betimseldir.
- **Sonuç:** İç CVPL hiçbir katta 300 veya daha büyük bir ceza seçmedi. M1 ve M3'te bütün katlar 100'ü seçti.
  - Bu yüzden C indeksleri ve ΔC değerleri asıl analizle birebir aynı: PFC −0,0019 (−0,0042 ile 0,0001); OTIA 0,0033 (−0,0032 ile 0,0088).
  - Yani α = 100, genişletilmiş ızgarada da en iyi değer. Birincil sonuçlar ızgaranın üst sınırına duyarsız.
- **Yeniden üretim:** Asıl ızgarayla yapılan yeniden çalıştırma, kayıtlı sonuçları farksız üretti.

## 5. Açık beyanlar ve sapmalar

### 5.1 Geçersiz ilk v2 çalışması

- **Ne oldu:** İlk çalışmada hayatta kalanların boş bırakılmış `Exit of the study` değeri "eksik sonlanım" olarak okundu. Kod sözlüğü hayatta kalanlar için 0 tanımlıyor, ama dosyada hücreler boş. Bu yüzden 424 hasta dışlandı ve analiz kohortu 126 hasta, 116 ölüme düştü.
- **Görülen sonuçlar:** Bu çalışmanın birincil ΔC'si görüldü: −0,0024 (%95 GA −0,0064 ile 0,0017).
- **Düzeltme:** Yalnızca sonlanım kodlaması değiştirildi; model ve parametreler aynı kaldı. Düzeltmeden sonra sayılar PhysioNet sayfasıyla uyumlu (`docs/music_protokol_v2.md` §13.4).
- **Sıra:** Düzeltilmiş çalışma bu bilgiden sonra yapıldı.

### 5.2 OTIA protokolü PFC sonucundan sonra yazıldı

- Protokol v3, MUSIC sonlanımları ve M1'in performansı biliniyorken yazıldı.
- OTIA'nın sonlanımla ilişkisine o ana kadar hiçbir veri setinde bakılmamıştı. Taslakta yalnızca OTIA'nın sonlanım içermeyen dağılımı kullanıldı.
- Yalnızca bir indeks önerildi. Gerekçeler:
  - SBF önceki sanat nedeniyle daha önce dışlanmıştı.
  - LH-PAC ve ERT sentetik testleri geçemedi.
- v3 §8 kuralı: Bundan sonra MUSIC'te başka bir indeks doğrulayıcı olarak test edilmeyecek.
- Bu nedenle v3 tamamen bağımsız bir doğrulama sayılmaz. Makalede iki test birlikte raporlanmalı.

### 5.3 Diğer beyanlar

- **MIMIC'ten etkilenen seçim:** Betimsel HR'de log(PFC) dönüşümü ve Wald ile bootstrap GA'larının birlikte raporlanması, MIMIC keşif sonuçları görüldükten sonra seçildi (v2 §10). Birincil ΔC analizi ham ölçekte yapıldı.
- **Uygulama açıklamaları:** Protokolün açık bıraktığı 19 nokta v2 §13'te kayıtlı. Hepsi sonlanım görülmeden belirlendi; §5.1'deki düzeltme bunun dışında. Bu noktalardan bazıları:
  - Boşluklu sütun adlarının normalleştirilmesi.
  - Ritim kodu 4'ün dışlanması.
  - Tırnaklı başlangıç saatlerinin okunması.
- **Ön kayıt:** Protokoller yerel olarak donduruldu (`docs/frozen/*.sha256`, UTC zaman damgalı). Herkese açık bir kayıt sistemine yüklenmediler; bu yüzden "ön kayıtlı" ifadesi kullanılamaz.

## 6. Sınırlılıklar

- **Ceza ızgarası:** Seçilen ridge cezası asıl ızgaranın üst sınırındaydı (α = 100; T6, T7). Sonuç sonrası duyarlılık analizinde ızgara 10.000'e kadar genişletildi ve yine 100 seçildi; sonuçlar değişmedi (§4.5, T12). 100 ile 300 arasındaki değerler denenmedi; optimum bu aralıkta olabilir ve bunun sonuçlara etkisi test edilmedi.
- **Bootstrap belirsizliği:** ΔC güven aralıkları, sabit kat dışı tahminler üzerinde hastaları yeniden örnekliyor. Modelin yeniden fit edilmesinden gelen belirsizliği içermiyor; gerçek belirsizlik daha geniş olabilir.
- **Seçilmiş kohort:** Ritim ve cihaz dışlamaları ölümlerin büyük kısmını çıkardı (T1). Sonuç yalnızca sinüs ritmindeki, pacemaker taşımayan hastalara genellenebilir.
- **Uyku evresi yok:** Gece penceresi uykuyu yalnızca yaklaşık olarak temsil ediyor.
- **Takip süresi (kısmen açıklandı):** Veri dosyasındaki takip süresinin medyanı tüm 992 hastada yaklaşık 59 ay; analiz kohortunda 1.839 gün (T4). PhysioNet sayfası ise "medyan 44 ay (Kasım 2008'e kadar)" diyor.
  - Veri, sayfadaki kapanış tarihiyle uyumlu: kayıt Nisan 2003 – Aralık 2004 arasında, kapanış Kasım 2008 ise hayatta kalanların takibi yaklaşık 1.430–2.070 gün olmalı. Verideki en uzun takip 2.065 gün; hayatta kalanların 5. yüzdeliği 1.405 gün. Kalan kısa takiplerin büyük olasılıkla takipten çıkan ve nakil olan hastalara ait olduğu düşünülüyor; bu ayrıca ayrıştırılmadı.
  - 44 aylık değer, Ağustos 2008'de, yani kapanıştan önce yayımlanan Cygankiewicz ve ark. (2008) çalışmasında da geçiyor (sinüs ritmindeki 651 hasta, medyan takip 44 ay; PubMed özeti). Bu nedenle 44 ay büyük olasılıkla daha erken bir veri kesimine ait. Bu bir çıkarımdır; veri setinin belgelerinde doğrulanmadı.
  - Makalede iki değer birlikte yazılmalı ve takip süresinin verinin kendisinden hesaplandığı belirtilmeli.
  - `days_4years` sütunu, anlamı belgelenmediği için kullanılmadı. Değerleri 1.460 günde kesiliyor; takip süresine 992 hastanın 289'unda eşit.
- **Tek ülke ve eski kohort:** Kayıtlar 2000'lerin ortasından. Tedavi standartları bugünden farklı.
- **Literatür:** MUSIC'te daha önce yayımlanmış HRV ve otonom belirteç çalışmaları var. Örneğin kalp hızı türbülansı sinüs ritmindeki hastalarda tüm nedenlere bağlı ölümü bağımsız olarak öngördü (Cygankiewicz ve ark., 2008). İskemik KY alt grubunda doğrusal olmayan HRV indeksleri yüksek riskli hastaları ayırt etti (Voss ve ark., 2013; ayırma analizi, sağkalım modeli değil). Bu çalışmanın sorusu yalnızca yeni indekslerin ek ayırt ediciliği; yerleşik doğrusal olmayan ölçütlerin zaten M1'de olduğu unutulmamalı. Kalp hızı türbülansı M1'de yok.
- **OTIA'nın yeniliği artımsal:** En yakın önceki yöntem TiROP (Martínez ve ark., 2018). Kaynakça DOI düzeyinde yeniden doğrulanmalı.

## 7. Önceki aşamalarla birlikte

| Aşama | Tür | PFC bulgusu |
|---|---|---|
| PhysioNet pilotu | Geliştirme, tanısal grup karşılaştırması | KKY ve yaşlılarda PFC daha düşük (`docs/physionet_pilot_raporu.md`) |
| MIMIC-IV keşif analizi | Keşif, 79 hasta, 28 ölüm | SD başına HR 1,23; Wald GA 0,95–1,58; bootstrap GA 1,03–3,04. Sonuç belirsiz, yön pilotun tersine (`docs/mimic4wdb_kesif_raporu.md`) |
| MUSIC, protokol v2 | Doğrulayıcı | Ek ayırt edicilik yok (§4.2) |
| MUSIC, protokol v3 (OTIA) | Doğrulayıcı (§5.2) | Ek ayırt edicilik yok (§4.2) |

- Tutarlı bulgu: Yeni indeksler, sinüs ritmindeki kalp yetmezliği hastalarında yerleşik klinik ve HRV ölçütlerinin ötesinde ölümü ayırt etmiyor.
- Pilottaki tanısal grup farkı, prognostik bir katkıya dönüşmedi.

## 8. Yayına hazırlık için gerekenler

Bu rapor bir iç sonuç raporudur, makale taslağı değildir. Makale için şunlar gerekli:

1. **Kaynakça:** Raporda kullanılan kaynaklar DOI düzeyinde doğrulandı (`docs/music_kaynakca_dogrulama.md`). Geri çekilme ve yağmacı dergi kontrolü yapılamadı (scite aboneliği yok). Voss ve ark. (2010) yalnızca künye olarak doğrulandı, içeriği okunmadı.
2. **Takip süresi:** Kısmen açıklandı (§6); makalede iki değer birlikte raporlanmalı.
3. **Dergi seçimi:** Hedef derginin yazım ve raporlama kurallarının, örneğin TRIPOD, doğrulanmış kaynaktan alınması.
4. **Sürüm kaydı:** Proje git deposu değil. Kod ve sonuçların sürüm kaydı için `git init` ayrı onay gerektirir.
5. **Ceza ızgarası duyarlılık analizi:** Yapıldı (§4.5). Makalede sonuç sonrası tanımlanmış bir analiz olarak belirtilmelidir.

## 9. Doğrulama durumu

**Yapılan kontroller:**
- SHA256 kontrolleri: indirilen dosyalar, manifest, dondurulmuş işleme çıktıları.
- M1 C indeksinin v2 ve v3'te birebir aynı olması.
- v2 ve v3 akış tablolarının ve tam vaka kohortlarının aynı olması. Tablo betiği bunları kontrol ediyor.
- Sonlanım dağılımının PhysioNet sayfasıyla uyumu.
- Cox modellerinin yakınsaması ve bootstrap tekrarlarında hata olmaması.
- Asıl ızgarayla yeniden çalıştırmanın v2 ve v3 birincil sonuçlarını farksız üretmesi (§4.5).
- Kat dışı tahminler kaydedildi; Harrell C ve ΔC bu dosyalardan ayrı bir uygulamayla yeniden hesaplandı ve kayıtlı değerlerle farksız çıktı. Farklı tohumlu, tabakasız bootstrap GA'ları da kayıtlı GA'lara çok yakın; örneğin PFC −0,00414 ile 0,00016 ve OTIA −0,00303 ile 0,00877 (T13).
- `pytest` → 70/70 geçti. Testler sentetik veriyle; bilimsel geçerliliği göstermezler.

**Yapılmayanlar:**
- Bağımsız hakem incelemesi yapılmadı. Bu rapordaki kontroller, yazarın kendi çapraz kontrolleridir.
- Sonuçlar ayrı bir yazılımla (örneğin R `survival` paketi) yeniden hesaplanmadı. C ve ΔC'nin yeniden hesabı aynı yazarın ayrı bir Python uygulamasıdır (T13); model fit'leri yeniden hesaplanmadı.
- Şekil üretilmedi.
