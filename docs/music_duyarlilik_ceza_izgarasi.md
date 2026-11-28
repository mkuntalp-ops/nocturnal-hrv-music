# MUSIC sonuç sonrası duyarlılık analizi: genişletilmiş ridge ceza ızgarası

**Durum:** Analiz tanımı, çalıştırmadan önce yazıldı ve donduruldu (SHA256: `docs/frozen/music_duyarlilik_ceza_izgarasi.sha256`). Araştırmacı ekleme ve çalıştırmayı 25 Kasım 2026'da onayladı ("Add it").
**Tür:** **Sonuç sonrası (post hoc) duyarlılık analizi.** Protokol v2 ve v3'te önceden belirlenmemişti. v2 ve v3 sonuçları görüldükten sonra tanımlandı. Doğrulayıcı bir test değildir ve birincil sonuçların yerini almaz.

## 1. Gerekçe

v2 ve v3'teki bütün MUSIC modellerinde iç çapraz doğrulamanın seçtiği medyan ceza, önceden belirlenen ızgaranın (0,01; 0,1; 1; 10; 100) üst sınırındaydı (α = 100; `docs/music_dogrulama_raporu_tablolar.md` T6, T7). Seçim sınırda kaldığında gerçek optimum ızgaranın dışında olabilir. Bu analiz, birincil ΔC sonuçlarının bu kısıta duyarlı olup olmadığını gösterir.

Ceza biçimi: `−l(b) + 0,5·α·‖b‖²`; `l` eğitim bölmesindeki toplam kısmi log olabilirliktir, özellikler standartlaştırılmıştır (`fit_cox_ridge`).

## 2. Tanım

- **Izgara:** 0,01; 0,1; 1; 10; 100; 300; 1.000; 3.000; 10.000. Asıl ızgaranın tamamını içerir ve üst sınırı 100 kat genişletir.
- **Kohort ve sonlanım:** v2 ve v3'ün tam vaka kohortu (508 kişi, 116 ölüm), tüm nedenlere bağlı ölüm.
- **Modeller:** v2 hiyerarşisi (önerilen `pfc_rms_multi`) ve v3 hiyerarşisi (önerilen `otia_jsd`); asıl analizdekiyle aynı özellikler.
- **Yöntem:** Asıl analizle aynı: iç içe 5 katlı çapraz doğrulama, dış katlar olaya göre tabakalı, tohum 42, iç CVPL ile ceza seçimi, Harrell C, 1.000 tekrarlı eşleştirilmiş bootstrap. Tek fark ızgaradır.
- **Raporlanacaklar:** Her model için C indeksleri, her dış katta seçilen α, M3 ile M1 ve M2 ile M0 için ΔC ve %95 GA.
- **Yapılmayacaklar:** Çoklu imputasyon, ikincil sonlanımlar ve betimsel HR bu analizde tekrarlanmaz.

## 3. Yorum kuralları (önceden)

- Sonuç yalnızca betimsel olarak, "sonuç sonrası duyarlılık analizi" diye raporlanır. Doğrulayıcı başarı ölçütü bu analize uygulanmaz.
- M3 ile M1 için ΔC'nin %95 GA alt sınırının 0'a göre tarafı asıl analizle aynı kalırsa: "Birincil sonuç ceza ızgarasının üst sınırına duyarsız."
- Taraf değişirse: "Birincil sonuç ceza ızgarasına duyarlı." Bu durumda asıl sonuç değiştirilmez, iki sonuç birlikte raporlanır ve yorum buna göre temkinli yapılır.
- Seçilen α yeni üst sınıra (10.000) da dayanırsa bu ayrıca belirtilir. Izgara bir daha genişletilmez.

## 4. Uygulama

- `evaluate_cohort_hierarchy` fonksiyonuna isteğe bağlı `alphas` parametresi eklenir; varsayılanı değişmez.
- `evaluate_nested_cv_cox` her dış katta seçilen α değerlerini `chosen_alphas` sütununa yazar.
- Çalıştırıcı: `scripts/run_music_alpha_sensitivity.py`. Dondurulmuş girdilerin özetlerini doğrular ve sonlanımları v2/v3 ile aynı fonksiyonlarla türetir. Çıktılar `results/music_sens_alpha_*.csv`, `results/music_sens_alpha_summary.json`; üzerine yazmaz.

---

## 5. Uygulama ve sonuç kaydı (dondurulmuş metinden sonra eklendi)

**Kod (25 Kasım 2026):** `cohorts.evaluate_cohort_hierarchy` fonksiyonuna `alphas` parametresi, `survival.evaluate_nested_cv_cox` fonksiyonuna `chosen_alphas` sütunu eklendi; varsayılanlar değişmedi. Çalıştırıcı `scripts/run_music_alpha_sensitivity.py`; asıl ızgarayla yeniden çalıştırmanın kayıtlı sonuçları birebir üretmesini şart koşar. Sentetik testler: 2 yeni test; `pytest` → 68/68 geçti.

**Sonuç:** `results/music_sens_alpha_models.csv`, `results/music_sens_alpha_summary.json`.
- Asıl ızgarayla yeniden çalıştırma v2 ve v3 sonuçlarını farksız üretti (en büyük mutlak fark 0).
- Genişletilmiş ızgarada M1 ve M3'ün bütün dış katlarında seçilen ceza yine 100; 300 ve üstü hiç seçilmedi. M0 ve M2'de bazı katlarda 10 seçildi (asıl analizdekiyle aynı).
- Sonuç olarak ΔC değerleri birebir aynı: PFC −0,0019 (−0,0042 ile 0,0001); OTIA 0,0033 (−0,0032 ile 0,0088).
- §3'e göre yorum: "Birincil sonuç ceza ızgarasının üst sınırına duyarsız." Seçilen ceza yeni üst sınıra dayanmadı.
