# MUSIC hakem revizyonu R2: yeniden eğitimli bootstrap'ın kontrollerle tekrarı (C3b)

**Durum:** Çalıştırmadan önce yazıldı ve donduruldu (SHA256: `docs/frozen/music_r2_yeniden_egitimli_bootstrap_tanim.sha256`). Araştırmacı 26 Kasım 2026'da onayladı ("Yeniden çalıştır").
**Tür:** Sonuç sonrası (post hoc), betimsel duyarlılık analizi. v2, v3 ve R1 C3 sonuçları görüldükten sonra, hakem raporu R2'ye (madde R2.2c) yanıt olarak tanımlandı. Birincil sonuçların yerini almaz; doğrulayıcı başarı ölçütü uygulanmaz.
**Dayanak:** `docs/music_r1_ek_analizler_tanim.md`, C3. Bu belgede yazılmayan her ayrıntı C3 ile aynıdır.

## 1. Değişmeyenler

- Kohort: tam vaka kohortu (508 kişi, 116 ölüm), tüm nedenlere bağlı ölüm.
- Modeller: M0, M1, M2 ve M3; PFC ve OTIA için. Özellikler v2 ve v3 ile aynı.
- Ceza ızgarası: asıl ızgara (0,01–100).
- Gruplu iç içe CV: dış 5 kat ve iç 3 kat `StratifiedGroupKFold`; grup = asıl hasta kimliği; dış tohum 42, iç tohum 42 + kat.
- Her eğitim bölmesinde imputasyon, ölçekleme ve ceza seçimi yeniden yapılır.
- Bootstrap: hasta düzeyinde, olaya göre tabakalanmamış.
- Başarısız örneklem kuralı (atlanır, sayılır, %5'i aşarsa "güvenilmez") ve uyum kuralı C3 ile aynı.

## 2. Değişenler

1. **Tekrar sayısı:** B = 1.000. Tohum C3 ile aynı (20261126) ve örneklemler aynı sırayla çekilir; böylece ilk 200 örneklem C3'ün örneklemleriyle birebir aynıdır.
2. **Yeniden üretim kontrolü:** 0–199 numaralı örneklemlerin bütün C değerleri, kayıtlı C3 değerlerine (`results/music_r1_c3_replicates.csv`) mutlak 1e-12 toleransla eşit olmalıdır. Eşit değilse analiz raporlanır ama C3'ün yerine geçmez; fark araştırılır.
3. **Kod içi kontroller.** Her dış ve iç bölmede aşağıdakiler sağlanmalıdır. Sağlanmazsa çalışma durur; bu bir kod hatası sayılır, başarısız örneklem değildir.
   - Hiçbir grup hem eğitim hem test bölümünde bulunmaz.
   - Dış katlarda her satır tam bir kez test bölümüne düşer.
4. **Örneklem başına kayıt:**
   - benzersiz hasta sayısı;
   - satır düzeyinde ve benzersiz hasta düzeyinde olay sayısı;
   - bir hastanın en çok kopya sayısı;
   - dış test katlarının en küçük ve en büyük satır sayısı ve en küçük olay sayısı;
   - her model ve dış kat için seçilen ceza;
   - başarısızlık nedeni.
5. **Özet:**
   - ΔC'nin (M3 − M1 ve M2 − M0) medyanı, 2,5 ve 97,5 yüzdelikleri ("yeniden eğitimi içeren yaklaşık bootstrap yüzdelik aralığı"), ΔC ≥ 0,01 olan örneklem oranı.
   - Yüzdelik sınırlarının Monte Carlo belirsizliği: sıralı ΔC değerlerinde, Binom(B, 0,025) ve Binom(B, 0,975) dağılımlarının 0,5 ve 99,5 yüzdeliklerine karşılık gelen sıra istatistikleri. Bu, yalnızca B'nin sonlu olmasından gelen belirsizliği gösterir.
6. **Gruplu bölücünün asıl kohorttaki sonucu:** Gruplu iç içe CV, bootstrap yapılmadan asıl 508 hastada çalıştırılır. Her hasta kendi grubudur; tohum 42. M0–M3 havuzlanmış Harrell C ve ΔC, birincil analizin kayıtlı değerleriyle (`results/music_primary.csv`, `results/music_v3_primary.csv`) yan yana raporlanır. Bu karşılaştırma için GA hesaplanmaz. Fark yalnızca bölücü değişikliğinin etkisini gösterir: `StratifiedGroupKFold` tek kişilik gruplarla `StratifiedKFold` ile aynı katları üretmeyebilir.

## 3. Raporlama

- Makalede C3b aralığı, sonucu ne olursa olsun, C3 aralığının yerine verilir.
- C3'ün sonucu (200 tekrar) kayıtta kalır. Uyum kuralına göre iki sonuç farklıysa makalede ikisi de yazılır.
- Kod: `scripts/run_music_r2_refit_bootstrap.py`. R1 betiği değiştirilmez; R1 çalışmasının kayıtlı betik özeti geçerli kalır.
- Çıktılar: `results/music_r2_c3b_*.csv` ve `results/music_r2_c3b_summary.json`. Var olan dosyaların üzerine yazılmaz.

---

## Sonuç kaydı (dondurulmuş metinden sonra eklendi, 26 Kasım 2026)

**Çalıştırma:**
- Komut: `scripts/run_music_r2_refit_bootstrap.py --workers 8`; 223 saniye; çıkış kodu 0.
- Tanım özeti çalıştırma başında donmuş özetle karşılaştırıldı ve eşleşti. Girdi özetleri (manifest ve işleme çıktıları) doğrulandı.
- Betik SHA256: `6e6d20b3…09af` (tam değer `results/music_r2_c3b_summary.json` içinde).
- Birim testler: kontrollü gruplu CV, R1 fonksiyonuyla aynı C değerlerini veriyor; sızıntı olan bölmede kontrol hata veriyor; sıra istatistiği sınırları yüzdeliği kapsıyor. Bütün test takımı 78/78 geçti.

**Kontroller:**
- İlk 200 örneklem, C3'ün kayıtlı değerlerini birebir verdi (en büyük mutlak fark 0).
- Bütün dış ve iç bölmeler kontrolden geçti.
- 1.000 örneklemin hepsi başarılı oldu.
- Örneklem başına benzersiz hasta sayısının medyanı 321 (aralık 300–341); benzersiz ölümlü hasta sayısının medyanı 73 (56–90); bir hastanın en çok kopya sayısının medyanı 5 (4–9); dış test katlarındaki en küçük olay sayısı 16 ile 29 arasında. Ayrıntı: `results/music_r2_c3b_replicate_descriptors.csv`.

**Sonuç (M3 − M1):**

| | PFC | OTIA |
|---|---|---|
| Medyan ΔC | −0,0018 | 0,0012 |
| 2,5–97,5 yüzdelik | −0,0098 ile 0,0081 | −0,0083 ile 0,0141 |
| Üst sınırın Monte Carlo %99 sınırları | 0,0058 ile 0,0119 | 0,0124 ile 0,0166 |
| ΔC ≥ 0,01 olan örneklem | %1,7 | %7,2 |
| Uyum kuralı | Üst sınır < 0,01 → ölçüt düzeyinde artışla uyumsuz | Bu düzeyde bir artış dışlanamıyor |

- Uyum kuralına göre sonuç C3 ile aynı. Bu nedenle §3 gereği makalede yalnızca C3b aralığı veriliyor; C3 değerleri S10 açıklamasında kalıyor.
- PFC'nin üst sınırı 0,01'in altında, ancak bu sınırın Monte Carlo belirsizliği 0,01'i içeriyor (0,0058–0,0119). "Ölçüt düzeyinde artışla uyumsuz" sonucu bu nedenle kesin bir sınır olarak sunulmamalı.

**Gruplu bölücü, asıl 508 hasta (S15):**
- ΔC (M3 − M1): PFC −0,0034 (birincil bölmede −0,0019); OTIA 0,0013 (birincil bölmede 0,0033).
- M2 − M0 için OTIA'nın işareti değişti: 0,0011 (birincil bölmede −0,0015).
- M0'ın C değeri 0,7069 (birincil bölmede 0,6981).
- Gruplu bölmede bazı katlarda ceza 10 seçildi; birincil analizde bütün katlarda 100 seçilmişti.
- Yorum: Bölücü değişince ΔC birkaç binde bir oynuyor. Bu, C2'deki bölme duyarlılığıyla tutarlı. Birincil sonuçlar değişmedi.
