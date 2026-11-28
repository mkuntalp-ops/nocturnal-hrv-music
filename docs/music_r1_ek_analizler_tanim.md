# MUSIC hakem revizyonu R1: sonuç sonrası ek analizlerin tanımı

**Durum:** Çalıştırmadan önce yazıldı ve donduruldu (SHA256: `docs/frozen/music_r1_ek_analizler_tanim.sha256`). Araştırmacı 25 Kasım 2026'da hakem raporundaki bütün işleri onayladı ("Hepsi").
**Tür:** Sonuç sonrası (post hoc), betimsel duyarlılık analizleri. v2 ve v3 sonuçları görüldükten sonra, hakem raporu R1'e yanıt olarak tanımlandı. Birincil sonuçların yerini almaz ve doğrulayıcı başarı ölçütü uygulanmaz.
**Kaynak:** `docs/manuscript/review_inputs/hakem_r1_triyaj.md` (R1.2, R1.3, R1.18).

## Ortak tanımlar

- **Kohort:** v2 ve v3'ün tam vaka kohortu (508 kişi, 116 ölüm); tüm nedenlere bağlı ölüm.
- **Kohortun kurulması:** Analizlerle aynı fonksiyonlar kullanılır.
- **Modeller:** M0, M1, M2 (M0 + indeks) ve M3 (M1 + indeks), PFC ve OTIA için; v2 ve v3 ile aynı özellikler.
- **Ceza ızgarası:** Asıl ızgara (0,01–100).
- **Odak karşılaştırma:** M3 ile M1. M2 ile M0 ikincil olarak raporlanır.
- **Yorum:** Her analiz yalnızca betimseldir. Sonuç, birincil bulguyla "uyumlu" ya da "uyumsuz" diye nitelenir (aşağıdaki kurallar). Uyumsuzluk varsa birincil sonuç değiştirilmez, iki sonuç birlikte raporlanır.

## C1. Kat içi ΔC ve çift ağırlıklı özet (R1.2)

- **Veri:** Kayıtlı kat dışı tahminler (`data/derived/music/oof/`). Dış kat ataması, analizdeki bölmeyle yeniden üretilir: `StratifiedKFold(5, shuffle=True, random_state=42)`, olaya göre, aynı satır sırasıyla. Yeniden üretilen bölme, kayıtlı kat içi C ortalamalarını birebir vermelidir; vermezse analiz durur.
- **Hesap:** Her kat için M1 ve M3'ün Harrell C'si, karşılaştırılabilir çift sayısı ve ΔC_k.
- **Özetler:** Çift ağırlıklı ΔC = Σ w_k·ΔC_k, w_k = çift_k / Σ çift. Katların basit ortalaması. ΔC > 0 olan kat sayısı.
- **Belirsizlik:** GA hesaplanmaz; beş kat bağımsız gözlem sayılmaz.
- **Uyum kuralı:** Çift ağırlıklı ΔC, havuzlanmış ΔC ile aynı işaretteyse ve 0,01'in altındaysa "uyumlu".
- **Sentetik test:** Bir katın skorlarına sabit bir kayma eklendiğinde kat içi C değişmemeli, havuzlanmış C değişebilmeli.

## C2. Tekrarlı iç içe çapraz doğrulama: bölme duyarlılığı (R1.3)

- **Tekrarlar:** 20 tekrar. Tohumlar 1, 2, …, 20; her tohum hem dış bölmeyi hem iç ceza seçimini belirler (asıl analizdeki gibi `seed + kat`).
- **Hesap:** Her tekrar için havuzlanmış C (M0–M3), ΔC (M3 − M1 ve M2 − M0) ve kat ortalaması ΔC. Bootstrap yapılmaz.
- **Raporlanacaklar:** ΔC'nin medyanı, çeyrekler arası aralığı, en küçüğü ve en büyüğü; ΔC > 0 olan tekrar oranı; ΔC ≥ 0,01 olan tekrar sayısı.
- **Sınır:** Tekrarların dağılımı güven aralığı olarak sunulmaz. Yalnızca bölme seçiminin etkisini gösterir.
- **Uyum kuralı:** ΔC ≥ 0,01 olan tekrar yoksa ve medyan havuzlanmış ΔC 0,01'in altındaysa "uyumlu".

## C3. Model yeniden eğitimini içeren bootstrap (R1.1, R1.3)

- **Tahmin edilen nicelik:** Bu popülasyondan aynı büyüklükte bir örneklem alındığında, bütün modelleme sürecinin (standartlaştırma, imputasyon, iç CV ile ceza seçimi, model fit) ürettiği havuzlanmış kat dışı ΔC'nin (M3 − M1) dağılımı.
- **Örnekleme:** Hasta düzeyinde B = 200 bootstrap örneklemi. Rastgele sayı üreteci tohumu 20261126; örneklemler olaya göre tabakalanmaz.
- **Her örneklemde:**
  - Asıl analizdeki iç içe 5 katlı CV yeniden çalıştırılır. Tek fark, dış ve iç katlarda `StratifiedGroupKFold` kullanılmasıdır; grup = asıl hasta kimliği. Böylece aynı hastanın kopyaları eğitim ve test bölmelerine dağılmaz.
  - Tohum 42; ızgara aynı.
  - İmputasyon, ölçekleme ve ceza seçimi her eğitim bölmesinde yeniden yapılır.
- **Hesap:** M0, M1, M2 ve M3 (PFC ve OTIA) için havuzlanmış kat dışı Harrell C ve ΔC. Aynı bootstrap örneklemi iki indeks için ortak kullanılır.
- **Aralık:** ΔC'nin 2,5 ve 97,5 yüzdelikleri, "yeniden eğitimi içeren yaklaşık bootstrap aralığı" olarak raporlanır.
- **Bilinen sınırlar (önceden):**
  - Bootstrap örneklemindeki kopyalar test bölmesinde birden çok kez sayılır.
  - Bu yöntem çapraz doğrulama tahmininin sapmasını düzeltmez.
  - Aralık yaklaşık kabul edilir ve birincil GA'nın yerine geçmez.
- **Başarısız örneklemler:** Bir örneklemde fit yakınsamazsa veya katlarda olay sayısı yetersizse o örneklem atlanır ve sayısı raporlanır. Atlanan örneklem %5'i aşarsa sonuç "güvenilmez" diye işaretlenir.
- **Uyum kuralı:** Aralığın üst sınırı 0,01'in altındaysa "kanıt, önceden belirlenen ölçüt düzeyindeki bir artışla uyumsuz". Değilse "bu düzeyde bir artış dışlanamıyor" diye raporlanır.

## C4. Uno C, τ = 1.095 gün (R1.18)

- **Gerekçe:** τ = 3 yıl seçildi. Bu değer, tüm 992 hastadaki hayatta kalanların takip süresinin 5. yüzdeliğinin (1.405 gün) altında kalıyor; böylece sansür ağırlıkları kararlı olur. Seçim sonuç verisine bakılarak yapılmadı.
- **Hesap:**
  - Sansür dağılımı G, analiz kohortunda Kaplan–Meier ile tahmin edilir (sansür olay sayılır).
  - Uno C = Σ_i Σ_j Δ_i · G(T_i)^−2 · I(T_i < T_j, T_i < τ) · [I(η_i > η_j) + 0,5 · I(η_i = η_j)], aynı ağırlıklı toplamın I(η) olmadan hâline bölünür.
  - G'nin T_i'den hemen önceki değeri kullanılır.
- **Veri:** Kayıtlı havuzlanmış kat dışı tahminler, M0–M3.
- **Belirsizlik:** ΔC için GA, asıl analizdeki gibi sabit kat dışı tahminler üzerinde olaya göre tabakalı eşleştirilmiş bootstrap ile hesaplanır (1.000 tekrar, tohum 42). Bu GA da model yeniden fit belirsizliğini içermez.
- **Doğrulama:** Sansürsüz bir veride ve τ = ∞ iken Uno C'nin Harrell C'ye eşit olduğu bir birim testle doğrulanır.

## Ek: sonlanım kullanmayan betimsel bilgi

- **Ters Kaplan–Meier medyan takip:** Analiz kohortunda; sansür olay olarak alınır. Gözlenen medyan takip süresinden ayrı raporlanır.

---

## Sonuç kaydı (dondurulmuş metinden sonra eklendi, 25 Kasım 2026)

**Çalıştırma:** `scripts/run_music_r1_sensitivity.py --workers 8`, 61 saniye, çıkış kodu 0. Girdi özetleri (manifest, işleme çıktıları, kat dışı tahminler) doğrulandı. Çıktılar `results/music_r1_*.csv` ve `results/music_r1_summary.json`. Yardımcı fonksiyonlar için birim testler: Uno C ile Harrell C eşitliği, Kaplan–Meier, ters Kaplan–Meier, kat kayması, gruplu katlar.

**Uyum kurallarına göre sonuç:**

| Analiz | PFC (M3 − M1) | OTIA (M3 − M1) |
|---|---|---|
| C1, çift ağırlıklı kat içi ΔC | −0,0004 → uyumlu | 0,0039 → uyumlu |
| C2, 20 tekrar, havuzlanmış | Medyan −0,0010, ≥ 0,01 olan 0 → uyumlu | Medyan 0,0027, ≥ 0,01 olan 1 (en büyük 0,0148) → **uyumsuz** |
| C3, yeniden eğitimli bootstrap | −0,0094 ile 0,0072, üst sınır < 0,01 → ölçüt düzeyinde artışla uyumsuz | −0,0079 ile 0,0140 → **bu düzeyde bir artış dışlanamıyor** |
| C4, Uno C, τ = 1.095 gün | −0,0024 (−0,0052 ile −0,0001) | 0,0029 (−0,0044 ile 0,0090) |

- M2 ile M0 için OTIA'nın çift ağırlıklı ΔC'si (+0,0005), havuzlanmış ΔC (−0,0015) ile ters işaretli: C1 kuralına göre "uyumsuz".
- C3'te 200 örneklemin hepsi başarılı oldu.
- Medyan takip: gözlenen 1.839 gün; ters Kaplan–Meier ile 1.875 gün.

**Yorum (§3'e göre):** Birincil sonuçlar değişmedi. OTIA için, sabit tahmin GA'sına dayanan "ölçüt düzeyinde bir artış dışlandı" ifadesi yeniden eğitimli analizle desteklenmiyor. Makale taslağı v0.2 buna göre yazıldı.
