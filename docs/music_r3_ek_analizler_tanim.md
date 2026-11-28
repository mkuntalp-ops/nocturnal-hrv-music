# MUSIC hakem revizyonu R3: ek analizlerin tanımı

**Durum:** Çalıştırmadan önce yazıldı ve donduruldu (SHA256: `docs/frozen/music_r3_ek_analizler_tanim.sha256`). Araştırmacı 26 Kasım 2026'da R3 triyajındaki bütün işleri onayladı ("Hepsi").
**Tür:** Sonuç sonrası (post hoc), betimsel. Birincil sonuçların yerini almaz; doğrulayıcı başarı ölçütü uygulanmaz.
**Dayanak:**
- `docs/manuscript/review_inputs/hakem_r3_triyaj.md`
- `docs/music_r1_ek_analizler_tanim.md` (C1, C3)
- `docs/music_r2_yeniden_egitimli_bootstrap_tanim.md` (C3b)

## C5. Kat içi ΔC için yeniden eğitimi içeren bootstrap (R3.1)

**Tahmin edilen nicelik:** Çift ağırlıklı kat içi ΔC. Her dış test katında iki model aynı hastaları, aynı fit edilmiş modelle skorlar. Bu nedenle kat içi C, katlar arasında skor ölçeğinin değişmesinden etkilenmez.

**Formül:** ΔC_pw = Σ_k n_k · (C_ext,k − C_base,k) / Σ_k n_k.
- C_·,k: k. dış test katında Harrell C.
- n_k: o kattaki karşılaştırılabilir çift sayısı. Çift kuralı, analizdeki `harrell_c_index` ile aynıdır: olay i ile j yalnızca t_j > t_i ise ya da t_j = t_i ve j sansürlüyse karşılaştırılır. Çift sayısı iki model için aynıdır, çünkü süre ve olay aynıdır.

**Karşılaştırmalar:** PFC ve OTIA için M3 − M1 (odak) ve M2 − M0.

**Bootstrap:**
- C3b ile aynı: aynı 1.000 örneklem (tohum 20261126, aynı çekim sırası), aynı gruplu iç içe CV.
  - Dış 5 kat ve iç 3 kat `StratifiedGroupKFold`; grup = asıl hasta kimliği.
  - Tohum 42 ve 42 + kat; asıl ceza ızgarası.
  - Aynı bölme kontrolleri.
- Her örneklemde, her model ve her dış kat için kat C'si ve çift sayısı kaydedilir. Aynı örneklemde havuzlanmış ΔC de yeniden hesaplanır.
- Kopyalar: Grup bölmesi, aynı hastanın kopyalarını aynı test katına koyar. Kopyalar birbiriyle çift oluşturmaz: olaylı kopyaların süreleri eşittir, sansürlü bir kopya ise çiftin ilk üyesi olamaz. Başka hastalarla oluşturdukları çiftler çokluklarıyla sayılır.

**Yeniden üretim kontrolü:** Her örneklemde yeniden hesaplanan havuzlanmış C değerleri, kayıtlı C3b değerlerine (`results/music_r2_c3b_replicates.csv`) mutlak 1e-12 toleransla eşit olmalıdır. Eşit değilse sonuç raporlanır ama kullanılmaz ve fark araştırılır.

**Asıl kohort:**
- Gruplu bölücüyle, yeniden örnekleme yapılmadan: kat içi ΔC_pw ve havuzlanmış ΔC.
- Birincil bölücüyle (`StratifiedKFold`): kat içi ΔC_pw, C1'den (`results/music_r1_c1_summary.csv`), değiştirilmeden.

**Özet:**
- Medyan; 2,5 ve 97,5 yüzdelikleri ("yaklaşık bootstrap yüzdelik aralığı"); yüzdelik sınırları için Monte Carlo %99 sıra istatistiği sınırları (C3b'deki gibi); ΔC ≥ 0,01 olan örneklem oranı.
- Bu oran, gerçek artışın 0,01'i aşma olasılığı olarak yorumlanmaz.

**Ana tablo:** Her karşılaştırma için şu sütunlar yan yana verilir. Her sonucun bölücüsü etiketlenir; kat içi analizler post hoc diye işaretlenir.
1. önceden belirlenmiş havuzlanmış tahmin ve sabit tahmin GA'sı;
2. gruplu bölücüyle asıl kohort tahmini ve havuzlanmış yeniden eğitimli aralık;
3. kat içi tahmin (birincil ve gruplu bölücü) ve kat içi yeniden eğitimli aralık.

**Birim testleri (çalıştırmadan önce):**
- Bir kattaki skorlara sabit eklemek kat içi C'yi değiştirmez.
- Risk eşitliği 0,5 sayılır.
- Olay zamanı eşitliği ve sansür, çift kuralına uyar.
- Kopya kimlikler kendi aralarında çift oluşturmaz.
- Kat içi fonksiyon, mevcut gruplu CV fonksiyonuyla aynı havuzlanmış C'yi verir.

**Uyum kuralı:** C3 ile aynıdır. Kat içi aralığın üst sınırı 0,01'in altındaysa "kanıt, ölçüt düzeyindeki bir artışla uyumsuz"; değilse "bu düzeyde bir artış dışlanamıyor". Monte Carlo sınırları 0,01'i kapsıyorsa bu ayrıca yazılır.

**Başarısız örneklemler:** C3 kuralı (atlanır ve sayılır; %5'i aşarsa "güvenilmez").

## C6. Temiz yeniden üretim (R3.6)

**Amaç:** Kayıtlı MUSIC çıktılarının, temiz bir kod kopyasından sırayla yeniden üretilip üretilmediğini görmek. Yeni bir tahmin yapılmaz; aynı kod, aynı veri ve aynı tohumlar kullanılır. Sonlanım analizleri de yeniden çalışır, ama sonuçları zaten görülmüştür.

**Kod ve ortam:**
- Kod: yerel git deposundaki son commit (`d888513`), geçici klasöre `git clone` ile alınır. Bu commit, R3 öncesindeki bütün MUSIC betiklerini içerir.
- Ortam: projenin mevcut sanal ortamı. Paket sürümleri `requirements-lock.txt` dosyasına yazılır.

**Sıra:**
1. manifest
2. işleme
3. v2 analizi
4. v3 analizi
5. ceza ızgarası duyarlılığı
6. OOF çapraz kontrolü
7. sonlanım denetimi
8. eşitlik denetimi
9. ölçüm geçerliliği
10. R1 analizleri
11. R2 ölçüm kontrolleri
12. C3b
13. tablo üreteçleri

Kayıtlı bir girdiye (örneğin arşivlenmiş geçersiz çalışma çıktısına) bağımlı adımlar raporda ayrıca belirtilir.

**Karşılaştırma:**
- Her sonuç dosyası, kayıtlı karşılığıyla karşılaştırılır. Sayısal hücrelerde mutlak 1e-12 tolerans kullanılır; diğer hücreler birebir karşılaştırılır.
- Raporlanacaklar:
  - birebir aynı dosyalar;
  - yalnızca zaman damgası, süre veya mutlak yol gibi çalışma bilgisi farklı olan dosyalar;
  - sayısal olarak farklı dosyalar ve en büyük fark.
- Kayıtlı sonuçların üzerine yazılmaz.
- Fark çıkarsa nedeni araştırılır ve raporlanır. Asıl sonuçlar ancak araştırmacı onayıyla değiştirilir.

## Sonlanım kullanmayan işler (kayıt için)

Bu işler ölçüm, eksik veri ve sunumla ilgilidir. Model seçimini veya analiz kararlarını etkilemez.
- Tam vaka süzgecinden önce, 563 kişilik sinyal kohortunda değişken düzeyinde eksiklik tablosu. Yalnızca ortak değişkenler kullanılır; sonlanıma göre ayrım yapılmaz.
- IAAFT tanılaması: R2'deki aynı pencereler ve aynı vekil seriler yeniden üretilir; kayıtlı vekil değerleriyle eşleşme kontrol edilir.
  - Spektral uyumsuzluk: vekil ile gözlenen periodogramın göreli farkı.
  - Değer dağılımının korunması.
  - Ardışık eşitlik ve üçlü eşitlik oranının korunması.
- Birim testleri: PFC (`pfc_rms_multi`) ve OTIA (`otia_jsd`) için zaman ters çevirmeye karşı değişmezlik; elle hesaplanmış, eşitlik içeren bir OTIA örneği.
- Şekiller: sentetik kontroller ve ΔC özetleri, kayıtlı çıktılardan.

---

## Sonuç kaydı (dondurulmuş metinden sonra eklendi, 26 Kasım 2026)

**C5 (kat içi bootstrap):**
- Komut: `scripts/run_music_r3_withinfold_bootstrap.py --workers 8`; 246 saniye; çıkış kodu 0.
- Birim testleri çalıştırmadan önce geçti.
- Her örneklemin havuzlanmış C'si C3b'yi birebir verdi (1.000 örneklem, en büyük fark 0). Başarısız örneklem yok.
- Gruplu bölmeyle asıl kohort: havuzlanmış ΔC'ler S15'i birebir verdi.

| M3 − M1 | PFC | OTIA |
|---|---|---|
| Kat içi ΔC, gruplu bölme, asıl kohort | −0,0045 | −0,0007 |
| Kat içi ΔC, birincil bölme (C1) | −0,0004 | 0,0039 |
| Kat içi yeniden eğitimli aralık | −0,0106 ile 0,0071 | −0,0073 ile 0,0144 |
| Üst sınırın MC %99 sınırları | 0,0052 ile 0,0089 | 0,0135 ile 0,0175 |
| ΔC ≥ 0,01 olan örneklem | %1,0 | %9,0 |
| Uyum kuralı | Üst sınır < 0,01; MC sınırları da 0,01'in altında → ölçüt düzeyinde artışla uyumsuz | Bu düzeyde bir artış dışlanamıyor |

- Yorum: Sonuç, havuzlanmış analizle (C3b) aynı yönde.
- OTIA'nın nokta tahmini, bölücüye ve birleştirme biçimine göre −0,0007 ile 0,0039 arasında değişiyor.
- PFC için kat içi aralık 0,01'in altında, ama yaklaşık bir aralık ve çapraz doğrulama sapmasını düzeltmiyor. Makalede kesin dışlama olarak sunulmadı.

**C6 (temiz yeniden üretim):**
- Kod: yerel depodaki `d888513` commit'inin temiz kopyası (`git clone`). Sıra: `scripts/reproduce_music.sh` (bu dosya sonradan eklendi; yalnızca komutları sırayla çalıştırır).
- Ortam: projenin sanal ortamı; `PYTHONPATH` temiz kopyanın `src/` klasörünü gösterdi.
- **Bulunan hata:** 12. adım (C3b) durdu. C3b betiği tanım dosyasının tamamını dondurulmuş özetle karşılaştırıyordu; sonuç kaydı dosyaya sonradan eklendiği için özet tutmadı.
  - Düzeltme: kontrol artık yalnızca dondurulmuş kısmı (sonuç kaydı işaretinden önceki metni) karşılaştırıyor. Aynı düzeltme C5 betiğine de uygulandı; birim testi eklendi.
  - Dondurulmuş kısmın, kayıtlı özetle eşleştiği doğrulandı. Bu nedenle C3b betiğinin güncel SHA256'sı, `results/music_r2_c3b_summary.json` içinde kayıtlı olandan farklı.
  - Düzeltilmiş betiklerle 12–14. adımlar ve R3 adımları temiz kopyada çalıştırıldı.
- **Karşılaştırma** (`results/music_r3_c6_regeneration_comparison.csv`, 53 sonuç dosyası):
  - 36 dosya birebir aynı. 1 dosyada yalnızca süre ve zaman damgası farklı.
  - 12 CSV dosyasında yalnızca, v2/v3 çalıştırıldıktan sonra koda eklenen `chosen_alphas` kayıt sütunu fazla; ortak bütün hücreler aynı.
  - 4 JSON dosyasında yalnızca kayıtlı kod, tanım ve çıktı özetleri ile çalışma bilgisi farklı. Sayısal bir fark yok. Tek görünür değer farkı NaN ≠ NaN karşılaştırmasından geliyor.
- **Ara veriler:** manifest, işleme çıktıları, iki analiz tablosu, kat dışı tahminler ve R2 pencere dosyaları birebir aynı (SHA256).
- **Tablolar:** Makale tabloları (d888513'teki üreteçle) birebir aynı. Türkçe rapor tablolarında yalnızca listelenen çıktı özetleri farklı.
- **Sonuç:** Kayıtlı bütün MUSIC sonuçları, temiz bir kopyadan sayısal olarak birebir yeniden üretildi.
