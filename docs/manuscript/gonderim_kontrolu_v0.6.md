# Gönderim kontrolü — taslak v0.6

**Tarih:** 2026-11-26
**Kapsam:** v0.5 → v0.6 (gönderim adayı).

Aşağıdakilerin hiçbiri değişmedi:
- birincil analizler;
- protokol v2 ve v3;
- indeks tanımları;
- kayıtlı sayısal çıktılar (`results/`, `data/derived/`).

Değişiklik yalnızca üç yerde yapıldı:
- tablo ve şekillerin gösterimi;
- makale metni;
- derleme betikleri.

**İlgili dosyalar:**
- Sürüm, ortam ve özetler: `docs/manuscript/submission_record_v0.6.md`.
- Değişmeden saklanan önceki sürüm: `music_manuscript_draft_v0.5.{md,docx}` ve `figures/fig2_delta_c_summary.png`.

---

## 1. Değişiklik günlüğü

| No | Ne değişti | Nerede |
|---|---|---|
| G1 | **S13 betimsel hâle getirildi.** Wilcoxon p sütunu makale tablosundan çıkarıldı. Arşiv dosyası `results/music_r2_surrogate_floor.csv` aynen duruyor ve `wilcoxon_p` sütununu hâlâ içeriyor. Sütunlar adlandırıldı, oranlar yüzde olarak verildi. | `make_music_manuscript_tables.py` (S13) |
| G2 | **Vekil seriler için "time-reversible" güvencesi ve "beyond a linear Gaussian process" çıkarımı kaldırıldı.** S13 başlığından, Yöntem §2.8'deki "usual reference … linear Gaussian process" cümlesinden ve Tartışma §4.2'deki "surrogate test" ifadesinden ("surrogate comparison" oldu) çıkarıldı. Sentetik kontrollerin (beyaz gürültü, Gauss AR(2)) "time-reversible" diye anılması yerinde bırakıldı, çünkü bu süreçler tanımları gereği tersinir. | S13; v0.6 §2.8, §4.2 |
| G3 | **Hesaplama kuralı her yerde açık yazıldı.** Pencere düzeyinde vekil referansı, o pencerenin üç vekil serisinin ortalaması. Hasta düzeyinde gözlenen değer pencerelerin medyanı; vekil referansı ise pencere referanslarının medyanı. | S13, S14 başlıkları; Özet; §2.8; §3.5 tablo başlığı ve maddesi; Şekil 1 açıklaması |
| G4 | **Tablo 6 üç kaynağı ayrı sütunlarda veriyor:** (A) birincil bölme ve sabit OOF güven aralığı; (B) özgün kohortta gruplu bölmenin tek çalıştırmasıyla nokta tahmini; (C) yeniden eğitimli bootstrap'in medyanı ve yaklaşık 2,5–97,5 yüzdelik aralığı. v0.5'te B'nin nokta tahmini C'nin aralığıyla aynı hücredeydi; bu ayrıldı. Satırlar havuzlanmış ve kat içi olarak ikiye bölündü. Başlığa "C'deki medyan B'deki tahmin değildir" notu eklendi. | `insert_table6()`; v0.6 §3.4 özet tablosu |
| G5 | **Şekil 2 Tablo 6 ile aynı dosyalardan çiziliyor.** A, B ve C ayrı satırlarda ve farklı işaretlerle gösteriliyor. B için içi boş eşkenar dörtgen kullanıldı; aralık çizgisi yok. C için dolu eşkenar dörtgen ve aralık çizgisi var. Yeni dosya `fig2_delta_c_sources.png`. | `make_music_r3_figures.py` |
| G6 | **S12 terimi düzeltildi.** "Refinement flag" ve "unrefined" yerine "on-grid indicator" kullanıldı (kod denetimi: bölüm 2). Arşivdeki sütun adının `*_unrefined` olduğu başlıkta belirtildi. Aynı düzeltme S4 başlığına da yapıldı. | S12, S4; §2.5, §2.8, §3.5 |
| G7 | **Porta ve Guzik indekslerinin uygulamadaki tanımı Yöntem'e yazıldı:** merkezlenmemiş oranlar (0–1, dengede 0,5), yüzde değil. §2.5'teki "signed summaries" ifadesi "directional proportions" oldu (kod denetimi: bölüm 2). | §2.5 |
| G8 | **Şekiller metnin sonundaki "Figures" bölümüne 1, 2 sırasıyla taşındı.** v0.5'te Şekil 2 metinde Şekil 1'den önce geliyordu; PDF'te LaTeX bunları yeniden numaralıyordu ("Figure 1: Figure 2."). LaTeX'in otomatik etiketi kapatıldı. | v0.6; `build_music_manuscript.py` |
| G9 | **Tablolar artık sırayla ilk kez anılıyor** (önceden Tablo 2, Tablo 1'den önce anılıyordu). §3.1 cümlesi yeniden düzenlendi. | §3.1 |
| G10 | **"MUSIC patient median 0.0966" ifadesindeki kohort karışıklığı giderildi.** 0,0966 Tablo 1'deki 508 kişinin medyanı; Şekil 1'deki çizgi ise 563 kişinin medyanı (0,0962). İkisi ayrı ayrı yazıldı. | §3.5; Şekil 1 açıklaması |
| G11 | **Tablo biçimi düzeltildi:** S12'deki tam sayılar ondalıksız gösteriliyor; S14 sütunları adlandırıldı. S2 sütunları birleştirildi; üçüncü güven aralıklarının farklı bootstrap şemalarından geldiği nota yazıldı. | `make_music_manuscript_tables.py` |
| G12 | **Derleme tekrarlanabilir hâle getirildi.** `scripts/build_music_manuscript.py` birleşik MD, DOCX ve PDF'i üretiyor. PDF'te listeler, alt ve üst simgeler, font ve tablo sütun genişlikleri düzeltildi. `reproduce_music.sh` dosyasına şekil adımı eklendi. | yeni betik |
| G13 | **Kayıtlar güncellendi.** TRIPOD+AI listesi v0.6'yı gösteriyor (bölüm numaraları değişmedi). Supplement'e sürüm kaydına giden bir satır eklendi. | `tripod_ai_checklist_music.md`; v0.6 Supplement |
| G14 | **Yeniden üretim, CLI argümanları ve alt simge dizgisi düzeltildi.** Beş MUSIC betiğindeki sabit `/Volumes/KIOXIA/...` yolları `--music-dir` / `MUSIC_DIR` ile parametrikleştirildi; `reproduce_music.sh` varsayılan olarak R3 adımlarını ve `--contrast-only` adımını çalıştıracak ve izlenen `results/music_*` dosyaları için `--clean-existing` bayrağını kabul edecek biçimde güncellendi; Tablo 1 için kişi düzeyi veri içermeyen toplu `results/music_baseline_table1.csv` yedeği eklendi; `frozen_part()` 6/6 dondurulmuş dosyayı doğrulayacak şekilde birleştirildi; `compare_music_regeneration.py` ek günlük sütunlarında ortak sütunların sayısal eşitliğini denetliyor; DOCX ve PDF'te alt/üst simgeler (`∂v_y/∂x`, `t_i`, `C_ext,k`, `|F_s|`) yerel alt simge olarak üretiliyor (`U+1D67` kaldırıldı); kök `README.md` eklendi ve `pyproject.toml` güncellendi. | `scripts/`, `README.md`, `pyproject.toml`, `v0.6` |
| G15 | **`--clean-existing` korumaya alındı (2026-11-26).** Bayrak artık yalnızca Git'te izlenen `results/music_*` dosyalarını siliyor. Çalışma ağacında commit edilmemiş ya da izlenmeyen dosya varsa, betik klonun üst dizininde çalışmıyorsa ya da `data/derived/music` varsa hiçbir şey silmeden reddediyor. Önceki sürüm bu klasörde çalıştırılırsa commit edilmemiş R3 sonuçlarını ve türetilmiş veriyi siliyordu. Test: `test_reproduce_clean_existing_refuses_unless_fresh_clone` (pytest 89 passed). |
| G16 | **v0.6 betikleriyle uçtan uca yeniden üretim (2026-11-27).** `reproduce_music.sh --clean-existing` ham MUSIC verisinden, çalışma ağacının birebir kopyasını taşıyan geçici bir klonda çalıştı. Bu klon yalnızca kendi içinde commit edildi; proje deposu commit edilmedi. Çalışma 42 dakika sürdü; 1–15 arasındaki bütün adımlar tamamlandı. 55 sonuç dosyası karşılaştırıldı: 37 birebir aynı; 10 CSV'de yalnızca `chosen_alphas` kayıt sütunu fazla; 7 JSON'da yalnızca çalışma bilgisi ve özetler farklı; sayısal fark yok. Ara verilerden 19'u birebir aynı. Makale tabloları, Tablo 1 CSV'si ve şekiller birebir aynı. Kanıt: `results/music_v06_regeneration_comparison.csv`. |
| G17 | **Karşılaştırma betiği düzeltildi (2026-11-27, kod incelemesi).** `compare_json` ilk farklı anahtarda duruyordu; artık bütün anahtarları tarıyor ve özet farklarını sayısal ve metin farklarından ayırıyor ("run metadata and digests only"). `compare_csv` eksik sütunu ya da değişmiş sütun sırasını artık "different" sayıyor. v0.6 yeniden üretimi düzeltilmiş betikle tekrar karşılaştırıldı: 37 birebir aynı, 10 şema üst kümesi, 7 yalnızca çalışma bilgisi ve özetler, sayısal fark yok (`results/music_v06_regeneration_comparison_fixed.csv`). İlk karşılaştırma dosyası değiştirilmedi. Testler: 90 passed. |
| G18 | **Kod incelemesindeki yedi küçük bulgu düzeltildi (2026-11-27).** `frozen_part()` tek kopya (`src/hrv_dynamics/music_protocol.py`); Tablo 1 kontrolü boş hücrede yanlış hata vermiyor; 'No observed death' notu listelenmeyen çıkış kodunda hata veriyor; S12/S18 sayıları ada göre biçimleniyor, boş değer boş hücre; alt simge dönüşümü kod parçalarına dokunmuyor ve tek başına `~` işaretini kaçırıyor; MIMIC keşif betiği PhysioNet referans dosyaları yoksa uyarıyor; koruma testi `PATH`'i araçların bulunduğu yerden kuruyor. Makale paketinde tek değişiklik: S18'de "share of windows with value distribution preserved exactly" `1` yerine `1.000` (aynı değer). Tablolar, DOCX ve PDF yeniden derlendi; özetler `submission_record_v0.6.md`'de. Testler: 95 passed. |
| G19 | **IEEE hakem simülasyonu bulguları (M1–M3, m3) metin ve sürüm kayıtlarında giderildi (2026-11-27).** §1 ve §2.1'deki `[internal report; not peer reviewed]` ifadesi kaldırılarak açık PhysioNet geliştirme veri setleri (`nsr2db`, `chf2db`, `fantasia`; QC geçen 118 kayıt) ve keşifsel durağan-pencere seçimi açıkça yazıldı; §2.5'te pencere uç kırpma (`≤ 2` atım) ve son pencere süre sınırı (`≥ 810 sn`), Welch PSD doğrusal trend giderme / Hann / 1.024 örnek / %50 örtüşme ayarları, M1 karşılaştırıcı metriklerinin (CCM, SampEn, DFA α1, DC `%25` çapa filtresi, `sf_lf` Wiener düzlüğü) tam parametreleri ve doğrulanmış 6 birincil kaynağı (`docs/music_kaynakca_dogrulama.md` §4b) ile PFC `10⁻¹²` düzenlileştirmesi ve kenar sonlu farkları (`numpy.gradient`) eklendi; §2.6'da MUSIC Risk Skoru yerine `M0` kullanılmasının iç-örneklem iyimserliğini önleme gerekçesi yazıldı; §4.1'de tüm katlarda `α = 100` seçilmesinin cezasız Cox modelleriyle (Tablo 5) ilişkisi ve §4.3'te Tablo 1 medyan/ÇAA çakışması belirtildi; `submission_record_v0.6.md` ve `HANDOFF.md` yerel `a7825e8` / `81afe79` commit durumuyla uyumlu hâle getirildi. Kod, protokol, tablo veya şekiller değişmedi. | `music_manuscript_draft_v0.6.md`, `music_kaynakca_dogrulama.md`, `submission_record_v0.6.md`, `HANDOFF.md` |
| G20 | **G19 metninin kodla ve sonuç dosyalarıyla kontrolünde bulunan iki hata düzeltildi (2026-11-27).** §4.1'de M0–M3'ün bütün dış katlarında `α = 100` seçildiği yazıyordu; `results/music_sens_alpha_models.csv`'ye göre M1 ve M3'te 5/5 katta 100, M0 ve M0 + indekste `100;100;100;10;10`. Cümle buna göre düzeltildi; M0 ile düzeltilmiş cezasız Cox modellerinin (Tablo 5) M3'teki cezalandırma etkisini doğrudan göstermediği eklendi. §1'deki geliştirme verisi cümlesi `results/physionet_refinement_univariate.csv`'deki FDR q değerleriyle yeniden yazıldı (`pfc_rms_multi`: 24 saatte q = 0,067, en düşük kalp hızlı 3 pencerede q < 0,001; `otia_jsd`: KY–sağlıklı 24 saatte q = 0,017, yaşlı–genç 3 pencerede q = 0,022). Kod, protokol, tablo ve şekiller değişmedi; makale yeniden derlendi. | `music_manuscript_draft_v0.6.md`, `submission_record_v0.6.md` |
| G21 | **Şekil 1–2 için dış denetim kaydının kapanış ölçütleri kontrol edildi; Şekil 2 açıklamasına bir cümle eklendi (2026-11-28).** PDF'te Şekil 2'nin sources sürümü var (v0.5 summary sürümüne başvuru yok); açıklama yalnız A'nın havuzlanmış satırını önceden belirlenmiş analiz olarak tanımlıyor; çizilen bütün değerler Tablo 6 (M1 + indeks vs M1) ve S8–S11, S15–S16 ile, Şekil 1 değerleri S5 (continuous) ve S13 (hasta düzeyi) ile aynı; iki PNG kayıtlı sonuçlardan bayt düzeyinde aynı yeniden üretildi. Açıklamanın sonuna "All rows other than the pooled row in A are post hoc." eklendi. Şekil, tablo, kod ve sonuç dosyaları değişmedi; makale yeniden derlendi. | `music_manuscript_draft_v0.6.md`, `submission_record_v0.6.md` |
| G22 | **Teslim kaydı dış değerlendirmeye göre sabitlendi (2026-11-28).** G21 commit'i tam kimliğiyle (`a9b7ba358d922d41ae8309bb2da2418d93f3bd89`) yazıldı; kanıt türleri ayrıldı: (1) 27 Kasım uçtan uca yeniden üretim (`d64dd18f` anlık görüntüsü; `a9b7ba3` üzerinde tekrarlanmadı), (2) aynı çıktılar üzerinde düzeltilmiş karşılaştırma, (3) `a9b7ba3` paket kontrolleri: tablolar ve iki PNG kayıtlı agregat çıktılardan bayt düzeyinde aynı üretildi; PDF'e gömülü iki görüntü PNG'lerle piksel düzeyinde aynı. Tablo 1–6 ve Şekil 1–2 için girdi dosyası eşlemesi (SHA-256) eklendi. Yalnız kayıt dosyaları değişti. | `submission_record_v0.6.md`, `gonderim_kontrolu_v0.6.md`, `HANDOFF.md` |
| G23 | **Public sürüm (2026-11-28).** MIMIC-IV'ten türetilen 1–10 arası sayımlar `<11` olarak bastırıldı (`012d347`). Özgün değerler private geçmişte kaldığı için public depo geçmişsiz bir anlık görüntü olarak açıldı: `mkuntalp-ops/nocturnal-hrv-music` (`HANDOFF.md` hariç). README buna göre güncellendi. Makale dosyaları değişmedi. Makaledeki bağlantı yer tutucusu G24'te (`71336db`) düzeltildi; gönderim adayı dosyalar bu commit'e ait ve public depoya da gönderildi. | `README.md`, `submission_record_v0.6.md`, `gonderim_kontrolu_v0.6.md` |
| G24 | **Depo bağlantısı makaleye eklendi (2026-11-28).** Yöntem 2.8'deki ve Veri ve kod erişimi bölümündeki yer tutucu `https://github.com/mkuntalp-ops/nocturnal-hrv-music` bağlantısıyla değiştirildi; public depo geçmişsiz olduğu için "repository history also contains record-level HRV feature tables" cümlesi kaldırıldı, yerine deponun kayıt düzeyi veri içermediği yazıldı. TRIPOD+AI 18c ve 18f güncellendi (18f: lisans dosyası yok, yazarlara açık). Makale yeniden derlendi; PDF/PNG eşliği yeni PDF'te yeniden doğrulandı. Tablo, şekil, kod ve sonuçlar değişmedi. | `music_manuscript_draft_v0.6.md`, `tripod_ai_checklist_music.md`, `submission_record_v0.6.md` |
| G25 | **PAPER-004–008 dış değerlendirme maddeleri kodla, sonuçlarla ve kaynak kaydıyla kontrol edilip metinde düzeltildi (2026-11-28).** Geliştirme verisinin vuru anotasyon dosyaları (RR) olduğu ve ODC-By v1.0 lisansı §1'e ve Veri erişimine yazıldı; q değerleri sonuç dosyasıyla eşleşti, dosya ve BH ailesi belirtildi; Özet'teki "ikisi de farklıydı" genellemesi daraltıldı; 25 kaynağın kimlik–durum–iddia tablosu `docs/music_kaynakca_dogrulama.md` §6'ya eklendi (4 kaynak ilk kez doğrulandı, Shao ifadesi daraltıldı); §2.7'de sansür ağırlığı "kararlı" iddiası kanıtsız olduğu için sınırlandı; §2.4'teki veri kesimi açıklaması varsayım olarak etiketlendi; §2.5 ve §4.1'deki iki neden ifadesi beklenti/tutarlılık diline çevrildi. Aynı gün kaynak desteği kontrolü: Crossref geri çekilme sorgusu (yok; TRIPOD+AI'de yalnız kurum düzeltmesi), PMC tam metinleri (Uno, Porta, Voss) ve 11 özet okundu; Vázquez 2009'un 44 ay medyanı nedeniyle §2.4 varsayımı kaldırıldı, Bian atfı entropiyle sınırlandı. Sağlanan PDF'lerle Bauer, Dubnov, Schreiber ve Shrout doğrulandı; Guzik 2006 yerine Guzik 2023 ikincil destek; Yao 2019 doğru PDF'le doğrulandı (ilk gelen dosya farklı makaleydi). G25 = `aeec0d8`; gönderim adayı dosyalar bu commit'e ait ve public depoya gönderildi. Birincil sonuç, protokol, tablo ve şekiller değişmedi. | `music_manuscript_draft_v0.6.md`, `music_kaynakca_dogrulama.md`, `submission_record_v0.6.md` |
| G26 | **Lisans (2026-11-28, araştırmacının seçimi).** Kod MIT (`LICENSE`, telif satırı yazar listesi kesinleşene kadar 'The authors'); README'de lisans bölümü: belgeler ve şekiller CC BY 4.0, makale paketi dergi seçilene kadar tüm hakları saklı, MUSIC türevi agregat sonuçlar ODbL 1.0, PhysioNet geliştirme agregatları CC BY 4.0, MIMIC-IV verisine lisans verilmez. TRIPOD+AI 18f güncellendi; makale yeniden derlendi. G26 = `d9abff6`; gönderim adayı dosyalar bu commit'e ait; public depoya henüz gönderilmedi. | `LICENSE`, `README.md`, `tripod_ai_checklist_music.md`, `submission_record_v0.6.md` |
| G27 | **İkinci dış denetim (Antigravity, CODE-01–05, PAPER-01–06) kontrol edilip uygulandı (2026-11-28).** CODE-01: MIMIC dosyalarında tamamlayıcı farklarla 3 ve 6'lık olay sayıları geri hesaplanabiliyor; karar: MIMIC türevi sonuç ve raporlar public depodan çıkarılacak, public depo yeniden oluşturulacak (ayrı onay). CODE-02: kayıttaki eski public depo ifadeleri düzeltildi. CODE-03: `descriptive_hr` docstring notu. CODE-04: Tablo 5 SD notu (0,15 Hz sınır farkı MUSIC'i etkilemiyor, değiştirilmedi). CODE-05: README font notu. PAPER-03: §1'de iki pencere seçimi her iki indeks için simetrik, eğim filtresi tanımlandı, Özet düzeltildi. PAPER-04: McCullough 2015 atfı eklendi. PAPER-05: 266/205 ile 267/213 farkı §2.4'e yazıldı. PAPER-06: biçim işleri dergi aşamasına bırakıldı. PAPER-01: yazar beyanları açık. Testler 96 passed. G27 = `e058a3d`; gönderim adayı dosyalar bu commit'e ait. Public depo araştırmacı tarafından silindi ve `7e3577a`'dan MIMIC çıktıları olmadan tek commit'le yeniden kuruldu (`76380a6`; API ile doğrulandı). | `music_manuscript_draft_v0.6.md`, `make_music_manuscript_tables.py`, `music_analysis.py`, `README.md`, `music_kaynakca_dogrulama.md`, `submission_record_v0.6.md` |
| G29 | **Yazar beyanları (PAPER-01) ve TRIPOD+AI özet listesi (2026-11-28).** Yazarlar, kurum, sorumlu yazar, etik, hasta/halk katılımı yok, finansman ve çıkar çatışması yok, CRediT katkıları, üretken YZ beyanı (Claude Code; Antigravity Gemini 4 Carbon; Perplexity GPT-6.2 Sol), §4.4 ölüm sınıflaması (kimin yaptığı ve körlük belgelenmemiş). Özet 13 TRIPOD+AI for Abstracts maddesine göre tamamlandı (madde 1 için başlık "Incremental discrimination of all-cause mortality by …" olarak değiştirildi). LICENSE/README telif satırında iki yazar. Makale `--no-banner` ile yeniden derlendi. G29 = `c42f65c`; gönderim adayı dosyalar bu commit'e ait; public depoya henüz gönderilmedi. | `music_manuscript_draft_v0.6.md`, `tripod_ai_checklist_music.md`, `LICENSE`, `README.md`, `submission_record_v0.6.md` |

## 2. Koda karşı denetlenen iki terim

**S12, "unrefined peaks":**
- **Sonuç:** Bu bir ızgarada kalma göstergesi, gerçek bir işlem bayrağı değil.
- **Hesaplama:** `scripts/music_r2_measurement_checks.py:51-54`, dedektörün çıktısındaki zamanlardan `|t·fs − round(t·fs)| < 1e-6` koşuluyla hesaplıyor.
- **Neden işlem bayrağı değil:** `refine_rpeaks_parabolic` (`src/hrv_dynamics/preprocessing.py:209`) düzeltmeyi uygulamadığı dalda (`delta = 0.0`) hiçbir bayrak kaydetmiyor.
- **Sonuç olarak:** Metin ve tablolarda yalnızca "on-grid" ifadesi kullanıldı. Yöntem §2.5'teki "düz tepede düzeltme uygulanmaz" cümlesi kodun davranışını anlattığı için yerinde bırakıldı.

**Porta ve Guzik:**
- **Sonuç:** İkisi de ham oran; merkezlenmemiş, yüzde değil.
- **Uygulama** (`src/hrv_dynamics/baselines.py:135-148`):
  - `porta_pi` = Δ<0 olan noktaların sayısı / kimlik doğrusu dışındaki noktaların sayısı.
  - `guzik_gi` = Δ>0 olan noktaların Δ²/2 toplamı / kimlik doğrusu dışındaki noktaların Δ²/2 toplamı.
  - |Δ| ≤ 1e-12 ms olan noktalar dışlanıyor; kimlik doğrusu dışında hiç nokta yoksa değer 0,5.
- **Yöntem metni:** Uygulama §2.5'e bu şekilde yazıldı.
- **Doğrulanmayan:** Özgün yayınların yüzde kullandığı Porta 2009 ve Guzik 2006'da doğrulanmadı. Metinde bu yüzden yalnızca "not percentages" deniyor; özgün tanımlar hakkında bir iddia yok.
- **Model etkisi:** Yok, çünkü bütün yordayıcılar standartlaştırılıyor.

## 3. İddia → tablo/kod eşlemesi

| İddia (v0.6) | Tablo / şekil | Sonuç dosyası | Üreten betik |
|---|---|---|---|
| 992 kayıtlı, 508 analiz, 116 ölüm; akış | Tablo 2 | `music_flow.csv` | `run_music_cohort.py`, `build_music_manifest.py` |
| 382 / 4 / 6 (gözlenen ölüm yok) | Tablo 1 notu | `music_outcome_audit.csv` | `music_outcome_audit.py` |
| Temel özellikler (yaş 63, LVEF %35, …) | Tablo 1 | `results/music_baseline_table1.csv` (`data/derived/music/analysis_v3/analysis_table.csv` toplu özeti) | `make_music_manuscript_tables.py` |
| M0 C 0,698, M1 C 0,702 | Tablo 3 | `music_primary.csv` | `run_music_cohort.py --stage analyze` |
| PFC ΔC −0,0019 (−0,0042 ile 0,0001) | Tablo 4, Tablo 6A | `music_primary.csv` | aynı |
| OTIA ΔC 0,0033 (−0,0032 ile 0,0088) | Tablo 4, Tablo 6A | `music_v3_primary.csv` | `… --protocol v3` |
| Destekleyici analizler: çoklu imputasyon, kardiyak, ölüm/nakil, M2 | Tablo 4 | `music_mi_pooled.csv`, `music_cardiac_main.csv`, `music_d1_death_or_tx.csv` (+ `music_v3_*`) | `run_music_cohort.py` |
| HR 1,02 / 0,85; Schoenfeld | Tablo 5 | `music_hr_log_pfc.csv`, `music_v3_hr_log_otia.csv` | aynı |
| α = 100, tahminler değişmedi | S1 | `music_sens_alpha_models.csv` | `run_music_alpha_sensitivity.py` |
| Ayrı uygulamayla birebir yeniden hesaplama | S2 | `music_crosscheck.csv` | `music_oof_crosscheck.py` |
| Birincil bölmede kat içi ΔC: −0,0004 / 0,0039 | S8, Tablo 6A | `music_r1_c1_summary.csv`, `music_r3_c5_original.csv` | `run_music_r1_sensitivity.py` |
| 20 bölme tohumu: medyan ve aralık; 17/20 | S9, Şekil 2 | `music_r1_c2_summary.csv` | aynı |
| Havuzlanmış yeniden eğitimli aralık: PFC −0,0098 ile 0,0081; OTIA −0,0083 ile 0,0141; MC sınırları; %1,7 / %7,2 | S10, Tablo 6C, Şekil 2 | `music_r2_c3b_summary.csv` | `run_music_r2_refit_bootstrap.py` |
| Sabit aralıktan 4,1 ve 1,9 kat geniş | S10 / Tablo 4'ten türetilmiş | yukarıdaki iki dosya | yeniden hesaplandı: 4,135 ve 1,872 |
| Uno ΔC −0,0024 / 0,0029 | S11, Şekil 2 | `music_r1_c4_uno.csv` | `run_music_r1_sensitivity.py` |
| Gruplu tek çalıştırma: PFC −0,0034 / −0,0045; OTIA 0,0013 / −0,0007; M0+OTIA 0,0011 | S15, Tablo 6B, Şekil 2 | `music_r2_c3b_grouped_original.csv`, `music_r3_c5_original.csv` | `run_music_r2_refit_bootstrap.py`, `run_music_r3_withinfold_bootstrap.py` |
| Kat içi yeniden eğitimli aralık: PFC −0,0106 ile 0,0071 (MC 0,0052–0,0089); OTIA −0,0073 ile 0,0144; %1,0 / %9,0 | S16, Tablo 6C, Şekil 2 | `music_r3_c5_summary.csv` | `run_music_r3_withinfold_bootstrap.py` |
| Eşitlik: 173/563, 82, 872/6.126, 0,014 | S12 | `music_r2_tie_cohort.csv` | `music_r2_measurement_checks.py` |
| Izgarada kalan tepeler: medyan %0,4, 246 hasta, ρ = 0,60 | S12 | aynı | aynı (satır 51-54, 76, 89-92) |
| Düzeltme yokken üçlülerin ~0,19'unda eşitlik | S4 | `music_otia_tie_audit.csv` | `music_otia_tie_audit.py` |
| Sentetik kontroller: AR(2) PFC 0,109; OTIA 0,0055 / 0,016; AUC ≈ 1,0 | S5, Şekil 1 | `music_index_synthetic_controls.csv` | `music_index_measurement_validity.py` |
| Vekil karşıtlığı: hastaların %96 / %99'u; pencerelerin %88 / %86'sı | S13, S14, Şekil 1 | `music_r2_surrogate_floor.csv`, `music_r2_surrogate_by_length.csv` | `music_r2_measurement_checks.py` (satır 61-80: üç vekilin ortalaması, sonra pencere medyanı) |
| Vekil tanılaması: uyumsuzluk %0,6 (ÇAA %0,5–1,1; 99. yüzdelik %10,9); %25'inde iterasyon sınırına ulaşıldı; eşitlik 0,012 / 0,014; uyumu iyi pencerelerde %92 / %87 | S18 | `music_r3_iaaft_diagnostics.csv`, `music_r3_iaaft_contrast_by_matching.csv` | `music_r3_iaaft_diagnostics.py` |
| Eksik veri 55/563 (NT-proBNP 54, LVEF 2, kreatinin 1, sodyum 1); kayıp %9,8; NT-proBNP %9,6 | S17 | `music_r3_missingness.csv` | `music_r3_missingness.py` |
| ICC 0,76 / 0,79 (karşılaştırıcılar 0,82–0,98) | S6 | `music_index_window_reproducibility.csv` | `music_index_measurement_validity.py` |
| ρ: PFC–RMSSD 0,69; PFC–DFA −0,46; OTIA–DFA −0,52 | S7 | `music_index_correlations.csv` | aynı |
| Takip medyanı 1.839 / 1.875 gün | **tabloda yok** | `results/music_r1_summary.json` (metinde kaynak olarak geçiyor) | `run_music_r1_sensitivity.py` |
| Geçersiz ilk çalışma ΔC −0,0024 (−0,0064 ile 0,0017), n = 126 | **tabloda yok** | protokol v2 §13 uygulama kaydı (metinde kaynak olarak geçiyor) | — |
| Porta ve Guzik tanımı | §2.5 | — | `src/hrv_dynamics/baselines.py:135-148` |
| Zaman ters çevirmeye karşı değişmezlik; elle çözülmüş OTIA örneği 7/9 | Ek Not 1 | — | `tests/test_music_analysis.py` |

## 4. Gönderimi engelleyen açık maddeler

Aşağıdakileri tahmin etmedim; makalede köşeli parantez içinde yer tutucu olarak duruyorlar.

**İnsan onayı veya bilgisi gerektirenler (engelleyici):**
1. **Yazarlar:** adlar, kurumlar, sorumlu yazar (başlık altındaki yer tutucu).
2. **Etik (§2.9):** açık veri ikincil analizi için etik beyanı. Hedef derginin politikasına göre yazılmalı; MUSIC'in özgün etik onayının dayanağı da doğrulanmalı.
3. **Hasta ve halk katılımı (§2.9):** "none" ifadesini yazarlar onaylamalı.
4. **Sonlanımların doğrulanması (§4.4):** MUSIC'te ölümlerin nasıl doğrulandığı ve doğrulayanların kör olup olmadığı özgün yayınlardan kontrol edilmeli. TRIPOD+AI 8b ve 8c bu maddeye bağlı.
5. **Finansman, çıkar çatışması, yazar katkıları.**
6. **Kod ve veri erişimi:** Depo henüz private ve bağlantısı makalede yok (TRIPOD+AI 18c, 18f). Public yapmak ayrı bir onay gerektiriyor; aşağıdaki 8. maddeyle birlikte karar verilmeli.
7. **TRIPOD+AI:** Resmî kontrol listesi ve özet kontrol listesi madde madde doldurulmadı; sayfa numaraları da eklenmedi. Elimizdeki liste yalnızca bir eşleme.
8. **Public pakette hasta düzeyi dosyalar:**
   - Pakete girecek 344 dosyada (`git ls-files -co --exclude-standard`, 2026-11-26) `data/` yok.
   - MUSIC ve MIMIC sonuç dosyaları toplu düzeyde (bootstrap örneklemi, kat, model).
   - **Ancak** `results/physionet_subject_features.csv`, `physionet_window_features.csv`, `physionet_qc_summary.csv`, `physionet_real_iaaft.csv`, `physionet_multilag_iaaft.csv` `subject_id` içeriyor. Kök dizindeki `figures/` klasörü görsel olarak incelendi (2026-11-26): `fig1`–`fig4` sentetik, `fig6`–`fig9` toplu özet grafikleridir; yalnızca `figures/fig5_physionet_group_distributions.png` açık PhysioNet veritabanlarındaki (`nsr2db`, `chf2db`, `fantasia`) kimliksiz tek değer noktalarını kutu grafiği üzerinde göstermektedir.
   - Makale "patient-level derived tables … will not be posted" diyor. Depo public yapılmadan önce bu dosyaların çıkarılması ya da açıkça kapsam dışı bırakılması gerekiyor.
   - **Uygulandı (2026-11-26, kullanıcı kararı Claude'a bıraktı):** Beş dosya `git rm --cached` ile izlemeden çıkarıldı (silme staged, commit edilmedi) ve `.gitignore`'a eklendi. Dosyalar diskte duruyor; `run_physionet_pilot.py` ve `run_refinement_ablation.py` bunları yeniden üretiyor. CSV başlık taraması kimlik sütunu bulmadı (yalnızca `n_subjects` gibi sayımlar). Testler: 88 passed.
   - **Hâlâ açık:** Beş dosya ilk commit'te (`3e11a0b`) git geçmişinde duruyor. Bu depo olduğu gibi public yapılırsa geçmişten erişilebilirler. Seçenekler: (a) geçmişi yeniden yazmak (ayrı açık onay gerekir), (b) public sürüm için geçmişi olmayan yeni bir anlık görüntü deposu açmak, (c) bu verinin açık PhysioNet kayıtlarından türediğini kabul edip makaledeki cümleyi buna göre daraltmak.
   - **Karar (2026-11-27, kullanıcı seçimi Claude'a bıraktı): (c) uygulandı.** Beş dosya yalnızca açık erişimli PhysioNet veritabanlarından türetilmiş (chf2db, nsr2db, fantasia; PhysioNet sayfalarına göre Open Data Commons Attribution License v1.0, DUA yok; kayıt adları PhysioNet'in yayımladıkları). Bütün commit'lerdeki bütün veri dosyaları tarandı: kimlik sütunu yalnızca bu beş dosyada var; MUSIC ya da MIMIC-IV hasta düzeyi dosya yok. Makaledeki cümle MUSIC'e daraltıldı ve geçmişteki açık PhysioNet türevleri atıfla belirtildi; README'ye aynı not eklendi. Geçmiş yeniden yazılmadı, yeni depo açılmadı.
9. **Commit:** R3, v0.6 ve kod incelemesi düzeltmeleri `a7825e8`, veri erişimi cümlesi düzeltmesi `81afe79`, M1–M3 metin/kaynakça açıklamaları ve sürüm kaydı güncellemeleri (G19) ise `81afe79` üzerindeki güncel `HEAD` commit'i olarak yerel `main` dalına kaydedildi (2026-11-27). G19 commit'i `3c05a61`. G20 düzeltmeleri (§1 ve §4.1) bunun üzerinde `9fd1e3f` olarak commit edildi. G21 (Şekil 2 açıklaması, 2026-11-28) bunun üzerinde `a9b7ba3` olarak commit edildi; gönderim adayı dosyalar bu commit'e aittir. G22 (yalnız kayıtlar) bunun üzerinde `acb7bf0` olarak commit edildi. Bu 6 commit 2026-11-28'de kullanıcı onayıyla private origin'e push edildi (`origin/main` = `acb7bf0`); depo PRIVATE kaldı. Push durumunu kaydeden güncelleme ayrı bir sonraki commit.
10. **Hedef dergi:** Seçilmedi. Kaynak biçimi, sözcük sınırı ve şekil/tablo kuralları dergiye göre ayarlanacak. Metin 12.600 sözcük civarında (DOCX); çoğu dergi için uzun.

**Engelleyici olmayan notlar:**
- DOCX'in Word'deki görünümü açılıp incelenmedi; yalnızca yapısı kontrol edildi (2 görsel, 38 tablo, listeler tanınıyor). PDF'in 26 sayfası tek tek incelendi.
- Tablo 1'de değerler 3 anlamlı basamakla gösteriliyor; sondaki sıfır düştüğü için "0.096" ile "0.0966" yan yana çıkıyor. Yuvarlama tutarlı ama dergi biçimine göre düzeltilebilir.
- Bazı ek tablolarda (S3–S7) sütun adları hâlâ snake_case.
- Kaynakların geri çekilme durumu kontrol edilmedi.
- v0.6 için bağımsız bir yeniden değerlendirme yapılmadı.

## 5. Yapılan kontroller

| Kontrol | Sonuç |
|---|---|
| `pytest -q` | 95 passed |
| Çapraz atıflar: Tablo 1–6, S1–S18, Şekil 1–2, Ek Not 1, Bölüm x.y | Hepsi tanımlı; tanımsız atıf yok; atıfsız tablo yok; ilk atıf sırası 1→6, şekiller 1→2 |
| Metindeki 3–4 ondalıklı 94 sayının tablolarla karşılaştırılması | Eşleşmeyenler yalnızca DOI parçaları, 3 basamağa yuvarlanmış tablo değerleri (0,698, 0,700, 0,702, 0,705, 0,109, 0,016, 0,012, 0,014) ve tabloda olmayan, kaynağı metinde verilen geçersiz çalışma güven aralığı (−0,0064 ile 0,0017) |
| PDF glif kontrolü | Eksik karakter uyarısı yok (STIXGeneral) |
| PDF görsel inceleme | 26 sayfanın hepsi; tablo çakışması, şekil numarası ve listeler düzeltildi |
| Dondurulmuş tanımlar | 6/6 tanımın dondurulmuş kısmı kayıtlı SHA-256 ile eşleşiyor |
| Kayıtlı çıktılar | Bu turda `results/`, `data/derived/`, `src/` ve protokol dosyalarında değişiklik yok (git diff ve dosya zamanları) |
| Tekrar üretim | Tablolar, şekiller ve birleşik MD iki derlemede birebir aynı; DOCX ve PDF baytları derleme bilgisi nedeniyle farklı |
| Public paket taraması | `data/` yok; MUSIC ve MIMIC kimlik sütunu yok; PhysioNet geliştirme dosyalarında `subject_id` var (bölüm 4, madde 8) |
