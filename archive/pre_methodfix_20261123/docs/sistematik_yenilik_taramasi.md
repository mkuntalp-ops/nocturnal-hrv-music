# PFC, LH-PAC ve OTE Metrikleri ile Büyük Ölçekli Prognostik Kohortlar (SHHS, MIMIC-IV) İçin Sistematik Literatür ve Yenilik Taraması

**Tarama Tarihi:** 23 Kasım 2026  
**Kapsam:** OpenAlex (24 sorgu), Europe PMC Open Access (11 sorgu + 3 tam metin incelemesi), arXiv (web indeksi + OpenAlex eşleştirmesi; canlı arXiv API zaman aşımı notu ile) ve PhysioNet / NSRR kohort doğrulamaları  
**Önemli Ön Koşul Notu:** Bu oturumda öneri metninde anılan PDF dosyası veya üç metriğin tam kapalı formülleri çalışma klasöründe henüz yer almadığından, yenilik değerlendirmesi **kavramsal adlandırma + en yakın matematiksel aileler** düzeyinde yapılmıştır. PDF paylaşıldığında denklem düzeyinde birebir fark doğrulaması yapılmalıdır.

---

## 1. Yönetici Özeti ve Yenilik Risk Matrisi

Tek kanallı EKG/RR aralık serilerinden türetilmesi önerilen **Poincaré Flow Curl (PFC)**, **LF-HF Faz-Genlik Bağlaşımı (LH-PAC)** ve **Ordinal Geçiş Enerjisi (OTE)** metrikleri üzerinde yürütülen çoklu veritabanı taramasında, bu üç terimin **birebir isimleriyle** literatürde yayınlanmış hiçbir çalışmaya rastlanmamıştır (OpenAlex tam ifade sorgularında 0/0/0 eşleşme). Ancak matematiksel içerik ve yakın yöntem aileleri incelendiğinde, üç metriğin Q1 hakem direnci ve özgünlük profili açısından belirgin biçimde ayrıştığı görülmektedir:

| Metrik | Tam Terim Taraması (OpenAlex) | En Yakın Matematiksel Önceki Sanat (Prior Art) | Kavramsal/Matematiksel Örtüşme Riski | SHHS / MIMIC Prognostik Boşluk | Q1 Hakem Savunma Stratejisi |
| --- | --- | --- | --- | --- | --- |
| **LH-PAC** *(LF-HF Faz-Genlik Bağlaşımı)* | **0 eşleşme** | Lyu ve ark. (2025, *Commun. Biol.*: VMD + MI ile EEG-$\delta$ $\leftrightarrow$ HRV-LF/HF); Gravitis ve ark. (2026, *Epilepsia*: iktal EKG solunum–kalp hızı PAC); Tao ve ark. (2024, *EMBC*: solunum–RR PAC); Martín-Montero ve ark. (2021, *Entropy*: HRV bispektrum) | **Düşük–Orta** *(En yüksek gerçek özgünlük)* | İntrasinyal (yalnızca RR serisi içi) LF fazı $\to$ HF genlik modülasyonunun büyük ölçekli mortalite/MACE öngörüsü literatürde yerleşik değildir. | Aru ve ark. (2014) uyarıları doğrultusunda sahte harmonik PAC'ı elemek için IAAFT / blok-karıştırma (block-shuffle) surrogate testleri, dalga formu simetri denetimi ve 5/15/30–60 dk pencere duyarlılığı eklenmelidir. |
| **PFC** *(Poincaré Flow Curl)* | **0 eşleşme** | Karmakar ve ark. (2009, 2011, *BioMed. Eng. OnLine*: işaretli üçgen alanlı Complex Correlation Measure — CCM); Yan ve ark. (2017, *BioMed. Eng. OnLine*: Area Index — AI); Guzik ve ark. (2006) & Piskorski ve Guzik (2007, 2011: HRA); Porta ve ark. (2009); Skinner & Dunkel (2021, *PRL*: kalp atışı entropi üretimi) | **Orta–Yüksek** | CCM ağırlıklı olarak KKY/aritmi/depresyon ayrımlarında çalışılmıştır; dönel akış sirkülasyonu (*signed curl / circulation flux*) olarak SHHS ve yoğun bakım mortalitesinde artımlı $\Delta$AUC testi eksiktir. | PFC'nin yalnızca noktasal asimetri (Porta/Guzik/Yan AI) veya işaretsiz üçgen dağılımı (CCM) olmadığını; $(RR_n, RR_{n+1})$ düzleminde **kapalı döngü yönlülüğünü ve kırık ayrıntılı denge (broken detailed balance) sirkülasyonunu** ölçen gerçek bir vektör alanı *curl* / dolaşım akısı olduğunu göstermek ve **CCM + Porta + Guzik** tabanına karşı artımlı değer kanıtlamak şarttır. |
| **OTE** *(Ordinal Geçiş Enerjisi)* | **0 eşleşme** *(ancak isim çakışması var)* | Dai ve ark. (2024, *IEEE Sensors J.*: *Multiscale Ordinal Transition Entropy*); Leyva ve ark. (2025, *Entropy*: *OPT entropy*); McCullough ve ark. (2015, 2017: kardiyak çok ölçekli ordinal ağlar); Kulp ve ark. (2016, *Chaos*: EKG OPTN); Pessa & Ribeiro (2021, *Chaos*: `ordpy`); Martínez ve ark. (2018, *Chaos*: TiROP); Zanin ve ark. (2018); Amigó ve ark. (2007); Bian ve ark. (2012) & Yao ve ark. (2019: RR eşitlik bağları) | **Yüksek** *(İsim çakışması + yoğun yöntem rekabeti)* | Kardiyak OPTN ve ordinal tersinmezlik çoğunlukla küçük PhysioNet vaka-kontrol serilerinde (NSR vs. KKY/AF) sınanmıştır; büyük mortalite kohortları eksiktir. | **Acil adlandırma revizyonu** (*"Ordinal Transition Entropy"* ile OTE kısaltması zaten kullanılmaktadır); McCullough/OPTN, `ordpy` eksik geçişleri ve Martínez TiROP'tan matematiksel farkın açıkça kanıtlanması; ayrıca klinik EKG'lerdeki **eşit RR aralıkları (ties)** için Bian (2012) / Yao (2019) uyumlu düzeltme zorunludur. |

### Kritik Kohort Uyarısı (Tasarım Düzeyinde Düzeltme Gereksinimi)

Iterasyon 3 planında harici doğrulama için önerilen **PhysioNet MIMIC-IV Waveform Database** (`mimic4wdb`) üzerinde yapılan doğrudan sürüm ve ölçek doğrulamasında kritik bir kısıt tespit edilmiştir:

1. **`MIMIC-IV-ECG` (Diagnostic Electrocardiogram Matched Subset):** Yaklaşık 160.000 hasta ve 800.000 EKG kaydı içermekle birlikte kayıtların tamamı **10 saniyelik tanısal 12-derivasyonlu EKG** kesitleridir. 10 saniyelik bir kayıt, 0.04–0.15 Hz LF bandında tam bir döngü bile (25 sn) barındırmadığından **LH-PAC, PFC ve OTE hesaplamaları için matematiksel olarak kullanılamaz**.
2. **`MIMIC-IV Waveform Database` (`mimic4wdb` v0.1.0):** Sürekli yatakbaşı monitör dalga formlarını içermekle birlikte, mevcut v0.1.0 sürümü yalnızca **198 hastaya ait 200 kayıttan** oluşmaktadır ("binlerce yoğun bakım EKG kaydı" varsayımını karşılamamaktadır).

**Q1 Yayın Kalitesini Koruyan Önerilen Alternatifler:**
* **Akut Yoğun Bakım Genellenebilirliği İçin:** **MIMIC-III Waveform Database Matched Subset** (`mimic3wdb/matched`), **10.282 yoğun bakım hastası** ve **22.317 sürekli dalga formu kaydı** ile doğrudan hastane/YBÜ mortalitesi ve klinik kötüleşme sonlanımları için kanıtlanmış gerçek büyük ölçekli kaynaktır (ör. Bashar ve ark., 2021, *Biosensors*).
* **Uzun Dönem Kardiyovasküler Mortalite Harici Doğrulaması İçin:** SHHS ile aynı NSRR ekosisteminde (Dean ve ark., 2016, *SLEEP*) yer alan **MrOS Sleep Study** (~2.911 yaşlı erkek; Shahrbabaki ve ark., 2023, *Chest* çalışmasında 2.558 katılımcıda 10.1 yıllık KV mortalite takibi) ve **MESA Sleep** (2.237 katılımcı, 256 Hz polisomnografi/EKG ve adjudike edilmiş KV olay/mortalite verileri).

---

## 2. Tarama Metodolojisi ve PRISMA-Uyumlu Kayıt Özeti

Bu tarama, Antigravity bilimsel literatür becerilerinin resmi CLI sarmalayıcıları (`literature-search-openalex`, `literature-search-europepmc`, `literature-search-arxiv`) ve tamamlayıcı web/veritabanı doğrulamaları kullanılarak yürütülmüştür.

* **PubMed E-utilities Notu:** Doğrudan NCBI PubMed API CLI'ı (`pubmed_api.py`), `~/.env` dosyasında opsiyonel `NCBI_API_KEY` ve `USER_EMAIL` tanımlı olmadığı için `credentials` protokolü uyarınca çalıştırılmamıştır. Ancak MEDLINE/PubMed kapsamındaki dergiler, PMID eşleştirmeli **OpenAlex** indeksi, **Europe PMC** ve web doğrulamaları üzerinden taranmıştır.
* **arXiv API Notu:** `search_arxiv.py` betiğinin `http://export.arxiv.org/api/query` uç noktasına yaptığı canlı istekler 20 saniyelik zaman aşımına (`rc=124`) takılmıştır. Bu teknik aksaklık, arXiv ön baskılarını indeksleyen **OpenAlex** kayıtları ve `site:arxiv.org` hedefli `search_web` sorguları ile telafi edilmiştir (bu sayede Yao ve ark., 2019 `arXiv:1901.08594` ön baskısı ve *Physics Letters A* yayını doğrudan tespit edilmiştir).

### Tablo 2.1 — Veritabanı Sorgu ve Kayıt Özeti (23 Kasım 2026)

| Sütun / Konu | Veritabanı | Sorgu Dosyası | Toplam Eşleşme (*Hit*) | İncelenen / Dönen | Tekilleştirilmiş Havuz |
| --- | --- | --- | ---: | ---: | ---: |
| **PFC** (Tam adlandırma) | OpenAlex | `pfc_oa_exact.json` | 0 | 0 | **115** tekil kayıt |
| **PFC** (CCM & Alan) | OpenAlex | `pfc_oa_ccm_area.json` | 2.952 | 15 | |
| **PFC** (Vektör alanı / curl) | OpenAlex | `pfc_oa_vector_curl_focused.json` | 2.392 | 15 | |
| **PFC** (Tersinmezlik / Asimetri) | OpenAlex | `pfc_oa_irrev.json` | 119 | 15 | |
| **PFC** (Entropi üretimi / Akı) | OpenAlex | `pfc_oa_flux_focused.json` | 293 | 15 | |
| **PFC** (Karmakar CCM / Costa) | OpenAlex | `pfc_oa_karmakar_costa.json`, `pfc_oa_ccm_title.json` | 110 / 47 | 10 / 5 | |
| **PFC** (Curl flux / Guzik / Shiogai) | OpenAlex | `pfc_oa_curlflux.json`, `pfc_oa_guzik.json`, `pfc_oa_costa_exact.json` | 1.076 / 109 / 253 | 10 / 5 / 5 | |
| **PFC** (Akış / Tersinmezlik) | Europe PMC | `pfc_epmc_flow.json`, `pfc_epmc_irrev.json` | 166 / 46 | 15 / 15 (+1 tam metin: Yan 2017) | |
| **LH-PAC** (Tam adlandırma) | OpenAlex | `lhpac_oa_exact.json` | 0 | 0 | **80** tekil kayıt |
| **LH-PAC** (PAC & CFC) | OpenAlex | `lhpac_oa_pac.json`, `lhpac_oa_cfc.json` | 25.991 / 2.637 | 15 / 15 | |
| **LH-PAC** (Bispektrum / Sahte PAC) | OpenAlex | `lhpac_oa_bicoherence.json`, `lhpac_oa_spurious.json` | 2.763 / 533 | 15 / 10 | |
| **LH-PAC** (PAC & Bikoherens) | Europe PMC | `lhpac_epmc_pac.json`, `lhpac_epmc_bicoh.json` | 172 / 71 | 15 / 15 (+2 tam metin: Lyu 2025, Gravitis 2026) | |
| **OTE** (Tam adlandırma) | OpenAlex | `ote_oa_exact.json` | 0 | 0 | **108** tekil kayıt |
| **OTE** (OPTN / Çakışma / İsim) | OpenAlex | `ote_oa_collision.json`, `ote_oa_ote_acronym.json`, `ote_oa_exact_title.json` | 91 / 57 / 1 | 15 / 10 / 1 | |
| **OTE** (HRV / Tersinmezlik / Bağlar) | OpenAlex | `ote_oa_optn_hrv.json`, `ote_oa_irrev_ord.json`, `ote_oa_ties_parlitz.json`, `ote_oa_bian_ties.json` | 294 / 103 / 246 / 76 | 15 / 15 / 15 / 10 | |
| **OTE** (Kurucu çalışmalar) | OpenAlex | `ote_oa_forbidden_title.json`, `ote_oa_bp2002.json`, `ote_oa_yao2019.json`, `ote_oa_amigo.json` | 146 / 2 / 1 / 133 | 5 / 2 / 1 / 5 | |
| **OTE** (Ordinal & Tersinmezlik) | Europe PMC | `ote_epmc_ord.json`, `ote_epmc_trans.json`, `ote_epmc_hrv_irrev.json` | 57 / 8 / 545 | 15 / 8 / 15 | |
| **Kohortlar** (SHHS & MIMIC) | OpenAlex | `cohort_oa_shhs.json`, `cohort_oa_mimic.json`, `cohort_oa_shhs_hrv.json`, `cohort_oa_mimic_hrv.json`, `cohort_oa_shhs_specific.json`, `cohort_oa_shhs_sdfa.json`, `cohort_oa_mimic4wdb.json` | 824 / 2.805 / 185 / 449 / 21 / 3 / 1 | 15 / 15 / 10 / 10 / 5 / 3 / 1 | **97** tekil kayıt |
| **Kohortlar** (SHHS & MIMIC) | Europe PMC | `cohort_epmc_shhs.json`, `cohort_epmc_mimic.json`, `cohort_epmc_shhs_nonlinear.json`, `cohort_epmc_mimic_wfdb.json` | 123 / 172 / 40 / 130 | 15 / 15 / 15 / 15 | |

---

## 3. Metrik 1 — PFC (Poincaré Flow Curl) Önceki Sanat ve Yenilik Analizi

### 3.1 Literatürdeki En Yakın Çalışmalar

| Çalışma (Yazarlar, Yıl, Dergi) | Atıf | Yöntem / Matematiksel Çekirdek | PFC ile Örtüşme ve Kritik Fark | Bağlantı (DOI) |
| --- | ---: | --- | --- | --- |
| **Karmakar ve ark.** (2009, *BioMed. Eng. OnLine*) | 200 | **Complex Correlation Measure (CCM):** Poincaré çizimindeki ardışık üç nokta $(RR_i, RR_{i+1})$, $(RR_{i+1}, RR_{i+2})$, $(RR_{i+2}, RR_{i+3})$ tarafından oluşturulan üçgenlerin **işaretli determinant alanlarının** kayan pencere ortalaması (NSR vs. aritmi/KKY). | **En yüksek kavramsal yakınlık.** Üç nokta determinantı 2B çapraz çarpımla (*discrete circulation / curl* öğesiyle) cebirsel olarak akrabadır; ancak CCM genellikle ortalama/mutlak alan değişimini özetler, faz uzayında lokal vektör alanı ızgarası (*vector field curl*) kurmaz. | [10.1186/1475-925x-8-17](https://doi.org/10.1186/1475-925x-8-17) |
| **Karmakar ve ark.** (2011, *BioMed. Eng. OnLine*) | 87 | CCM'nin atropin, head-up tilt ve skopolamin altında parasempatik değişimlere $SD_1/SD_2$'den daha duyarlı olduğunun gösterilmesi. | Temporal Poincaré yapısının vagal duyarlılığını ve veri karıştırma (*surrogate*) testini kurmuştur. | [10.1186/1475-925x-10-17](https://doi.org/10.1186/1475-925x-10-17) |
| **Manilo & Kholmatov** (2022, *Pattern Recognit. Image Anal.*) | 2 | Çoklu gecikmeli CCM uzayında KKY tanısı. | Çok gecikmeli CCM türevlerinin hâlâ aktif çalışıldığını gösterir. | [10.1134/s1054661822030233](https://doi.org/10.1134/s1054661822030233) |
| **Guzik ve ark.** (2006, *Biomed. Tech.*) | 230 | 5 dk'lık EKG'lerde Poincaré nokta dağılımının özdeşlik doğrusu ($RR_{n+1}=RR_n$) etrafındaki kalp hızı asimetrisi (HRA — Guzik İndeksi). | Yalnızca noktaların konumsal asimetrisine bakar; ardışık vektör akışını ve rotasyonu ölçmez. | [10.1515/bmt.2006.054](https://doi.org/10.1515/bmt.2006.054) |
| **Piskorski & Guzik** (2007, *Physiol. Meas.*; 2011, *MBEC*) | 311 / 99 | $SD_1$ ve $SD_2/SDNN$ varyanslarının hızlanma ve yavaşlama bileşenlerine ayrıştırılması ($SD_{1d}, SD_{1a}, SD_{2d}, SD_{2a}$). | Varyans tabanlı statik bölümlemedir; vektörel yörünge dönüşünü yakalamaz. | [10.1088/0967-3334/28/3/005](https://doi.org/10.1088/0967-3334/28/3/005) |
| **Karmakar ve ark.** (2009, *Physiol. Meas.*) | 65 | GI, PI ve EI asimetri indekslerinin Poincaré geometrisine göre yeniden tanımlanması. | Desen yönünü kısmen eklese de vektör alanı rotasyoneli (*curl*) değildir. | [10.1088/0967-3334/30/11/007](https://doi.org/10.1088/0967-3334/30/11/007) |
| **Yan ve ark.** (2017, *BioMed. Eng. OnLine*, `PMC5607847`) | 26 | **Area Index (AI):** Tam metin incelemesinde her nokta $P_i=(RR_i, RR_{i+1})$ için özdeşlik doğrusuna göre açısal sektör alanı $S_i = \frac{1}{2} R\theta_i r^2$ toplamlarının oranı olarak doğrulanmıştır. | "Alan" sözcüğüne rağmen tamamen **noktasal (statik) bir sektör alanı** oranıdır; ardışık adımlar arası $\Delta \vec{x}$ hız vektörlerini ve akış rotasyonunu kullanmaz. | [10.1186/s12938-017-0402-3](https://doi.org/10.1186/s12938-017-0402-3) |
| **Porta ve ark.** (2009, *Phil. Trans. R. Soc. A*) | 69 | 24 saat Holter kayıtlarında (sağlıklı vs. KKY) 2B ve optimal gömülü faz uzayında **zaman tersinmezliği** (*Porta's / Guzik's / Ehlers' indices*). | KKY'de zaman tersinmezliğinin gündüz/gece farklarını ortaya koymuştur; ancak SHHS/MIMIC sağkalım öngörüsü değildir. | [10.1098/rsta.2008.0265](https://doi.org/10.1098/rsta.2008.0265) |
| **Višňovcová ve ark.** (2014, *Physiol. Meas.*) | 159 | Akut zihinsel streste sembolik dinamikler ve zaman asimetrisi indeksleri (P%, G%, E). | Kısa kayıtlarda stres altında HRA azalmasını gösterir; akış sirkülasyonu değildir. | [10.1088/0967-3334/35/7/1319](https://doi.org/10.1088/0967-3334/35/7/1319) |
| **Henriques ve ark.** (2015/2016, *BMC Med. Inf. Decis. Mak.*) | 48 | **Multiscale Poincaré (MSP):** Kaba tanecikleme (*coarse-graining*) ölçeklerinde Poincaré faz uzayı alanı görselleştirmesi. | Çok ölçekli dağılım alanıdır, vektör akışı rotasyonu değildir. | [10.1186/s12911-016-0252-0](https://doi.org/10.1186/s12911-016-0252-0) |
| **Skinner & Dunkel** (2021, *Phys. Rev. Lett.*) | 152 | Gizli Markov bekleme sürelerinden denge dışı **entropi üretimi sınırları** (*heartbeat regulation* dâhil). | Fiziksel motivasyon açısından doğrudan PFC'nin kırık ayrıntılı denge (*broken detailed balance*) çerçevesini destekler; Poincaré 2B vektör alanı formu değildir. | [10.1103/physrevlett.127.198101](https://doi.org/10.1103/physrevlett.127.198101) |
| **Zanin & Papo** (2021, *Entropy*) | 48 | Zaman serilerinde tersinmezlik algoritmalarının karşılaştırmalı derlemesi. | Farklı tersinmezlik testlerinin birbiriyle çelişebileceğini ("tek yöntem herkese uymaz") gösterir; benchmark tasarımında referans alınmalıdır. | [10.3390/e23111474](https://doi.org/10.3390/e23111474) |

### 3.2 Matematiksel Özgünlük Sınırı ve Hakem Savunması

PFC üzerindeki en büyük hakem saldırısı şu noktadan gelecektir: *"$(RR_n, RR_{n+1})$ düzleminde ardışık noktalar arası yönlü alan/hareket zaten Karmakar'ın Complex Correlation Measure (CCM) metriği veya Porta/Guzik/Yan zaman tersinmezliği indeksleri değil midir?"*

* **Nasıl Ayrışmalı?** PFC eğer yalnızca ardışık üçgenlerin işaretli alan ortalamasını alıyorsa CCM ile matematiksel eşdeğerlik veya çok yüksek kolinearite ($r > 0.85$) riski taşır. Buna karşılık PFC şu iki yapısal özellikten biriyle tanımlanıyorsa özgünlüğü güçlüdür:
  1. Faz düzlemi hücreleri üzerinde tahmin edilen **yerel akış hızı vektör alanı** $\vec{v}(x, y)$ üzerinden hesaplanan **ayrık rotasyonel / dolaşım (*curl* = $\partial v_y/\partial x - \partial v_x/\partial y$ veya Stokes çizgi integrali $\oint \vec{J}\cdot d\vec{l}$)**, ya da
  2. Saat yönü ile saat yönünün tersi döngüsel olasılık akılarının net dengesizliğini (**kırık ayrıntılı denge / olasılık akısı rotasyonu**) nicelendiren işaretli sirkülasyon metriği.
* **Zorunlu Kıyaslama (Benchmark):** Prognostik modellerde PFC'nin yalnızca `SDNN`, `RMSSD` ve `SD1/SD2` üzerine değil; doğrudan **CCM**, **Porta İndeksi (PI)**, **Guzik İndeksi (GI)** ve **Yan Alan İndeksi (AI)** üzerine de $\Delta$AUC / NRI katkısı ve korelasyon/VIF analizi raporlanmalıdır.

---

## 4. Metrik 2 — LH-PAC (LF-HF Faz-Genlik Bağlaşımı) Önceki Sanat ve Yenilik Analizi

### 4.1 Literatürdeki En Yakın Çalışmalar

| Çalışma (Yazarlar, Yıl, Dergi) | Atıf | Yöntem / Sinyal Çiftleri | LH-PAC ile Örtüşme ve Kritik Fark | Bağlantı (DOI) |
| --- | ---: | --- | --- | --- |
| **Lyu, Yeh, Shi & Penzel** (2025, *Commun. Biol.*, `PMC12357881`) | 20 | **Variational PAC (VMD + KL-tabanlı Modulation Index):** Tam metin doğrulamasında faz sinyalinin **RR aralık serisinin 0–0.5 Hz bileşenlerinden (HRV-LF ve HRV-HF)**, genlik zarfının ise **EEG $\delta$ (0.5–4 Hz)** bandından alındığı görülmüştür. | **Beyin–Kalp (EEG $\leftrightarrow$ HRV) PAC'ıdır.** Çok önemli bir yöntem akrabasıdır (VMD + MI + *block-shuffle* surrogate kullanımı); ancak iki kanal (EEG + EKG) gerektirir. **Yalnızca tek kanallı RR içi LF fazı $\to$ HF genliği** hesaplamaz. | [10.1038/s42003-025-08685-6](https://doi.org/10.1038/s42003-025-08685-6) |
| **Gravitis ve ark.** (2026, *Epilepsia*, `PMC13075621`) | 1 | **Tek kanallı iktal EKG üzerinden sürekli dalgacık (CWT) PAC:** Tam metin doğrulamasında düşük frekanslı fazın ham EKG'deki **solunum bandından (0.1–0.55 Hz)**, yüksek frekanslı genliğin ise **kalp atım/QRS frekansından (0.7–3.7 Hz)** türetildiği belirlenmiştir (SUDEP öngörüsü). | İktal EKG'den tek kanalla hesaplanması açısından dikkat çekicidir; ancak **solunum fazı $\to$ kalp hızı (QRS frekansı) genliği** modülasyonudur, **RR takogramı içi LF (0.04–0.15 Hz) fazı $\to$ HF (0.15–0.40 Hz) genliği** değildir. | [10.1002/epi.70057](https://doi.org/10.1002/epi.70057) |
| **Tao, Yeh, Li ve ark.** (2024, *IEEE EMBC*) | 1 | EMD + *direct Modulation Index (dMI)* ile **ayrı solunum sinyali (RESP) ve RR serisi** arasındaki kardiyopulmoner PAC. | Ayrı solunum sensörü gerektirir; RR içi LF–HF bağlaşımı değildir. | [10.1109/embc53108.2024.10782259](https://doi.org/10.1109/embc53108.2024.10782259) |
| **Sargent ve ark.** (2024, *Psychol. Sci.*); **Young & Schooler** (2026, *bioRxiv*) | 42 / 0 | HF-HRV fazı ile kortikal EEG genlikleri arasındaki nöro-kardiyak PAC. | EEG gerektiren beyin–kalp bağlaşımıdır. | [10.1177/09567976241235932](https://doi.org/10.1177/09567976241235932) |
| **Martín-Montero ve ark.** (2021, *Entropy*) | 15 | **HRV Bispektrum Analizi:** Pediatrik uyku apnesinde yalnızca RR serisi üzerinden VLF, LF ve HF bölgelerinde kuadratik faz bağlaşımı ve bispektral öznitelikler (1.738 kayıt). | **Yalnızca RR tabanlı çapraz-frekans doğrusal olmayan etkileşim açısından en yakın aile.** Bispektrum $f_1, f_2$ ile $f_1+f_2$ arasındaki kuadratik faz kilidini ölçer; **LF fazının HF genlik zarfını modüle etmesi** (*asimetrik faz-genlik modülasyonu*) ise doğrudan PAC formülasyonudur. | [10.3390/e23081016](https://doi.org/10.3390/e23081016) |
| **Kralemann ve ark.** (2013, *Nat. Commun.*); **Shiogai ve ark.** (2009, *Phys. Rep.*) | 177 / 340 | Kardiyovasküler osilatörlerin faz dinamiği, *cardiac phase response curve* ve solunum–kalp etkileşiminin doğrusal olmayan yaşlanması. | Barorefleks/Mayer dalgası (LF) ve RSA (HF) osilatörlerinin doğrusal olmayan etkileşiminin fizyolojik temelini sağlar. | [10.1038/ncomms3418](https://doi.org/10.1038/ncomms3418) |
| **Aru ve ark.** (2014, *Curr. Opin. Neurobiol.*); **Bastos & Schoffelen** (2016, *Front. Syst. Neurosci.*) | 677 / 1572 | **Sahte PAC (*Spurious CFC*) Metodolojisi:** Sinüzoidal olmayan keskin dalga formlarının, harmoniklerin ve duraylı olmayan sıçramaların gerçek faz-genlik bağlaşımı olmadan yüksek PAC üretmesi. | **Hakemlerin bir numaralı metodolojik itiraz kaynağı.** HRV takogramı darbe/çentik içerdiğinde sahte LF–HF PAC oluşabilir. | [10.1016/j.conb.2014.08.002](https://doi.org/10.1016/j.conb.2014.08.002) |

### 4.2 LH-PAC Yenilik Değerlendirmesi ve Metodolojik Tuzaklar

Üç metrik içinde **gerçek literatür boşluğu en net olan aday LH-PAC'tır.** Mevcut PAC literatürü neredeyse tamamen EEG/MEG içi (teta–gama) veya beyin–kalp/solunum–kalp (EEG–HRV, RESP–HRV) eksenindedir; tek kanallı RR takogramının kendi içindeki barorefleks/sempatovagal **LF (0.04–0.15 Hz) fazının** vagal/solunumsal **HF (0.15–0.40 Hz) genlik zarfını** modüle etmesinin büyük kohortlarda prognostik bir biyobelirteç olarak çalışılmadığı görülmektedir.

**Q1 Yayın İçin Zorunlu Üç Güvence:**
1. **Sahte Harmonik PAC Kontrolü (Aru ve ark., 2014):** Sinyaldeki ani ektopik artıklar, keskin dalga şekli asimetrisi veya harmonik sızıntılar sahte PAC üretir. **IAAFT** ve Lyu ve ark. (2025) tarafından kullanılan döngü bazlı **blok-karıştırma (*block-shuffle*) surrogate z-skorlaması** ile normalizasyon şarttır. Ayrıca klasik **bikoherens (bispektrum)** ile karşılaştırmalı performans verilmelidir (Kim & Powers, 1979; Martín-Montero ve ark., 2021).
2. **Minimum Pencere Uzunluğu Kısıtı:** LF bandının alt sınırı 0.04 Hz ($T = 25\text{ sn}$) olduğundan, 5 dakikalık standart bir pencere yalnızca $\sim 12$ adet en düşük frekanslı LF döngüsü içerir. Faz-genlik dağılımı (Tort/MI veya MVL) kestiriminin varyansı 5 dakikalık pencerelerde yüksek olacağından **15 dk ve 30–60 dk pencere duyarlılığı** mutlaka raporlanmalıdır.
3. **Yavaş Solunum Sızıntısı (*Respiratory Rate Confounding*):** Uyku apnesi, derin uyku veya yavaş solunumda solunum frekansı 0.15 Hz'nin altına kaydığında RSA enerjisi LF bandına taşar; bu durumda LH-PAC kendi harmonikleriyle sahte bağlaşım gösterebilir. İkinci aşamada solunum hızı kestirimi veya VMD/adaptif bant kontrolü (uygun kayıtlarda SHHS solunum kanalıyla duyarlılık testi) güçlü bir savunma sağlar.

---

## 5. Metrik 3 — OTE (Ordinal Geçiş Enerjisi) Önceki Sanat ve Yenilik Analizi

### 5.1 Literatürdeki En Yakın Çalışmalar

| Çalışma (Yazarlar, Yıl, Dergi) | Atıf | Yöntem / Katkı | OTE ile Örtüşme ve Kritik Risk | Bağlantı (DOI) |
| --- | ---: | --- | --- | --- |
| **Dai, Ren, Zhang & Jin** (2024, *IEEE Sensors J.*) | 0 | ***Multiscale Ordinal Transition Entropy*:** Ordinal ağ geçiş olasılıklarından hesaplanan çok ölçekli geçiş entropisi. | **Doğrudan isim ve kısaltma (OTE) çakışması.** İki fazlı akışta uygulansa da *"Ordinal Transition Entropy (OTE)"* adı ve geçiş entropisi tanımı mevcuttur. | [10.1109/jsen.2024.3509976](https://doi.org/10.1109/jsen.2024.3509976) |
| **Leyva, Almendral, Letellier & Sendiña-Nadal** (2025, *Entropy*) | 2 | ***Ordinal Pattern Transition (OPT) Entropy*:** Kritik senkronizasyon geçişlerinin erken uyarısı. | "Ordinal transition" + entropi çerçevesinin aktif kuramsal rakibi. | [10.3390/e27020113](https://doi.org/10.3390/e27020113) |
| **McCullough, Small, Iu & Stemler** (2015, *Chaos*; 2017, *Phil. Trans. R. Soc. A*) | 176 / 97 | **Ordinal Partition Transition Networks (OPTN):** Sürekli sistemler ve **insan kardiyak dinamikleri (EKG + yaşlanma RR serileri)** için ordinal ağlardan geçiş entropisi / karmaşıklığı. | Kardiyak RR ve EKG dinamiklerinde ordinal geçiş ağları ve geçiş entropisinin doğrudan kurucu yayınıdır. | [10.1098/rsta.2016.0292](https://doi.org/10.1098/rsta.2016.0292) |
| **Kulp, Chobot, Freitas & Sprechini** (2016, *Chaos*) | 74 | EKG verilerinde OPTN ortalama derecesi, geçiş entropisi ve **ortaya çıkmayan ordinal desen sayısı (NFP — *forbidden patterns*)**. | Kardiyak patolojilerde OPTN + yasaklı desenleri birlikte test eden doğrudan öncül. | [10.1063/1.4959537](https://doi.org/10.1063/1.4959537) |
| **Pessa & Ribeiro** (2021, *Chaos*) | 113 | **`ordpy` Python paketi:** Permütasyon entropisi, **eksik ordinal desenler (*missing ordinal patterns*)**, ordinal ağlar ve **eksik ordinal geçişler (*missing ordinal transitions*)**. | Açık kaynak Python araç kutusunun *de facto* standardı; OTE'nin sunduğu herhangi bir eksik/yasaklı geçiş metriği `ordpy` ile kıyaslanmak zorundadır. | [10.1063/5.0049901](https://doi.org/10.1063/5.0049901) |
| **Martínez, Herrera & Chávez** (2018, *Chaos*) | 58 | **TiROP (*Time Reversibility from Ordinal Patterns*):** İleri ve geri zaman ordinal desen dağılımları arasındaki Jensen-Shannon ıraksaması. | Ordinal desenlerle zaman tersinmezliği ölçümü; OTE geçiş asimetrisine dayanıyorsa doğrudan rakip. | [10.1063/1.5055855](https://doi.org/10.1063/1.5055855) |
| **Zanin, Rodríguez-González, Menasalvas & Papo** (2018, *Entropy*) | 72 | Permütasyon desenleri üzerinden zaman serisi tersinmezliği (ileri-geri geçiş asimetrisi). | Hızlı yakınsayan ordinal tersinmezlik ölçütü. | [10.3390/e20090665](https://doi.org/10.3390/e20090665) |
| **Parlitz, Berg, Luther ve ark.** (2011, *Comput. Biol. Med.*) | 228 | Ordinal desen istatistikleri ve sembolik dinamiklerle **kardiyak biyosinyallerin (KKY dahil)** sınıflandırılması. | Kalp yetmezliği / aritmi sınıflandırmasında ordinal desenlerin kurucu klinik çalışması. | [10.1016/j.compbiomed.2011.03.017](https://doi.org/10.1016/j.compbiomed.2011.03.017) |
| **Amigó, Zambrano & Sanjuán** (2007, *EPL*) | 192 | **Gerçek ve sahte yasaklı desenler (*True and false forbidden patterns*):** Sonlu örneklem boyutunda sahte yasaklı desen yanlılığı. | Kısa RR pencerelerinde ($N \approx 300\text{–}1000$) $d! \times d!$ geçiş matrisindeki boş hücrelerin "gerçek dinamik yasaklı geçiş" değil **örneklem seyrekliği artefaktı** olabileceği uyarısı! | [10.1209/0295-5075/79/50001](https://doi.org/10.1209/0295-5075/79/50001) |
| **Bian, Chang, Ma & Shen** (2012, *Phys. Rev. E*); **Yao, Yao & Wang** (2019, *Phys. Lett. A* / `arXiv:1901.08594`) | 212 / 27 | **HRV'de Eşit RR Aralıkları (Ties) Sorunu:** Düşük örnekleme frekansı (ör. 125–250 Hz) ve KKY hastalarında eşit komşu RR oranının ~%20'ye ulaşması nedeniyle standart Bandt-Pompe sıralamasının bozulması ve *Modified Permutation Entropy*. | **Kritik teknik tuzak:** SHHS/MIMIC EKG'lerinde örnekleme hızı sınırlı olduğundan, eşitlikleri ortaya çıkış sırasıyla kıran standart Bandt-Pompe yöntemi yapay asimetri/tersinmezlik üretebilir! | [10.1103/physreve.85.021906](https://doi.org/10.1103/physreve.85.021906) / [10.1016/j.physleta.2019.03.002](https://doi.org/10.1016/j.physleta.2019.03.002) |
| **Ruan, Donner, Guan & Zou** (2019, *Chaos*); **Zhang ve ark.** (2017, *Sci. Rep.*); **Keller ve ark.** (2014, *Entropy*) | 42 / 110 / 107 | OPTN tabanlı karmaşıklık ölçütleri, koşullu ordinal entropi ve geçiş matrisi teorisi. | OTE'nin geçiş olasılığı matrisinden ürettiği her skaler özetle doğrudan kıyaslanması gereken literatür tabanı. | [10.1063/1.5086527](https://doi.org/10.1063/1.5086527) |

### 5.2 OTE İçin Kritik Bulgular ve Eylem Gereksinimleri

Üç metrik içinde **en yüksek önceki sanat örtüşme riski OTE'dedir**:
1. **İsim / Kısaltma Çakışması:** *"Ordinal Transition Entropy (OTE)"* hâlihazırda sıvı akışı ve ağ dinamiği literatüründe (Dai ve ark., 2024; Leyva ve ark., 2025) kullanılmaktadır. Önerilen metrik *"Ordinal Transition Energy"* ise kısaltması mutlaka **değiştirilmelidir** (ör. `OTEA` — *Ordinal Transition Energy Asymmetry* veya `FOTE` — *Forbidden-Aware Ordinal Transition Energy*).
2. **Sonlu Pencere Seyrekliği (Amigó ve ark., 2007):** Gömme boyutu $d=4$ seçildiğinde $d! = 24$ durum ve $24 \times 24 = 576$ olası geçiş hücresi vardır ($d=5$ için $120 \times 120 = 14.400$). 5 dakikalık bir RR penceresinde ($N \approx 300\text{–}400$ atım), bu geçişlerin çoğu yalnızca örneklem küçüklüğünden boş kalır. $d=3$ ($6 \times 6 = 36$ geçiş) veya düzenli olasılık düzeltmesi + uzun pencere analizi şarttır.
3. **Nicemleme Eşitliği (*Quantization Ties*) Tuzağı (Yao ve ark., 2019; Bian ve ark., 2012):** SHHS polisomnografi EKG'lerinin bir kısmı 125–250 Hz ile örneklenmiştir ($\Delta t = 4\text{–}8\text{ ms}$). Düşük HRV'li yaşlı veya KKY hastalarında $RR_n = RR_{n+1}$ eşitliği sık görülür; standart `ordpy` varsayılanı eşitlikleri indeks sırasıyla bozarak **yapay yükselen desenler ve sahte tersinmezlik** oluşturur. OTE'de **eşitlik-duyarlı (*modified ordinal patterns*) kodlama** kullanılmalı ve eklenen yapay mikro-gürültüye (*jitter*) karşı duyarlılık testi yapılmalıdır.

---

## 6. Klinik Kohort Doğrulaması — SHHS ve MIMIC-IV Kritik Bulgusu

### 6.1 SHHS Üzerindeki Mevcut Doğrusal Olmayan HRV Çıtası

Tarama sonuçları, **Sleep Heart Health Study (SHHS)** veri setinin yalnızca geleneksel HRV için değil, **gelişmiş doğrusal olmayan HRV ve mortalite çalışmaları** için de son derece aktif bir rekabet alanı olduğunu göstermiştir:
* **Niemi ve ark.** (2026, *Respir. Res.* & *J. Electrocardiol.*): SHHS verisinde *scale-dependent Detrended Fluctuation Analysis* (**sDFA**) yönteminin geleneksel HRV'ye göre uyku apnesi ve kardiyovasküler alt gruplarda (MI, KKY, anjina) daha yüksek ROC-AUC sunduğunu göstermiştir.
* **Qin, Vaquerizo-Villar, Kantelhardt ve ark.** (2026, *SLEEP*): **5.225 SHHS katılımcısında** doğrusal ve doğrusal olmayan HRV metriklerini inceleyerek, kalp hızı **Yavaşlama Kapasitesinin (*Deceleration Capacity — DC*)** COMISA grubunda tüm nedenlere bağlı mortaliteyi bağımsız olarak öngördüğünü ($HR = 0.68\text{–}0.75$) kanıtlamıştır.
* **Sonuç:** Q1 dergi hakemleri artık yalnızca `SDNN`, `RMSSD` ve `LF/HF`'nin geçilmesini yeterli görmeyecektir. SHHS'de PFC, LH-PAC ve OTE'nin **hem doğrusal HRV hem de Deceleration Capacity (DC), DFA $\alpha_1$ ve Sample Entropy (SampEn)** üzerine anlamlı $\Delta C\text{-index}$ / NRI artışı sağlaması gerekir.

### 6.2 MIMIC-IV Waveform Database İçin Kritik Fizibilite Düzeltmesi

PhysioNet ve açık literatür doğrulaması, planlanan harici doğrulama kohortunda **ciddi bir veri ölçeği uyumsuzluğu** ortaya çıkarmıştır:

| PhysioNet Veri Seti | Hasta / Kayıt Ölçeği | Sinyal Süresi ve İçeriği | PFC, LH-PAC, OTE İçin Uygunluk |
| --- | --- | --- | --- |
| **`MIMIC-IV-ECG`** | ~160.000 hasta / ~800.000 kayıt | **10 saniyelik** 12-derivasyonlu tanısal EKG | **UYGUN DEĞİL.** 10 saniye (~10–15 kalp atımı) ne LF-HF bağlaşımı ($0.04\text{ Hz} \Rightarrow 25\text{ sn/döngü}$) ne de kararlı ordinal geçiş/akış hesaplaması için yeterlidir. |
| **`MIMIC-IV Waveform Database` (`mimic4wdb` v0.1.0)** | **198 tekil hasta / 200 kayıt** | Sürekli çok parametreli YBÜ yatakbaşı dalga formları (EKG, PPG, solunum) | **YETERSİZ ÖLÇEK.** "Binlerce yoğun bakım EKG kaydı" varsayımını karşılamamaktadır; v0.1.0 yalnızca pilot/teknik önizleme sürümüdür. |
| **`MIMIC-III Waveform Database Matched Subset` (`mimic3wdb/matched`)** *(Önerilen)* | **10.282 tekil YBÜ hastası / 22.317 dalga formu kaydı** | Saatler/günler süren sürekli YBÜ EKG dalga formları + klinik mortalite kayıtlarıyla eşleşmiş | **TAM UYGUN.** Bashar ve ark. (2021, *Biosensors*) gibi yayınlarda kritik YBÜ HRV öngörüsü için aktif kullanılan kanıtlanmış büyük ölçekli kaynaktır. |
| **NSRR `MrOS Sleep` / `MESA Sleep`** *(Alternatif/Ek)* | **MrOS:** ~2.911 yaşlı erkek (2.558 EKG/QT-RR mortalite analizi); **MESA Sleep:** 2.237 katılımcı (2.056 EDF @ 256 Hz) | Tam gece polisomnografi EKG + uzun dönem adjudike KV olay ve mortalite takibi | **TAM UYGUN.** Shahrbabaki ve ark. (2023, *Chest*) MrOS'ta 10.1 yıllık KV mortalite öngörüsü için kullanmıştır; SHHS ile aynı EDF/NSRR boru hattını paylaşır. |

---

## 7. Stratejik Konumlandırma Önerileri ve Sonraki Adımlar

1. **Özgünlük Sıralamasına Göre Vurgu Ağırlığı:**
   * **1. Sıra — LH-PAC:** RR takogramı içi çapraz-frekans faz-genlik bağlaşımı en net gerçek yenilik boşluğuna sahiptir. Kuramsal ve klinik ana sütun olarak öne çıkarılmalıdır.
   * **2. Sıra — PFC:** Yalnızca gerçek bir 2B faz düzlemi vektör alanı *curl* / dolaşım akısı (kırık ayrıntılı denge ölçütü) olarak formüle edildiğinde ve **CCM + Porta/Guzik/Yan AI** üzerinde artımlı bilgi gösterdiğinde güçlüdür.
   * **3. Sıra — OTE:** En yüksek önceki sanat riskini taşır. Kısaltma mutlaka değiştirilmeli, **eşit RR aralıkları (ties)** için Bian/Yao düzeltmesi eklenmeli ve McCullough OPTN / Martínez TiROP / `ordpy` ile birebir matematiksel fark kanıtlanmalıdır. Eğer PDF'teki OTE formülü doğrudan *transition entropy* veya basit ileri-geri KL ıraksaması çıkarsa, çalışmadan elenmesi veya ikincil kıyaslama ölçütüne çekilmesi düşünülmelidir.
2. **Harici Doğrulama Kohort Revizyonu:** Çalışma tasarımında `MIMIC-IV Waveform` yerine **MIMIC-III Waveform Matched Subset (`mimic3wdb/matched`)** (akut YBÜ mortalitesi) ve tercihen üçüncü doğrulama ayağı olarak NSRR **MrOS veya MESA Sleep** (uzun dönem KV mortalite) konumlandırılmalıdır.
3. **Adım 2'ye Geçmeden Önce Gerekli Eylem:** Öneride geçen PDF dosyasının veya üç metriğin tam matematiksel denklemlerinin çalışma dizinine eklenmesi hâlinde, denklem düzeyinde nihai örtüşme kontrolü yapılarak Python prototip ve IAAFT/blok-karıştırma surrogate test boru hattına geçilebilir.

---

## 8. Doğrulanmış Kaynakça ve Makale URL Listesi

Bu raporda kullanılan tüm bibliyografik kayıtlar, OpenAlex, Europe PMC ve arXiv indekslerinden yerel `literature/raw/` ve `literature/summary_index.json` kayıtlarına çekilerek doğrulanmıştır:

1. Amigó JM, Zambrano S, Sanjuán MAF. True and false forbidden patterns in deterministic and random dynamics. *Europhysics Letters (EPL)*. 2007. https://doi.org/10.1209/0295-5075/79/50001
2. Aru J, Aru J, Priesemann V, et al. Untangling cross-frequency coupling in neuroscience. *Current Opinion in Neurobiology*. 2014. https://doi.org/10.1016/j.conb.2014.08.002
3. Bandt C, Pompe B. Permutation Entropy: A Natural Complexity Measure for Time Series. *Physical Review Letters*. 2002. https://doi.org/10.1103/physrevlett.88.174102
4. Bashar SK, Ding EY, Walkey AJ, McManus DD, Chon KH. Atrial Fibrillation Prediction from Critically Ill Sepsis Patients. *Biosensors*. 2021. https://doi.org/10.3390/bios11080269
5. Bastos AM, Schoffelen JM. A Tutorial Review of Functional Connectivity Analysis Methods and Their Interpretational Pitfalls. *Frontiers in Systems Neuroscience*. 2016. https://doi.org/10.3389/fnsys.2015.00175
6. Bian C, Chang Q, Ma QDY, Shen Q. Modified permutation-entropy analysis of heartbeat dynamics. *Physical Review E*. 2012. https://doi.org/10.1103/physreve.85.021906
7. Chen M, Wu S, Chen T, Wang C, Liu G. Information-Based Similarity of Ordinal Pattern Sequences as a Novel Descriptor in Obstructive Sleep Apnea Screening Based on Wearable Photoplethysmography Bracelets. *Biosensors*. 2022. https://doi.org/10.3390/bios12121089
8. Dai Q, Ren W, Zhang J, Jin N. Identifying Flow Pattern of Horizontal Oil-Water Two-Phase Flow Based on Multiscale Ordinal Transition Entropy. *IEEE Sensors Journal*. 2024. https://doi.org/10.1109/jsen.2024.3509976
9. Dean DA, Goldberger AL, Mueller R, et al. Scaling Up Scientific Discovery in Sleep Medicine: The National Sleep Research Resource. *SLEEP*. 2016. https://doi.org/10.5665/sleep.5774
10. Gami AS, Olson EJ, Shen WK, et al. Obstructive Sleep Apnea and the Risk of Sudden Cardiac Death. *Journal of the American College of Cardiology*. 2013. https://doi.org/10.1016/j.jacc.2013.04.080
11. Gottlieb DJ, Yenokyan G, Newman AB, et al. Prospective Study of Obstructive Sleep Apnea and Incident Coronary Heart Disease and Heart Failure. *Circulation*. 2010. https://doi.org/10.1161/circulationaha.109.901801
12. Gravitis AC, Wennberg R, Carlen PL, et al. Cardiorespiratory cross-frequency coupling biomarker for sudden unexpected death in epilepsy. *Epilepsia*. 2026. https://doi.org/10.1002/epi.70057
13. Guzik P, Piskorski J, Krauze T, Wykrętowicz A, Wysocki H. Heart rate asymmetry by Poincaré plots of RR intervals. *Biomedizinische Technik/Biomedical Engineering*. 2006. https://doi.org/10.1515/bmt.2006.054
14. Henriques TS, Mariani S, Burykin A, et al. Multiscale Poincaré plots for visualizing the structure of heartbeat time series. *BMC Medical Informatics and Decision Making*. 2015. https://doi.org/10.1186/s12911-016-0252-0
15. Karmakar CK, Khandoker AH, Gubbi J, Palaniswami MS. Complex Correlation Measure: a novel descriptor for Poincaré plot. *BioMedical Engineering OnLine*. 2009. https://doi.org/10.1186/1475-925x-8-17
16. Karmakar CK, Khandoker AH, Gubbi J, Palaniswami MS. Defining asymmetry in heart rate variability signals using a Poincaré plot. *Physiological Measurement*. 2009. https://doi.org/10.1088/0967-3334/30/11/007
17. Karmakar CK, Khandoker AH, Voss A, Palaniswami MS. Sensitivity of temporal heart rate variability in Poincaré plot to changes in parasympathetic nervous system activity. *BioMedical Engineering OnLine*. 2011. https://doi.org/10.1186/1475-925x-10-17
18. Keller K, Unakafov AM, Unakafova VA. Ordinal Patterns, Entropy, and EEG. *Entropy*. 2014. https://doi.org/10.3390/e16126212
19. Kim YC, Powers EJ. Digital Bispectral Analysis and Its Applications to Nonlinear Wave Interactions. *IEEE Transactions on Plasma Science*. 1979. https://doi.org/10.1109/tps.1979.4317207
20. Kralemann B, Frühwirth M, Pikovsky AS, et al. In vivo cardiac phase response curve elucidates human respiratory heart rate variability. *Nature Communications*. 2013. https://doi.org/10.1038/ncomms3418
21. Kulp CW, Chobot JM, Freitas HR, Sprechini GD. Using ordinal partition transition networks to analyze ECG data. *Chaos*. 2016. https://doi.org/10.1063/1.4959537
22. Leyva I, Almendral JA, Letellier C, Sendiña-Nadal I. Local Predictors of Explosive Synchronization with Ordinal Methods. *Entropy*. 2025. https://doi.org/10.3390/e27020113
23. Lyu J, Yeh CH, Shi W, Penzel T. Dynamic brain-heart interaction in sleep characterized by variational phase-amplitude coupling framework. *Communications Biology*. 2025. https://doi.org/10.1038/s42003-025-08685-6
24. Manilo LA, Kholmatov DU. Recognition of Congestive Heart Failure Based on a Complex Correlation Measure of the Heart Rate Signal. *Pattern Recognition and Image Analysis*. 2022. https://doi.org/10.1134/s1054661822030233
25. Martínez JH, Herrera JL, Chávez M. Detection of time reversibility in time series by ordinal patterns analysis. *Chaos*. 2018. https://doi.org/10.1063/1.5055855
26. Martín-Montero A, Gutiérrez-Tobal GC, Gozal D, et al. Bispectral Analysis of Heart Rate Variability to Characterize and Help Diagnose Pediatric Sleep Apnea. *Entropy*. 2021. https://doi.org/10.3390/e23081016
27. McCullough M, Small M, Stemler T, Iu HHC. Time lagged ordinal partition networks for capturing dynamics of continuous dynamical systems. *Chaos*. 2015. https://doi.org/10.1063/1.4919075
28. McCullough M, Small M, Iu HHC, Stemler T. Multiscale ordinal network analysis of human cardiac dynamics. *Philosophical Transactions of the Royal Society A*. 2017. https://doi.org/10.1098/rsta.2016.0292
29. Niemi T, Kanniainen M, Nurmo M, et al. Detecting sleep apnea using non-linear measures of heart rate variability. *Respiratory Research*. 2026. https://doi.org/10.1186/s12931-026-03621-6
30. Niemi T, Huovinen M, Räsänen E. Beat-to-beat signatures of sleep apnea across cardiovascular diseases. *Journal of Electrocardiology*. 2026. https://doi.org/10.1016/j.jelectrocard.2026.154452
31. Parlitz U, Berg S, Luther S, et al. Classifying cardiac biosignals using ordinal pattern statistics and symbolic dynamics. *Computers in Biology and Medicine*. 2011. https://doi.org/10.1016/j.compbiomed.2011.03.017
32. Pessa AAB, Ribeiro HV. ordpy: A Python package for data analysis with permutation entropy and ordinal network methods. *Chaos*. 2021. https://doi.org/10.1063/5.0049901
33. Piskorski J, Guzik P. Geometry of the Poincaré plot of RR intervals and its asymmetry in healthy adults. *Physiological Measurement*. 2007. https://doi.org/10.1088/0967-3334/28/3/005
34. Piskorski J, Guzik P. Asymmetric properties of long-term and total heart rate variability. *Medical & Biological Engineering & Computing*. 2011. https://doi.org/10.1007/s11517-011-0834-z
35. Piskorski J, Guzik P. The structure of heart rate asymmetry: deceleration and acceleration runs. *Physiological Measurement*. 2011. https://doi.org/10.1088/0967-3334/32/8/002
36. Porta A, D'Addio G, Bassani T, Maestri R, Pinna GD. Assessment of cardiovascular regulation through irreversibility analysis of heart period variability: a 24 hours Holter study in healthy and chronic heart failure populations. *Philosophical Transactions of the Royal Society A*. 2009. https://doi.org/10.1098/rsta.2008.0265
37. Qin H, Vaquerizo-Villar F, Kantelhardt JW, et al. Altered heart rate variability is associated with all-cause mortality in patients with co-morbid insomnia and obstructive sleep apnea. *SLEEP*. 2026. https://doi.org/10.1093/sleep/zsag150
38. Ruan Y, Donner RV, Guan S, Zou Y. Ordinal partition transition network based complexity measures for inferring coupling direction and delay from time series. *Chaos*. 2019. https://doi.org/10.1063/1.5086527
39. Sargent K, Martinez EL, Reed AC, et al. Oscillatory Coupling Between Neural and Cardiac Rhythms. *Psychological Science*. 2024. https://doi.org/10.1177/09567976241235932
40. Shaffer F, McCraty R, Zerr CL. A healthy heart is not a metronome: an integrative review of the heart's anatomy and heart rate variability. *Frontiers in Psychology*. 2014. https://doi.org/10.3389/fpsyg.2014.01040
41. Shahrbabaki SS, Linz D, Redline S, Stone K, Ensrud K, Baumert M. Sleep Arousal-Related Ventricular Repolarization Lability Is Associated With Cardiovascular Mortality in Older Community-Dwelling Men. *Chest*. 2023. https://doi.org/10.1016/j.chest.2022.09.043
42. Shiogai Y, Stefanovska A, McClintock PVE. Nonlinear dynamics of cardiovascular ageing. *Physics Reports*. 2009. https://doi.org/10.1016/j.physrep.2009.12.003
43. Skinner DJ, Dunkel J. Estimating Entropy Production from Waiting Time Distributions. *Physical Review Letters*. 2021. https://doi.org/10.1103/physrevlett.127.198101
44. Tao P, Yeh CH, Li W, Xu K, Shi W. Exploring Cardiopulmonary Interactions: A Novel Phase-Amplitude Coupling Method. *IEEE EMBC*. 2024. https://doi.org/10.1109/embc53108.2024.10782259
45. Višňovcová Z, Mestanik M, Javorka M, et al. Complexity and time asymmetry of heart rate variability are altered in acute mental stress. *Physiological Measurement*. 2014. https://doi.org/10.1088/0967-3334/35/7/1319
46. Yan C, Li P, Ji L, Yao L, Karmakar C, Liu C. Area asymmetry of heart rate variability signal. *BioMedical Engineering OnLine*. 2017. https://doi.org/10.1186/s12938-017-0402-3
47. Yao W, Yao W, Wang J. Equal heartbeat intervals and their effects on the nonlinearity of permutation-based time irreversibility in heart rate. *Physics Letters A*. 2019 (ön baskı: https://arxiv.org/abs/1901.08594). https://doi.org/10.1016/j.physleta.2019.03.002
48. Young A, Schooler JW. Resting-state and task-evoked phase-amplitude coupling between cardiac and neural rhythms is sensitive to anxiety severity. *bioRxiv*. 2026. https://doi.org/10.64898/2026.08.06.743330
49. Zanin M, Rodríguez-González A, Menasalvas E, Papo D. Assessing Time Series Reversibility through Permutation Patterns. *Entropy*. 2018. https://doi.org/10.3390/e20090665
50. Zanin M, Papo D. Algorithmic Approaches for Assessing Irreversibility in Time Series: Review and Comparison. *Entropy*. 2021. https://doi.org/10.3390/e23111474
51. Zhang JY, Zhou J, Tang M, Guo H, Small MP, Zou Y. Constructing ordinal partition transition networks from multivariate time series. *Scientific Reports*. 2017. https://doi.org/10.1038/s41598-017-08245-x
