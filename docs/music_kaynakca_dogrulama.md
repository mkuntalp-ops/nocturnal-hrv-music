# MUSIC raporu — kaynakça doğrulaması

**Tarih:** 25 Kasım 2026
**Yöntem:**
- DOI'ler Crossref API'si üzerinden çözüldü; başlık, ilk yazar, yıl ve dergi karşılaştırıldı.
- PhysioNet veri seti DOI'si DataCite'ta çözüldü (HTTP 200).
- PubMed kayıtları PubMed aracıyla okundu (özetler dahil).
- scite abonelik gerektirdiği için kullanılamadı. Bu yüzden geri çekilme (retraction) ve yağmacı dergi kontrolü **yapılmadı**.

**Kapsam:** Bu kontrol kaynakların var olduğunu ve künyelerinin doğru olduğunu gösterir. Rapordaki her iddianın tam metinle desteklendiği ayrıca kontrol edilmedi. İstisna, aşağıda "Desteklediği ifade" sütununda özetinden okunan bilgiler.

## 1. Veri seti ve MUSIC çalışması

| Kaynak | DOI | Doğrulama | Desteklediği ifade |
|---|---|---|---|
| MUSIC veri seti v1.0.1, PhysioNet | [10.13026/z3m7-rf58](https://doi.org/10.13026/z3m7-rf58) | DataCite'ta çözüldü | Veri kaynağı; ODbL lisansı; kayıt dönemi Nisan 2003 – Aralık 2004, takip Kasım 2008'e kadar (proje sayfası, 25 Kasım 2026) |
| Goldberger AL ve ark. PhysioBank, PhysioToolkit, and PhysioNet. *Circulation* 2000 | [10.1161/01.CIR.101.23.e215](https://doi.org/10.1161/01.CIR.101.23.e215) | Crossref | PhysioNet'in standart kaynağı |
| Vázquez R ve ark. The MUSIC Risk score. *Eur Heart J* 2009;30(9):1088–96 | [10.1093/eurheartj/ehp032](https://doi.org/10.1093/eurheartj/ehp032) | Crossref | MUSIC kohortunun klinik tanımı |
| Martín-Yebra A ve ark. The MUSIC Database: Sudden Cardiac Death in Heart Failure Patients. *Computing in Cardiology* 2024 | [10.22489/CinC.2024.355](https://doi.org/10.22489/CinC.2024.355) | Crossref | Veri tabanının tanıtımı |
| Cygankiewicz I ve ark. Heart rate turbulence predicts all-cause mortality and sudden death in congestive heart failure patients. *Heart Rhythm* 2008;5(8):1095–102 (PMID 18675217) | [10.1016/j.hrthm.2008.04.017](https://doi.org/10.1016/j.hrthm.2008.04.017) | PubMed (özet okundu) | MUSIC'te sinüs ritmindeki 651 hasta; medyan takip 44 ay; 129 ölüm (HRT analiz edilebilen 607 hastada). Kalp hızı türbülansının bağımsız prognostik değeri |
| Ramírez J ve ark. Sudden cardiac death and pump failure death prediction in chronic heart failure by combining ECG and clinical markers. *PLoS One* 2017;12(10):e0186152 (PMID 29020031) | [10.1371/journal.pone.0186152](https://doi.org/10.1371/journal.pone.0186152) | PubMed (özet okundu) | MUSIC'te EKG belirteçlerinin klinik modele ek değeri (597 hasta) |

## 2. MUSIC'te daha önceki HRV çalışmaları (makalede karşılaştırılmalı)

| Kaynak | DOI | Doğrulama | Özet bilgisi |
|---|---|---|---|
| Voss A ve ark. Segmented Symbolic Dynamics for Risk Stratification in Patients with Ischemic Heart Failure. *Cardiovasc Eng Technol* 2010;1:290–8 | [10.1007/s13239-010-0025-3](https://doi.org/10.1007/s13239-010-0025-3) | Crossref (PubMed'de yok) | Okunmadı |
| Voss A ve ark. Short-term vs. long-term heart rate variability in ischemic cardiomyopathy risk stratification. *Front Physiol* 2013;4:364 (PMID 24379785) | [10.3389/fphys.2013.00364](https://doi.org/10.3389/fphys.2013.00364) | PubMed (özet okundu) | İskemik KY'li 256 hasta (35 yüksek risk). Doğrusal olmayan HRV indeksleri tek değişkenli analizde riski ayırt etti; klinik ve doğrusal olmayan indekslerden oluşan setlerle AUC %80–84 (ayırma analizi, sağkalım modeli değil). Bu çalışma birincil kaynakta 363 değil 364 numaralı makale |

## 3. Yöntem kaynakları

| Kaynak | DOI | Doğrulama |
|---|---|---|
| Harrell FE ve ark. Evaluating the Yield of Medical Tests. *JAMA* 1982 | [10.1001/jama.1982.03320430047030](https://doi.org/10.1001/jama.1982.03320430047030) | Crossref |
| Verweij PJM, van Houwelingen HC. Cross-validation in survival analysis. *Stat Med* 1993 | [10.1002/sim.4780122407](https://doi.org/10.1002/sim.4780122407) | Crossref |

## 4. OTIA'nın önceki çalışmaları ve tersinmezlik indeksleri

| Kaynak | DOI | Doğrulama |
|---|---|---|
| Martínez JH ve ark. Detection of time reversibility in time series by ordinal patterns analysis (TiROP). *Chaos* 2018 | [10.1063/1.5055855](https://doi.org/10.1063/1.5055855) | Crossref |
| Zanin M ve ark. Assessing Time Series Reversibility through Permutation Patterns. *Entropy* 2018 | [10.3390/e20090665](https://doi.org/10.3390/e20090665) | Crossref |
| Zanin M, Papo D. Algorithmic Approaches for Assessing Irreversibility in Time Series: Review and Comparison. *Entropy* 2021 | [10.3390/e23111474](https://doi.org/10.3390/e23111474) | Crossref |
| Bian C ve ark. Modified permutation-entropy analysis of heartbeat dynamics. *Phys Rev E* 2012 | [10.1103/physreve.85.021906](https://doi.org/10.1103/physreve.85.021906) | Crossref |
| Yao W ve ark. Equal heartbeat intervals and their effects on the nonlinearity of permutation-based time irreversibility in heart rate. *Phys Lett A* 2019 | [10.1016/j.physleta.2019.03.002](https://doi.org/10.1016/j.physleta.2019.03.002) | Crossref |
| Porta A ve ark. Assessment of cardiovascular regulation through irreversibility analysis of heart period variability: a 24 hours Holter study in healthy and chronic heart failure populations. *Phil Trans R Soc A* 2009 | [10.1098/rsta.2008.0265](https://doi.org/10.1098/rsta.2008.0265) | Crossref |
| Guzik P ve ark. Heart rate asymmetry by Poincaré plots of RR intervals. *Biomed Tech* 2006 | [10.1515/bmt.2006.054](https://doi.org/10.1515/bmt.2006.054) | Crossref |
| Parlitz U ve ark. Classifying cardiac biosignals using ordinal pattern statistics and symbolic dynamics. *Comput Biol Med* | [10.1016/j.compbiomed.2011.03.017](https://doi.org/10.1016/j.compbiomed.2011.03.017) | Crossref: yıl **2012** (proje belgelerinde 2011 yazıyor; büyük olasılıkla çevrimiçi yayın yılı). Kaynakçada 2012 kullanılmalı |
| McCullough M ve ark. Time lagged ordinal partition networks. *Chaos* 2015 | [10.1063/1.4919075](https://doi.org/10.1063/1.4919075) | Crossref |
| Pessa AAB, Ribeiro HV. ordpy. *Chaos* 2021 | [10.1063/5.0049901](https://doi.org/10.1063/5.0049901) | Crossref |

## 4b. M1 karşılaştırıcı metrikleri ve ek yöntem kaynakları (27 Kasım 2026'da doğrulandı)

| Kaynak | DOI | Doğrulama | Desteklediği ifade |
|---|---|---|---|
| Bauer A ve ark. Deceleration capacity of heart rate as a predictor of mortality after myocardial infarction: cohort study. *Lancet* 2006;367(9523):1674–81 | [10.1016/S0140-6736(06)68735-7](https://doi.org/10.1016/S0140-6736(06)68735-7) | PubMed / Crossref | Yavaşlama kapasitesi (DC) tanımı (%5 çapa filtresi; koddaki %25 uyarlaması metinde belirtildi) |
| Dubnov S. Generalization of spectral flatness measure for non-Gaussian linear processes. *IEEE Signal Process Lett* 2004;11(8):698–701 | [10.1109/LSP.2004.831663](https://doi.org/10.1109/LSP.2004.831663) | IEEE / Crossref | Wiener spektral düzlük (geometrik / aritmetik PSD ortalaması) |
| Karmakar CK ve ark. Complex Correlation Measure: a novel descriptor for Poincaré plot. *BioMed Eng OnLine* 2009;8:17 | [10.1186/1475-925X-8-17](https://doi.org/10.1186/1475-925X-8-17) | PubMed / Crossref | Karmaşık korelasyon ölçütü (CCM) |
| Peng CK ve ark. Quantification of scaling exponents and crossover phenomena in nonstationary heartbeat time series. *Chaos* 1995;5(1):82–7 | [10.1063/1.166141](https://doi.org/10.1063/1.166141) | PubMed / AIP | DFA kısa dönem ölçekleme üssü ($\alpha_1$) |
| Richman JS, Moorman JR. Physiological time-series analysis using approximate entropy and sample entropy. *Am J Physiol Heart Circ Physiol* 2000;278(6):H2039–49 | [10.1152/ajpheart.2000.278.6.H2039](https://doi.org/10.1152/ajpheart.2000.278.6.H2039) | PubMed | Örneklem entropisi (SampEn) |
| Shao S ve ark. Obstructive sleep apnea recognition based on multi-bands spectral entropy analysis of short-time heart rate variability. *Entropy* 2019;21(8):812 | [10.3390/e21080812](https://doi.org/10.3390/e21080812) | PubMed / MDPI | Alt-bant spektral şekil/entropi taban öncülü (`sf_lf`) |

## 5. Doğrulanmayanlar

- `docs/metodolojik_duzeltmeler_raporu.md` §9'daki iki kaynak (Martynenko ve ark. 2022, Wessel ve ark. 2000) yalnızca SBF'nin dışlanma gerekçesiyle ilgili. MUSIC raporunda atıf olarak kullanılmıyor. Doğrulanmadılar.
- `docs/references.bib` dosyasındaki (toplam 51 kayıt) yukarıda listelenmeyen kayıtlar bu kontrolün kapsamı dışında kaldı. Bu kayıtlar sistematik yenilik taramasından geliyor.
- Geri çekilme ve yağmacı dergi kontrolü yapılmadı (scite yok).

## 6. Makaledeki 26 kaynak: kimlik, durum, iddia (28 Kasım 2026)

Makale v0.6 kaynakçasındaki 26 kaydın (G27'de McCullough 2015 eklendi; önceki 25 kayıt) her biri metinde en az bir kez atıf alıyor ve metindeki her atıfın kaynakçada karşılığı var (atıflar betikle çıkarıldı). Collins 2024, Schreiber 1996, Shrout 1979 ve Uno 2011 bu belgede daha önce yoktu; 28 Kasım 2026'da Crossref'te çözüldü (başlık, ilk yazar, dergi, yıl, cilt ve sayfa eşleşti). "Dayanak" sütunu, iddianın neye karşı kontrol edildiğini söyler (28 Kasım 2026 güncellemesi): tam metin (PubMed Central), özet (PubMed ya da Crossref) ya da yalnız künye. Açık erişimli tam metinler okundu; araştırmacının sağladığı PDF'ler (Bauer, Dubnov, Schreiber, Shrout, Guzik 2023, Yao 2019 yayıncı PDF'i; ilk gelen Yao dosyası farklı bir makaleydi) 28 Kasım'da okundu. Guzik 2006 dışında her kaynağın iddiası tam metin ya da özetle kontrol edildi. Geri çekilme ve düzeltme bildirimleri Crossref API'siyle (Retraction Watch verisi dahil) 25 DOI için sorgulandı: geri çekilme yok; TRIPOD+AI'de yalnız yazar kurumlarını düzelten bir düzeltme var.

| # | Kaynak | DOI | Künye durumu | Makalede | Bağlanan iddia | Dayanak | Geri çekilme / düzeltme (Crossref, 28 Kasım 2026) |
|---|---|---|---|---|---|---|---|
| 1 | Bauer 2006 | 10.1016/S0140-6736(06)68735-7 | Crossref/PubMed (§4b) | §2.5 | DC tanımı; koddaki %25 eşiği Bauer'in %5 filtresinden uyarlama | Tam metin (yayıncı PDF'i, s. 1675, Şekil 1, 28 Kasım): önceki aralıktan uzun RR çapa; artefakt için >%5 uzamalar dışlanıyor; DC = [X(0)+X(1)−X(−1)−X(−2)]/4. Metindeki tanım ve '%5'ten uyarlama' ifadesi doğru | Yok |
| 2 | Bian 2012 | 10.1103/physreve.85.021906 | Crossref (§4) | §1 | Eşit RR (bağ) permütasyon tabanlı ölçümleri yanlılaştırabilir | Özet (PubMed 22463243): eşit değerlerin permütasyon **entropisinde** ele alınışı; G25'te atıf entropiyle sınırlandı | Yok |
| 3 | Collins 2024 | 10.1136/bmj-2023-078378 | Crossref (28 Kasım 2026) | §2.1 | Raporlama TRIPOD+AI'ye göre | Kontrol listesi kaynağı PMC11019967 Tablo 2 (25 Kasım); düzeltme bmj.q902 yalnız yazar kurumları (PMC11025451, okundu) | Düzeltme: bmj.q902 (yalnız yazar kurumları) |
| 4 | Cygankiewicz 2008 | 10.1016/j.hrthm.2008.04.017 | PubMed, özet okundu (§1) | §1, §2.4, §4.3 | MUSIC sinüs ritminde HRT tüm nedenli ölümü öngördü; 2008'de medyan takip 44 ay; HRT bu çalışmada yok | Özet (PubMed 18675217): 651 sinüs ritmi hastası; HRT tüm nedenli ölümle bağımsız ilişkili; medyan takip 44 ay | Yok |
| 5 | Dubnov 2004 | 10.1109/LSP.2004.831663 | IEEE/Crossref (§4b) | §2.5 | Wiener spektral düzlük tanımı | Tam metin (yazar el yazması sürümü, denklem 10, 28 Kasım): SFM = geometrik / aritmetik spektral ortalama. 'Wiener' adı makalede geçmiyor (yaygın ad); tanım doğru | Yok |
| 6 | Goldberger 2000 | 10.1161/01.CIR.101.23.e215 | Crossref (§1) | §1, §2.1, Veri erişimi | PhysioNet'in standart kaynağı; geliştirme veritabanlarının dağıtımı (lisans: PhysioNet proje sayfaları, 27 Kasım 2026) | Standart atıf; lisans PhysioNet proje sayfalarından (27 Kasım) | Yok |
| 7 | Guzik 2006 | 10.1515/bmt.2006.054 | Crossref (§4) | §1, §2.5 | Guzik asimetri indeksi | 2006 tam metni yok. İkincil destek: Guzik ve ark. 2023, J Med Sci 92(4), doi:10.20883/medical.e941 (tam metin okundu): HRA'yı Guzik 2006'ya atfediyor; C1d'yi yavaşlamaların kısa dönem HRV'ye katkısı olarak tanımlıyor (bizim Guzik indeksi formülümüze denk). Birincil tanım 2006 metniyle doğrulanmadı | Yok |
| 8 | Harrell 1982 | 10.1001/jama.1982.03320430047030 | Crossref (§3) | §2.7 | Harrell C | Yalnız künye; Harrell C'nin standart kaynağı | Yok |
| 9 | Karmakar 2009 | 10.1186/1475-925X-8-17 | Crossref/PubMed (§4b) | §2.5 | CCM | Özet (PubMed 19674482): CCM tanımı | Yok |
| 10 | Martínez 2018 | 10.1063/1.5055855 | Crossref (§4) | §1 | Sıralı örüntü tersinmezliği (TiROP); OTIA bunun artımsal bir uyarlaması | Özet (Crossref): TiROP, sıralı örüntüler ve Jensen–Shannon ıraksaması | Yok |
| 11 | Martín-Yebra 2024 | 10.22489/CinC.2024.355 | Crossref (§1) | §2.1 | MUSIC veritabanının tanıtımı; takip Kasım 2008'e kadar | Yalnız künye (özet yok); takip tarihi MUSIC veri seti sayfasıyla destekleniyor | Yok |
| 12 | McCullough 2015 | 10.1063/1.4919075 | Crossref (28 Kasım 2026; Chaos 25:053101) | §1 | Ardışık sıralı örüntüler arasındaki geçişler (sıralı bölüntü geçiş ağları, Markov zinciri gösterimi); OTIA'nın geçiş bileşeninin öncülü (G27'de eklendi) | Özet (Crossref): örüntüler düğüm, ardışıklık kenar, Markov zinciri gösterimi | Yok |
| 13 | MUSIC veri seti v1.0.1 | 10.13026/z3m7-rf58 | DataCite (§1) | §2.1, Veri erişimi | Veri kaynağı; ODbL; kayıt ve takip dönemleri | Proje sayfası (25 Kasım); DataCite kaydı 28 Kasım'da çözüldü | DataCite kaydı (Crossref dışı); bildirim yok |
| 14 | Peng 1995 | 10.1063/1.166141 | PubMed/AIP (§4b) | §2.5 | DFA α1 | Özet (PubMed 11538314): DFA ve kısa/uzun ölçekleme üsleri; 4–16 atım aralığı özette yok | Yok |
| 15 | Porta 2009 | 10.1098/rsta.2008.0265 | Crossref (§4) | §1, §2.5 | Porta asimetri indeksi | Tam metin (PMC2635499, okundu): N% = negatif değişimlerin oranı, iki boyutlu tersinmezlik indeksi | Yok |
| 16 | Richman 2000 | 10.1152/ajpheart.2000.278.6.H2039 | PubMed (§4b) | §2.5 | SampEn | Özet (PubMed 10843903): SampEn tanımı; m ve r değerleri özette yok | Yok |
| 17 | Schreiber 1996 | 10.1103/PhysRevLett.77.635 | Crossref (28 Kasım 2026) | §2.8 | IAAFT vekil verisi | Tam metin (arXiv chao-dyn/9909041, PRL 77:635'in ön baskısı, 28 Kasım): güç spektrumu ve değer dağılımını koruyan yinelemeli (IAAFT) algoritma | Yok |
| 18 | Shao 2019 | 10.3390/e21080812 | PubMed/MDPI (§4b) | §2.5 | İlgili alt-bant spektral entropi HRV öznitelikleri (G25'te ifade daraltıldı; Wiener düzlüğünü doğrudan desteklemez) | Özet (PubMed 33267526): alt-bant spektral entropi; daraltılmış G25 ifadesiyle uyumlu | Yok |
| 19 | Shrout 1979 | 10.1037/0033-2909.86.2.420 | Crossref (28 Kasım 2026) | §2.8 | ICC(2,1) | Tam metin (yayıncı PDF'i, 28 Kasım): ICC(2,1), Durum 2 (iki yönlü rastgele etkiler); formül ve tanım metindeki kullanımla uyumlu | Yok |
| 20 | Uno 2011 | 10.1002/sim.4154 | Crossref (28 Kasım 2026), özet okundu | §2.7 | Sansürden bağımsız (sansür ağırlıklı) C istatistiği | Tam metin (PMC3079915, okundu): (2.4) kestiricisi, Kaplan–Meier sansür ağırlıkları G⁻², τ ile kesme; koddaki `uno_c` aynı biçimde | Yok |
| 21 | Vázquez 2009 | 10.1093/eurheartj/ehp032 | Crossref (§1) | §2.1, §2.6, §4.3 | MUSIC kohort tanımı; MUSIC Risk Skoru aynı kohortta türetildi ve Holter aritmi değişkenleri içerir | Özet (PubMed 19240065): 992 hasta, aynı kohortta türetilmiş skor, NSVT ve sık VES değişkenleri; medyan takip **44 ay** (§2.4 buna göre düzeltildi) | Yok |
| 22 | Verweij 1993 | 10.1002/sim.4780122407 | Crossref (§3) | §2.7 | Çapraz doğrulanmış kısmi olabilirlik | Özet (Crossref): biri-dışarıda çapraz doğrulanmış kısmi olabilirlik | Yok |
| 23 | Voss 2013 | 10.3389/fphys.2013.00364 | PubMed, özet okundu (§2) | §1 | İskemik KY'de doğrusal olmayan HRV yüksek riskli hastaları ayırt etti | Tam metin (PMC3862074; özet, hasta ve bulgular bölümleri okundu): MUSIC2'de 256 iskemik KY hastası; doğrusal olmayan HRV düşük/yüksek riski ayırt etti | Yok |
| 24 | Yao 2019 | 10.1016/j.physleta.2019.03.002 | Crossref (§4) | §1 | Eşit RR aralıkları permütasyon tabanlı tersinmezliği etkiler | Tam metin (yayıncı PDF'i, Phys Lett A 383:1764–1771, 28 Kasım): kalp atımı serilerinde eşit aralıklar sık (KKY'de yaklaşık %20); eşitliklerin hesaba katılıp katılmaması permütasyon tabanlı tersinmezlik sonucunu değiştiriyor. §1'deki ifadeyi destekliyor (ilk sağlanan arXiv 1801.05421 dosyası farklı bir makaleydi) | Yok |
| 25 | Zanin 2018 | 10.3390/e20090665 | Crossref (§4) | §1 | Permütasyon örüntüleriyle tersinirlik | Özet (Crossref): permütasyon örüntüleriyle tersinmezlik | Yok |
| 26 | Zanin 2021 | 10.3390/e23111474 | Crossref (§4) | §1 | Tersinmezlik yöntemleri derlemesi | Özet (Crossref): tersinmezlik yöntemleri derlemesi | Yok |

## 7. Başlık denetimi, taslak v0.8 (28 Kasım 2026)

Dış bir denetim notu (araştırmacı tarafından paylaşıldı) Yao 2019 başlığının eksik olduğunu bildirdi. Bunun üzerine 26
kaynağın tamamı yeniden sorgulandı (Crossref API; MUSIC veri seti için DataCite API) ve her kaydın başlığı ile yılı
kaynakçadaki metinle karşılaştırıldı. 26 DOI'nin tamamı çözüldü ve yılların tamamı eşleşti. İki başlık eksikti:
Porta 2009 (alt başlık "a 24 hours Holter study in healthy and chronic heart failure populations" yoktu) ve Yao 2019
("in heart rate" yoktu); ikisi de v0.8'de ve yukarıdaki tabloda tamamlandı. Diğer üç fark (Richman 2000, Verweij 1993,
Uno 2011) yalnızca Crossref kaydındaki çift boşluk ve U+2010 tire karakterinden kaynaklanıyor. v0.7 kaynakçası ve
gönderim dosyaları değiştirilmedi; o sürümde bu iki başlık eksik.
