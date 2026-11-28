# SHHS (NSRR EDF + XML) ve MIMIC-III Matched Veri Erişimi ve Çalıştırma Kılavuzu

Bu kılavuz, `hrv-dynamics` boru hattının iki büyük klinik doğrulama kohortunda (**Sleep Heart Health Study — SHHS** ve **MIMIC-III Waveform Database Matched Subset**) doğrudan çalıştırılması için gereken veri kullanım anlaşması (DUA), yerel dizin düzeni, manifest CSV şemaları ve çalıştırma komutlarını özetler.

---

## 1. Veri Erişim Başvuruları ve DUA Adımları

### A. NSRR — Sleep Heart Health Study (SHHS) / MrOS / MESA Sleep
1. **Portal:** [sleepdata.org](https://sleepdata.org/) üzerinde kurumsal e-posta ile hesap oluşturun.
2. **DUA Başvurusu:** *Datasets → SHHS* sayfasından çevrimiçi *Data Access & Use Agreement* formunu (kısa proje özeti ve IRB/etik kurul muafiyet durumu ile) onaylayın. (Alternatif ek NSRR kohortları: **MrOS** ~2.911 yaşlı erkek, **MESA Sleep** ~2.237 çok etnisiteli yetişkin.)
3. **İndirme Aracı (`nsrr` Ruby/CLI veya doğrudan HTTP):**
   * Onay sonrası token ile EDF polisomnografi kayıtlarını (`shhs1/*.edf`, EKG kanalı tipik olarak **125 Hz** `ECG`), Profusion/Compumedics uyku evresi XML dosyalarını (`shhs1/*-nsrr.xml`) ve harmonizasyon klinik/sağkalım tablolarını (`shhs1-dataset-*.csv`, `shhs-cvd-summary-dataset-*.csv`) yerel güvenli diske indirin.
4. **Önerilen Birincil Sonlanım ve Değişkenler:**
   * **Olay (`outcome`):** Uzun dönem kardiyovasküler mortalite veya tüm nedenlere bağlı mortalite / MACE (`0` sansürlü, `1` olay).
   * **Süre (`time_to_event`):** Takip süresi (yıl veya gün; `censdate` / `cvd_death` / `vital_status`).
   * **Kovaryatlar:** Yaş, cinsiyet, BKİ (`bmi`), AHI, hipertansiyon, diyabet, beta-bloker kullanımı, sigara öyküsü.

### B. PhysioNet — MIMIC-III Waveform Database Matched Subset (`mimic3wdb/matched`)
1. **CITI Eğitimi ve Yetkilendirme:** [physionet.org](https://physionet.org/) hesabı açın ve MIMIC-III Clinical Database (`mimiciii` v1.4) ile `mimic3wdb/matched` erişimi için gerekli CITI *Data or Specimens Only Research* sertifikasını tamamlayıp PhysioNet DUA'sını onaylayın.
2. **Eşleştirme:**
   * `mimic3wdb/matched` **10.282 yoğun bakım hastası / 22.317 sürekli kayıt** (tipik **125 Hz** çoklu fizyolojik dalga formu) içerir ve hasta kimlikleri (`pXXXXXX`, `SUBJECT_ID`) doğrudan `mimiciii` klinik tablolarıyla (`PATIENTS`, `ADMISSIONS`, `ICUSTAYS`, `HOSPITAL_EXPIRE_FLAG`) eşleşir.
   * **Uyarı:** `mimic4wdb` v0.1.0 yalnızca 198 hasta içermektedir; `mimic-iv-ecg` ise 10 saniyelik kesitlerden oluştuğu için LF–HF faz-genlik bağlaşımı ve 15 dk akış curl analizi için uygun değildir.
3. **Senkronize İndirme:** Yetkili PhysioNet kimliğinizle (`~/.netrc` veya `wget --user ...`) yalnızca EKG lead'i içeren WFDB `.hea` ve `.dat` segmentlerini (veya `wfdb` Python üzerinden ilk 6–24 saatlik yoğun bakım penceresini) çalışma dışındaki güvenli bir dizine çekin.

---

## 2. Manifest CSV Şemaları

### A. SHHS EDF + XML Manifesti (`shhs_manifest.csv`)
Zorunlu sütunlar (`subject_id`, `edf_path`), önerilen sütunlar (`xml_path`, `ecg_channel`, `outcome`, `time_to_event`, kovaryatlar):

```csv
subject_id,edf_path,xml_path,ecg_channel,outcome,time_to_event,age,bmi,sex,beta_blocker
200001,/secure/data/shhs/edfs/shhs1-200001.edf,/secure/data/shhs/xml/shhs1-200001-nsrr.xml,ECG,0,11.4,62,26.8,M,0
200002,/secure/data/shhs/edfs/shhs1-200002.edf,/secure/data/shhs/xml/shhs1-200002-nsrr.xml,ECG,1,4.2,69,30.1,F,1
```

* Notlar:
  * `xml_path` hem Compumedics/Profusion `<ScoredEvents>` hem de 30 sn epoch `<SleepStages><SleepStage>` formatlarını destekler.
  * `--stages N2,N3` varsayılan olarak en az `%80` N2/N3 saflığındaki 15 dk pencereleri seçer; uyku evresi XML'i yoksa veya saflık eşiğine ulaşan pencere çıkmazsa otomatik olarak durağan yavaş kalp hızı (*quiescent*) yedek seçimine geçer (`selection_mode` kolonu bunu kaydeder).
  * 125 Hz EKG kanallarında varsayılan olarak 3-noktalı **parabolik alt-örneklem R-tepe enterpolasyonu** açıktır (0.40 ms doğruluk, %0 eşit RR).

### B. MIMIC-III Matched WFDB Manifesti (`mimic3_manifest.csv`)
Zorunlu sütunlar (`subject_id`, `record_prefix`), önerilen sütunlar (`annotator`, `ecg_channel`, `outcome`, kovaryatlar):

```csv
subject_id,record_prefix,ecg_channel,outcome,age,sapsii
p000020,/secure/data/mimic3wdb/p00/p000020/p000020-2183-04-28-17-47,II,0,67,32
p000033,/secure/data/mimic3wdb/p00/p000033/p000033-2116-12-23-12-40,II,1,74,48
```

* Notlar:
  * Ham WFDB dalga formundan parabolik R-tepe çıkarımı için `annotator` sütunu eklemeyin veya boş bırakın.
  * `--max-hours 24` ile yoğun bakım kabulünün ilk 24 saati alınır; içinden en düşük sürüklenmeli, en durağan 3 pencere (`select_quiescent_windows`) seçilir.

---

## 3. Çalıştırma Komutları

### Kurulumsuz Sentetik Duman Testleri (`--dry-run`, Yerel Dosya Bırakmaz)
```bash
.venv/bin/python scripts/run_shhs_cohort.py --dry-run
.venv/bin/python scripts/run_mimic3_cohort.py --dry-run
```

### Gerçek SHHS Kohortu
```bash
.venv/bin/python scripts/run_shhs_cohort.py \
  --manifest /secure/data/shhs/shhs_manifest.csv \
  --out-dir results/shhs_n2n3 \
  --stages N2,N3 \
  --outcome-col outcome \
  --time-col time_to_event \
  --covariates age,bmi,sex,beta_blocker
```

*(REM duyarlılık analizi için `--stages REM --out-dir results/shhs_rem` kullanın.)*

### Gerçek MIMIC-III Matched Kohortu
```bash
.venv/bin/python scripts/run_mimic3_cohort.py \
  --manifest /secure/data/mimic3wdb/mimic3_manifest.csv \
  --out-dir results/mimic3_24h \
  --max-hours 24 \
  --quiescent-top-k 3 \
  --outcome-col outcome \
  --covariates age,sapsii
```

Her iki komut da sabitlenmiş Adım 4 model hiyerarşisini (`M0_ClinLinear`, `M1_ClinLinNonlin`, `M2_ClinLinProposed = M0 + lhpac_z_shift, pfc_rms_multi, sf_lf`, `M3_FullCombined` ve `M2_Sensitivity_SBF_OTIA`) birey düzeyinde 5 katlı iç içe çapraz doğrulama, Sun–Xu DeLong testi, continuous NRI ve (SHHS için) Harrell C-indeksi ile raporlar.
