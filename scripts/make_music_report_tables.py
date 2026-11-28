"""Generate the Markdown tables of the MUSIC validation report from saved outputs (no manual transcription).

Inputs: results/music_*.csv, results/music_v3_*.csv, the two *_primary_assessment.json files and the
complete-case analysis tables (aggregated only; v2 and v3 must contain the same subjects). Output: docs/music_dogrulama_raporu_tablolar.md

Usage: python scripts/make_music_report_tables.py
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results"
OUT = ROOT / "docs" / "music_dogrulama_raporu_tablolar.md"
# The v3 complete-case table has the same 508 subjects as v2 and additionally carries otia_jsd.
ANALYSIS_TABLE = ROOT / "data" / "derived" / "music" / "analysis_v3" / "analysis_table.csv"
ANALYSIS_TABLE_V2 = ROOT / "data" / "derived" / "music" / "analysis" / "analysis_table.csv"
CMP_COLS = ["model", "compared_vs", "n", "n_events", "n_features", "c_index_pooled", "c_index_fold_mean",
            "c_index_fold_sd", "median_alpha", "delta_c", "delta_c_ci_low", "delta_c_ci_high"]


def md(df: pd.DataFrame, digits: int = 3) -> str:
    d = df.copy()
    for c in d.columns:
        if pd.api.types.is_float_dtype(d[c]):
            d[c] = d[c].map(lambda v: "" if pd.isna(v) else f"{v:.{digits}f}")
    head = "| " + " | ".join(map(str, d.columns)) + " |"
    sep = "|" + "|".join("---" for _ in d.columns) + "|"
    rows = ["| " + " | ".join("" if pd.isna(v) else str(v) for v in r) + " |" for r in d.itertuples(index=False)]
    return "\n".join([head, sep, *rows])


def _m3(path: Path, model: str = "M3_FullCombined") -> pd.Series:
    return pd.read_csv(path).set_index("model").loc[model]


def _num(v: float) -> str:
    a = abs(v)
    if a >= 100:
        return f"{v:.0f}"
    if a >= 1:
        return f"{v:.1f}"
    return f"{v:.3g}"


def baseline_table(a: pd.DataFrame) -> pd.DataFrame:
    """Aggregate baseline characteristics of the complete-case cohort, by all-cause death."""
    groups = {"tümü": a, "ölüm yok": a[a.event_death == 0], "ölüm": a[a.event_death == 1]}
    cont = {"age": "Yaş (yıl)", "lvef": "LVEF (%)", "log_creatinine": "Kreatinin (µmol/L)",
            "sodium": "Sodyum (mEq/L)", "log_ntprobnp": "NT-proBNP (ng/L)", "mean_rr": "Ortalama RR (ms)",
            "sdnn": "SDNN (ms)", "rmssd": "RMSSD (ms)", "pfc_rms_multi": "pfc_rms_multi", "otia_jsd": "otia_jsd",
            "time_days": "Takip (gün)"}
    binary = {"female": "Kadın", "nyha3": "NYHA III", "ischemic": "İskemik etiyoloji", "diabetes": "Diyabet",
              "beta_blocker": "Beta-bloker", "amiodarone": "Amiodaron"}
    rows = [{"değişken": "n", **{g: str(len(x)) for g, x in groups.items()}}]
    for c, lab in cont.items():
        if c not in a.columns:
            continue
        r = {"değişken": f"{lab}, medyan (Ç1–Ç3)"}
        for g, x in groups.items():
            v = np.exp(x[c]) if c.startswith("log_") else x[c]
            r[g] = f"{_num(v.median())} ({_num(v.quantile(.25))}–{_num(v.quantile(.75))})"
        rows.append(r)
    for c, lab in binary.items():
        r = {"değişken": f"{lab}, n (%)"}
        for g, x in groups.items():
            r[g] = f"{int(x[c].sum())} ({100 * x[c].mean():.1f})"
        rows.append(r)
    return pd.DataFrame(rows)


def main() -> None:
    v2 = lambda k: RES / f"music_{k}.csv"  # noqa: E731
    v3 = lambda k: RES / f"music_v3_{k}.csv"  # noqa: E731
    s2 = json.loads((RES / "music_primary_assessment.json").read_text())
    s3 = json.loads((RES / "music_v3_primary_assessment.json").read_text())
    flow2, flow3 = pd.read_csv(v2("flow")), pd.read_csv(v3("flow"))
    if not flow2.equals(flow3):
        raise RuntimeError("v2 and v3 flow tables differ; the report assumes one cohort")

    parts = ["# MUSIC doğrulama raporu — otomatik tablolar", "",
             "Bu dosya `scripts/make_music_report_tables.py` tarafından `results/music_*.csv`, "
             "`results/music_v3_*.csv`, iki `*_primary_assessment.json` dosyası ve v2 tam vaka analiz tablosundan "
             "üretilir; elle düzenlemeyin. Kişi düzeyinde veri içermez.", ""]
    parts += ["## T1. Uygunluk akışı (v2 ve v3 aynı)", "",
              "`n_events`: tüm nedenlere bağlı ölüm. Olay sayıları sonlanımlar birleştirildikten sonra hesaplandı; "
              "dışlama kararları sonlanım görülmeden verildi.", "", md(flow2), ""]
    oc = s2["outcomes"]
    cells = pd.DataFrame([{"hücre": k, "n": v} for k, v in oc["cause_cells"].items()])
    tx = oc["transplant_followup_days"]
    parts += ["## T2. Sonlanım hücreleri (≥ 2 pencereli 563 kişi) ve nakil takip süreleri", "", md(cells), "",
              f"- Tutarsız kayıt: {oc['n_inconsistent']}; sonlanımı eksik: {oc['n_outcome_missing']}; "
              f"0 gün düzeltmesi: {oc['n_time_zero_adjusted']}; boş `Exit` → hayatta: "
              f"{oc['n_exit_blank_read_as_survivor']}.",
              f"- Nakil (n = {tx['n']}): takip medyanı {tx['median']:.0f} gün (Ç1–Ç3 {tx['q1']:.0f}–{tx['q3']:.0f}; "
              f"en az {tx['min']:.0f}, en çok {tx['max']:.0f}).", ""]
    cc = s2["complete_case"]
    rule = s2["ntprobnp_rule"]
    parts += ["## T3. Eksik veri ve NT-proBNP kuralı", "",
              f"- NT-proBNP eksikliği (sonlanımsız 563 kişi): {100 * rule['ntprobnp_missing_frac']:.1f}% → "
              f"M0'a {'girdi' if rule['ntprobnp_in_m0'] else 'girmedi'} (eşik %10).",
              f"- Tam vaka: {cc['n_complete']} / {cc['n_before']} (kayıp {100 * cc['loss_frac']:.1f}%; "
              f"> %5 olduğu için çoklu imputasyon çalıştı).",
              "- Eksik değer sayıları: " + ", ".join(f"`{k}` {v}" for k, v in cc["missing_by_column"].items()) + ".", ""]
    a3 = pd.read_csv(ANALYSIS_TABLE, dtype={"subject_id": str})
    a2 = pd.read_csv(ANALYSIS_TABLE_V2, dtype={"subject_id": str})
    if set(a2.subject_id) != set(a3.subject_id):
        raise RuntimeError("v2 and v3 complete-case cohorts differ")
    parts += ["## T4. Tam vaka kohortunun temel özellikleri", "",
              "Kreatinin ve NT-proBNP modellerde log ölçekte; burada geri dönüştürülmüş medyanlar.", "",
              md(baseline_table(a3)), ""]
    lead = pd.read_csv(v2("lead_used"))
    parts += ["## T5. Kullanılan derivasyon (≥ 2 pencereli 563 kişi)", "", md(lead), ""]

    for tag, f, prop in (("T6", v2("primary"), "pfc_rms_multi (v2)"), ("T7", v3("primary"), "otia_jsd (v3)")):
        t = pd.read_csv(f)
        if "proposed" in t.columns:
            t = t.drop(columns="proposed")
        parts += [f"## {tag}. Model hiyerarşisi, tüm nedenlere bağlı ölüm — önerilen indeks: {prop}", "",
                  "C: Harrell; `c_index_pooled` katlar dışı doğrusal öngörücülerin birleştirilmesiyle, "
                  "`c_index_fold_mean` katların ortalaması. ΔC GA: 1.000 tekrarlı eşleştirilmiş bootstrap "
                  "(model yeniden fit belirsizliğini içermez).", "",
                  md(t[[c for c in CMP_COLS if c in t.columns]], 4), ""]

    rows = []
    def add(protocol, analysis, path, model="M3_FullCombined", kind="ΔC (M3 − M1)"):
        r = _m3(path, model)
        n = r.get("n", r.get("n_subjects"))
        rows.append({"protokol": protocol, "analiz": analysis, "karşılaştırma": kind, "n": int(n),
                     "olay": int(r["n_events"]), "ΔC": r["delta_c"], "GA alt": r["delta_c_ci_low"],
                     "GA üst": r["delta_c_ci_high"]})
    for p, f in (("v2 PFC", v2), ("v3 OTIA", v3)):
        add(p, "Birincil: tüm nedenlere bağlı ölüm", f("primary"))
        add(p, "Çoklu imputasyon (m = 20)", f("mi_pooled"))
        add(p, "Kardiyak ölüm", f("cardiac_main"))
        add(p, "D1: ölüm veya nakil", f("d1_death_or_tx"))
        add(p, "İndeks M0'a eklenince", f("primary"), model="M2_ClinLinProposed", kind="ΔC (M2 − M0)")
    add("v2 PFC", "Keşif: ani kardiyak ölüm", v2("exploratory_scd"))
    add("v2 PFC", "Keşif: pompa yetmezliği ölümü", v2("exploratory_pfd"))
    add("v2 PFC", "Duyarlılık: PFC + LH-PAC, M0'a eklenince", v2("primary"), model="M2_Sensitivity",
        kind="ΔC (M2_Sens − M0)")
    parts += ["## T8. Birincil ve destekleyici karşılaştırmaların özeti", "",
              "Birincil başarı ölçütü: %95 GA alt sınırı > 0; klinik eşik: ΔC ≥ 0,01. Kardiyak ölümde nedeni bilinmeyen "
              "ölüm olmadığı için S1 ve S2 ana analizle aynıdır. Çoklu imputasyon satırlarında n = 563 ve GA Rubin "
              "kurallarıyla birleştirilmiştir.", "", md(pd.DataFrame(rows), 4), ""]
    succ = pd.DataFrame([
        {"protokol": "v2 PFC", **s2["primary_all_cause_death_M3_vs_M1"]},
        {"protokol": "v3 OTIA", **s3["primary_all_cause_death_M3_OTIA_vs_M1"]},
    ])
    parts += ["## T9. Önceden belirlenmiş birincil ölçütün değerlendirmesi", "", md(succ, 4), ""]

    hcols = ["term", "n", "n_events", "hr", "hr_wald_low", "hr_wald_high", "hr_boot_low", "hr_boot_high",
             "ph_p", "converged", "n_boot_failed"]
    for tag, f, lab in (("T10", v2("hr_log_pfc"), "log(pfc_rms_multi)"), ("T11", v3("hr_log_otia"), "log(otia_jsd)")):
        h = pd.read_csv(f)
        parts += [f"## {tag}. Betimsel Cox modeli — {lab}, M0 ile düzeltilmiş", "",
                  "HR: sürekli değişkenlerde SD başına, ikili değişkenlerde birim başına. Bootstrap GA (2.000 tekrar) "
                  "yalnızca indeks terimi için. `ph_p`: Schoenfeld tanı testi.", "",
                  md(h[[c for c in hcols if c in h.columns]]), ""]

    sens_p = RES / "music_sens_alpha_models.csv"
    if sens_p.exists():
        sm = pd.read_csv(sens_p)
        sm = sm[sm["model"].isin(["M1_ClinLinNonlin", "M3_FullCombined"])]
        parts += ["## T12. Sonuç sonrası duyarlılık: genişletilmiş ceza ızgarası (tüm nedenlere bağlı ölüm)", "",
                  "Tanım: `docs/music_duyarlilik_ceza_izgarasi.md` (çalıştırmadan önce donduruldu). Asıl ızgara "
                  "0,01–100; genişletilmiş ızgara 0,01–10.000. `chosen_alphas`: her dış katta iç CVPL ile seçilen ceza. "
                  "`original` satırları kayıtlı sonuçları birebir yeniden üretti (fark 0).", "",
                  md(sm, 4), ""]
    cc_p = RES / "music_crosscheck.csv"
    if cc_p.exists():
        ck = pd.read_csv(cc_p)
        parts += ["## T13. Kayıtlı kat dışı tahminlerden bağımsız yeniden hesaplama", "",
                  "`scripts/music_oof_crosscheck.py`: kat dışı doğrusal öngörücüler `data/derived/music/oof/` altına "
                  "kaydedildi; Harrell C ayrı, vektörleştirilmiş bir uygulamayla yeniden hesaplandı. Bağımsız GA: "
                  "tabakasız hasta bootstrap'ı, 1.000 tekrar, farklı tohum (kayıtlı analiz: olaya göre tabakalı). "
                  "Aynı yazarın ikinci hesaplamasıdır; bağımsız inceleme değildir.", "", md(ck, 5), ""]
    parts += ["## Kaynak dosyalar (SHA256, ilk 16 karakter)", ""]
    srcs = sorted(RES.glob("music_*.csv")) + [RES / "music_primary_assessment.json",
                                              RES / "music_sens_alpha_summary.json",
                                              RES / "music_crosscheck.json",
                                              RES / "music_v3_primary_assessment.json", ANALYSIS_TABLE_V2,
                                              ANALYSIS_TABLE]
    for p in srcs:
        parts.append(f"- `{p.relative_to(ROOT)}`: `{hashlib.sha256(p.read_bytes()).hexdigest()[:16]}…`")
    OUT.write_text("\n".join(parts) + "\n")
    print(f"wrote {OUT}")


if __name__ == "__main__":
    main()
