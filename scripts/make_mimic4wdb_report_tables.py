"""Generate the Markdown tables of the mimic4wdb exploratory report from results/*.csv (no manual transcription).

Usage: python scripts/make_mimic4wdb_report_tables.py  ->  docs/mimic4wdb_kesif_raporu_tablolar.md
"""

from __future__ import annotations

import hashlib
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results"
OUT = ROOT / "docs" / "mimic4wdb_kesif_raporu_tablolar.md"
FOCUS = "pfc_rms_multi"


def md(df: pd.DataFrame, digits: int = 3) -> str:
    d = df.copy()
    for c in d.columns:
        if pd.api.types.is_float_dtype(d[c]):
            d[c] = d[c].map(lambda v: "" if pd.isna(v) else f"{v:.{digits}f}")
    head = "| " + " | ".join(map(str, d.columns)) + " |"
    sep = "|" + "|".join("---" for _ in d.columns) + "|"
    rows = ["| " + " | ".join("" if pd.isna(v) else str(v) for v in r) + " |" for r in d.itertuples(index=False)]
    return "\n".join([head, sep, *rows])


def main() -> None:
    f = lambda k: RES / f"mimic4wdb_explore_{k}.csv"  # noqa: E731
    parts = ["# mimic4wdb keşif raporu — otomatik tablolar", "",
             "Bu dosya `scripts/make_mimic4wdb_report_tables.py` tarafından `results/mimic4wdb_explore_*.csv` "
             "dosyalarından üretilir; elle düzenlemeyin.", ""]
    parts += ["## T1. Uygunluk akışı", "", md(pd.read_csv(f("flow"))), ""]
    parts += ["## T2. EKG–monitör kalp hızı uyumu (birincil kohort)", "", md(pd.read_csv(f("hr_agreement")), 2), ""]
    parts += ["## T3. Betimsel istatistikler (medyan, çeyrekler)", "", md(pd.read_csv(f("descriptives")), 4), ""]
    parts += ["## T4. `pfc_rms_multi` ile Spearman korelasyonları (bootstrap %95 GA)", "",
              md(pd.read_csv(f("correlations"))), ""]
    cols = ["model", "term", "n", "n_events", "events_per_term", "hr", "hr_wald_low", "hr_wald_high",
            "hr_boot_low", "hr_boot_high", "ph_rho", "ph_p", "converged", "n_boot_failed"]
    cox = pd.read_csv(f("cox"))
    parts += ["## T5. Cox modelleri, 1 yıllık mortalite (birincil)", "",
              "HR: sürekli değişkenlerde SD başına, `female` için kadın/erkek. `ph_p`: Schoenfeld tanı testi "
              "(karşılaştırma testi değildir).", "", md(cox[[c for c in cols if c in cox.columns]]), ""]
    dc = pd.read_csv(f("delta_c"))
    dcols = ["model", "compared_vs", "n", "n_events", "c_index_pooled", "c_index_fold_mean", "c_index_fold_sd",
             "median_alpha", "delta_c", "delta_c_ci_low", "delta_c_ci_high"]
    parts += ["## T6. İç içe çapraz doğrulama, Harrell C ve ΔC (eşleştirilmiş bootstrap %95 GA)", "",
              md(dc[[c for c in dcols if c in dc.columns]], 4), ""]
    s = pd.read_csv(f("sensitivity"))
    s = s[(s.term == FOCUS) | (s.model == "not_run")]
    scols = ["analysis", "model", "term", "n", "n_events", "hr", "hr_wald_low", "hr_wald_high", "hr_boot_low",
             "hr_boot_high", "ph_p", "converged"]
    parts += ["## T7. Duyarlılık analizleri — `pfc_rms_multi` terimi", "", md(s[[c for c in scols if c in s.columns]]), ""]
    parts += ["## Kaynak dosyalar (SHA256)", ""]
    for k in ("flow", "hr_agreement", "descriptives", "correlations", "cox", "delta_c", "sensitivity"):
        parts.append(f"- `{f(k).relative_to(ROOT)}`: `{hashlib.sha256(f(k).read_bytes()).hexdigest()[:16]}…`")
    OUT.write_text("\n".join(parts) + "\n")
    print(f"wrote {OUT}")


if __name__ == "__main__":
    main()
