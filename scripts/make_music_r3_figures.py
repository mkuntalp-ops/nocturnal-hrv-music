"""Manuscript figures for reviewer round R3, drawn from saved aggregate outputs only (no outcome analysis).

Figure 1: synthetic controls (median index value by window length) with the MUSIC patient median and the
          window-matched IAAFT surrogate median as reference lines.
Figure 2: delta-C (M1 + index vs M1) from three separately labelled sources (A primary split; B grouped split,
          single run; C refit-inclusive bootstrap) plus two other sensitivity analyses, with zero and the
          prespecified +0.01 benchmark marked. Same result files as Table 6.
Output: docs/manuscript/figures/fig1_synthetic_controls.png, fig2_delta_c_sources.png (draft v0.6 onward;
        fig2_delta_c_summary.png is the v0.5 version and is left unchanged)
Usage: python scripts/make_music_r3_figures.py [--format png|pdf]
       --format pdf writes vector copies (fig1_synthetic_controls.pdf, fig2_delta_c_sources.pdf) for journals that
       do not accept PNG (BMJ Open: TIFF, EPS, JPEG or PDF); the PNG files are then left untouched.
"""
from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results"
OUT = ROOT / "docs" / "manuscript" / "figures"
INK, INK2, GRID, SURF = "#0b0b0b", "#52514e", "#d9d8d4", "#fcfcfb"
SERIES = {"G1_white_noise (negative)": ("White noise (reversible)", "#2a78d6", "o"),
          "G2_linear_AR2 (negative)": ("Linear AR(2) (reversible)", "#eb6834", "s"),
          "G3_asymmetric (positive)": ("Asymmetric G3 (irreversible)", "#1baf7a", "^"),
          "MIX30_G3_AR2 (weak positive)": ("30% G3 + 70% AR(2) (weak)", "#eda100", "D")}


def _style(ax):
    ax.set_facecolor(SURF)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(INK2)
    ax.tick_params(colors=INK2, labelsize=8)
    ax.grid(axis="y", color=GRID, linewidth=0.6)
    ax.set_axisbelow(True)


def fig_synthetic(fmt: str = "png") -> Path:
    sc = pd.read_csv(RES / "music_index_synthetic_controls.csv")
    sc = sc[sc.sampling == "continuous"]
    floor = pd.read_csv(RES / "music_r2_surrogate_floor.csv")
    floor = floor[floor.level.str.startswith("patient")].set_index("index")
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.2), dpi=300, facecolor="white")
    for ax, (col, idx, title) in zip(axes, (("pfc_median", "pfc", "PFC"), ("otia_median", "otia", "OTIA"))):
        _style(ax)
        for gen, (lab, color, marker) in SERIES.items():
            g = sc[sc.generator == gen].sort_values("n_beats")
            if g.empty:
                continue
            ax.plot(g.n_beats, g[col], color=color, linewidth=2, marker=marker, markersize=5, label=lab,
                    linestyle="--" if gen.startswith("MIX") else "-", zorder=3 if gen.startswith("MIX") else 2)
        ax.axhline(floor.loc[idx, "obs_median"], color=INK, linewidth=1, linestyle="-")
        ax.axhline(floor.loc[idx, "surrogate_median"], color=INK2, linewidth=1, linestyle="--")
        ax.text(1470, floor.loc[idx, "obs_median"], "MUSIC", va="bottom", fontsize=7, color=INK)
        ax.text(1470, floor.loc[idx, "surrogate_median"], "IAAFT", va="bottom", fontsize=7, color=INK2)
        ax.set_xticks([600, 1000, 1400])
        ax.set_xlim(560, 1640)
        ax.set_xlabel("Beats per window", fontsize=8, color=INK2)
        ax.set_ylabel(f"Median {title}", fontsize=8, color=INK2)
        ax.set_title(title, fontsize=9, color=INK, loc="left")
    h, lab = axes[0].get_legend_handles_labels()
    fig.legend(h, lab, loc="lower center", ncol=4, fontsize=7, frameon=False, bbox_to_anchor=(0.5, -0.01))
    fig.tight_layout(rect=(0, 0.08, 1, 1))
    p = OUT / f"fig1_synthetic_controls.{fmt}"
    fig.savefig(p, facecolor="white")
    plt.close(fig)
    return p


def _rows(idx: str) -> list[tuple[str, float, float | None, float | None, str]]:
    """(label, point, low, high, kind) for M1 + index vs M1."""
    prim = pd.read_csv(RES / ("music_primary.csv" if idx == "pfc" else "music_v3_primary.csv")).set_index("model")
    p = prim.loc["M3_FullCombined"]
    uno = pd.read_csv(RES / "music_r1_c4_uno.csv")
    u = uno[(uno.analysis == ("v2_pfc" if idx == "pfc" else "v3_otia")) & (uno.model == "M3_FullCombined")].iloc[0]
    c2 = pd.read_csv(RES / "music_r1_c2_summary.csv")
    r2 = c2[(c2.comparison == f"M3_{idx} vs M1") & (c2.aggregation == "pooled")].iloc[0]
    c3b = pd.read_csv(RES / "music_r2_c3b_summary.csv").set_index("comparison").loc[f"M3_{idx} vs M1"]
    c5 = pd.read_csv(RES / "music_r3_c5_summary.csv")
    w = c5[(c5.comparison == f"M3_{idx} vs M1") & (c5.aggregation == "within-fold, pair-weighted")].iloc[0]
    orig = pd.read_csv(RES / "music_r3_c5_original.csv")
    o = orig[orig.comparison == f"M3_{idx} vs M1"]
    og = o[o.splitter.str.startswith("StratifiedGroupKFold")].iloc[0]
    op = o[o.splitter.str.startswith("StratifiedKFold")].iloc[0]
    # Sources (same files as Table 6): A = primary split, original cohort; B = grouped split, original cohort,
    # single run (point only); C = refit-inclusive bootstrap (median, 2.5th-97.5th percentiles). Other rows are
    # labelled with their own source.
    return [
        ("A  Primary split, pooled: ΔC, fixed-prediction 95% CI", p.delta_c, p.delta_c_ci_low, p.delta_c_ci_high, "ci"),
        ("A  Primary split, within-fold: ΔC (no interval)", op.within_fold_pw_delta_c, None, None, "point"),
        ("B  Grouped split, single run, pooled: ΔC", og.pooled_delta_c, None, None, "gpoint"),
        ("B  Grouped split, single run, within-fold: ΔC", og.within_fold_pw_delta_c, None, None, "gpoint"),
        ("C  Refit bootstrap, pooled: median, 2.5–97.5th pct", c3b["median"], c3b["pct_2.5"], c3b["pct_97.5"], "refit"),
        ("C  Refit bootstrap, within-fold: median, 2.5–97.5th pct", w["median"], w["pct_2.5"], w["pct_97.5"], "refit"),
        ("Primary split, Uno C (3 y): ΔC, fixed-prediction 95% CI", u.delta_uno_c, u.ci_low, u.ci_high, "ci"),
        ("20 split seeds, pooled: median, min–max", r2["median"], r2["min"], r2["max"], "range"),
    ]


def fig_delta_c(fmt: str = "png") -> Path:
    fig, axes = plt.subplots(1, 2, figsize=(7.4, 3.6), dpi=300, sharey=True, sharex=True, facecolor="white")
    marker = {"ci": "o", "point": "o", "gpoint": "D", "refit": "D", "range": "s"}
    hollow = {"point", "gpoint"}
    for ax, (idx, title) in zip(axes, (("pfc", "PFC"), ("otia", "OTIA"))):
        _style(ax)
        ax.grid(axis="y", visible=False)
        ax.grid(axis="x", color=GRID, linewidth=0.6)
        rows = _rows(idx)
        for i, (lab, pt, lo, hi, kind) in enumerate(rows):
            y = len(rows) - 1 - i
            if lo is not None:
                ax.plot([lo, hi], [y, y], color=INK2 if kind == "range" else INK, linewidth=2,
                        linestyle=":" if kind == "range" else "-", solid_capstyle="round")
            ax.plot([pt], [y], marker=marker[kind], color=INK, markersize=5,
                    markerfacecolor=SURF if kind in hollow else INK)
        for y in (1.5, 3.5, 5.5):  # separate the source groups (other rows | C | B | A, bottom to top)
            ax.axhline(y, color=GRID, linewidth=0.6)
        ax.axvline(0, color=INK2, linewidth=1)
        ax.axvline(0.01, color=INK2, linewidth=1, linestyle="--")
        ax.text(0.0103, len(rows) - 0.45, "+0.01", fontsize=7, color=INK2, ha="left")
        ax.set_yticks(range(len(rows)))
        ax.set_yticklabels([r[0] for r in rows][::-1], fontsize=7)
        ax.set_xticks([-0.01, -0.005, 0, 0.005, 0.01, 0.015])
        ax.set_xticklabels(["−0.01", "", "0", "", "0.01", ""])
        ax.set_xlabel("ΔC (M1 + index vs M1)", fontsize=8, color=INK2)
        ax.set_title(title, fontsize=9, color=INK, loc="left")
        ax.set_ylim(-0.6, len(rows) - 0.1)
    fig.tight_layout()
    p = OUT / f"fig2_delta_c_sources.{fmt}"
    fig.savefig(p, facecolor="white")
    plt.close(fig)
    return p


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--format", choices=("png", "pdf"), default="png")
    fmt = ap.parse_args().format
    OUT.mkdir(parents=True, exist_ok=True)
    print(fig_synthetic(fmt))
    print(fig_delta_c(fmt))


if __name__ == "__main__":
    main()
