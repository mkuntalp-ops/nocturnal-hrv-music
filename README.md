# new-hrv-indices

Code, frozen protocols, post hoc analysis definitions, aggregate outputs, and manuscript build pipeline for evaluating two nocturnal heart rate variability (HRV) indices in chronic heart failure:

- **Poincaré flow curl (`pfc_rms_multi`, PFC):** occupancy-weighted root-mean-square curl difference between forward and time-reversed displacement fields on a standardised Poincaré grid across lags 1 and 2 (`src/hrv_dynamics/pfc.py`).
- **Ordinal transition irreversibility asymmetry (`otia_jsd`, OTIA):** base-2 Jensen–Shannon divergence between forward and time-reversed length-3 weak-ordering transition distributions with explicit tie encoding (`src/hrv_dynamics/otia.py`).

In the confirmatory evaluation on the open PhysioNet MUSIC cohort (v1.0.1; $n = 508$ complete-case patients, 116 all-cause deaths), neither index met the prespecified incremental discrimination criterion when added to a ridge-penalised Cox model containing 11 clinical covariates, 4 linear HRV indices, and 7 nonlinear HRV indices (`M1`):

| Protocol | Index | $n$ | Deaths | $\Delta C$ (`M3 - M1`) | Fixed-OOF 95% CI | Prespecified criterion |
|---|---|---:|---:|---:|---|---|
| v2 (`docs/music_protokol_v2.md`) | PFC (`pfc_rms_multi`) | 508 | 116 | −0.0019 | −0.0042 to 0.0001 | Not met |
| v3 (`docs/music_protokol_v3_otia.md`) | OTIA (`otia_jsd`) | 508 | 116 | 0.0033 | −0.0032 to 0.0088 | Not met |

## Repository layout

- `src/hrv_dynamics/` — Signal preprocessing, R-peak parabolic refinement, comparator HRV indices, PFC, OTIA, synthetic generators, IAAFT surrogates, nested cross-validated ridge Cox models, and MUSIC cohort evaluation functions.
- `scripts/` — Reproducible runners for MUSIC manifest construction, outcome-blind signal processing, protocol v2/v3 analyses, post hoc sensitivity and measurement-validity checks (rounds R1–R3), regeneration comparison, and manuscript table/figure/document generation.
- `docs/` — Frozen protocols (`music_protokol_v2.md`, `music_protokol_v3_otia.md`), frozen post hoc definitions, SHA-256 freeze records (`docs/frozen/*.sha256`), bibliography verification, and the manuscript package (`docs/manuscript/`).
- `results/` — Aggregate analysis tables and JSON summaries (no patient-level rows or out-of-fold predictions).
- `tests/` — Unit and synthetic end-to-end tests (`pytest`).

## Environment setup

Tested with Python 3.12.13 on macOS:

```bash
python3.12 -m venv .venv
.venv/bin/pip install -r requirements-lock.txt
.venv/bin/pip install --no-deps -e .
```

Building the manuscript `.docx` and `.pdf` additionally requires `pandoc` (tested with 3.11) and `tectonic` (tested with 0.17.0) on `PATH`. The PDF uses the STIXGeneral and Menlo fonts, which ship with macOS; on other systems install them or pass `--no-pdf` to `scripts/build_music_manuscript.py`.

## Running tests

```bash
.venv/bin/python -m pytest -q
```

## Rebuilding manuscript tables, figures, and documents from saved aggregate outputs

All manuscript tables and figures can be rebuilt directly from the tracked aggregate files in `results/` (no `data/` directory required):

```bash
.venv/bin/python scripts/make_music_manuscript_tables.py
.venv/bin/python scripts/make_music_r3_figures.py
.venv/bin/python scripts/build_music_manuscript.py --version v0.6
```

Pass `--no-banner` to `scripts/build_music_manuscript.py` to omit the internal draft status banner above the abstract. The BMJ Open version (v0.7) is built with `scripts/make_music_r3_figures.py --format pdf` (vector figure copies; BMJ does not accept PNG) and `scripts/build_music_manuscript.py --version v0.7 --bmj`, which places the main tables after the paragraph that first cites them, replaces the figures with their legends and file names, and writes the supplement to `docs/manuscript/music_manuscript_supplement_v0.7.{md,docx,pdf}` (files and digests: `docs/manuscript/submission_record_v0.7.md`). Drafts v0.8 and v0.9 (paragraph style; v0.9 is the current submission version, record `docs/manuscript/submission_record_v0.9.md`) are built with `--version v0.9 --bmj --no-file-labels`; `--no-file-labels` drops the file names after the figure legends (record: `docs/manuscript/bmjopen_uyum_kontrolu.md`). `--separate-figures` alone keeps the v0.6 layout without embedded figures. If `docs/manuscript/tripod_ai_checklist_music_<version>.md` exists, it is used instead of `tripod_ai_checklist_music.md`.

## Full numerical regeneration from raw PhysioNet MUSIC files

1. Download **MUSIC (Sudden Cardiac Death in Chronic Heart Failure) v1.0.1** from PhysioNet (`doi:10.13026/z3m7-rf58`, Open Database License) and verify its `SHA256SUMS`.
2. Because analysis scripts refuse to overwrite existing outputs and `results/music_*` are tracked in Git, run `scripts/reproduce_music.sh` in a fresh clone with `--clean-existing`. The flag removes only the Git-tracked `results/music_*` files and refuses, removing nothing, if the working tree has uncommitted or untracked files or `data/derived/music` exists:

```bash
PY=.venv/bin/python MUSIC_DIR=/path/to/music/1.0.1 WORKERS=8 bash scripts/reproduce_music.sh --clean-existing
```

To compare a regenerated `results/` directory against the archived `results/` directory:

```bash
.venv/bin/python scripts/compare_music_regeneration.py /path/to/saved/results /path/to/regenerated/results comparison.csv
```

## Data protection and licensing

- Raw waveforms, patient-level derived tables (`data/`), and out-of-fold predictions are excluded via `.gitignore` and are not distributed in this repository.
- Record-level development outputs (`results/physionet_*` feature, QC and surrogate tables) are local outputs of `scripts/run_physionet_pilot.py` and are not included. They derive only from the open-access PhysioNet databases chf2db, nsr2db and fantasia (Open Data Commons Attribution License v1.0; Goldberger et al., Circulation 2000, doi:10.1161/01.CIR.101.23.e215). No MUSIC or MIMIC-IV patient-level data are included.
- MIMIC-IV-derived exploratory outputs (`results/mimic4wdb_explore_*`, `docs/mimic4wdb_kesif_*`) are not included in the public repository: single counts of 1–10 were suppressed, but some small counts could still be recovered from differences between rows. They are kept only in the private development repository. The MIMIC-IV code remains, and the outputs can be regenerated only with credentialed PhysioNet access.
- The public repository `mkuntalp-ops/nocturnal-hrv-music` is a snapshot without history of the private development repository; commit identifiers in the submission records (`docs/manuscript/submission_record_v0.*.md`; current version: v0.9) refer to the development repository, and the snapshot's commit message names the development commit it was taken from.

## Licence

| Content | Licence |
|---|---|
| Source code: `src/`, `scripts/`, `tests/`, `archive/**/scripts/`, `literature/parse_results.py`, build and configuration files | MIT (`LICENSE`) |
| Protocols, reports and figures written by the authors: `docs/` (except `docs/manuscript/`), `archive/**/docs/`, `figures/` | Creative Commons Attribution 4.0 (CC BY 4.0, <https://creativecommons.org/licenses/by/4.0/>) |
| Manuscript package: `docs/manuscript/` | All rights reserved by the authors until a journal is chosen |
| MUSIC-derived aggregate results: `results/music_*`, `results/invalid_20261125_music_exit_blank/` | Open Database License 1.0 (ODbL), the licence of the MUSIC source data |
| PhysioNet development aggregates: `results/physionet_*`, `results/lhpac_*`, other non-MUSIC `results/` files | CC BY 4.0; the source databases are under ODC-By 1.0 (cite Goldberger et al. 2000) |
| MIMIC-IV-derived exploratory outputs (private development repository only) | Not distributed; no licence is granted to MIMIC-IV data, whose use remains subject to the PhysioNet credentialed data use agreement |
| Literature search records: `literature/raw/`, `literature/summary_index.json` | Third-party metadata under the terms of the source services (`.licenses/`) |

Copyright (c) 2026 Mehmet Kuntalp and Damla Gürkan Kuntalp.

