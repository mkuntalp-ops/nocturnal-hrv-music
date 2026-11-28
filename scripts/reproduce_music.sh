#!/usr/bin/env bash
# Regenerate every MUSIC output from the raw PhysioNet files, in order, in an isolated checkout.
# Analysis scripts refuse to overwrite existing outputs. Because aggregate files in results/music_* are tracked in Git,
# pass --clean-existing inside a fresh clone to clear those tracked MUSIC outputs before regenerating.
# Restricted MIMIC-IV analyses are not part of this script.
#
#   PY=.venv/bin/python MUSIC_DIR=/path/to/music/1.0.1 WORKERS=8 bash scripts/reproduce_music.sh --clean-existing
#
# Options:
#   --clean-existing  In a fresh, unmodified clone only: remove the Git-tracked results/music_* files before running.
#                     Refuses (removing nothing) if the tree has uncommitted/untracked files or data/derived/music exists.
#   --with-r3         Run reviewer-round-3 steps (default: enabled, required by manuscript tables and figures).
#   --without-r3      Skip reviewer-round-3 steps, manuscript tables and R3 figures (runs report tables only).
set -euo pipefail
export PYTHONPATH="${PYTHONPATH:+${PYTHONPATH}:}src"

PY="${PY:-python}"
MUSIC_DIR="${MUSIC_DIR:-/Volumes/KIOXIA/Datasets/music/1.0.1}"
WORKERS="${WORKERS:-8}"
WITH_R3=1
CLEAN_EXISTING=0

while [[ $# -gt 0 ]]; do
  case "$1" in
    --with-r3)        WITH_R3=1; shift ;;
    --without-r3)     WITH_R3=0; shift ;;
    --clean-existing) CLEAN_EXISTING=1; shift ;;
    *) echo "Unknown option: $1" >&2; exit 2 ;;
  esac
done

if [[ ! -f "$MUSIC_DIR/subject-info.csv" ]]; then
  echo "Error: MUSIC subject-info.csv not found under MUSIC_DIR=$MUSIC_DIR" >&2
  exit 1
fi

if [[ $CLEAN_EXISTING -eq 1 ]]; then
  # Guard: only in a fresh, unmodified clone. Removes only Git-tracked results/music_* files (recoverable with
  # `git checkout -- results/`); refuses if anything could be lost (uncommitted or untracked files, derived data).
  if ! git rev-parse --is-inside-work-tree > /dev/null 2>&1 \
     || [[ "$(git rev-parse --show-toplevel)" != "$(pwd -P)" ]]; then
    echo "Error: --clean-existing must be run from the top level of a Git clone." >&2
    exit 1
  fi
  if [[ -n "$(git status --porcelain --untracked-files=all)" ]]; then
    echo "Error: --clean-existing refused: the working tree has uncommitted or untracked changes." >&2
    echo "Use a fresh clone; nothing was removed." >&2
    exit 1
  fi
  if [[ -e data/derived/music ]]; then
    echo "Error: --clean-existing refused: data/derived/music exists (patient-level derived data are not in Git)." >&2
    echo "Use a fresh clone; nothing was removed." >&2
    exit 1
  fi
  git ls-files -z -- 'results/music_*' | xargs -0 rm -f --
elif compgen -G "results/music_*" > /dev/null || [[ -e data/derived/music/manifest.csv ]]; then
  echo "Error: existing MUSIC outputs found in results/ or data/derived/music/." >&2
  echo "Scripts refuse to overwrite archived outputs. Run in a separate clone with --clean-existing." >&2
  exit 1
fi

step() { echo; echo "=== $(date -u +%H:%M:%S) $*"; }

step "1 manifest (outcome-free)";             "$PY" scripts/build_music_manifest.py --music-dir "$MUSIC_DIR" --out-dir data/derived/music
step "2 signal processing (outcome-free)";    "$PY" scripts/run_music_cohort.py --stage process --manifest data/derived/music/manifest.csv --out-dir data/derived/music/process --workers "$WORKERS"
step "3 analysis, protocol v2 (PFC)";         "$PY" scripts/run_music_cohort.py --stage analyze --music-dir "$MUSIC_DIR"
step "4 analysis, protocol v3 (OTIA)";        "$PY" scripts/run_music_cohort.py --stage analyze --music-dir "$MUSIC_DIR" --protocol v3
step "5 penalty-grid sensitivity";            "$PY" scripts/run_music_alpha_sensitivity.py --music-dir "$MUSIC_DIR"
step "6 OOF predictions + cross-check";       "$PY" scripts/music_oof_crosscheck.py --music-dir "$MUSIC_DIR"
step "7 outcome-coding audit";                "$PY" scripts/music_outcome_audit.py --music-dir "$MUSIC_DIR"
step "8 OTIA tie audit (outcome-free)";       "$PY" scripts/music_otia_tie_audit.py --workers "$WORKERS"
step "9 measurement validity (outcome-free)"; "$PY" scripts/music_index_measurement_validity.py
step "10 reviewer R1 analyses (C1-C4)";       "$PY" scripts/run_music_r1_sensitivity.py --workers "$WORKERS" --music-dir "$MUSIC_DIR"
step "11 reviewer R2 measurement checks";     "$PY" scripts/music_r2_measurement_checks.py --workers "$WORKERS"
step "12 reviewer R2 refit bootstrap (C3b)";  "$PY" scripts/run_music_r2_refit_bootstrap.py --workers "$WORKERS" --music-dir "$MUSIC_DIR"
if [[ $WITH_R3 -eq 1 ]]; then
  step "13a R3 missingness (outcome-free)";   "$PY" scripts/music_r3_missingness.py
  step "13b R3 IAAFT diagnostics";            "$PY" scripts/music_r3_iaaft_diagnostics.py --workers "$WORKERS"
  step "13b2 R3 IAAFT matching contrast";     "$PY" scripts/music_r3_iaaft_diagnostics.py --contrast-only
  step "13c R3 within-fold bootstrap (C5)";   "$PY" scripts/run_music_r3_withinfold_bootstrap.py --workers "$WORKERS" --music-dir "$MUSIC_DIR"
fi
step "14 validation report tables";           "$PY" scripts/make_music_report_tables.py
if [[ $WITH_R3 -eq 1 ]]; then
  step "15 manuscript tables and figures";    "$PY" scripts/make_music_manuscript_tables.py
  "$PY" scripts/make_music_r3_figures.py
fi
# Manuscript files (needs pandoc and tectonic; not part of the numerical regeneration):
#   "$PY" scripts/build_music_manuscript.py --version v0.6
step "done"
