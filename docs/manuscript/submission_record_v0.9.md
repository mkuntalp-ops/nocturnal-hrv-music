# Submission record — draft v0.9 (BMJ Open)

Created 2026-11-29. Draft v0.9 is draft v0.8 (record `submission_record_v0.8.md`, submission files of G34 `d75b94c`)
with three wording fixes made after an external check of the v0.8 submission package (a Perplexity note supplied by
the researcher on 29 November 2026). No analysis, protocol, index definition, saved numerical output, table, figure or
reference changed. This record states what the files are; it is not a statement that the submission is complete (open
items at the end). It replaces `submission_record_v0.8.md` as the record of the intended submission files; the v0.8
record and `submission/bmjopen_v0.8/` are kept unchanged.

## Changes from v0.8 and decision on each point of the external note

| Point in the note | Check | Decision |
|---|---|---|
| Figure 2 legend gives the bottom rows in the wrong order | Not supported: in the figure PNG and PDF the Uno C row is above the 20-seed row, the order the legend uses | No change |
| Abstract: "secondary and supportive estimates included zero" | Correct: intervals, not estimates, include zero (the Results already say so) | Changed to "the confidence intervals of the secondary and supportive analyses included zero" |
| Supplementary files cited without numbers | Correct for Methods (checklist; protocols) and the Supplement section | File 1 (tables, TRIPOD+AI checklist, Note 1), Files 2 and 3 (frozen protocols, Turkish), Files 4 and 5 (English translations) cited by number in Methods, the Supplement section and TRIPOD+AI item 18c |
| AI declaration: "to recompute reported values independently" | "Independently" can suggest an independent verification; the work was a recomputation from saved outputs, i.e. a cross-check. The note's "separate implementation" would overstate it | Changed to "to cross-check reported values by recomputing them from the saved outputs". Model names and versions are the authors' to confirm against their own records |
| Keywords line between abstract and box | No BMJ Open rule found; keywords are entered in ScholarOne | No change (optional) |
| Page 5 of the PFC English translation holds only the last bullet | Correct (layout only) | No change: rebuilding would change the recorded digest of an author-checked file |
| Abstract about 348 words | Counting difference (headings included); 342 words without headings and Registration line in v0.9 | No change |

## Code version

- `92545e17d623394936dd22a45777646a0893652e` (`92545e1`, G35, 2026-11-29, on top of `2200ae3`): draft v0.9, its
  builds, this record and `submission/bmjopen_v0.9/`. **The submission files listed below are those of G35.** Not pushed.

## Commands

```bash
.venv/bin/python scripts/build_music_manuscript.py --version v0.9 --date "29 November 2026" --bmj --no-file-labels
```

Figures and the four protocol PDFs were not rebuilt; they are the files of `submission_record_v0.7.md` (same digests).
The build script is unchanged from v0.8.

Checks run on 2026-11-29: `.venv/bin/python -m pytest -q` → 96 passed; v0.7 and v0.8 output digests unchanged after
building v0.9; the v0.8 and v0.9 Word texts differ only in the four changed sentences (abstract Results, Methods
checklist sentence, Methods protocol sentence, AI declaration), and the only numbers added are the supplementary file
numbers; the supplement differs only in its Supplement paragraph and TRIPOD+AI header and item 18c; the built Word
file contains no "File:" or "source:" note. The PDFs were not inspected visually by Claude.

## Digests of the submission files

| File | SHA-256 |
|---|---|
| `docs/manuscript/music_manuscript_draft_v0.9.docx` (main document, upload as Word) | `33d2e5b4874e763e525c8bc1d22c0cc6326b04cca0e8d6c9257aa7066ac506ee` |
| `docs/manuscript/music_manuscript_draft_v0.9.pdf` (reference copy) | `9fa7662262ccaf55a1f92a40c049f143ecda3ea604ddabedbd4fe400603c6740` |
| `docs/manuscript/music_manuscript_combined_v0.9.md` | `82ded3b6643d1a8217925bb224068e3b65fc67ca847687853f21f218c4df6225` |
| `docs/manuscript/music_manuscript_draft_v0.9.md` | `0a64301ff1402b435d8183b39a6bc5bb1a71eee70e49c8ec341af0a80005c56f` |
| `docs/manuscript/music_manuscript_supplement_v0.9.pdf` (Supplementary File 1, upload as PDF) | `8aa6f777e40e88f0680a9010af48ed7bcc4694e13d20d1673293869303a17eab` |
| `docs/manuscript/music_manuscript_supplement_v0.9.docx` | `09618132063691bf74df0727eabbef48404a17026a0327d84bf41e40719d31ba` |
| `docs/manuscript/music_manuscript_supplement_v0.9.md` | `548b987de312e211b6359fded7f856a62e238a9d9b29756c5911577c3e7ed9fa` |
| `docs/manuscript/tripod_ai_checklist_music_v0.9.md` | `b53f43e553614cea392fd19a67ed48698c5a9387330dc3751283f7d86e52af7b` |
| `scripts/build_music_manuscript.py` (unchanged) | `ef7fe78deda2a0bc906f503aaa19a0de7026107be1f5b1d0c41240eea5b3b864` |

Figures 1–2 and Supplementary Files 2–5: unchanged, digests as in `submission_record_v0.8.md`.

## Upload folder

`submission/bmjopen_v0.9/` holds the eight upload files, numbered in upload order, with `OKU_BENI.md`. Files 01 and
04 match the digests above; 02, 03 and 05–08 are byte-identical to `submission/bmjopen_v0.8/` (checked with `cmp`
on 2026-11-29).

## Open items before submission

- Committed as G35 `92545e1`, not pushed; the public repository still holds v0.8 (snapshot `14ed67c`) and
  updating it needs separate authorization.
- Abstract 342 words; whether the ScholarOne abstract box enforces a limit was not verified.
- Discussion has no comparison with other studies; Guzik 2006 (reference 4) checked against a secondary source only.
- Review of the ScholarOne-generated PDF (Table 6, small text in Figure 2, author block, order of supplementary files),
  official TRIPOD+AI form if requested, cover letter and ScholarOne fields: by the submitting author.
