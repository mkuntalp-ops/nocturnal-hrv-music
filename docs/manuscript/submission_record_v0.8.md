# Submission record — draft v0.8 (BMJ Open)

Created 2026-11-28. Draft v0.8 is draft v0.7 (record `submission_record_v0.7.md`, submission files of G32 `9ae1567`)
restyled after a published BMJ Open original research article and revised after an external re-review. No
analysis, protocol, index definition or saved numerical output changed; tables and figures come from the same saved
aggregate outputs as v0.7. Changes and the decision on each re-review finding: `docs/manuscript/bmjopen_uyum_kontrolu.md`
(third pass). This record states what the files are; it is not a statement that the submission is complete (open
items at the end). It replaces `submission_record_v0.7.md` as the record of the intended submission files; the v0.7
record and `submission/bmjopen_v0.7/` are kept unchanged.

## Code version

- `9b09ed0f29fba14dbebf1774d2e642cc90568232` (`9b09ed0`, G33, 2026-11-28, on top of `e3cefb7`): draft v0.8 — lists in
  the main text turned into paragraphs, section numbers removed, back matter in the BMJ Open order, abstract shortened
  (337 words; BMJ Open sets no abstract limit), repository file notes and figure file labels removed
  (`--no-file-labels`), titles of references 3 and 9 completed from Crossref, MUSIC dataset cited as [12] in the data
  availability statement. Pinned in records by `11fcf0c`.
- `d75b94c4a7beffe9b82b33b6db995eceadc46d66` (`d75b94c`, G34, 2026-11-28, on top of `11fcf0c`): Discussion reduced to one paragraph per subsection (14 to 5; numbers
  repeated from the Results removed, penalty paragraph moved into Interpretation, cause-of-death definitions moved to
  Methods, Outcomes and follow-up; TRIPOD+AI 8b updated), rebuilt main document and supplement, this record and
  `submission/bmjopen_v0.8/`. **The submission files listed below are those of G34.**
- Pushed on 2026-11-28 with the researcher's approval: the development repository `origin/main` = `656000b` (pin of
  G34). Public repository `mkuntalp-ops/nocturnal-hrv-music`: new commit
  `14ed67c089b36c773bca36cd867e013bec1666a7` on top of `76380a6` (no history rewritten), a snapshot of development
  commit `656000b` without `HANDOFF.md` and the 10 MIMIC-IV-derived exploratory files. Checked: the snapshot tree equals
  `656000b` minus those 11 files (git blob identity, 380 files); through the GitHub API, visibility public, `main` at
  `14ed67c`, 380 files, none matching `mimic4wdb_explore_`, `mimic4wdb_kesif_`, `HANDOFF` or `data/`. This record
  update is a later development commit and is not in the public snapshot.

## Environment

As in `submission_record_v0.6.md` (Python 3.12.13, `.venv`, `requirements-lock.txt`; pandoc 3.11; Tectonic 0.17.0
with STIXGeneral; macOS Darwin 27.2.0).

## Commands

```bash
.venv/bin/python scripts/make_music_r3_figures.py --format pdf
.venv/bin/python scripts/build_music_manuscript.py --version v0.8 --date "28 November 2026" --bmj --no-file-labels
```

The figure PDFs and the four protocol PDFs were not rebuilt for v0.8; they are the files of `submission_record_v0.7.md`
(same digests below), built with the commands given there.

Checks run on 2026-11-28 for G33 (repeated for G34 where stated below): `.venv/bin/python -m pytest -q` → 96 passed; v0.7 output digests unchanged after
building v0.8; the v0.7 combined Markdown rebuilt with the modified build script is byte-identical (the docx files
differ at byte level from identical Markdown input; not examined further); numbers in the v0.7 and v0.8 bodies differ
only by list and section numbers and by values that are in Table 6; all 26 references are cited, in order of first
citation; all 26 DOIs resolved in Crossref/DataCite with matching years (`docs/music_kaynakca_dogrulama.md` §7); the
six main tables are first cited in numerical order; the built Word file contains no "File:", "source:" or
reference-verification note. The PDFs were not inspected visually by Claude; an external re-review reported a visual
inspection of the earlier v0.8 build.

G34 checks (2026-11-28): numbers removed from the Discussion are all in the Results, the abstract or Table 6, except the
per-fold penalty selections of M0 and M0 + index (α = 100 in three of five folds, 10 in two), which are now given only by the median α in Table 3 and in `results/music_sens_alpha_models.csv`, not in the manuscript text;
the order of first citation is unchanged; every caveat of the old Discussion ("does not establish harm", approximate
ranges, no firm exclusion of 0.01, compatible with no gain, descriptive contrast, post hoc, Monte Carlo error) is
still present; `.venv/bin/python -m pytest -q` was not rerun because no code changed after G33.

## Digests of the submission files

**Main document (upload as Word)**

| File | SHA-256 |
|---|---|
| `docs/manuscript/music_manuscript_draft_v0.8.docx` | `0607efd4061b84df76d6a72714e0e5f2b30decf995e5e5764be68300453acd96` |

**Main document, reference copies**

| File | SHA-256 |
|---|---|
| `docs/manuscript/music_manuscript_draft_v0.8.pdf` | `423b2684f2e632e17b318f498f7bbf6562942dfa75c9d161f489d5331efd232e` |
| `docs/manuscript/music_manuscript_combined_v0.8.md` | `691de66a37ee440bb2f761544369d78a68f14d793fac57bb631e7ec976e74c7f` |
| `docs/manuscript/music_manuscript_draft_v0.8.md` | `a89596a7b33c7778ee1363d57ce4df643a66a45cbf5437f35ec4a046ac092c64` |

**Figures (upload as separate files; unchanged from v0.7)**

| File | SHA-256 |
|---|---|
| `docs/manuscript/figures/fig1_synthetic_controls.pdf` | `6886f6ffa40093d280deb9c11a00bc50f8e478c6748f8f1a1f75c4d87e5ba718` |
| `docs/manuscript/figures/fig2_delta_c_sources.pdf` | `144cde2103f7a4e859ca8721dc4b98192fc9dff98cb098c76ec1d3202f554bbd` |

**Supplementary file 1: tables S1–S18, TRIPOD+AI checklist, Note 1 (upload as PDF)**

| File | SHA-256 |
|---|---|
| `docs/manuscript/music_manuscript_supplement_v0.8.pdf` | `c79bd25faed459541dd03bb00469a3c6a91a8e5643f79d2e645de40216d8b3db` |
| `docs/manuscript/music_manuscript_supplement_v0.8.docx` | `07633ce1c45d104586db97ce8a6f9b30241e6f6b830dc6113bb7454528f84eea` |
| `docs/manuscript/music_manuscript_supplement_v0.8.md` | `cbfdf858ab885d8aed4cc8d2d6af12e88fb14da7c421425952947e3c037e6044` |

**Supplementary files 2–5: frozen protocols and English translations (upload as PDF; unchanged from v0.7)**

| File | SHA-256 |
|---|---|
| `docs/manuscript/supplementary/protocol_v2_pfc_frozen.pdf` | `c3999f8001eac3f00b23573709bc2eadeaeb013b6e52d4cc47e4c8b36e384f99` |
| `docs/manuscript/supplementary/protocol_v3_otia_frozen.pdf` | `becded7d18bad2e60629f0f565b7a4ea8e57d6c2e90c344f8d47e37d7f4a2ed5` |
| `docs/manuscript/supplementary/protocol_v2_pfc_frozen_EN.pdf` | `0a3dd59bc16874a64a3095183b9c3d578659222f8f48bc4fbf670406ed07310c` |
| `docs/manuscript/supplementary/protocol_v3_otia_frozen_EN.pdf` | `3054ff5bdfc65a025aa93c2d4c02b51859fbd7787c6c4ff3cd2fbcdcdea35ead` |

The frozen Markdown sources keep the frozen digests (`54526015…c777a3` for v2, `a8f54b93…554b5e` for v3; full values
in `submission_record_v0.7.md`).

**Inputs**

| File | SHA-256 |
|---|---|
| `docs/manuscript/music_manuscript_tables.md` | `15a72f961ac63397a90381beec165c03263559c6bc202e2ff25542d281c2bf52` |
| `docs/manuscript/tripod_ai_checklist_music_v0.8.md` | `2e59a94d8ff5391dad69b88b12bbcf7f02d65bd0a37e7ce00603568db5465f17` |
| `scripts/build_music_manuscript.py` | `ef7fe78deda2a0bc906f503aaa19a0de7026107be1f5b1d0c41240eea5b3b864` |
| `scripts/make_music_r3_figures.py` | `7c1257f3819b643e6d8b7014040068e2e90b685f0c105f0498868bbfc7d2c7a8` |
| `scripts/make_music_manuscript_tables.py` | `f7bef2051f3ec3b338e9317eccb0e79da1349c5e50acdb1d0a50ab6b3553d324` |
| `requirements-lock.txt` | `d8d0ffe42219aa4b81ef3e306c9ff7b9ebf8bf404a29118289154167d1be6700` |
| `LICENSE` | `66a00d2b1928acdac6ed939aea9bc8e6eb70c1076485edc4829585fac888e9cd` |

## Upload folder

`submission/bmjopen_v0.8/` holds copies of the files above, numbered in upload order, with `OKU_BENI.md`. All eight
copies were checked against the digests above on 2026-11-28. Only files 01 and 04 differ from `submission/bmjopen_v0.7/`.

## Open items before submission

- The public repository linked from the abstract, Methods, supplement and data availability statement now holds the
  v0.8 files, build options, protocol translations and this record as of G34 (snapshot `14ed67c`).
- Abstract length: 337 words without headings and Registration line. BMJ Open's author page gives no abstract limit;
  whether the ScholarOne abstract box enforces a limit was not verified.
- Main text about 6,740 words (Introduction to Conclusions), 26 references, 6 tables + 2 figures (limit 8).
- Discussion: five paragraphs, one per subsection (about 920 words), as BMJ Open recommends. It has no comparison with
  other studies, which the BMJ discussion structure also suggests; adding one would need a new, verified literature
  search.
- Guzik 2006 (reference 4) was checked against a secondary source, not its full text.
- Page numbers on the official TRIPOD+AI checklist form if the journal asks for it; cover letter; author, institution,
  ORCID and keyword fields in ScholarOne are entered by the submitting author.
