# Submission record — draft v0.7 (BMJ Open)

Created 2026-11-28. Draft v0.7 is draft v0.6 (submitted version G29 `c42f65c`, record `submission_record_v0.6.md`)
reformatted for BMJ Open (Original research). No analysis, protocol, index definition or saved numerical output
changed; tables and figures come from the same saved aggregate outputs as v0.6. Requirement-by-requirement comparison:
`docs/manuscript/bmjopen_uyum_kontrolu.md`. This record states what the files are; it is not a statement that the
submission is complete (open items at the end).

## Code version

- `67da9d3` (G30, 2026-11-28, on top of `d11a461`): first BMJ Open pass (title, abstract headings, strengths and
  limitations box, ORCID, funding wording, Methods 2.10, author contributions, frozen protocols as supplementary
  files, `--separate-figures`).
- `057db6f76243e9f0763ba983571388d7e1bbb398` (`057db6f`, G31, 2026-11-28, on top of `67da9d3`): BMJ Author Hub pass — numbered Vancouver references (author lists from
  Crossref/DataCite, Harrell 1982 from PubMed), main tables placed at first citation and in-text summary tables
  turned into sentences (`build_music_manuscript.py --bmj`), supplement as a separate file, figures as vector PDF
  (`make_music_r3_figures.py --format pdf`; PNG files unchanged), MeSH keywords, English translations of the frozen
  protocols, protocol PDFs, this record. (superseded as the submission version by G32).
- `9ae1567f9f434382f6fc5bdbf762e42f2b181026` (`9ae1567`, G32, 2026-11-28, on top of `ac6fbe5`): clarifications in both protocol translations, author-check notes removed,
  TRIPOD+AI 18f stale placeholder fixed, rebuilt supplement and PDFs, upload folder `submission/bmjopen_v0.7/`
  (copies of the files below, numbered in upload order, with `OKU_BENI.md`). **The submission files listed below are
  those of this commit.**
- Not pushed: the private repository and the public repository (still the G27 manuscript of `7e3577a`) do not hold
  G30–G32.

## Environment

As in `submission_record_v0.6.md` (Python 3.12.13, `.venv`, `requirements-lock.txt`; pandoc 3.11; Tectonic 0.17.0
with STIXGeneral; macOS Darwin 27.2.0).

## Commands

```bash
.venv/bin/python scripts/make_music_r3_figures.py --format pdf
.venv/bin/python scripts/build_music_manuscript.py --version v0.7 --date "28 November 2026" --bmj
```

Protocol PDFs (from the frozen Markdown files, which are byte-identical to the frozen digests in `docs/frozen/`):

```bash
cd docs/manuscript/supplementary
for f in protocol_v2_pfc_frozen protocol_v3_otia_frozen protocol_v2_pfc_frozen_EN protocol_v3_otia_frozen_EN; do pandoc -f markdown+lists_without_preceding_blankline $f.md -o $f.pdf --pdf-engine=tectonic -V geometry:margin=2cm -V fontsize=10pt -V mainfont=STIXGeneral -V monofont=Menlo -V papersize=a4; done
```

Checks run on 2026-11-28 before G31: `.venv/bin/python -m pytest -q` → 96 passed; the v0.6 combined Markdown rebuilt with
the modified build script is byte-identical to the committed `music_manuscript_combined_v0.6.md`; the PNG figures are
byte-identical after `--format pdf`; all 26 references are cited in the main text, numbered in order of first citation;
the six main tables are first cited in numerical order; the figure legends contain no colour words.

## Digests of the submission files

**Main document (upload as Word)**

| File | SHA-256 |
|---|---|
| `docs/manuscript/music_manuscript_draft_v0.7.docx` | `2280c727dd8c2338f3ce37ae4ccb95a24ed80bb36be785c8ac6c8d635c2da018` |

**Main document, reference copies**

| File | SHA-256 |
|---|---|
| `docs/manuscript/music_manuscript_draft_v0.7.pdf` | `f6e6b0b36fbc25d9afb3d1a2c10133c33a1861aee3e832e544c22c3a637d0173` |
| `docs/manuscript/music_manuscript_combined_v0.7.md` | `a307f257d3a7503e3213d16f27c3829d2901700964db4aa235edb467c1e56909` |
| `docs/manuscript/music_manuscript_draft_v0.7.md` | `620baf8dc4e39db68a24aaf910df1e2bf36673195996a8eceb4947da9edfcff8` |

**Figures (upload as separate files)**

| File | SHA-256 |
|---|---|
| `docs/manuscript/figures/fig1_synthetic_controls.pdf` | `6886f6ffa40093d280deb9c11a00bc50f8e478c6748f8f1a1f75c4d87e5ba718` |
| `docs/manuscript/figures/fig2_delta_c_sources.pdf` | `144cde2103f7a4e859ca8721dc4b98192fc9dff98cb098c76ec1d3202f554bbd` |

**Figures, raster copies (not uploaded; BMJ does not list PNG)**

| File | SHA-256 |
|---|---|
| `docs/manuscript/figures/fig1_synthetic_controls.png` | `032d7415c466c12080603c1272879916d89edb99c33cf6c3e8dc94070b0c4c93` |
| `docs/manuscript/figures/fig2_delta_c_sources.png` | `bc59470a7dc58a5a87ecc1c6427d47818efcb913a6a2d7c56f10727eb1551b49` |

**Supplementary file 1: tables S1–S18, TRIPOD+AI checklist, Note 1 (upload as PDF)**

| File | SHA-256 |
|---|---|
| `docs/manuscript/music_manuscript_supplement_v0.7.pdf` | `6043a77cf45e04c6a26dc6bebf7e08cef974ec1c2c69028a8b33e8744d59996a` |
| `docs/manuscript/music_manuscript_supplement_v0.7.docx` | `c85cc553d55b5282d8f7657f7e4aa27b56bc0ed046b180148efea9f1412e2eac` |
| `docs/manuscript/music_manuscript_supplement_v0.7.md` | `90492946161776bb1d74dc08dbe77133ab5b561318e1b5cbbc0e0675fb4130b5` |

**Supplementary files 2–3: frozen protocols (upload as PDF; the .md digests are the frozen digests)**

| File | SHA-256 |
|---|---|
| `docs/manuscript/supplementary/protocol_v2_pfc_frozen.pdf` | `c3999f8001eac3f00b23573709bc2eadeaeb013b6e52d4cc47e4c8b36e384f99` |
| `docs/manuscript/supplementary/protocol_v2_pfc_frozen.md` | `54526015b41d23b342a8f308d6351fcfa52470e7b56e9beae4f2ab1a59c777a3` |
| `docs/manuscript/supplementary/protocol_v3_otia_frozen.pdf` | `becded7d18bad2e60629f0f565b7a4ea8e57d6c2e90c344f8d47e37d7f4a2ed5` |
| `docs/manuscript/supplementary/protocol_v3_otia_frozen.md` | `a8f54b93b5c538c4bfe01c5545f6ecea38faf496705a57103676db5986554b5e` |

**Supplementary files 4–5: English translations of the protocols (upload as PDF)**

| File | SHA-256 |
|---|---|
| `docs/manuscript/supplementary/protocol_v2_pfc_frozen_EN.pdf` | `0a3dd59bc16874a64a3095183b9c3d578659222f8f48bc4fbf670406ed07310c` |
| `docs/manuscript/supplementary/protocol_v2_pfc_frozen_EN.md` | `eec0c0e47e1edbda1726aaaf10629d45c31396f14857403583d6bd72b61072d2` |
| `docs/manuscript/supplementary/protocol_v3_otia_frozen_EN.pdf` | `3054ff5bdfc65a025aa93c2d4c02b51859fbd7787c6c4ff3cd2fbcdcdea35ead` |
| `docs/manuscript/supplementary/protocol_v3_otia_frozen_EN.md` | `8270662e25dcc44dbc4c94f6f30cb0eb24e2cafb8576b7324662ad666b2d65b5` |

**Inputs**

| File | SHA-256 |
|---|---|
| `docs/manuscript/music_manuscript_tables.md` | `15a72f961ac63397a90381beec165c03263559c6bc202e2ff25542d281c2bf52` |
| `docs/manuscript/tripod_ai_checklist_music_v0.7.md` | `6eee26c21b964a6edf0488179bc40c77b9bd81df19defbbe0b9697bf0a478092` |
| `scripts/build_music_manuscript.py` | `c945ba0cbd36cc18db4817a485cbde1916d148d96fb9d98be35fe1515b578210` |
| `scripts/make_music_r3_figures.py` | `7c1257f3819b643e6d8b7014040068e2e90b685f0c105f0498868bbfc7d2c7a8` |
| `scripts/make_music_manuscript_tables.py` | `f7bef2051f3ec3b338e9317eccb0e79da1349c5e50acdb1d0a50ab6b3553d324` |
| `requirements-lock.txt` | `d8d0ffe42219aa4b81ef3e306c9ff7b9ebf8bf404a29118289154167d1be6700` |
| `LICENSE` | `66a00d2b1928acdac6ed939aea9bc8e6eb70c1076485edc4829585fac888e9cd` |

## Open items before submission

- 2026-11-28, after G31: three wording clarifications in the English translation of protocol v2 (§4 follow-up time
  at transplantation, §5 item 3 scope of the ICD exception, §7 creatinine unit note), each explained in a
  translator's note at the top of the file; the digests of `protocol_v2_pfc_frozen_EN.{md,pdf}` above are updated.
  The frozen Turkish files are unchanged.
- 2026-11-28, after G31: in the English translation of protocol v3, "time-reversed conjugate" (§3, as in the article)
  and two clarifications explained in a translator's note (§1 PFC result stated as the unmet primary criterion; §6
  models evaluated in v3 separated from the unreported `M2_Sensitivity` code output); digests of
  `protocol_v3_otia_frozen_EN.{md,pdf}` above are updated.
- The English protocol translations were checked by the authors against the Turkish originals (28 November 2026);
  the check note was removed from both files and their PDFs rebuilt.
- Placeholder search (28 November 2026) over the main document, the supplement and both translations: one stale
  item fixed (TRIPOD+AI 18f said the copyright names were still to be added; they are in `LICENSE`), and the unused
  "Open – authors / Open – unverified" status labels removed from the v0.7 checklist. Remaining author action: page
  numbers on the official TRIPOD+AI checklist form if the journal asks for it.
- Word limit: none for BMJ Open Original research (researcher's statement, 28 November 2026; none is given in the
  saved guideline PDF or the BMJ Author Hub). Main text about 7,040 words (Introduction to Conclusions), abstract
  about 560 words, 26 references, 6 tables + 2 figures (limit 8).
- MeSH keywords verified: Prognosis, Electrocardiography, Ambulatory and Mortality with the NLM MeSH lookup service;
  Heart Failure and Heart Rate (and again Prognosis and Mortality) as MeSH headings assigned by NLM indexers to
  PMID 18675217 (Cygankiewicz 2008, reference 1), retrieved from PubMed on 28 November 2026.
- Discussion is longer than the five paragraphs BMJ Open recommends (recommendation only).
- Author and institution fields, ORCID link and keywords are entered in ScholarOne by the submitting author.
