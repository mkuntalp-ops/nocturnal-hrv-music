#!/usr/bin/env python3
"""Parse, normalize, and deduplicate local search JSON files from OpenAlex, Europe PMC, and arXiv."""

from __future__ import annotations

import json
import re
from pathlib import Path
from typing import Any

RAW_DIR = Path("/Volumes/KIOXIA/Projects/new-hrv-indices/literature/raw")
OUT_PATH = Path("/Volumes/KIOXIA/Projects/new-hrv-indices/literature/summary_index.json")

PILLAR_FILES: dict[str, list[str]] = {
    "pfc": [
        "pfc_oa_exact.json",
        "pfc_oa_ccm_area.json",
        "pfc_oa_vector_curl_focused.json",
        "pfc_oa_irrev.json",
        "pfc_oa_flux_focused.json",
        "pfc_oa_karmakar_costa.json",
        "pfc_oa_curlflux.json",
        "pfc_oa_ccm_title.json",
        "pfc_oa_guzik.json",
        "pfc_oa_costa_exact.json",
        "pfc_epmc_flow.json",
        "pfc_epmc_irrev.json",
        "pfc_arxiv.json",
    ],
    "lhpac": [
        "lhpac_oa_exact.json",
        "lhpac_oa_pac.json",
        "lhpac_oa_cfc.json",
        "lhpac_oa_bicoherence.json",
        "lhpac_oa_spurious.json",
        "lhpac_epmc_pac.json",
        "lhpac_epmc_bicoh.json",
        "lhpac_arxiv.json",
    ],
    "ote": [
        "ote_oa_exact.json",
        "ote_oa_collision.json",
        "ote_oa_optn_hrv.json",
        "ote_oa_irrev_ord.json",
        "ote_oa_ties_parlitz.json",
        "ote_oa_ote_acronym.json",
        "ote_oa_bian_ties.json",
        "ote_oa_forbidden_title.json",
        "ote_oa_exact_title.json",
        "ote_oa_bp2002.json",
        "ote_oa_yao2019.json",
        "ote_oa_amigo.json",
        "ote_epmc_ord.json",
        "ote_epmc_trans.json",
        "ote_epmc_hrv_irrev.json",
        "ote_arxiv.json",
    ],
    "cohorts": [
        "cohort_oa_shhs.json",
        "cohort_oa_mimic.json",
        "cohort_oa_shhs_hrv.json",
        "cohort_oa_mimic_hrv.json",
        "cohort_oa_shhs_specific.json",
        "cohort_oa_shhs_sdfa.json",
        "cohort_oa_mimic4wdb.json",
        "cohort_epmc_shhs.json",
        "cohort_epmc_mimic.json",
        "cohort_epmc_shhs_nonlinear.json",
        "cohort_epmc_mimic_wfdb.json",
    ],
}


def reconstruct_abstract(inv_idx: dict[str, list[int]] | None) -> str:
    if not inv_idx or not isinstance(inv_idx, dict):
        return ""
    pos_words: list[tuple[int, str]] = []
    for word, positions in inv_idx.items():
        for pos in positions:
            pos_words.append((pos, word))
    pos_words.sort(key=lambda x: x[0])
    return " ".join(w for _, w in pos_words)


def clean_text(s: str | None) -> str:
    if not s:
        return ""
    s = re.sub(r"<[^>]+>", " ", s)
    s = re.sub(r"\s+", " ", s).strip()
    return s


def norm_doi(doi: str | None) -> str:
    if not doi:
        return ""
    d = doi.strip().lower()
    d = re.sub(r"^https?://(dx\.)?doi\.org/", "", d)
    return d


def norm_title(title: str | None) -> str:
    if not title:
        return ""
    return re.sub(r"[^a-z0-9]+", " ", title.lower()).strip()


def parse_openalex_item(item: dict[str, Any], source_file: str) -> dict[str, Any]:
    doi = norm_doi(item.get("doi") or (item.get("ids") or {}).get("doi"))
    pmid_raw = (item.get("ids") or {}).get("pmid") or ""
    pmid = pmid_raw.rstrip("/").split("/")[-1] if pmid_raw else ""
    oa_id = (item.get("id") or "").rstrip("/").split("/")[-1]
    loc = item.get("primary_location") or {}
    src = loc.get("source") or {}
    venue = src.get("display_name") or ""
    authors = [
        (a.get("author") or {}).get("display_name", "")
        for a in (item.get("authorships") or [])
        if (a.get("author") or {}).get("display_name")
    ]
    abstract = clean_text(reconstruct_abstract(item.get("abstract_inverted_index")))
    url = f"https://doi.org/{doi}" if doi else (item.get("id") or "")
    return {
        "source_db": "OpenAlex",
        "source_file": source_file,
        "title": clean_text(item.get("display_name")),
        "year": item.get("publication_year"),
        "authors": authors,
        "venue": venue,
        "cited_by_count": item.get("cited_by_count") or 0,
        "doi": doi,
        "pmid": pmid,
        "pmcid": "",
        "arxiv_id": "",
        "openalex_id": oa_id,
        "url": url,
        "abstract": abstract,
    }


def parse_epmc_item(item: dict[str, Any], source_file: str) -> dict[str, Any]:
    doi = norm_doi(item.get("doi"))
    pmid = str(item.get("pmid") or "").strip()
    pmcid = str(item.get("pmcid") or "").strip()
    authors_str = item.get("authorString") or ""
    authors = [a.strip() for a in authors_str.split(",") if a.strip()]
    journal_info = item.get("journalInfo") or {}
    journal = (journal_info.get("journal") or {}).get("title") or item.get("bookTitle") or ""
    year_raw = item.get("pubYear") or journal_info.get("yearOfPublication")
    try:
        year = int(year_raw) if year_raw else None
    except ValueError:
        year = None
    if doi:
        url = f"https://doi.org/{doi}"
    elif pmcid:
        url = f"https://europepmc.org/article/PMC/{pmcid.replace('PMC', '')}"
    elif pmid:
        url = f"https://europepmc.org/article/MED/{pmid}"
    else:
        url = ""
    return {
        "source_db": "EuropePMC",
        "source_file": source_file,
        "title": clean_text(item.get("title")),
        "year": year,
        "authors": authors,
        "venue": journal,
        "cited_by_count": int(item.get("citedByCount") or 0),
        "doi": doi,
        "pmid": pmid,
        "pmcid": pmcid,
        "arxiv_id": "",
        "openalex_id": "",
        "url": url,
        "abstract": clean_text(item.get("abstractText")),
    }


def parse_arxiv_item(item: dict[str, Any], source_file: str) -> dict[str, Any]:
    doi = norm_doi(item.get("doi"))
    raw_id = str(item.get("id") or "")
    arxiv_id = raw_id.rstrip("/").split("/abs/")[-1] if "/abs/" in raw_id else raw_id
    pub = str(item.get("published") or "")
    year = int(pub[:4]) if len(pub) >= 4 and pub[:4].isdigit() else None
    url = f"https://arxiv.org/abs/{arxiv_id}" if arxiv_id else raw_id
    return {
        "source_db": "arXiv",
        "source_file": source_file,
        "title": clean_text(item.get("title")),
        "year": year,
        "authors": item.get("authors") or [],
        "venue": item.get("journal_ref") or f"arXiv:{arxiv_id}",
        "cited_by_count": 0,
        "doi": doi,
        "pmid": "",
        "pmcid": "",
        "arxiv_id": arxiv_id,
        "openalex_id": "",
        "url": f"https://doi.org/{doi}" if doi else url,
        "abstract": clean_text(item.get("summary")),
    }


def merge_records(existing: dict[str, Any], new: dict[str, Any]) -> None:
    for k in ["doi", "pmid", "pmcid", "arxiv_id", "openalex_id", "venue"]:
        if not existing.get(k) and new.get(k):
            existing[k] = new[k]
    if new.get("cited_by_count", 0) > existing.get("cited_by_count", 0):
        existing["cited_by_count"] = new["cited_by_count"]
    if len(new.get("abstract", "")) > len(existing.get("abstract", "")):
        existing["abstract"] = new["abstract"]
    if len(new.get("authors", [])) > len(existing.get("authors", [])):
        existing["authors"] = new["authors"]
    if new["source_db"] not in existing["source_dbs"]:
        existing["source_dbs"].append(new["source_db"])
    if new["source_file"] not in existing["source_files"]:
        existing["source_files"].append(new["source_file"])
    if new.get("doi") and not existing["url"].startswith("https://doi.org/"):
        existing["url"] = f"https://doi.org/{new['doi']}"


def main() -> None:
    query_stats: dict[str, Any] = {}
    pillars: dict[str, list[dict[str, Any]]] = {}

    for pillar, filenames in PILLAR_FILES.items():
        dedup_map: dict[str, dict[str, Any]] = {}
        title_to_key: dict[str, str] = {}
        doi_to_key: dict[str, str] = {}
        pmid_to_key: dict[str, str] = {}

        for fname in filenames:
            fpath = RAW_DIR / fname
            if not fpath.exists() or fpath.stat().st_size == 0:
                query_stats[fname] = {"status": "empty_or_missing", "total_hits": 0, "returned": 0}
                continue
            try:
                data = json.loads(fpath.read_text(encoding="utf-8"))
            except json.JSONDecodeError:
                query_stats[fname] = {"status": "json_error", "total_hits": 0, "returned": 0}
                continue

            items: list[dict[str, Any]] = []
            if isinstance(data, dict) and "results" in data and "meta" in data:
                # OpenAlex
                total_hits = (data.get("meta") or {}).get("count", 0)
                raw_items = data.get("results") or []
                query_stats[fname] = {"db": "OpenAlex", "total_hits": total_hits, "returned": len(raw_items)}
                items = [parse_openalex_item(x, fname) for x in raw_items]
            elif isinstance(data, dict) and "results" in data and "hitCount" in data:
                # Europe PMC
                total_hits = data.get("hitCount", 0)
                raw_items = data.get("results") or []
                query_stats[fname] = {"db": "EuropePMC", "total_hits": total_hits, "returned": len(raw_items)}
                items = [parse_epmc_item(x, fname) for x in raw_items]
            elif isinstance(data, list):
                # arXiv
                query_stats[fname] = {"db": "arXiv", "total_hits": len(data), "returned": len(data)}
                items = [parse_arxiv_item(x, fname) for x in data]

            for rec in items:
                d = rec["doi"]
                p = rec["pmid"]
                nt = norm_title(rec["title"])
                key = None
                if d and d in doi_to_key:
                    key = doi_to_key[d]
                elif p and p in pmid_to_key:
                    key = pmid_to_key[p]
                elif nt and nt in title_to_key:
                    key = title_to_key[nt]

                if key is None:
                    key = d or (f"pmid:{p}" if p else "") or (f"arxiv:{rec['arxiv_id']}" if rec["arxiv_id"] else "") or f"title:{nt}"
                    rec_entry = dict(rec)
                    rec_entry["source_dbs"] = [rec["source_db"]]
                    rec_entry["source_files"] = [rec["source_file"]]
                    dedup_map[key] = rec_entry
                else:
                    merge_records(dedup_map[key], rec)

                if d:
                    doi_to_key[d] = key
                if p:
                    pmid_to_key[p] = key
                if nt:
                    title_to_key[nt] = key

        records = list(dedup_map.values())
        records.sort(key=lambda r: (r.get("cited_by_count", 0), r.get("year") or 0), reverse=True)
        pillars[pillar] = records

    out = {"query_stats": query_stats, "pillars": pillars}
    OUT_PATH.write_text(json.dumps(out, indent=2, ensure_ascii=False), encoding="utf-8")

    print("=== QUERY STATS ===")
    for k, v in query_stats.items():
        print(f"{k}: {v}")
    print("\n=== DEDUP COUNTS PER PILLAR ===")
    for p, recs in pillars.items():
        print(f"{p}: {len(recs)} unique records")


if __name__ == "__main__":
    main()
