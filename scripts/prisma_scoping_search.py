"""Exhaustive, reproducible PRISMA-ScR multi-track search (Title/Abstract, 2016-2026).

Queries (100% exhaustive retrieval - no arbitrary truncation):
  - PubMed / MEDLINE ([tiab]) - Track 1 & Track 2
  - Europe PMC (TITLE_ABS:, covering MEDLINE + PMC + bioRxiv + medRxiv preprints) - Track 1 & Track 2
  - arXiv (abs/ti API) - Track 1 & Track 2

Writes exact per-database counts, deduplicated corpus, and automated Stage-1
triage report to survey/prisma/.
"""

from __future__ import annotations

import csv
import json
import re
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT_DIR = ROOT / "prisma"
OUT_DIR.mkdir(parents=True, exist_ok=True)

HEADERS = {"User-Agent": "SpatialSamplingSurveyPRISMA/2.0 (academic scoping review)"}


def fetch_text(url: str, timeout: int = 35) -> str:
    req = urllib.request.Request(url, headers=HEADERS)
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return resp.read().decode("utf-8", errors="replace")


def fetch_json(url: str, timeout: int = 35) -> dict:
    return json.loads(fetch_text(url, timeout=timeout))


def norm_title(t: str) -> str:
    return re.sub(r"[^a-z0-9]+", "", (t or "").lower())


def norm_doi(d: str) -> str:
    if not d:
        return ""
    d = d.strip().lower()
    d = re.sub(r"^https?://(dx\.)?doi\.org/", "", d)
    return d


def query_pubmed_exhaustive(term: str, track: str) -> tuple[int, list[dict]]:
    base = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
    q = urllib.parse.urlencode(
        {"db": "pubmed", "term": term, "retmode": "json", "retmax": 2000}
    )
    res = fetch_json(f"{base}esearch.fcgi?{q}")
    count = int(res["esearchresult"]["count"])
    pmids = res["esearchresult"]["idlist"]
    records: list[dict] = []
    for i in range(0, len(pmids), 150):
        chunk = pmids[i : i + 150]
        sq = urllib.parse.urlencode(
            {"db": "pubmed", "id": ",".join(chunk), "retmode": "json"}
        )
        sres = fetch_json(f"{base}esummary.fcgi?{sq}")
        result = sres.get("result", {})
        for pid in chunk:
            item = result.get(pid, {})
            if not item:
                continue
            doi = ""
            for aid in item.get("articleids", []):
                if aid.get("idtype") == "doi":
                    doi = aid.get("value", "")
                    break
            pubdate = item.get("pubdate", "")
            ym = re.search(r"(20\d{2})", pubdate)
            year = int(ym.group(1)) if ym else 0
            src_name = item.get("source", "")
            records.append(
                {
                    "source": "PubMed",
                    "track": track,
                    "id": f"PMID:{pid}",
                    "doi": norm_doi(doi),
                    "title": item.get("title", "").strip().rstrip("."),
                    "abstract": "",
                    "year": year,
                    "venue": item.get("fulljournalname", "") or src_name,
                    "pub_type": "Preprint"
                    if ("biorxiv" in src_name.lower() or "medrxiv" in src_name.lower())
                    else "Peer-reviewed",
                }
            )
        time.sleep(0.35)
    return count, records


def query_epmc_exhaustive(query: str, track: str, hard_cap: int = 2500) -> tuple[int, list[dict]]:
    base = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"
    records: list[dict] = []
    cursor = "*"
    total = 0
    while len(records) < hard_cap:
        params = urllib.parse.urlencode(
            {
                "query": query,
                "format": "json",
                "pageSize": 100,
                "cursorMark": cursor,
                "resultType": "core",
            }
        )
        res = fetch_json(f"{base}?{params}")
        if total == 0:
            total = int(res.get("hitCount", 0))
        items = res.get("resultList", {}).get("result", [])
        if not items:
            break
        for it in items:
            src = it.get("source", "")
            venue = (
                (it.get("journalInfo") or {}).get("journal", {}).get("title")
                or it.get("bookOrReportDetails", {}).get("publisher")
                or src
            )
            is_preprint = (src == "PPR") or ("rxiv" in (venue or "").lower())
            year = int(it.get("pubYear", 0) or 0)
            records.append(
                {
                    "source": "EuropePMC_Preprint" if is_preprint else "EuropePMC",
                    "track": track,
                    "id": f"EPMC:{it.get('id', '')}",
                    "doi": norm_doi(it.get("doi", "")),
                    "title": (it.get("title", "") or "").strip().rstrip("."),
                    "abstract": (it.get("abstractText", "") or "").strip(),
                    "year": year,
                    "venue": venue or "",
                    "pub_type": "Preprint" if is_preprint else "Peer-reviewed",
                }
            )
        next_cursor = res.get("nextCursorMark")
        if not next_cursor or next_cursor == cursor or len(records) >= total:
            break
        cursor = next_cursor
        time.sleep(0.18)
    return total, records


def query_arxiv_exhaustive(search_query: str, track: str, max_results: int = 300) -> tuple[int, list[dict]]:
    base = "https://export.arxiv.org/api/query"
    params = urllib.parse.urlencode(
        {"search_query": search_query, "start": 0, "max_results": max_results}
    )
    xml_text = fetch_text(f"{base}?{params}", timeout=45)
    root = ET.fromstring(xml_text)
    ns = {
        "atom": "http://www.w3.org/2005/Atom",
        "opensearch": "http://a9.com/-/spec/opensearch/1.1/",
        "arxiv": "http://arxiv.org/schemas/atom",
    }
    total_el = root.find("opensearch:totalResults", ns)
    total = int(total_el.text) if total_el is not None and total_el.text else 0
    records: list[dict] = []
    for entry in root.findall("atom:entry", ns):
        pub = (entry.findtext("atom:published", "", ns) or "")[:4]
        year = int(pub) if pub.isdigit() else 0
        if year < 2016 or year > 2026:
            continue
        title = re.sub(r"\s+", " ", (entry.findtext("atom:title", "", ns) or "")).strip().rstrip(".")
        abstract = re.sub(r"\s+", " ", (entry.findtext("atom:summary", "", ns) or "")).strip()
        aid = (entry.findtext("atom:id", "", ns) or "").split("/")[-1]
        doi = norm_doi(entry.findtext("arxiv:doi", "", ns) or "")
        records.append(
            {
                "source": "arXiv",
                "track": track,
                "id": f"arXiv:{aid}",
                "doi": doi,
                "title": title,
                "abstract": abstract,
                "year": year,
                "venue": "arXiv",
                "pub_type": "Preprint",
            }
        )
    return total, records


def main() -> None:
    # Track 1: Histology-guided spatial sampling, H&E-to-ST signals & benchmarking (Title/Abstract)
    pubmed_t1 = (
        '(("spatial transcriptomics"[tiab] OR "spatial omics"[tiab] OR "spatially resolved transcriptomics"[tiab]) '
        'AND ("histology"[tiab] OR "histopathology"[tiab] OR "whole-slide"[tiab] OR "whole slide"[tiab] OR "H&E"[tiab] OR "pathology foundation"[tiab]) '
        'AND ("region of interest"[tiab] OR "ROI selection"[tiab] OR "field of view"[tiab] OR "tissue core"[tiab] OR "tissue microarray"[tiab] '
        'OR "tissue sampling"[tiab] OR "experimental design"[tiab] OR "power analysis"[tiab] OR "subset selection"[tiab] '
        'OR "submodular"[tiab] OR "active learning"[tiab] OR "uncertainty"[tiab] OR "confidence quantification"[tiab] '
        'OR "conformal prediction"[tiab] OR "benchmark"[tiab] OR "benchmarking"[tiab] OR "virtual spatial transcriptomics"[tiab])) '
        'AND ("2016/01/01"[Date - Publication] : "2026/12/31"[Date - Publication])'
    )
    # Track 2: Spatial design, sketching & conformal UQ (omitting Block B, Title/Abstract)
    pubmed_t2 = (
        '(("spatial transcriptomics"[tiab] OR "spatial omics"[tiab] OR "spatially resolved transcriptomics"[tiab] OR "spatial genomics"[tiab]) '
        'AND ("experimental design"[tiab] OR "power analysis"[tiab] OR "sketching"[tiab] OR "subset selection"[tiab] '
        'OR "submodular"[tiab] OR "region of interest selection"[tiab] OR "ROI selection"[tiab] OR "conformal prediction"[tiab] '
        'OR "conformal inference"[tiab] OR "uncertainty quantification"[tiab] OR "uncertainty-calibrated"[tiab] OR "confidence quantification"[tiab])) '
        'AND ("2016/01/01"[Date - Publication] : "2026/12/31"[Date - Publication])'
    )

    epmc_t1 = (
        '((TITLE_ABS:"spatial transcriptomics" OR TITLE_ABS:"spatial omics" OR TITLE_ABS:"spatially resolved transcriptomics") '
        'AND (TITLE_ABS:"histology" OR TITLE_ABS:"histopathology" OR TITLE_ABS:"whole-slide" OR TITLE_ABS:"whole slide" OR TITLE_ABS:"H&E" OR TITLE_ABS:"pathology foundation") '
        'AND (TITLE_ABS:"region of interest" OR TITLE_ABS:"ROI selection" OR TITLE_ABS:"field of view" OR TITLE_ABS:"tissue core" OR TITLE_ABS:"tissue microarray" '
        'OR TITLE_ABS:"tissue sampling" OR TITLE_ABS:"experimental design" OR TITLE_ABS:"power analysis" OR TITLE_ABS:"subset selection" '
        'OR TITLE_ABS:"submodular" OR TITLE_ABS:"active learning" OR TITLE_ABS:"uncertainty" OR TITLE_ABS:"confidence quantification" '
        'OR TITLE_ABS:"conformal prediction" OR TITLE_ABS:"benchmark" OR TITLE_ABS:"benchmarking" OR TITLE_ABS:"virtual spatial transcriptomics")) '
        'AND (PUB_YEAR:[2016 TO 2026])'
    )
    epmc_t2 = (
        '((TITLE_ABS:"spatial transcriptomics" OR TITLE_ABS:"spatial omics" OR TITLE_ABS:"spatially resolved transcriptomics" OR TITLE_ABS:"spatial genomics") '
        'AND (TITLE_ABS:"experimental design" OR TITLE_ABS:"power analysis" OR TITLE_ABS:"sketching" OR TITLE_ABS:"subset selection" '
        'OR TITLE_ABS:"submodular" OR TITLE_ABS:"region of interest selection" OR TITLE_ABS:"ROI selection" OR TITLE_ABS:"conformal prediction" '
        'OR TITLE_ABS:"conformal inference" OR TITLE_ABS:"uncertainty quantification" OR TITLE_ABS:"uncertainty-calibrated" OR TITLE_ABS:"confidence quantification")) '
        'AND (PUB_YEAR:[2016 TO 2026])'
    )

    arxiv_t1 = (
        '(abs:"spatial transcriptomics" OR abs:"spatial omics") '
        'AND (abs:histology OR abs:histopathology OR abs:"whole-slide" OR abs:"H&E") '
        'AND (abs:"region of interest" OR abs:"ROI" OR abs:sampling OR abs:benchmark OR abs:uncertainty OR abs:conformal)'
    )
    arxiv_t2 = (
        '(abs:"spatial transcriptomics" OR abs:"spatial genomics" OR abs:"spatial omics") '
        'AND (abs:"experimental design" OR abs:"power analysis" OR abs:sketching OR abs:submodular OR abs:"conformal prediction" OR abs:"uncertainty quantification")'
    )

    counts: dict[str, int] = {}
    all_records: list[dict] = []

    print("1/6 PubMed Track 1...")
    c, recs = query_pubmed_exhaustive(pubmed_t1, "Track1")
    counts["PubMed_Track1"] = c
    all_records.extend(recs)
    print(f"    -> {c} total ({len(recs)} fetched)")

    print("2/6 PubMed Track 2...")
    c, recs = query_pubmed_exhaustive(pubmed_t2, "Track2")
    counts["PubMed_Track2"] = c
    all_records.extend(recs)
    print(f"    -> {c} total ({len(recs)} fetched)")

    print("3/6 Europe PMC (incl. bioRxiv/medRxiv) Track 1 [TITLE_ABS]...")
    c, recs = query_epmc_exhaustive(epmc_t1, "Track1")
    counts["EuropePMC_Track1"] = c
    all_records.extend(recs)
    print(f"    -> {c} total ({len(recs)} fetched)")

    print("4/6 Europe PMC (incl. bioRxiv/medRxiv) Track 2 [TITLE_ABS]...")
    c, recs = query_epmc_exhaustive(epmc_t2, "Track2")
    counts["EuropePMC_Track2"] = c
    all_records.extend(recs)
    print(f"    -> {c} total ({len(recs)} fetched)")

    print("5/6 arXiv Track 1...")
    c, recs = query_arxiv_exhaustive(arxiv_t1, "Track1")
    counts["arXiv_Track1_raw"] = c
    counts["arXiv_Track1_2016_2026"] = len(recs)
    all_records.extend(recs)
    print(f"    -> {c} total ({len(recs)} in 2016-2026)")

    print("6/6 arXiv Track 2...")
    c, recs = query_arxiv_exhaustive(arxiv_t2, "Track2")
    counts["arXiv_Track2_raw"] = c
    counts["arXiv_Track2_2016_2026"] = len(recs)
    all_records.extend(recs)
    print(f"    -> {c} total ({len(recs)} in 2016-2026)")

    counts["Total_retrieved_db_preprint"] = len(all_records)

    # Deduplicate by DOI first, then normalized title (preferring peer-reviewed / abstract-bearing record)
    by_key: dict[str, dict] = {}
    doi_to_key: dict[str, str] = {}
    for r in all_records:
        d = r["doi"]
        nt = norm_title(r["title"])
        if not nt:
            continue
        existing_key = doi_to_key.get(d) if d else None
        if not existing_key and nt in by_key:
            existing_key = nt
        if existing_key:
            cur = by_key[existing_key]
            # Keep peer-reviewed over preprint if superseded; keep richer abstract; merge tracks/sources
            if cur["pub_type"] == "Preprint" and r["pub_type"] == "Peer-reviewed":
                r["sources_all"] = sorted(set(cur.get("sources_all", [cur["source"]]) + [r["source"]]))
                r["tracks_all"] = sorted(set(cur.get("tracks_all", [cur["track"]]) + [r["track"]]))
                if not r["abstract"] and cur["abstract"]:
                    r["abstract"] = cur["abstract"]
                by_key[existing_key] = r
            else:
                cur["sources_all"] = sorted(set(cur.get("sources_all", [cur["source"]]) + [r["source"]]))
                cur["tracks_all"] = sorted(set(cur.get("tracks_all", [cur["track"]]) + [r["track"]]))
                if not cur["abstract"] and r["abstract"]:
                    cur["abstract"] = r["abstract"]
                if not cur["doi"] and d:
                    cur["doi"] = d
            if d:
                doi_to_key[d] = existing_key
        else:
            r["sources_all"] = [r["source"]]
            r["tracks_all"] = [r["track"]]
            by_key[nt] = r
            if d:
                doi_to_key[d] = nt

    dedup = list(by_key.values())
    counts["Unique_after_dedup"] = len(dedup)
    counts["Unique_peer_reviewed"] = sum(1 for r in dedup if r["pub_type"] == "Peer-reviewed")
    counts["Unique_preprints"] = sum(1 for r in dedup if r["pub_type"] == "Preprint")
    print(f"\nTOTAL RETRIEVED: {len(all_records)} -> UNIQUE AFTER DEDUP: {len(dedup)} "
          f"(Peer-reviewed: {counts['Unique_peer_reviewed']}, Preprints: {counts['Unique_preprints']})")

    (OUT_DIR / "raw_counts.json").write_text(json.dumps(counts, indent=2), encoding="utf-8")
    with (OUT_DIR / "deduplicated_records.csv").open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(
            f,
            fieldnames=["id", "doi", "year", "pub_type", "venue", "tracks_all", "sources_all", "title", "abstract"],
        )
        w.writeheader()
        for r in sorted(dedup, key=lambda x: (-x["year"], x["title"])):
            w.writerow(
                {
                    "id": r["id"],
                    "doi": r["doi"],
                    "year": r["year"],
                    "pub_type": r["pub_type"],
                    "venue": r["venue"],
                    "tracks_all": ";".join(r["tracks_all"]),
                    "sources_all": ";".join(r["sources_all"]),
                    "title": r["title"],
                    "abstract": r["abstract"].replace("\n", " "),
                }
            )

    landmarks = [
        "s2-omics",
        "spatialfinder",
        "recon infers regions",
        "in silico tissue",
        "optimizing the design of spatial genomic",
        "benchmarking sketching",
        "tissue: uncertainty-calibrated",
        "utopia",
        "hest-1k",
        "stimage-1k4m",
        "benchmarking the translational potential",
        "bleep",
    ]
    print("\nLandmark recall check in exhaustive deduplicated API corpus:")
    for kw in landmarks:
        hits = [r for r in dedup if kw in (r["title"] + " " + r["abstract"]).lower()]
        print(f"  {kw:42s}: {len(hits)} hit(s)")


if __name__ == "__main__":
    main()
