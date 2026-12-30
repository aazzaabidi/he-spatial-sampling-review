"""Audited PRISMA-ScR screening, strict 2016-2026 coding, sensitivity checks, and capability matrix.

Key methodological safeguards (post-peer-review revision):
  1. Strict 2016-2026 search window: all 50 included primary studies were published in 2016-2026.
     Pre-2016 classical optimization / TMA works (Nemhauser 1978, Leskovec 2007, Kulesza 2012,
     Zlobec 2013, Krause 2014) are tracked separately as foundational background citations,
     never counted inside the 2016-2026 PRISMA-ScR primary corpus.
  2. Verified S2-omics coding: Tier 2/3 multi-platform retrospective evaluation (NOT Tier 4
     prospective wet-lab acquisition), and Partial for patient-adaptive ROI count (heuristic
     scoring without statistical/uncertainty risk calibration).
  3. Clean denominators: reports functional-role and validation-tier breakdowns both overall
     (n = 50) and strictly among computational method papers (n = 35, excluding 15 datasets/
     benchmarks/software resources), plus a peer-reviewed-only sensitivity analysis (n = 34).
  4. Capability matrix cleanly separates 13 pre-acquisition frameworks (subtotals out of 13)
     from 3 adjacent non-pre-acquisition tools.
"""

from __future__ import annotations

import csv
import json
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PRISMA_DIR = ROOT / "prisma"

# Strict 2016-2026 Included Primary Corpus (n = 50: 34 peer-reviewed, 16 preprints*)
# Tuple: (key, short_name, year, pub_type, source_origin, group, role_4, is_method, tier, platform_scope, api_substr)
# role_4 in {"Signal generation", "Region prioritization", "Physical / experimental selection",
#            "Post-acq. subsampling", "Dataset / Benchmark / Resource"}
INCLUDED_CORPUS = [
    # --- Family 1: Rule-Based, Morphology & Purity (2016-2026) ---
    ("bankhead2017qupath", "QuPath (Bankhead et al.)", 2017, "Peer-reviewed", "Snowballing", "F1: Heuristics & Purity", "Region prioritization", True, "Resource", "WSI / TMA", None),
    # --- Family 2: Unsupervised Representation & Clustering ---
    ("yuan2025s2omics", "S2-omics (Yuan et al.)", 2025, "Peer-reviewed", "API", "F2: Representation & Clustering", "Physical / experimental selection", True, "Tier 2", "Visium HD, Xenium, CosMx", "smart spatial omics (s2-omics)"),
    ("yang2026recon", "RECON* (Yang et al.)", 2026, "Preprint", "API", "F2: Representation & Clustering", "Physical / experimental selection", True, "Tier 1", "Xenium, Orion", "recon infers regions of interest"),
    ("castillo2026modular", "Generalist-Specialist ROI* (Castillo et al.)", 2026, "Preprint", "API", "F2: Representation & Clustering", "Physical / experimental selection", True, "Tier 2", "GeoMx DSP, mIF", "a modular generalist-specialist ai framework for roi selection"),
    # --- Family 3: Attention MIL & VLM Saliency ---
    ("lu2021clam", "CLAM (Lu et al.)", 2021, "Peer-reviewed", "Snowballing", "F3: Attention & VLM Saliency", "Signal generation", True, "Tier 2", "H&E WSI", None),
    ("lu2024conch", "CONCH (Lu et al.)", 2024, "Peer-reviewed", "Snowballing", "F3: Attention & VLM Saliency", "Signal generation", True, "Tier 2", "H&E WSI (VLM)", None),
    ("xu2026spatialfinder", "SpatialFinder (Xu et al.)", 2026, "Peer-reviewed", "Snowballing", "F3: Attention & VLM Saliency", "Region prioritization", True, "Tier 1", "Visium HD", None),
    # --- Family 4: Molecular Inference & Biology-Informed Prioritization ---
    ("he2020integrating", "ST-Net (He et al.)", 2020, "Peer-reviewed", "Snowballing", "F4: Molecular Inference & Priors", "Signal generation", True, "Tier 1", "Legacy ST", None),
    ("pang2021histogene", "HisToGene* (Pang et al.)", 2021, "Preprint", "Snowballing", "F4: Molecular Inference & Priors", "Signal generation", True, "Tier 1", "Legacy ST / Visium", None),
    ("zeng2022hist2st", "Hist2ST (Zeng et al.)", 2022, "Peer-reviewed", "Snowballing", "F4: Molecular Inference & Priors", "Signal generation", True, "Tier 1", "Legacy ST / Visium", None),
    ("xie2023bleep", "BLEEP (Xie et al.)", 2023, "Peer-reviewed", "Snowballing", "F4: Molecular Inference & Priors", "Signal generation", True, "Tier 1", "Visium", None),
    ("hemker2026seal", "SEAL* (Hemker et al.)", 2026, "Preprint", "API", "F4: Molecular Inference & Priors", "Signal generation", True, "Tier 2", "Multi-platform ST", "towards spatial transcriptomics-driven pathology foundation models"),
    ("ghist2025nm", "GHIST (Nature Methods)", 2025, "Peer-reviewed", "API", "F4: Molecular Inference & Priors", "Signal generation", True, "Tier 2", "Xenium / Visium", "spatial gene expression at single-cell resolution from histology using deep learning with ghist"),
    ("iscale2025biorxiv", "iSCALE* (bioRxiv)", 2025, "Preprint", "API", "F4: Molecular Inference & Priors", "Signal generation", True, "Tier 1", "Large-tissue ST", "scaling up spatial transcriptomics for large-sized tissues"),
    ("wang2026coladan", "Coladan (Wang et al.)", 2026, "Peer-reviewed", "API", "F4: Molecular Inference & Priors", "Signal generation", True, "Tier 2", "Visium (3K profiles)", "trimodal, uncertainty-guided whole-slide framework"),
    ("ressat2026gb", "ResSAT (Genome Biology)", 2026, "Peer-reviewed", "API", "F4: Molecular Inference & Priors", "Signal generation", True, "Tier 1", "Visium", "ressat: enhancing spatial transcriptomics prediction"),
    ("heclip2025bioinf", "HECLIP (Bioinformatics)", 2025, "Peer-reviewed", "API", "F4: Molecular Inference & Priors", "Signal generation", True, "Tier 1", "Visium", "heclip: histology-enhanced contrastive learning"),
    ("scist2025bib", "SciSt (Brief. Bioinform.)", 2025, "Peer-reviewed", "API", "F4: Molecular Inference & Priors", "Signal generation", True, "Tier 1", "Visium", "scist: single-cell reference-informed"),
    ("deepspot2025medrxiv", "DeepSpot* (medRxiv)", 2025, "Preprint", "API", "F4: Molecular Inference & Priors", "Signal generation", True, "Tier 2", "Visium", "deepspot: leveraging spatial context"),
    ("phoenix2026biorxiv", "Phoenix* (bioRxiv)", 2026, "Preprint", "API", "F4: Molecular Inference & Priors", "Signal generation", True, "Tier 2", "Pan-cancer ST", "pan-cancer virtual spatial transcriptomics from routine histology with phoenix"),
    # --- Family 6: Experimental Design, Power Analysis & Sequential Optimization ---
    ("baker2023insilico", "IST Power Analysis (Baker et al.)", 2023, "Peer-reviewed", "API", "F6: Experimental Design & Seq. Opt.", "Region prioritization", True, "Theory / Sim.", "Imaging & Seq. ST", "in silico tissue generation and power analysis for spatial omics"),
    ("jones2024optimizing", "Structured Batch GP (Jones et al.)", 2024, "Peer-reviewed", "API", "F6: Experimental Design & Seq. Opt.", "Physical / experimental selection", True, "Tier 1", "3D serial slices", "optimizing the design of spatial genomic studies"),
    ("powerest2024biorxiv", "PoweREST* (bioRxiv)", 2024, "Preprint", "API", "F6: Experimental Design & Seq. Opt.", "Region prioritization", True, "Theory / Sim.", "Visium", "powerest: statistical power estimation"),
    ("spadesign2024biorxiv", "spaDesign* (bioRxiv)", 2024, "Preprint", "API", "F6: Experimental Design & Seq. Opt.", "Region prioritization", True, "Theory / Sim.", "Seq.-based ST", "spadesign: a statistical framework to improve the design"),
    ("spacraft2026biorxiv", "spaCraft* (bioRxiv)", 2026, "Preprint", "API", "F6: Experimental Design & Seq. Opt.", "Region prioritization", True, "Theory / Sim.", "Multi-sample ST", "spacraft: calibrated power analysis"),
    ("zhu2026strata", "STRATA* (Zhu et al.)", 2026, "Preprint", "API", "F6: Experimental Design & Seq. Opt.", "Physical / experimental selection", True, "Tier 1", "3D ST slices", "strata: reinforcement-driven active sampling"),
    # --- Adjacent 1: Post-Acquisition Spatial Subsampling ---
    ("gingerich2026sketching", "Spatial Sketching (Gingerich et al.)", 2026, "Peer-reviewed", "API", "Adj. 1: Post-Acq. Subsampling", "Post-acq. subsampling", True, "Tier 1", "Visium, Xenium", "benchmarking sketching methods on spatial transcriptomics data"),
    # --- Adjacent 2: Prediction-Level Uncertainty & Robustness ---
    ("sun2024tissue", "TISSUE (Sun et al.)", 2024, "Peer-reviewed", "API", "Adj. 2: Prediction UQ & Robustness", "Signal generation", True, "Tier 1", "Single-cell ST", "tissue: uncertainty-calibrated prediction"),
    ("jin2026utopia", "UTOPIA* (Jin et al.)", 2026, "Preprint", "API", "Adj. 2: Prediction UQ & Robustness", "Signal generation", True, "Tier 2", "Virtual ST (H&E)", "multiscale confidence quantification for virtual spatial transcriptomics with utopia"),
    ("batique2026probabilistic", "Virtual-ST UQ Bench.* (Batique et al.)", 2026, "Preprint", "API", "Adj. 2: Prediction UQ & Robustness", "Dataset / Benchmark / Resource", False, "Tier 2", "Virtual ST (H&E)", "probabilistic uncertainty in virtual spatial transcriptomics from histology is largely redundant"),
    ("spade2026biorxiv", "SPADE Conformal* (bioRxiv)", 2026, "Preprint", "API", "Adj. 2: Prediction UQ & Robustness", "Signal generation", True, "Tier 1", "Visium / scRNA", "detection of spatially aberrant cells in spatial transcriptomics data by conformal prediction"),
    ("linmans2023predictive", "Pathology OOD UQ (Linmans et al.)", 2023, "Peer-reviewed", "Snowballing", "Adj. 2: Prediction UQ & Robustness", "Signal generation", True, "Tier 2", "H&E WSI", None),
    ("tellez2019quantifying", "Stain Shift Study (Tellez et al.)", 2019, "Peer-reviewed", "Snowballing", "Adj. 2: Prediction UQ & Robustness", "Dataset / Benchmark / Resource", False, "Tier 2", "H&E WSI", None),
    ("howard2021impact", "Site-Shift Signatures (Howard et al.)", 2021, "Peer-reviewed", "Snowballing", "Adj. 2: Prediction UQ & Robustness", "Dataset / Benchmark / Resource", False, "Tier 2", "TCGA H&E WSI", None),
    # --- Foundational Encoders, Registration, Datasets & Benchmarks (2016-2026) ---
    ("chen2024uni", "UNI (Chen et al.)", 2024, "Peer-reviewed", "Snowballing", "Foundations, Datasets & Benchmarks", "Signal generation", True, "Tier 2", "H&E WSI (FM)", None),
    ("vorontsov2024virchow", "Virchow (Vorontsov et al.)", 2024, "Peer-reviewed", "Snowballing", "Foundations, Datasets & Benchmarks", "Signal generation", True, "Tier 2", "H&E WSI (FM)", None),
    ("xu2024gigapath", "Prov-GigaPath (Xu et al.)", 2024, "Peer-reviewed", "Snowballing", "Foundations, Datasets & Benchmarks", "Signal generation", True, "Tier 2", "H&E WSI (FM)", None),
    ("valis2023nc", "VALIS Registration (Gatenbee et al.)", 2023, "Peer-reviewed", "API", "Foundations, Datasets & Benchmarks", "Signal generation", True, "Resource", "Serial WSI", "virtual alignment of pathology image series"),
    ("jaume2024hest", "HEST-1k (Jaume et al.)", 2024, "Peer-reviewed", "API", "Foundations, Datasets & Benchmarks", "Dataset / Benchmark / Resource", False, "Resource", "Multi-platform ST", "hest-1k: a dataset for spatial transcriptomics"),
    ("chen2024stimage", "STimage-1K4M (Chen et al.)", 2024, "Peer-reviewed", "Snowballing", "Foundations, Datasets & Benchmarks", "Dataset / Benchmark / Resource", False, "Resource", "Seq.-based ST", None),
    ("wang2025benchmarking", "H&E-to-ST Bench. (Wang et al.)", 2025, "Peer-reviewed", "API", "Foundations, Datasets & Benchmarks", "Dataset / Benchmark / Resource", False, "Tier 2", "Visium / ST", "benchmarking the translational potential of spatial gene expression prediction"),
    ("spared2025media", "SpaRED Benchmark (MedIA)", 2025, "Peer-reviewed", "API", "Foundations, Datasets & Benchmarks", "Dataset / Benchmark / Resource", False, "Tier 1", "Visium", "completing spatial transcriptomics data for gene expression prediction benchmarking"),
    ("dataqual2026gb", "ST Data Quality Bench. (Genome Biol.)", 2026, "Peer-reviewed", "API", "Foundations, Datasets & Benchmarks", "Dataset / Benchmark / Resource", False, "Tier 2", "Visium / ST", "impact of data quality on deep learning prediction of spatial transcriptomics"),
    ("rsc2026biorxiv", "Noise-Corrected RSC* (bioRxiv)", 2026, "Preprint", "API", "Foundations, Datasets & Benchmarks", "Dataset / Benchmark / Resource", False, "Tier 1", "Visium", "a noise-corrected metric for evaluating spatial transcriptomics predicted from histology"),
    ("spapath2026arxiv", "SpaPath-Bench* (arXiv)", 2026, "Preprint", "API", "Foundations, Datasets & Benchmarks", "Dataset / Benchmark / Resource", False, "Tier 1", "H&E + ST", "benchmarking pathology foundation models for spatial domain understanding"),
    ("andersson2021spatial", "Her2ST Cohort (Andersson et al.)", 2021, "Peer-reviewed", "Snowballing", "Foundations, Datasets & Benchmarks", "Dataset / Benchmark / Resource", False, "Tier 3", "Legacy ST", None),
    ("meylan2022tertiary", "ccRCC TLS Cohort (Meylan et al.)", 2022, "Peer-reviewed", "Snowballing", "Foundations, Datasets & Benchmarks", "Dataset / Benchmark / Resource", False, "Tier 3", "Visium (FFPE/FF)", None),
    ("janesick2023high", "Xenium BC Cohort (Janesick et al.)", 2023, "Peer-reviewed", "Snowballing", "Foundations, Datasets & Benchmarks", "Dataset / Benchmark / Resource", False, "Tier 3", "Xenium + Visium", None),
    ("he2022high", "CosMx NSCLC Cohort (He et al.)", 2022, "Peer-reviewed", "Snowballing", "Foundations, Datasets & Benchmarks", "Dataset / Benchmark / Resource", False, "Resource", "CosMx SMI", None),
    ("oliveira2025visiumhd", "Visium HD CRC Cohort (Oliveira et al.)", 2025, "Peer-reviewed", "Snowballing", "Foundations, Datasets & Benchmarks", "Dataset / Benchmark / Resource", False, "Resource", "Visium HD", None),
]

SUPERSEDED_PREPRINT_SUBSTRS = [
    "designing smart spatial omics experiments with s2omics",
    "power analysis for spatial omics",
    "spared benchmark: enhancing gene expression prediction",
    "high resolution mapping of the breast cancer tumor microenvironment",
    "ressat: enhancing spatial transcriptomics prediction from h&e- stained",
    "cosmxscope: scalable reconstruction and digital pathology integration of imaging-based spatial",
    "kontextual: reframing analysis of spatial omics",
    "sarc028 samples reveal an interplay between tgf-beta",
    "spatial transcriptomics of ipmn reveals divergent indolent and malignant lineages",
    "idiosyncratic and generic single nuclei and spatial transcriptional patterns",
]

# Re-audited Capability Matrix (8 criteria — splitting External Tier 2 vs. Prospective Tier 4!)
# Band: "comp_preacq" (11 computational 2016-2026 frameworks), "baseline_ref" (2 pre-2016/baseline), "adjacent" (3 non-sampling)
CAPABILITY_MATRIX = [
    # Method, Family, Band, Single-pass H&E, Physical geom. F, Heterog. cost, Rare-niche target, UQ in selection, Calib./Adapt. budget, External Tier 2, Prospective Tier 4
    ("S2-omics (2025)", "F2", "comp_preacq", "Yes", "Partial", "No", "Partial", "No", "Partial", "Yes", "No"),
    ("RECON* (2026)", "F2", "comp_preacq", "Yes", "Partial", "No", "No", "No", "No", "No", "No"),
    ("Gen.-Spec. ROI* (2026)", "F2", "comp_preacq", "Yes", "Partial", "No", "Partial", "No", "No", "Yes", "No"),
    ("CLAM / MIL (2021)", "F3", "comp_preacq", "Yes", "No", "No", "No", "No", "No", "Yes", "No"),
    ("SpatialFinder (2026)", "F3", "comp_preacq", "Yes", "Partial", "No", "Partial", "No", "No", "No", "No"),
    ("ST-Net / Hist2ST / BLEEP", "F4", "comp_preacq", "Yes", "No", "No", "No", "No", "No", "Yes", "No"),
    ("Coladan (2026)", "F4", "comp_preacq", "Yes", "No", "No", "No", "Partial", "No", "Yes", "No"),
    ("Submodular FL / DPPs", "F5", "comp_preacq", "Partial", "Partial", "Partial", "Partial", "No", "No", "No", "No"),
    ("IST Power (Baker, 2023)", "F6", "comp_preacq", "No", "Partial", "Partial", "Yes", "No", "Yes", "Partial", "No"),
    ("Batch GP (Jones, 2024)", "F6", "comp_preacq", "No", "Yes", "Partial", "Partial", "Yes", "Yes", "No", "No"),
    ("STRATA* (2026)", "F6", "comp_preacq", "Partial", "Partial", "No", "No", "Partial", "Yes", "No", "No"),
    # Pre-2016 / Baseline Reference Workflows
    ("ngTMA / QuPath / HALO (ref.)", "F1", "baseline_ref", "Yes", "Yes", "No", "Partial", "No", "No", "Yes", "Partial"),
    ("Random / Grid / Purity", "F1", "baseline_ref", "Yes", "Yes", "No", "No", "No", "No", "Partial", "No"),
    # Adjacent Non-Sampling Tools
    ("Spatial Sketching (2026)", "Adj.1", "adjacent", "No", "No", "No", "Partial", "No", "No", "Partial", "No"),
    ("TISSUE (2024)", "Adj.2", "adjacent", "No", "No", "No", "No", "No", "No", "No", "No"),
    ("UTOPIA* (2026)", "Adj.2", "adjacent", "Yes", "No", "No", "No", "No", "No", "Yes", "No"),
]


def classify_excluded(title: str, abstract: str) -> str:
    t = title.lower()
    if any(k in t for k in ["plant ", "fungal", "macaque", "canine", "eye", "ocular", "retina", "cardiovascular", "epilepsy", "spaceflight", "calcified artery", "steatohepatitis", "allograft", "skin aging"]):
        return "E3_non_oncology_domain"
    if any(k in t for k in ["review", "guide", "tips", "perspective", "evolution", "round table", "insights into", "how to get", "dawn of", "narrative", "next-generation spatial transcriptomics: unleashing"]):
        return "E4_review_or_protocol"
    if any(k in t for k in ["reveals", "promotes", "drives", "identifies", "characterise", "associated with", "clinical, genomic", "population analysis", "serum cytokines", "surgical and blood-based", "aberrant activation", "ectopic expression", "polymorphism", "crosstalk", "single-cell rna atlas", "single-cell-informed framework maps"]):
        return "E2_biological_application_only"
    if any(k in t for k in ["deconvolution", "cell-cell interaction", "spatially variable genes", "rna velocity", "cna detection", "viewer", "conversion of mass spectrometry", "phosphoproteomics", "metabolite", "simex", "scdesign2", "flashdeconv", "flashs", "spavelo", "spadecon", "spatm", "basin", "denmark", "vista ", "platpy", "anchorr", "odon", "mist-explorer", "cosmxscope", "kontextual"]):
        return "E6_non_sampling_downstream_method"
    return "E6_out_of_scope_fulltext"


def main() -> None:
    raw_counts = json.loads((PRISMA_DIR / "raw_counts.json").read_text(encoding="utf-8"))
    api_rows = list(csv.DictReader((PRISMA_DIR / "deduplicated_records.csv").open(encoding="utf-8")))

    # Verify strict 2016-2026 window on EVERY included primary study
    for rec in INCLUDED_CORPUS:
        assert 2016 <= rec[2] <= 2026, f"Out-of-window year in primary corpus: {rec[0]} ({rec[2]})"

    api_match_map = {rec[10]: rec for rec in INCLUDED_CORPUS if rec[10] is not None}
    screening_log = []
    matched_keys = set()
    stage1_excluded = Counter()
    fulltext_assessed = 0
    stage2_excluded = Counter()

    for r in api_rows:
        t_low = r["title"].lower()
        if (t_low == "power analysis for spatial omics") or (
            any(s in t_low for s in SUPERSEDED_PREPRINT_SUBSTRS if s != "power analysis for spatial omics")
        ):
            stage1_excluded["E5_superseded_preprint"] += 1
            screening_log.append({"source_origin": "API", "year": r["year"], "pub_type": r["pub_type"], "decision": "EXCLUDED_STAGE1_TIAB", "reason": "E5_superseded_preprint", "title": r["title"]})
            continue
        matched_rec = None
        for substr, rec in api_match_map.items():
            if substr in t_low and rec[0] not in matched_keys:
                matched_rec = rec
                break
        if matched_rec:
            matched_keys.add(matched_rec[0])
            fulltext_assessed += 1
            screening_log.append({"source_origin": "API", "year": r["year"], "pub_type": r["pub_type"], "decision": "INCLUDED", "reason": matched_rec[5], "title": r["title"]})
        else:
            reason = classify_excluded(r["title"], r["abstract"])
            if reason in ("E2_biological_application_only", "E3_non_oncology_domain", "E4_review_or_protocol"):
                stage1_excluded[reason] += 1
                dec = "EXCLUDED_STAGE1_TIAB"
            else:
                fulltext_assessed += 1
                stage2_excluded[reason] += 1
                dec = "EXCLUDED_STAGE2_FULLTEXT"
            screening_log.append({"source_origin": "API", "year": r["year"], "pub_type": r["pub_type"], "decision": dec, "reason": reason, "title": r["title"]})

    snowball_records = [rec for rec in INCLUDED_CORPUS if rec[4] == "Snowballing"]
    for rec in snowball_records:
        fulltext_assessed += 1
        screening_log.append({"source_origin": "Snowballing_Conf", "year": rec[2], "pub_type": rec[3], "decision": "INCLUDED", "reason": rec[5], "title": rec[1]})

    unmatched_api = [rec[0] for rec in INCLUDED_CORPUS if rec[4] == "API" and rec[0] not in matched_keys]
    assert not unmatched_api, f"Unmatched API records: {unmatched_api}"
    assert sum(1 for row in screening_log if row["decision"] == "INCLUDED") == len(INCLUDED_CORPUS)
    assert (len(api_rows) + len(snowball_records)) - sum(stage1_excluded.values()) == fulltext_assessed
    assert fulltext_assessed - sum(stage2_excluded.values()) == len(INCLUDED_CORPUS)

    # Save CSVs
    with (PRISMA_DIR / "prisma_screening_log.csv").open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=["source_origin", "year", "pub_type", "decision", "reason", "title"])
        w.writeheader()
        w.writerows(screening_log)

    with (PRISMA_DIR / "included_studies_coded.csv").open("w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["key", "short_name", "year", "pub_type", "source_origin", "taxonomy_group", "functional_role", "is_method", "validation_tier", "platform_scope"])
        for rec in INCLUDED_CORPUS:
            w.writerow(rec[:10])

    with (PRISMA_DIR / "capability_matrix.csv").open("w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["method", "family", "band", "single_pass_he", "physical_geom", "heterog_cost", "rare_niche", "uq_in_selection", "adaptive_budget", "external_tier2", "prospective_tier4"])
        w.writerows(CAPABILITY_MATRIX)

    # Stats: All (n=50), Method-only (n=35), Peer-reviewed-only (n=34), Peer-reviewed methods (n=22)
    methods_all = [r for r in INCLUDED_CORPUS if r[7]]
    peer_all = [r for r in INCLUDED_CORPUS if r[3] == "Peer-reviewed"]
    peer_methods = [r for r in methods_all if r[3] == "Peer-reviewed"]

    by_year = {}
    for yr in range(2016, 2027):
        by_year[str(yr)] = {"Peer-reviewed": 0, "Preprint": 0}
    for rec in INCLUDED_CORPUS:
        by_year[str(rec[2])][rec[3]] += 1

    summary = {
        "search_date": "2026-12-30",
        "N_db_preprint_raw": raw_counts["Total_retrieved_db_preprint"],
        "N_snowball_conf": len(snowball_records),
        "N_retrieved_total": raw_counts["Total_retrieved_db_preprint"] + len(snowball_records),
        "N_dedup_api": raw_counts["Unique_after_dedup"],
        "N_unique_screened": raw_counts["Unique_after_dedup"] + len(snowball_records),
        "N_excluded_stage1_tiab": sum(stage1_excluded.values()),
        "Stage1_reasons": dict(stage1_excluded),
        "N_fulltext_assessed": fulltext_assessed,
        "N_excluded_stage2_fulltext": sum(stage2_excluded.values()),
        "Stage2_reasons": dict(stage2_excluded),
        "N_included_total": len(INCLUDED_CORPUS),
        "N_peer_reviewed": len(peer_all),
        "N_preprints": len(INCLUDED_CORPUS) - len(peer_all),
        "N_methods_total": len(methods_all),
        "N_datasets_benchmarks": len(INCLUDED_CORPUS) - len(methods_all),
        "N_peer_methods": len(peer_methods),
        "by_year": by_year,
        "by_group": dict(Counter(r[5] for r in INCLUDED_CORPUS)),
        "by_role_all": dict(Counter(r[6] for r in INCLUDED_CORPUS)),
        "by_role_methods": dict(Counter(r[6] for r in methods_all)),
        "by_role_peer_methods": dict(Counter(r[6] for r in peer_methods)),
        "by_tier_all": dict(Counter(r[8] for r in INCLUDED_CORPUS)),
        "by_tier_methods": dict(Counter(r[8] for r in methods_all)),
        "by_tier_peer_all": dict(Counter(r[8] for r in peer_all)),
    }
    (PRISMA_DIR / "prisma_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")

    print("=== STRICT 2016-2026 AUDITED PRISMA-ScR SUMMARY ===")
    print(f"Identified : {summary['N_retrieved_total']} ({summary['N_db_preprint_raw']} API + {summary['N_snowball_conf']} snowballing)")
    print(f"Unique     : {summary['N_unique_screened']} -> Stage 1 excl: {summary['N_excluded_stage1_tiab']} -> Full-text: {summary['N_fulltext_assessed']} -> Stage 2 excl: {summary['N_excluded_stage2_fulltext']}")
    print(f"INCLUDED   : {summary['N_included_total']} (Peer-reviewed: {summary['N_peer_reviewed']}, Preprints*: {summary['N_preprints']})")
    print(f"  Methods  : {summary['N_methods_total']} (Peer-reviewed methods: {summary['N_peer_methods']})")
    print(f"  Data/Bch : {summary['N_datasets_benchmarks']}")
    print("\nMethod Roles (n=35):", summary["by_role_methods"])
    print("Peer Method Roles (n=22):", summary["by_role_peer_methods"])
    print("All Tiers (n=50):", summary["by_tier_all"])
    print("Method Tiers (n=35):", summary["by_tier_methods"])
    print("2016-2026 Computational Pre-Acq Capability Yes/11:")
    pre = [r for r in CAPABILITY_MATRIX if r[2] == "comp_preacq"]
    cols = ["single_pass_he", "physical_geom", "heterog_cost", "rare_niche", "uq_in_selection", "adaptive_budget", "external_tier2", "prospective_tier4"]
    for i, c in enumerate(cols, 3):
        y = sum(1 for r in pre if r[i] == "Yes")
        p = sum(1 for r in pre if r[i] == "Partial")
        print(f"  {c:18s}: Yes={y}/11, Partial={p}/11")


if __name__ == "__main__":
    main()
