# H&E-Guided Tissue and ROI Sampling for Spatial Omics in Oncology

Companion reproducibility repository for the PRISMA-ScR scoping review:

> **H&E-Guided Tissue and ROI Sampling for Spatial Omics in Oncology: A Scoping Review of Computational Methods, Reliability, and Evaluation**

This repository archives the executable PRISMA-ScR multi-track search scripts, raw retrieval counts, deduplicated screening logs, coded study extraction tables, re-audited capability matrix, verified BibTeX bibliography, vector figure-generation scripts, and Supplementary Material (Note S1, Figure S1, Tables S1–S2).

---

## Repository Structure

```text
he-spatial-sampling-review/
├── prisma/
│   ├── raw_counts.json                  # Exact per-database API retrieval counts (375 API records)
│   ├── deduplicated_records.csv         # 223 unique deduplicated API records (2016–2026)
│   ├── prisma_screening_log.csv         # Full 243-record screening audit with explicit exclusion codes
│   ├── included_studies_coded.csv       # Coded extraction table for all 50 included 2016–2026 studies/resources
│   ├── capability_matrix.csv            # 8-criterion capability matrix (11 comp. pre-acq + 2 baselines + 3 adjacent)
│   └── prisma_summary.json              # Programmatically verified summary statistics & sensitivity checks
├── scripts/
│   ├── prisma_scoping_search.py         # Reproducible PubMed, Europe PMC (incl. bioRxiv/medRxiv), & arXiv API search
│   ├── prisma_code_and_analyze.py       # Auditable PRISMA screening, coding, and sensitivity analysis
│   ├── generate_fig1_taxonomy_2d.py     # Vector generator for Figure 1 (Two-Axis Conceptual Taxonomy)
│   ├── generate_fig2_error_reliability.py   # Vector generator for Figure 2 (Error Propagation & Reliability Gap)
│   └── generate_fig3_bibliometric_capability.py # Vector generator for Figure 3 (Bibliometrics & Capability Matrix)
├── figures/
│   ├── fig1_taxonomy_2d.{pdf,png}
│   ├── fig2_error_reliability.{pdf,png}
│   └── fig3_bibliometric_capability.{pdf,png}
├── supplementary/
│   ├── supplementary.tex                # Standalone LaTeX Supplementary Material (Note S1, Fig S1, Tables S1–S2)
│   └── supplementary_search_strings.md  # Human-readable Boolean query blocks
├── benchmark/
│   ├── README.md                        # Comparative benchmark guide (methods, metrics, public cohorts, Kaggle setup)
│   ├── kaggle_spatial_sampling_benchmark.ipynb  # Turnkey Kaggle GPU/CPU notebook for standardized evaluation
│   ├── data.py                          # Unified SlideData loaders (Her2ST, Visium/.h5ad, HEST-1k, generic .npz)
│   ├── features.py                      # H&E feature extractors (histomorphometry & GPU timm/foundation backbones)
│   ├── geometry.py                      # Physical ROI/core candidate grid & strict non-overlap feasibility (F)
│   ├── methods.py                       # Published baseline & representative sampling paradigms (F1–F6 + ST Oracle + external adapter)
│   ├── metrics.py                       # Section 7.2 evaluation suite (Mol. Cosine, Recon r, Cluster Recall, Rare Recall, AUNRC)
│   ├── evaluate.py                      # End-to-end patient-disjoint runner -> CSV, Markdown, elsarticle LaTeX & SVG/PNG curves
│   └── requirements.txt                 # Optional spatial & GPU dependencies
├── bibliography/
│   └── references.bib                   # 67 verified BibTeX entries (all 50 included 2016–2026 items + 17 context refs)
└── LICENSE
```

---

## Audited PRISMA-ScR Summary (January 1, 2016 – December 30, 2026)

| PRISMA-ScR Stage | Count | Breakdown |
| :--- | ---: | :--- |
| Records identified via Track 1 + Track 2 APIs | 375 | PubMed: 138 · Europe PMC (incl. bioRxiv/medRxiv): 185 · arXiv: 52 |
| Targeted conference & snowballing records (2016–2026) | 20 | NeurIPS, ICML, MICCAI, CVPR, and reference snowballing |
| **Total records identified** | **395** | Strict 2016–2026 window (pre-2016 classics tracked as background) |
| **Unique records screened (title/abstract)** | **243** | 223 API unique + 20 snowballing |
| Excluded at title/abstract | 68 | Biological application only (26), reviews/protocols (17), non-oncology (15), superseded preprints (10) |
| **Full-text articles assessed** | **175** | Verified directly against primary publications |
| Excluded at full text | 125 | Out-of-scope methods (103), downstream non-sampling tools (22) |
| **Included 2016–2026 publications & resources** | **50** | **34 peer-reviewed (68.0%) · 16 preprints\* (32.0%)** — **35 method papers + 15 datasets/benchmarks** |

### Key Quantitative Findings
- **Recent acceleration:** 70.0% (35/50) of included publications appeared in 2024–2026 (68.8% of 2026 works remain preprints\*).
- **Functional role imbalance (method papers, $n = 35$):** 66% (23/35) act solely as signal generators, 17% (6/35) perform region prioritization or power planning, 14% (5/35) perform physical/experimental subset selection, and 3% (1/35) perform post-acquisition subsampling. Restricting strictly to peer-reviewed method papers ($n = 22$) reinforces this pattern (73% signal generators, 9% physical selection).
- **Validation & capability gaps (11 computational 2016–2026 pre-acquisition frameworks):** 5/11 report external/cross-cohort validation (Tier 2), **0/11** report prospective wet-lab spatial omics validation (Tier 4), **0/11** natively optimize heterogeneous acquisition costs $C(S) \le B$, and only **1/11** (sequential Bayesian GP design) directly incorporates uncertainty into region selection.

---

## Reproducing the Audit and Figures

All scripts use the Python 3 standard library only (no third-party Python dependencies required). PDF/PNG rendering of SVG figures uses headless Microsoft Edge or Chrome if available (SVG files are always written cleanly).

```bash
# 1. Re-run audited screening, coding, and sensitivity statistics on archived API records
python scripts/prisma_code_and_analyze.py

# 2. (Optional) Re-execute live PubMed, Europe PMC, and arXiv API queries
python scripts/prisma_scoping_search.py

# 3. Regenerate vector figures (SVG, PDF, PNG)
python scripts/generate_fig1_taxonomy_2d.py
python scripts/generate_fig2_error_reliability.py
python scripts/generate_fig3_bibliometric_capability.py
```

---

## License

This repository is released under the [MIT License](LICENSE).
