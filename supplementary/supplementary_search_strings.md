# Supplementary Note S1: Multi-Track Database Search Strings (PRISMA-ScR)

*Time window: January 1, 2016 – [Cutoff Date]*

## Concept Blocks
- **Block A (Spatial Omics & Oncology):** `"spatial transcriptomics" OR "spatial omics" OR "spatially resolved transcriptomics" OR "Visium" OR "GeoMx" OR "Xenium" OR "CosMx"` (with optional oncology terms `"tumor" OR "cancer" OR "oncology"` where needed for precision)
- **Block B (Histology Input):** `"histology" OR "histopathology" OR "whole-slide" OR "whole slide" OR "H&E" OR "hematoxylin and eosin" OR "pathology foundation model"`
- **Block C (Sampling, Design & Selection):** `"region of interest" OR "ROI selection" OR "field of view" OR "tissue core" OR "tissue microarray" OR "tissue sampling" OR "experimental design" OR "power analysis" OR "subset selection" OR "submodular" OR "determinantal point process" OR "spatial sketching" OR "active learning"`
- **Block D (Reliability & Benchmarking):** `"uncertainty quantification" OR "conformal prediction" OR "out-of-distribution" OR "cross-cohort" OR "benchmark"`

---

## Track 1 — Histology-Guided Core Track (`A AND B AND (C OR D)`)

### 1A. PubMed / MEDLINE
```text
(("spatial transcriptomics"[tiab] OR "spatial omics"[tiab] OR "spatially resolved transcriptomics"[tiab] OR "Visium"[tiab] OR "GeoMx"[tiab] OR "Xenium"[tiab] OR "CosMx"[tiab])
AND
("histology"[tiab] OR "histopathology"[tiab] OR "whole-slide"[tiab] OR "whole slide"[tiab] OR "H&E"[tiab] OR "hematoxylin and eosin"[tiab] OR "pathology foundation model"[tiab])
AND
("region of interest"[tiab] OR "ROI selection"[tiab] OR "field of view"[tiab] OR "tissue core"[tiab] OR "tissue microarray"[tiab] OR "sampling"[tiab] OR "experimental design"[tiab] OR "power analysis"[tiab] OR "subset selection"[tiab] OR "submodular"[tiab] OR "active learning"[tiab] OR "uncertainty"[tiab] OR "conformal prediction"[tiab] OR "benchmark"[tiab]))
AND ("2016/01/01"[Date - Publication] : "2026/12/31"[Date - Publication])
```

### 1B. Web of Science / Scopus / IEEE Xplore / ACM DL
```text
("spatial transcriptomics" OR "spatial omics" OR "Visium" OR "GeoMx" OR "Xenium" OR "CosMx")
AND
("H&E" OR "histology" OR "histopathology" OR "whole-slide image" OR "computational pathology")
AND
("ROI selection" OR "region of interest" OR "tissue sampling" OR "core selection" OR "FOV selection" OR "experimental design" OR "power analysis" OR "submodular" OR "determinantal point process" OR "active learning" OR "uncertainty quantification" OR "conformal prediction" OR "benchmark")
```

---

## Track 2 — Spatial Design, Subsampling & Uncertainty Track (`A AND (C_design OR D_uq)`, omitting Block B)
*Captures platform-level experimental design, power analysis, spatial sketching, and spatial expression UQ that do not require routine H&E inputs (e.g., Baker et al. 2023, Jones et al. 2024, Sun et al. 2024, Gingerich et al. 2026).*

### 2A. PubMed / MEDLINE
```text
(("spatial transcriptomics"[tiab] OR "spatial omics"[tiab] OR "spatially resolved transcriptomics"[tiab] OR "spatial genomics"[tiab])
AND
("experimental design"[tiab] OR "power analysis"[tiab] OR "spatial sketching"[tiab] OR "subset selection"[tiab] OR "submodular"[tiab] OR "field of view"[tiab] OR "region of interest selection"[tiab] OR "conformal prediction"[tiab] OR "conformal inference"[tiab] OR "uncertainty quantification"[tiab] OR "uncertainty-calibrated"[tiab]))
AND ("2016/01/01"[Date - Publication] : "2026/12/31"[Date - Publication])
```

### 2B. arXiv / bioRxiv / medRxiv Targeted Queries
- **Track 1 Preprints:** `"spatial transcriptomics" AND ("ROI selection" OR "region of interest" OR "tissue sampling" OR "virtual spatial transcriptomics") AND ("H&E" OR "histology")`
- **Track 2 Preprints:** `("spatial transcriptomics" OR "spatial omics" OR "spatial genomics") AND ("experimental design" OR "power analysis" OR "spatial sketching" OR "submodular" OR "conformal prediction" OR "confidence quantification")`

---

## PRISMA-ScR Count Sheet (Fill After Running Final Exports)
- `[N_retrieved]`: Total raw records returned across Track 1 + Track 2 + snowballing
- `[N_dedup]`: Unique records after DOI/title deduplication
- `[N_fulltext]`: Full-text articles assessed for eligibility
- `[N_included]`: Final included primary studies (`[N_peer]` peer-reviewed + `[N_preprint]` preprints)
