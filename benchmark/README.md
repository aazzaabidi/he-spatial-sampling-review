# Standardized Comparative Benchmark for H&E-Guided Spatial ROI Sampling

This directory provides a clean, modular, **patient-disjoint** comparative evaluation framework aligned with **Sections 3, 5, and 7** of our scoping review:

> *H&E-Guided Tissue and ROI Sampling for Spatial Omics in Oncology: A Scoping Review of Computational Methods, Reliability, and Evaluation*

It lets investigators compare published H&E-guided ROI-selection paradigms **on the exact same cohort, under identical physical non-overlap geometry ($\mathcal{F}$), using the exact evaluation metrics defined in Section 7.2**, and automatically outputs a paper-ready comparison table (CSV, Markdown, and Elsevier `elsarticle` LaTeX) plus budget-efficiency curves.

---

## 1. Compared Methods (Spanning Taxonomy Families F1–F6)

| Key | Method | Survey Family | Principle |
| :--- | :--- | :--- | :--- |
| `random` | Random Feasible | **F1 (Heuristic)** | Uniform random non-overlapping ROI placement (multi-seed average) |
| `grid` | Systematic Spatial Grid | **F1 (Heuristic)** | Space-filling farthest-point placement across tissue coordinates |
| `purity` | Tumor-Purity Top-K | **F1 (Heuristic)** | Top-$K$ non-overlapping ROIs ranked by H&E cellularity/purity proxy |
| `fm_clustering` | Embedding Clustering | **F2 (Clustering)** | K-means++ clustering in H&E embedding space with feasible medoid selection (*S2-omics / RECON paradigm*) |
| `saliency_topk` | Saliency / Attention Top-K | **F3 (Saliency)** | Top-$K$ non-overlapping ROIs by morphological distinctiveness or plug-in MIL/VLM attention (*CLAM / SpatialFinder paradigm*) |
| `molecular_proxy` | H&E-to-ST Proxy (LOPO) | **F4 (Molecular Proxy)** | Strict patient-disjoint leave-one-patient-out (LOPO) Ridge H&E-to-ST predictor guiding molecular coverage & rare-niche targeting |
| `submodular_fl` | Submodular Facility Location | **F5 (Combinatorial)** | Greedy monotone submodular coverage in H&E embedding space under $\mathcal{F}$ |
| `dpp_diversity` | MAP k-DPP Diversity | **F5 (Combinatorial)** | Greedy log-determinant (Determinantal Point Process) diversity maximization under $\mathcal{F}$ |
| `gp_active` | Sequential GP Variance | **F6 (Sequential OED)** | Sequential Gaussian-process posterior variance reduction over joint spatial-morphological kernel (*Jones et al. paradigm*) |
| `oracle_st` | Constrained ST Oracle\* | **Upper Bound** | Retrospective ground-truth ST expression oracle under identical physical constraints $\mathcal{F}$ |
| `--external` | External Official Repo Adapter | **External Repo** | Evaluates ROI centers `(slide_id, x, y)` exported by official published tools (e.g., [S2-omics](https://github.com/ddb-qiwang/S2Omics), [spatial-experimental-design](https://github.com/andrewcharlesjones/spatial-experimental-design), RECON, SpatialFinder) on the exact same metrics |

---

## 2. Evaluation Metrics (Section 7.2 & Table 6)

All metrics are aggregated **at the patient level first** (avoiding multi-slide pseudoreplication):

1. **Molecular Profile Coverage:**
   - Whole-slide pseudobulk **Cosine Similarity** on top highly variable genes (HVGs).
   - **kNN Whole-Slide Reconstruction Pearson $r$** on unassayed spots (transferring expression from sampled spots via H&E similarity).
2. **Spatial & Transcriptional Diversity:**
   - **ST Cluster Recall@K:** fraction of ground-truth whole-slide ST transcriptional clusters captured by the selected $K$ ROIs.
   - **Normalized Cluster Entropy Ratio** relative to whole-slide diversity.
3. **Rare-Niche Discovery:**
   - **Rare-Niche Recall@K** and **Hit@K** (e.g., tertiary lymphoid structures [TLS] or minority immune infiltrate compartments).
   - **AUNRC:** normalized Area Under the Niche-Recovery Curve across budgets $K \in \{1, 2, 4, 6, 8\}$.
4. **Experimental Efficiency, Feasibility & Proxy Concordance:**
   - **% of Constrained ST Oracle** achieved.
   - **Overlap Violation Rate (%)** (verifies strict physical non-overlap feasibility $\mathcal{F}$).
   - **Paired Statistical Significance** vs. Random Feasible (paired Wilcoxon signed-rank / sign-flip permutation test).
   - **Proxy-vs-Sampling Concordance** (Spearman $\rho$ between slide-level H&E-to-ST gene Pearson $r$ and downstream sampling utility across patients).

---

## 3. Ready-to-Use Public Cohorts (for Kaggle / Colab / Local GPU)

| Cohort | Reference | Size & Assay | Biological Target | Public Source |
| :--- | :--- | :--- | :--- | :--- |
| **Her2ST** *(Fastest 1-click start)* | Andersson et al., *Nat. Commun.* 2021 | 8 HER2+ breast cancer patients, 36 ST sections + pathologist labels | Molecular coverage + `immune infiltrate` minority niche | [GitHub `almaan/her2st`](https://github.com/almaan/her2st) & [Zenodo `4739739`](https://zenodo.org/record/4739739) |
| **Meylan ccRCC TLS** | Meylan et al., *Immunity* 2022 | 24 Visium renal cancer sections + TLS annotations | Rare-niche discovery (Tertiary Lymphoid Structures) | [GEO `GSE175540`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE175540) |
| **HEST-1k** | Jaume et al., *NeurIPS* 2024 | 1,229 paired H&E–ST slides across 25 cancer types (Visium, Xenium, CosMx) | Multi-cancer, multi-platform cross-cohort benchmarking | [HuggingFace `MahmoodLab/hest`](https://huggingface.co/datasets/MahmoodLab/hest) (gated free access) |
| **Custom Cohort** | Investigator dataset | Any `.h5ad` / SpaceRanger Visium / `.npz` slides | User-defined compartments or rare niches | `/kaggle/input/<your-dataset>` |

---

## 4. Quick Start on Kaggle (Recommended)

1. Open [Kaggle Notebooks](https://www.kaggle.com/code) → **New Notebook** → **File → Import Notebook** and upload [`kaggle_spatial_sampling_benchmark.ipynb`](kaggle_spatial_sampling_benchmark.ipynb).
2. In the right-hand **Notebook Options** panel:
   - Set **Accelerator** to **GPU T4 x2** (optional, speeds up H&E foundation-model embedding extraction).
   - Toggle **Internet** to **ON** (to clone this repository and fetch public cohorts).
3. Select `DATASET_CHOICE` in Cell 4 (`"her2st"`, `"hest1k"`, `"custom_kaggle"`, or `"synthetic_test"`) and click **Run All**.
4. Download the generated `comparison_table.csv`, `comparison_table.md`, `comparison_table.tex`, and `budget_curves.png` from `/kaggle/working/benchmark_results/`.

---

## 5. Quick Start Locally (CLI)

```bash
# Verify the full pipeline end-to-end (synthetic smoke test ONLY — requires only NumPy)
python -m benchmark.evaluate --synthetic --budgets 1 2 4 6 8 --eval-k 6 --out-dir benchmark_smoke_test

# Run on a real cohort converted to standardized .npz slides
python -m benchmark.evaluate --npz-dir /path/to/cohort_npz --budgets 1 2 4 6 8 --eval-k 6 --shape square --out-dir results_real

# Include external ROI coordinates from an official published repository (CSV: slide_id,x,y)
python -m benchmark.evaluate --npz-dir /path/to/cohort_npz --external S2-omics=/path/to/s2omics_rois.csv --out-dir results_real
```
