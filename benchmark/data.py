"""Unified data structures and loaders for H&E + spatial transcriptomics cohorts.

Supports:
  1. Her2ST (Andersson et al., Nat. Commun. 2021) — 8 HER2+ breast cancer patients
  2. Standard 10x Visium / SpaceRanger folders & .h5ad files (e.g., Meylan ccRCC GSE175540)
  3. HEST-1k (.h5ad + patch embeddings from MahmoodLab/hest)
  4. Generic CSV/NPZ format for any custom cohort chosen by investigators
  5. Synthetic multi-patient tumor generator (for pipeline verification / smoke testing ONLY)
"""

from __future__ import annotations

import csv
import gzip
import json
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np


@dataclass
class SlideData:
    """Standardized representation of one paired H&E + spatial omics tissue section."""

    slide_id: str
    patient_id: str
    coords: np.ndarray  # (N_spots, 2) spatial coordinates (pixels or micrometers)
    expression: np.ndarray  # (N_spots, N_genes) log-normalized HVG expression matrix
    he_features: np.ndarray  # (N_spots, D_feat) H&E-derived embeddings or histomorphometry
    purity_score: np.ndarray  # (N_spots,) H&E-derived tumor/cellularity proxy in [0, 1]
    qc_valid: np.ndarray  # (N_spots,) bool mask (True = non-necrotic, in-tissue, artifact-free)
    st_clusters: Optional[np.ndarray] = None  # (N_spots,) int ground-truth ST transcriptional clusters
    rare_niche_mask: Optional[np.ndarray] = None  # (N_spots,) bool mask for target rare niche (e.g., TLS)
    saliency_score: Optional[np.ndarray] = None  # (N_spots,) optional diagnostic/VLM saliency proxy
    gene_names: List[str] = field(default_factory=list)
    spot_ids: List[str] = field(default_factory=list)
    image_path: Optional[str] = None
    coord_unit: str = "px"
    metadata: Dict[str, object] = field(default_factory=dict)

    @property
    def n_spots(self) -> int:
        return int(self.coords.shape[0])

    @property
    def n_genes(self) -> int:
        return int(self.expression.shape[1])


def normalize_log1p(counts: np.ndarray, target_sum: float = 1e4) -> np.ndarray:
    """Library-size normalize and log1p-transform a count matrix."""
    counts = np.asarray(counts, dtype=np.float64)
    totals = np.maximum(counts.sum(axis=1, keepdims=True), 1.0)
    normed = counts / totals * target_sum
    return np.log1p(normed)


def select_top_hvgs(expr: np.ndarray, n_top: int = 500) -> Tuple[np.ndarray, np.ndarray]:
    """Select top highly variable genes by variance-to-mean dispersion."""
    mean = expr.mean(axis=0)
    var = expr.var(axis=0)
    disp = var / np.maximum(mean, 1e-6)
    k = min(n_top, expr.shape[1])
    idx = np.argsort(disp)[::-1][:k]
    return expr[:, idx], idx


def kmeans_numpy(
    X: np.ndarray,
    n_clusters: int,
    seed: int = 42,
    max_iter: int = 60,
) -> Tuple[np.ndarray, np.ndarray]:
    """Deterministic k-means++ clustering in pure NumPy (no sklearn required)."""
    rng = np.random.default_rng(seed)
    n = X.shape[0]
    k = max(1, min(n_clusters, n))
    # k-means++ initialization
    centers = np.empty((k, X.shape[1]), dtype=np.float64)
    first = int(rng.integers(0, n))
    centers[0] = X[first]
    min_d2 = np.sum((X - centers[0]) ** 2, axis=1)
    for c in range(1, k):
        total = float(min_d2.sum())
        if total <= 1e-12:
            idx = int(rng.integers(0, n))
        else:
            probs = min_d2 / total
            idx = int(rng.choice(n, p=probs))
        centers[c] = X[idx]
        d2 = np.sum((X - centers[c]) ** 2, axis=1)
        min_d2 = np.minimum(min_d2, d2)

    labels = np.zeros(n, dtype=np.int64)
    for _ in range(max_iter):
        # Euclidean distances (n, k)
        dists = (
            np.sum(X ** 2, axis=1, keepdims=True)
            + np.sum(centers ** 2, axis=1)[None, :]
            - 2.0 * (X @ centers.T)
        )
        new_labels = np.argmin(dists, axis=1)
        if np.array_equal(new_labels, labels):
            break
        labels = new_labels
        for c in range(k):
            mask = labels == c
            if np.any(mask):
                centers[c] = X[mask].mean(axis=0)
            else:
                centers[c] = X[int(rng.integers(0, n))]
    return labels, centers


def ensure_st_clusters(slide: SlideData, n_clusters: int = 6, seed: int = 42) -> np.ndarray:
    """Return ground-truth ST transcriptional clusters (computing them via PCA+k-means if absent)."""
    if slide.st_clusters is not None:
        return slide.st_clusters
    X = slide.expression.astype(np.float64)
    X = X - X.mean(axis=0, keepdims=True)
    # Compact SVD for top PCs
    n_pcs = min(20, X.shape[0] - 1, X.shape[1])
    if n_pcs >= 2:
        u, s, _ = np.linalg.svd(X, full_matrices=False)
        pcs = u[:, :n_pcs] * s[:n_pcs]
    else:
        pcs = X
    labels, _ = kmeans_numpy(pcs, n_clusters=n_clusters, seed=seed)
    slide.st_clusters = labels
    return labels


# ---------------------------------------------------------------------------
# 1. Generic NPZ / CSV loader (works with any custom cohort)
# ---------------------------------------------------------------------------
def load_slide_npz(npz_path: str | Path) -> SlideData:
    """Load a standardized slide saved in .npz format."""
    p = Path(npz_path)
    d = np.load(p, allow_pickle=True)
    meta = json.loads(str(d["metadata"])) if "metadata" in d else {}
    return SlideData(
        slide_id=str(d["slide_id"]),
        patient_id=str(d["patient_id"]),
        coords=np.asarray(d["coords"], dtype=np.float64),
        expression=np.asarray(d["expression"], dtype=np.float64),
        he_features=np.asarray(d["he_features"], dtype=np.float64),
        purity_score=np.asarray(d["purity_score"], dtype=np.float64),
        qc_valid=np.asarray(d["qc_valid"], dtype=bool),
        st_clusters=np.asarray(d["st_clusters"], dtype=np.int64) if "st_clusters" in d and d["st_clusters"].size > 0 else None,
        rare_niche_mask=np.asarray(d["rare_niche_mask"], dtype=bool) if "rare_niche_mask" in d and d["rare_niche_mask"].size > 0 else None,
        saliency_score=np.asarray(d["saliency_score"], dtype=np.float64) if "saliency_score" in d and d["saliency_score"].size > 0 else None,
        gene_names=list(d["gene_names"]) if "gene_names" in d else [],
        spot_ids=list(d["spot_ids"]) if "spot_ids" in d else [],
        coord_unit=str(d["coord_unit"]) if "coord_unit" in d else "px",
        metadata=meta,
    )


def save_slide_npz(slide: SlideData, npz_path: str | Path) -> None:
    """Save a SlideData object to a portable .npz archive."""
    p = Path(npz_path)
    p.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(
        p,
        slide_id=slide.slide_id,
        patient_id=slide.patient_id,
        coords=slide.coords,
        expression=slide.expression,
        he_features=slide.he_features,
        purity_score=slide.purity_score,
        qc_valid=slide.qc_valid,
        st_clusters=slide.st_clusters if slide.st_clusters is not None else np.array([], dtype=np.int64),
        rare_niche_mask=slide.rare_niche_mask if slide.rare_niche_mask is not None else np.array([], dtype=bool),
        saliency_score=slide.saliency_score if slide.saliency_score is not None else np.array([], dtype=np.float64),
        gene_names=np.array(slide.gene_names, dtype=object),
        spot_ids=np.array(slide.spot_ids, dtype=object),
        coord_unit=slide.coord_unit,
        metadata=json.dumps(slide.metadata),
    )


# ---------------------------------------------------------------------------
# 2. AnnData (.h5ad) / HEST-1k / 10x Visium loader (requires anndata/scanpy)
# ---------------------------------------------------------------------------
def load_h5ad_slide(
    h5ad_path: str | Path,
    slide_id: Optional[str] = None,
    patient_id: Optional[str] = None,
    he_features: Optional[np.ndarray] = None,
    rare_niche_col: Optional[str] = None,
    rare_niche_values: Sequence[str] = ("TLS", "tls", "immune infiltrate", "Immune"),
    cluster_col: Optional[str] = None,
    purity_col: Optional[str] = None,
    n_top_genes: int = 500,
) -> SlideData:
    """Load a spatial transcriptomics slide from an .h5ad file (HEST-1k, Visium, Xenium)."""
    try:
        import anndata as ad  # type: ignore
    except ImportError as exc:
        raise ImportError(
            "Loading .h5ad files requires `anndata` (install with `pip install anndata scanpy`)."
        ) from exc

    adata = ad.read_h5ad(str(h5ad_path))
    X = adata.X.toarray() if hasattr(adata.X, "toarray") else np.asarray(adata.X, dtype=np.float64)
    if np.nanmax(X) > 30.0:  # raw counts heuristic
        X = normalize_log1p(X)
    expr_hvg, hvg_idx = select_top_hvgs(X, n_top=n_top_genes)
    gene_names = [str(adata.var_names[i]) for i in hvg_idx]

    if "spatial" in adata.obsm:
        coords = np.asarray(adata.obsm["spatial"], dtype=np.float64)[:, :2]
    elif {"pxl_col_in_fullres", "pxl_row_in_fullres"}.issubset(adata.obs.columns):
        coords = adata.obs[["pxl_col_in_fullres", "pxl_row_in_fullres"]].to_numpy(dtype=np.float64)
    elif {"x", "y"}.issubset(adata.obs.columns):
        coords = adata.obs[["x", "y"]].to_numpy(dtype=np.float64)
    else:
        raise ValueError(f"Could not find spatial coordinates in {h5ad_path}")

    n = coords.shape[0]
    if he_features is None:
        # Check common embedding slots in obsm
        for key in ("he_embeddings", "uni_embeddings", "img_features", "X_img"):
            if key in adata.obsm:
                he_features = np.asarray(adata.obsm[key], dtype=np.float64)
                break
    if he_features is None:
        raise ValueError(
            "No H&E features provided or found in adata.obsm. "
            "Extract patch embeddings first using benchmark/features.py."
        )

    # Tumor purity / cellularity proxy from H&E features or obs column
    if purity_col and purity_col in adata.obs.columns:
        purity = np.asarray(adata.obs[purity_col], dtype=np.float64)
    else:
        # Fallback: normalized L2 energy / first component of H&E feature vector
        raw = np.linalg.norm(he_features, axis=1)
        purity = (raw - raw.min()) / max(raw.max() - raw.min(), 1e-8)

    qc_valid = np.ones(n, dtype=bool)
    if "in_tissue" in adata.obs.columns:
        qc_valid &= adata.obs["in_tissue"].to_numpy().astype(bool)

    rare_mask: Optional[np.ndarray] = None
    if rare_niche_col and rare_niche_col in adata.obs.columns:
        vals = adata.obs[rare_niche_col].astype(str).to_numpy()
        target_set = {v.lower() for v in rare_niche_values}
        rare_mask = np.array([v.lower() in target_set for v in vals], dtype=bool)

    st_clusters: Optional[np.ndarray] = None
    if cluster_col and cluster_col in adata.obs.columns:
        _, st_clusters = np.unique(adata.obs[cluster_col].astype(str).to_numpy(), return_inverse=True)

    sid = slide_id or Path(h5ad_path).stem
    pid = patient_id or sid.split("_")[0]

    return SlideData(
        slide_id=sid,
        patient_id=pid,
        coords=coords,
        expression=expr_hvg,
        he_features=np.asarray(he_features, dtype=np.float64),
        purity_score=np.clip(purity, 0.0, 1.0),
        qc_valid=qc_valid,
        st_clusters=st_clusters,
        rare_niche_mask=rare_mask,
        gene_names=gene_names,
        spot_ids=[str(s) for s in adata.obs_names],
        metadata={"source": str(h5ad_path)},
    )


# ---------------------------------------------------------------------------
# 3. Her2ST Cohort Loader (Andersson et al., Nat. Commun. 2021)
# ---------------------------------------------------------------------------
def load_her2st_slide(
    counts_tsv_gz: str | Path,
    spot_selection_tsv: str | Path,
    he_features: np.ndarray,
    slide_id: str,
    annotation_tsv: Optional[str | Path] = None,
    rare_label: str = "immune infiltrate",
    n_top_genes: int = 500,
) -> SlideData:
    """Load one section from the public Her2ST dataset (Andersson et al., 2021).

    Expected files from https://github.com/almaan/her2st and Zenodo 4739739:
      - count-matrices/{slide_id}.tsv.gz
      - spot-selections/{slide_id}_selection.tsv
      - optional pathologist annotations: lbl/{slide_id}_labeled_coordinates.tsv
    """
    # Read spot coordinates
    coord_map: Dict[str, Tuple[float, float]] = {}
    with open(spot_selection_tsv, "r", encoding="utf-8") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            gx, gy = str(row["x"]).strip(), str(row["y"]).strip()
            px = float(row.get("pixel_x", row.get("new_x", gx)))
            py = float(row.get("pixel_y", row.get("new_y", gy)))
            coord_map[f"{gx}x{gy}"] = (px, py)

    # Read optional pathologist compartment labels
    label_map: Dict[str, str] = {}
    if annotation_tsv and Path(annotation_tsv).exists():
        with open(annotation_tsv, "r", encoding="utf-8") as fh:
            reader = csv.DictReader(fh, delimiter="\t")
            for row in reader:
                gx = str(round(float(row["x"])))
                gy = str(round(float(row["y"])))
                lbl = str(row.get("label", "")).strip()
                if lbl:
                    label_map[f"{gx}x{gy}"] = lbl

    # Read counts matrix (spots x genes)
    opener = gzip.open if str(counts_tsv_gz).endswith(".gz") else open
    spot_ids: List[str] = []
    rows_data: List[List[float]] = []
    with opener(counts_tsv_gz, "rt", encoding="utf-8") as fh:
        header = fh.readline().rstrip("\n").split("\t")
        gene_names = header[1:]
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            sid_spot = parts[0].strip()
            if sid_spot in coord_map:
                spot_ids.append(sid_spot)
                rows_data.append([float(v) for v in parts[1:]])

    counts = np.asarray(rows_data, dtype=np.float64)
    expr_all = normalize_log1p(counts)
    expr_hvg, hvg_idx = select_top_hvgs(expr_all, n_top=n_top_genes)
    sel_genes = [gene_names[i] for i in hvg_idx]
    coords = np.asarray([coord_map[s] for s in spot_ids], dtype=np.float64)

    if he_features.shape[0] != len(spot_ids):
        raise ValueError(
            f"he_features length ({he_features.shape[0]}) != matched spots ({len(spot_ids)}) for {slide_id}"
        )

    # Purity proxy from pathologist label if present, else H&E feature norm
    labels_list = [label_map.get(s, "unlabeled") for s in spot_ids]
    rare_mask: Optional[np.ndarray] = None
    if label_map:
        rare_mask = np.array([lbl.lower() == rare_label.lower() for lbl in labels_list], dtype=bool)
        if not np.any(rare_mask):
            rare_mask = None
        qc_valid = np.array([lbl.lower() != "undetermined" for lbl in labels_list], dtype=bool)
    else:
        qc_valid = np.ones(len(spot_ids), dtype=bool)

    feat_norm = np.linalg.norm(he_features, axis=1)
    purity = (feat_norm - feat_norm.min()) / max(feat_norm.max() - feat_norm.min(), 1e-8)

    patient_id = slide_id[0]  # Her2ST convention: A1..A6 -> patient A, B1..B6 -> patient B, etc.
    return SlideData(
        slide_id=slide_id,
        patient_id=patient_id,
        coords=coords,
        expression=expr_hvg,
        he_features=he_features,
        purity_score=purity,
        qc_valid=qc_valid,
        rare_niche_mask=rare_mask,
        gene_names=sel_genes,
        spot_ids=spot_ids,
        metadata={"dataset": "Her2ST", "pathologist_labels": labels_list},
    )


# ---------------------------------------------------------------------------
# 4. Synthetic Multi-Patient Tumor Generator (STRICTLY FOR PIPELINE SMOKE TESTS)
# ---------------------------------------------------------------------------
def generate_synthetic_cohort(
    n_patients: int = 6,
    grid_side: int = 28,
    n_genes: int = 120,
    feat_dim: int = 32,
    n_compartments: int = 5,
    rare_niche_frac: float = 0.03,
    seed: int = 2026,
) -> List[SlideData]:
    """Generate a realistic synthetic multi-patient cohort to verify the benchmark pipeline.

    IMPORTANT: Used ONLY for software testing and demonstration of code execution.
    Never report synthetic numbers as biological findings.
    """
    rng = np.random.default_rng(seed)

    # Shared biological prototypes across patients (with patient-specific batch shift)
    gene_prototypes = rng.gamma(shape=1.5, scale=0.8, size=(n_compartments + 1, n_genes))
    # Last prototype = rare biological niche (e.g., TLS-like immune niche)
    gene_prototypes[-1, :20] += 3.5

    # H&E morphology prototypes (partially correlated with biology, reflecting histological identifiability ceiling!)
    he_prototypes = rng.normal(0.0, 1.0, size=(n_compartments + 1, feat_dim))
    # Make two transcriptional compartments share similar H&E morphology (identifiability ceiling!)
    he_prototypes[1] = 0.8 * he_prototypes[0] + 0.2 * rng.normal(0.0, 1.0, size=feat_dim)
    # Rare niche has a subtle but detectable H&E signature
    he_prototypes[-1] = rng.normal(0.0, 1.2, size=feat_dim)

    slides: List[SlideData] = []
    xs, ys = np.meshgrid(np.linspace(0, 10000, grid_side), np.linspace(0, 10000, grid_side))
    base_coords = np.column_stack([xs.ravel(), ys.ravel()])

    for p in range(n_patients):
        # Elliptical tissue mask
        cx, cy = 5000.0 + rng.uniform(-400, 400), 5000.0 + rng.uniform(-400, 400)
        rx, ry = rng.uniform(3600, 4500), rng.uniform(3400, 4300)
        in_tissue = ((base_coords[:, 0] - cx) / rx) ** 2 + ((base_coords[:, 1] - cy) / ry) ** 2 <= 1.0
        coords = base_coords[in_tissue].copy()
        n = coords.shape[0]

        # Spatially smooth Voronoi compartments
        anchors = coords[rng.choice(n, size=n_compartments, replace=False)]
        d2 = np.sum((coords[:, None, :] - anchors[None, :, :]) ** 2, axis=2)
        comp = np.argmin(d2, axis=1)

        # Inject 1-2 spatially compact rare niches (~rare_niche_frac of tissue)
        rare_mask = np.zeros(n, dtype=bool)
        target_rare = max(6, int(round(rare_niche_frac * n)))
        niche_center = coords[int(rng.integers(0, n))]
        dist_niche = np.linalg.norm(coords - niche_center, axis=1)
        rare_idx = np.argsort(dist_niche)[:target_rare]
        rare_mask[rare_idx] = True
        comp[rare_mask] = n_compartments  # rare niche cluster id

        # Patient-specific batch shift (tests cross-patient generalization)
        patient_gene_shift = rng.normal(0.0, 0.25, size=(1, n_genes))
        patient_he_shift = rng.normal(0.0, 0.35, size=(1, feat_dim))

        expr = np.maximum(
            0.0,
            gene_prototypes[comp] + patient_gene_shift + rng.normal(0.0, 0.45, size=(n, n_genes)),
        )
        he_feat = (
            he_prototypes[comp] + patient_he_shift + rng.normal(0.0, 0.55, size=(n, feat_dim))
        )

        # Tumor purity proxy: high in compartments 0 & 1 (dominant tumor bulk), moderate in stroma, lower in rare immune niche
        base_purity = np.where(np.isin(comp, [0, 1]), 0.82, np.where(comp == n_compartments, 0.38, 0.45))
        purity = np.clip(base_purity + rng.normal(0.0, 0.08, size=n), 0.05, 0.99)

        # Small necrotic corner excluded by QC
        qc_valid = np.ones(n, dtype=bool)
        nec_center = coords[int(rng.integers(0, n))]
        nec_idx = np.argsort(np.linalg.norm(coords - nec_center, axis=1))[: max(4, int(0.04 * n))]
        qc_valid[nec_idx] = False
        rare_mask[nec_idx] = False

        slides.append(
            SlideData(
                slide_id=f"SYN_P{p + 1:02d}",
                patient_id=f"P{p + 1:02d}",
                coords=coords,
                expression=expr,
                he_features=he_feat,
                purity_score=purity,
                qc_valid=qc_valid,
                st_clusters=comp,
                rare_niche_mask=rare_mask,
                gene_names=[f"GENE_{g:03d}" for g in range(n_genes)],
                spot_ids=[f"S_{i:04d}" for i in range(n)],
                coord_unit="um",
                metadata={"synthetic": True},
            )
        )
    return slides
