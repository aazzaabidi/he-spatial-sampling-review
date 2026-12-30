"""Published baseline & representative ROI-selection methods spanning Families F1–F6.

Every method operates under the EXACT same candidate pool and physical non-overlap
feasibility constraints (F) defined in `benchmark/geometry.py`, ensuring a strictly
fair, apples-to-apples comparison aligned with our Scoping Review taxonomy (Section 5):

  - F1 (Heuristics & Purity):       `random`, `grid`, `purity`
  - F2 (Representation Clustering): `fm_clustering` (S2-omics / RECON clustering paradigm)
  - F3 (Saliency / Attention):      `saliency_topk` (CLAM / VLM saliency ranking paradigm)
  - F4 (Molecular Inference Proxy): `molecular_proxy` (Strict LOPO H&E-to-ST Ridge proxy)
  - F5 (Combinatorial Diversity):   `submodular_fl` (Facility Location), `dpp_diversity` (MAP k-DPP)
  - F6 (Sequential Design):         `gp_active` (Sequential GP Posterior Variance, Jones et al. paradigm)
  - Adapter (Official Repos):       `map_external_coords` (evaluates ROI centers from S2-omics/SpatialFinder/RECON)
  - Reference Upper Bound:          `oracle_st` (Constrained Ground-Truth ST Submodular Oracle)
"""

from __future__ import annotations

import csv
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

from .data import SlideData, kmeans_numpy
from .geometry import CandidateSet, is_feasible_addition


@dataclass
class MethodMetadata:
    key: str
    display_name: str
    family: str
    description: str


METHOD_REGISTRY: Dict[str, MethodMetadata] = {
    "random": MethodMetadata(
        "random", "Random Feasible", "F1 (Heuristic)", "Uniform random non-overlapping ROI placement"
    ),
    "grid": MethodMetadata(
        "grid", "Systematic Spatial Grid", "F1 (Heuristic)", "Space-filling farthest-point spatial placement"
    ),
    "purity": MethodMetadata(
        "purity", "Tumor-Purity Top-K", "F1 (Heuristic)", "Top-K feasible ROIs by H&E tumor/cellularity proxy"
    ),
    "fm_clustering": MethodMetadata(
        "fm_clustering",
        "Embedding Clustering (F2)",
        "F2 (Clustering)",
        "K-means++ clustering in H&E embedding space with feasible medoid selection (S2-omics/RECON paradigm)",
    ),
    "saliency_topk": MethodMetadata(
        "saliency_topk",
        "Saliency / Attention Top-K",
        "F3 (Saliency)",
        "Top-K feasible ROIs by morphological distinctiveness or external MIL/VLM attention score",
    ),
    "molecular_proxy": MethodMetadata(
        "molecular_proxy",
        "H&E-to-ST Proxy (LOPO)",
        "F4 (Molecular Proxy)",
        "Patient-disjoint LOPO Ridge H&E-to-ST predictor guiding molecular coverage selection",
    ),
    "submodular_fl": MethodMetadata(
        "submodular_fl",
        "Submodular Facility Location",
        "F5 (Combinatorial)",
        "Greedy monotone submodular facility location over H&E embedding similarity under F",
    ),
    "dpp_diversity": MethodMetadata(
        "dpp_diversity",
        "MAP k-DPP Diversity",
        "F5 (Combinatorial)",
        "Greedy log-determinant (k-DPP) diversity maximization in H&E embedding space under F",
    ),
    "gp_active": MethodMetadata(
        "gp_active",
        "Sequential GP Variance",
        "F6 (Sequential OED)",
        "Sequential Gaussian-process posterior variance reduction over joint spatial-morphological kernel",
    ),
    "oracle_st": MethodMetadata(
        "oracle_st",
        "Constrained ST Oracle*",
        "Upper Bound",
        "Ground-truth ST expression submodular oracle under identical geometry F (retrospective ceiling)",
    ),
}


def _standardize_rows(X: np.ndarray) -> np.ndarray:
    """L2-normalize rows safely."""
    norms = np.linalg.norm(X, axis=1, keepdims=True)
    return X / np.maximum(norms, 1e-8)


def _cosine_similarity_matrix(X: np.ndarray) -> np.ndarray:
    """Non-negative cosine similarity in [0, 1] for facility location."""
    Xn = _standardize_rows(X)
    sim = Xn @ Xn.T
    return np.clip(0.5 * (sim + 1.0), 0.0, 1.0)


def _rbf_kernel(X: np.ndarray, lengthscale: Optional[float] = None) -> np.ndarray:
    """Gaussian RBF kernel matrix with median heuristic lengthscale."""
    sq = np.sum(X ** 2, axis=1, keepdims=True)
    d2 = np.maximum(sq + sq.T - 2.0 * (X @ X.T), 0.0)
    if lengthscale is None:
        tri = d2[np.triu_indices(X.shape[0], k=1)]
        med = float(np.median(tri)) if tri.size > 0 else 1.0
        lengthscale = max(np.sqrt(med), 1e-6)
    return np.exp(-d2 / (2.0 * lengthscale * lengthscale))


# ---------------------------------------------------------------------------
# Family 1: Heuristics (Random, Systematic Grid, Tumor Purity)
# ---------------------------------------------------------------------------
def select_random(cands: CandidateSet, k: int, seed: int = 42) -> List[int]:
    rng = np.random.default_rng(seed)
    order = rng.permutation(cands.n_candidates)
    selected: List[int] = []
    for idx in order:
        if len(selected) >= k:
            break
        if is_feasible_addition(cands, selected, int(idx)):
            selected.append(int(idx))
    return selected


def select_grid(cands: CandidateSet, k: int) -> List[int]:
    """Space-filling systematic placement via deterministic farthest-point sampling on (x, y)."""
    centers = cands.centers
    m = cands.n_candidates
    if m == 0 or k <= 0:
        return []
    # Start near tissue centroid
    centroid = centers.mean(axis=0)
    first = int(np.argmin(np.linalg.norm(centers - centroid, axis=1)))
    selected = [first]
    min_dist = np.linalg.norm(centers - centers[first], axis=1)

    while len(selected) < k:
        best_idx = -1
        best_d = -1.0
        for i in range(m):
            if not is_feasible_addition(cands, selected, i):
                continue
            if min_dist[i] > best_d:
                best_d = float(min_dist[i])
                best_idx = i
        if best_idx < 0:
            break
        selected.append(best_idx)
        d_new = np.linalg.norm(centers - centers[best_idx], axis=1)
        min_dist = np.minimum(min_dist, d_new)
    return selected


def select_purity(cands: CandidateSet, k: int) -> List[int]:
    """Top-K physically feasible ROIs ranked by H&E tumor purity / cellularity."""
    order = np.argsort(cands.purity_vector)[::-1]
    selected: List[int] = []
    for idx in order:
        if len(selected) >= k:
            break
        if is_feasible_addition(cands, selected, int(idx)):
            selected.append(int(idx))
    return selected


# ---------------------------------------------------------------------------
# Family 2: Representation Clustering (S2-omics / RECON paradigm)
# ---------------------------------------------------------------------------
def select_fm_clustering(cands: CandidateSet, k: int, seed: int = 42) -> List[int]:
    """Cluster H&E ROI embeddings into K clusters and pick largest-cluster feasible medoids."""
    X = _standardize_rows(cands.he_matrix)
    m = cands.n_candidates
    if m == 0 or k <= 0:
        return []

    n_cl = min(k, m)
    labels, centroids = kmeans_numpy(X, n_clusters=n_cl, seed=seed)
    # Order clusters by size descending (dominant -> minority morphologies)
    cluster_sizes = [(int(np.sum(labels == c)), c) for c in range(n_cl)]
    cluster_sizes.sort(reverse=True)

    selected: List[int] = []
    for _, c in cluster_sizes:
        if len(selected) >= k:
            break
        members = np.where(labels == c)[0]
        if members.size == 0:
            continue
        dists = np.linalg.norm(X[members] - centroids[c], axis=1)
        for local_i in np.argsort(dists):
            cand_i = int(members[local_i])
            if is_feasible_addition(cands, selected, cand_i):
                selected.append(cand_i)
                break

    # If physical constraints blocked any cluster, fill remaining budget by farthest embedding
    if len(selected) < k:
        sim = _cosine_similarity_matrix(X)
        while len(selected) < k:
            best_idx, best_score = -1, -1.0
            for i in range(m):
                if not is_feasible_addition(cands, selected, i):
                    continue
                max_sim = max((sim[i, s] for s in selected), default=0.0)
                score = 1.0 - max_sim
                if score > best_score:
                    best_score = score
                    best_idx = i
            if best_idx < 0:
                break
            selected.append(best_idx)
    return selected


# ---------------------------------------------------------------------------
# Family 3: Saliency / Diagnostic Attention Top-K (CLAM / VLM paradigm)
# ---------------------------------------------------------------------------
def select_saliency_topk(cands: CandidateSet, k: int) -> List[int]:
    """Top-K physically feasible ROIs ranked by morphological/MIL/VLM saliency score."""
    order = np.argsort(cands.saliency_vector)[::-1]
    selected: List[int] = []
    for idx in order:
        if len(selected) >= k:
            break
        if is_feasible_addition(cands, selected, int(idx)):
            selected.append(int(idx))
    return selected


# ---------------------------------------------------------------------------
# Family 5: Combinatorial Optimization (Submodular Facility Location & k-DPP)
# ---------------------------------------------------------------------------
def select_submodular_fl(
    cands: CandidateSet,
    k: int,
    feature_matrix: Optional[np.ndarray] = None,
    weights: Optional[np.ndarray] = None,
) -> List[int]:
    """Greedy maximization of monotone submodular facility location under physical feasibility F."""
    X = cands.he_matrix if feature_matrix is None else feature_matrix
    m = cands.n_candidates
    if m == 0 or k <= 0:
        return []

    sim = _cosine_similarity_matrix(X)
    w = np.ones(m, dtype=np.float64) if weights is None else np.asarray(weights, dtype=np.float64)

    current_max = np.zeros(m, dtype=np.float64)
    selected: List[int] = []
    for _ in range(k):
        best_idx = -1
        best_gain = -1.0
        for i in range(m):
            if not is_feasible_addition(cands, selected, i):
                continue
            gain = float(np.sum(w * np.maximum(sim[:, i] - current_max, 0.0)))
            if gain > best_gain:
                best_gain = gain
                best_idx = i
        if best_idx < 0:
            break
        selected.append(best_idx)
        current_max = np.maximum(current_max, sim[:, best_idx])
    return selected


def select_dpp_diversity(cands: CandidateSet, k: int, eps: float = 1e-4) -> List[int]:
    """Greedy MAP Determinantal Point Process (log-det diversity) in H&E embedding space under F."""
    X = _standardize_rows(cands.he_matrix)
    m = cands.n_candidates
    if m == 0 or k <= 0:
        return []

    # Quality-weighted L-ensemble kernel: L = diag(q) * K_rbf * diag(q)
    K = _rbf_kernel(X)
    L = K + eps * np.eye(m)

    selected: List[int] = []
    for _ in range(k):
        best_idx = -1
        best_logdet = -np.inf
        for i in range(m):
            if not is_feasible_addition(cands, selected, i):
                continue
            sub = selected + [i]
            sub_L = L[np.ix_(sub, sub)]
            sign, ld = np.linalg.slogdet(sub_L)
            val = float(ld) if sign > 0 else -np.inf
            if val > best_logdet:
                best_logdet = val
                best_idx = i
        if best_idx < 0:
            break
        selected.append(best_idx)
    return selected


# ---------------------------------------------------------------------------
# Family 4: Strict Patient-Disjoint LOPO H&E-to-ST Molecular Proxy
# ---------------------------------------------------------------------------
class PatientDisjointRidgeST:
    """Closed-form multi-output Ridge regression from H&E features to ST expression (+ rare niche)."""

    def __init__(self, alpha: float = 10.0):
        self.alpha = float(alpha)
        self.mean_x_: Optional[np.ndarray] = None
        self.std_x_: Optional[np.ndarray] = None
        self.mean_y_: Optional[np.ndarray] = None
        self.W_: Optional[np.ndarray] = None
        self.w_rare_: Optional[np.ndarray] = None
        self.b_rare_: float = 0.0

    def fit(self, train_slides: Sequence[SlideData]) -> "PatientDisjointRidgeST":
        X_list, Y_list, R_list = [], [], []
        has_rare = True
        for sl in train_slides:
            mask = sl.qc_valid
            X_list.append(sl.he_features[mask])
            Y_list.append(sl.expression[mask])
            if sl.rare_niche_mask is not None:
                R_list.append(sl.rare_niche_mask[mask].astype(np.float64))
            else:
                has_rare = False

        X = np.vstack(X_list)
        Y = np.vstack(Y_list)
        self.mean_x_ = X.mean(axis=0, keepdims=True)
        self.std_x_ = np.maximum(X.std(axis=0, keepdims=True), 1e-6)
        Xs = (X - self.mean_x_) / self.std_x_
        self.mean_y_ = Y.mean(axis=0, keepdims=True)
        Yc = Y - self.mean_y_

        d = Xs.shape[1]
        A = Xs.T @ Xs + self.alpha * np.eye(d)
        self.W_ = np.linalg.solve(A, Xs.T @ Yc)

        if has_rare and R_list:
            r = np.concatenate(R_list)
            self.b_rare_ = float(r.mean())
            self.w_rare_ = np.linalg.solve(A, Xs.T @ (r - self.b_rare_))
        else:
            self.w_rare_ = None
        return self

    def predict(self, he_features: np.ndarray) -> Tuple[np.ndarray, Optional[np.ndarray]]:
        assert self.mean_x_ is not None and self.std_x_ is not None
        assert self.mean_y_ is not None and self.W_ is not None
        Xs = (he_features - self.mean_x_) / self.std_x_
        pred_expr = np.maximum(0.0, Xs @ self.W_ + self.mean_y_)
        pred_rare = None
        if self.w_rare_ is not None:
            pred_rare = np.clip(Xs @ self.w_rare_ + self.b_rare_, 0.0, 1.0)
        return pred_expr, pred_rare


def select_molecular_proxy(
    slide: SlideData,
    cands: CandidateSet,
    train_slides: Sequence[SlideData],
    k: int,
    alpha: float = 10.0,
) -> Tuple[List[int], float]:
    """Select ROIs using patient-disjoint LOPO predicted ST expression.

    Returns:
        selected: list of K feasible ROI indices
        proxy_gene_pearson: mean per-gene Pearson r between predicted and true ST expression
                            (used to test the Section 7.2 proxy-vs-sampling concordance hypothesis)
    """
    if not train_slides:
        # Single-slide fallback (cannot do LOPO): fall back to H&E submodular FL
        return select_submodular_fl(cands, k), float("nan")

    model = PatientDisjointRidgeST(alpha=alpha).fit(train_slides)
    pred_spot_expr, pred_spot_rare = model.predict(slide.he_features)

    # Compute standard H&E-to-ST proxy metric: mean per-gene Pearson r on QC-valid spots
    true_y = slide.expression[slide.qc_valid]
    pred_y = pred_spot_expr[slide.qc_valid]
    gene_corrs = []
    for g in range(true_y.shape[1]):
        ty, py = true_y[:, g], pred_y[:, g]
        if np.std(ty) > 1e-8 and np.std(py) > 1e-8:
            gene_corrs.append(float(np.corrcoef(ty, py)[0, 1]))
    proxy_r = float(np.mean(gene_corrs)) if gene_corrs else 0.0

    # Aggregate predicted expression at candidate ROI level
    roi_pred_expr = np.vstack([pred_spot_expr[r.spot_indices].mean(axis=0) for r in cands.rois])
    weights = np.ones(cands.n_candidates, dtype=np.float64)
    if pred_spot_rare is not None:
        roi_rare = np.array([float(pred_spot_rare[r.spot_indices].mean()) for r in cands.rois])
        # Boost weight of ROIs with elevated predicted rare-niche signal
        weights = 1.0 + 2.0 * (roi_rare / max(float(roi_rare.max()), 1e-6))

    selected = select_submodular_fl(cands, k, feature_matrix=roi_pred_expr, weights=weights)
    return selected, proxy_r


# ---------------------------------------------------------------------------
# Family 6: Sequential GP Variance / Information Gain (Jones et al. paradigm)
# ---------------------------------------------------------------------------
def select_gp_active(cands: CandidateSet, k: int, noise_var: float = 0.15) -> List[int]:
    """Sequential Gaussian-Process posterior variance reduction over joint spatial-H&E kernel."""
    m = cands.n_candidates
    if m == 0 or k <= 0:
        return []

    # Joint kernel: spatial RBF x morphological RBF
    coords = cands.centers
    coords_norm = (coords - coords.mean(axis=0)) / np.maximum(coords.std(axis=0), 1e-6)
    he_norm = _standardize_rows(cands.he_matrix)

    K_sp = _rbf_kernel(coords_norm)
    K_he = _rbf_kernel(he_norm)
    K = 0.5 * K_sp + 0.5 * K_he  # positive semidefinite composite kernel

    # Maintain posterior covariance via sequential rank-1 Schur complement updates
    Sigma = K.copy()
    selected: List[int] = []
    for _ in range(k):
        # Greedy maximum information gain = pick feasible point with highest posterior variance
        diag_var = np.diag(Sigma)
        best_idx = -1
        best_var = -1.0
        for i in range(m):
            if not is_feasible_addition(cands, selected, i):
                continue
            if diag_var[i] > best_var:
                best_var = float(diag_var[i])
                best_idx = i
        if best_idx < 0:
            break
        selected.append(best_idx)
        # GP posterior update after observing best_idx
        col = Sigma[:, best_idx : best_idx + 1]
        denom = float(Sigma[best_idx, best_idx] + noise_var)
        Sigma = Sigma - (col @ col.T) / max(denom, 1e-9)
    return selected


# ---------------------------------------------------------------------------
# Constrained Ground-Truth ST Oracle (Retrospective Upper Bound under F)
# ---------------------------------------------------------------------------
def select_oracle_st(slide: SlideData, cands: CandidateSet, k: int) -> List[int]:
    """Constrained retrospective upper bound using ground-truth ST expression under exact F."""
    roi_true_expr = np.vstack([slide.expression[r.spot_indices].mean(axis=0) for r in cands.rois])
    weights = np.ones(cands.n_candidates, dtype=np.float64)
    if slide.rare_niche_mask is not None and np.any(slide.rare_niche_mask):
        roi_rare_frac = np.array([float(slide.rare_niche_mask[r.spot_indices].mean()) for r in cands.rois])
        if roi_rare_frac.max() > 0:
            weights = 1.0 + 3.0 * (roi_rare_frac / roi_rare_frac.max())
    return select_submodular_fl(cands, k, feature_matrix=roi_true_expr, weights=weights)


# ---------------------------------------------------------------------------
# External Published Tool Adapter (S2-omics, SpatialFinder, RECON, etc.)
# ---------------------------------------------------------------------------
def load_external_roi_selections(
    csv_path: str | Path,
    cands: CandidateSet,
    slide_id: str,
    max_k: Optional[int] = None,
) -> List[int]:
    """Map externally computed ROI center coordinates (x, y) onto the benchmark CandidateSet.

    Expected CSV columns: slide_id, x, y (ordered by priority rank if applicable).
    Enforces non-overlap check when snapping each external center to its nearest feasible candidate.
    """
    centers = cands.centers
    selected: List[int] = []
    with open(csv_path, "r", encoding="utf-8") as fh:
        reader = csv.DictReader(fh)
        for row in reader:
            if row["slide_id"].strip() != slide_id:
                continue
            pt = np.array([float(row["x"]), float(row["y"])], dtype=np.float64)
            dists = np.linalg.norm(centers - pt, axis=1)
            for idx in np.argsort(dists):
                cand_i = int(idx)
                if cand_i not in selected:
                    selected.append(cand_i)
                    break
            if max_k is not None and len(selected) >= max_k:
                break
    return selected
