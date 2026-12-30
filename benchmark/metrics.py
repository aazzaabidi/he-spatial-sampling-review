"""Standardized Section 7.2 & Table 6 evaluation metrics for H&E-guided ROI sampling.

Implements all four metric axes proposed in our Scoping Review:
  1. Molecular Profile Coverage (pseudobulk cosine similarity + kNN whole-slide reconstruction Pearson r)
  2. Spatial & Transcriptional Diversity (ground-truth ST cluster Recall@K + normalized entropy)
  3. Rare-Niche Discovery (rare-niche Recall@K, Hit@K, and Area Under Niche Recovery Curve AUNRC)
  4. Experimental Efficiency & Physical Feasibility (Overlap Violation Rate, Oracle Efficiency Ratio,
     and Proxy-vs-Sampling Spearman concordance)
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, List, Optional, Sequence

import numpy as np

from .data import SlideData, ensure_st_clusters
from .geometry import CandidateSet, check_overlap_violation_rate


@dataclass
class SlideMetrics:
    slide_id: str
    patient_id: str
    method: str
    budget_k: int
    n_selected: int
    molecular_cosine: float  # Cosine similarity of sampled vs. whole-slide pseudobulk
    recon_pearson: float  # kNN expression reconstruction Pearson r across unassayed spots
    cluster_recall: float  # Fraction of ground-truth ST transcriptional clusters captured
    cluster_entropy_ratio: float  # Shannon entropy of sampled clusters / whole-slide entropy
    rare_niche_recall: float  # Fraction of rare-niche spots captured (NaN if slide has no rare niche)
    rare_niche_hit: float  # 1.0 if >= 1 rare-niche spot captured else 0.0 (NaN if none)
    overlap_violation_rate: float  # Fraction of selected ROI pairs violating physical non-overlap


def _cosine(a: np.ndarray, b: np.ndarray) -> float:
    na, nb = float(np.linalg.norm(a)), float(np.linalg.norm(b))
    if na < 1e-12 or nb < 1e-12:
        return 0.0
    return float(np.dot(a, b) / (na * nb))


def _shannon_entropy(labels: np.ndarray) -> float:
    if labels.size == 0:
        return 0.0
    _, counts = np.unique(labels, return_counts=True)
    p = counts / counts.sum()
    return float(-np.sum(p * np.log(np.maximum(p, 1e-12))))


def evaluate_selection(
    slide: SlideData,
    cands: CandidateSet,
    selected_rois: Sequence[int],
    method_name: str,
    budget_k: int,
    knn_k: int = 5,
) -> SlideMetrics:
    """Evaluate a set of selected ROI indices on all Section 7.2 ground-truth ST metrics."""
    clusters = ensure_st_clusters(slide)
    valid_mask = slide.qc_valid
    valid_indices = np.where(valid_mask)[0]

    # Collect unique spots physically acquired across all selected ROIs
    if len(selected_rois) == 0:
        return SlideMetrics(
            slide_id=slide.slide_id,
            patient_id=slide.patient_id,
            method=method_name,
            budget_k=budget_k,
            n_selected=0,
            molecular_cosine=0.0,
            recon_pearson=0.0,
            cluster_recall=0.0,
            cluster_entropy_ratio=0.0,
            rare_niche_recall=float("nan"),
            rare_niche_hit=float("nan"),
            overlap_violation_rate=0.0,
        )

    acquired_spots = np.unique(
        np.concatenate([cands.rois[r].spot_indices for r in selected_rois])
    )

    # 1a. Whole-slide pseudobulk molecular coverage (cosine similarity on top HVGs)
    full_pseudobulk = slide.expression[valid_indices].mean(axis=0)
    sampled_pseudobulk = slide.expression[acquired_spots].mean(axis=0)
    mol_cosine = _cosine(full_pseudobulk, sampled_pseudobulk)

    # 1b. H&E-guided virtual whole-slide reconstruction fidelity (kNN in H&E feature space
    #     from acquired spots to all unassayed spots, mirroring S2-omics / RECON evaluation)
    unassayed_mask = valid_mask.copy()
    unassayed_mask[acquired_spots] = False
    unassayed_idx = np.where(unassayed_mask)[0]

    if unassayed_idx.size >= 5 and acquired_spots.size >= 1:
        F_acq = slide.he_features[acquired_spots]
        F_un = slide.he_features[unassayed_idx]
        F_acq_n = F_acq / np.maximum(np.linalg.norm(F_acq, axis=1, keepdims=True), 1e-8)
        F_un_n = F_un / np.maximum(np.linalg.norm(F_un, axis=1, keepdims=True), 1e-8)
        sims = F_un_n @ F_acq_n.T  # (N_unassayed, N_acquired)
        k_eff = min(knn_k, acquired_spots.size)
        top_k = np.argpartition(sims, -k_eff, axis=1)[:, -k_eff:]
        # Inverse-distance weighted expression transfer from sampled spots
        row_idx = np.arange(unassayed_idx.size)[:, None]
        w = np.maximum(sims[row_idx, top_k], 0.0) + 1e-6
        w = w / w.sum(axis=1, keepdims=True)
        acq_expr = slide.expression[acquired_spots]
        pred_un = np.einsum("ij,ijk->ik", w, acq_expr[top_k])
        true_un = slide.expression[unassayed_idx]

        # Mean per-spot Pearson correlation across HVGs
        t_c = true_un - true_un.mean(axis=1, keepdims=True)
        p_c = pred_un - pred_un.mean(axis=1, keepdims=True)
        num = np.sum(t_c * p_c, axis=1)
        den = np.linalg.norm(t_c, axis=1) * np.linalg.norm(p_c, axis=1)
        valid_den = den > 1e-8
        recon_r = float(np.mean(num[valid_den] / den[valid_den])) if np.any(valid_den) else 0.0
    else:
        recon_r = 1.0

    # 2. Ground-truth ST transcriptional cluster coverage & entropy ratio
    all_clusters = set(int(c) for c in np.unique(clusters[valid_indices]))
    hit_clusters = set(int(c) for c in np.unique(clusters[acquired_spots]))
    cluster_recall = len(hit_clusters & all_clusters) / max(len(all_clusters), 1)

    full_ent = _shannon_entropy(clusters[valid_indices])
    samp_ent = _shannon_entropy(clusters[acquired_spots])
    ent_ratio = min(samp_ent / full_ent, 1.0) if full_ent > 1e-9 else 1.0

    # 3. Rare-niche discovery (e.g., TLS or minority immune compartment)
    if slide.rare_niche_mask is not None and np.any(slide.rare_niche_mask & valid_mask):
        total_rare = int(np.sum(slide.rare_niche_mask & valid_mask))
        captured_rare = int(np.sum(slide.rare_niche_mask[acquired_spots]))
        rare_recall = captured_rare / max(total_rare, 1)
        rare_hit = 1.0 if captured_rare > 0 else 0.0
    else:
        rare_recall = float("nan")
        rare_hit = float("nan")

    # 4. Physical feasibility check
    ov_rate = check_overlap_violation_rate(cands, selected_rois)

    return SlideMetrics(
        slide_id=slide.slide_id,
        patient_id=slide.patient_id,
        method=method_name,
        budget_k=budget_k,
        n_selected=len(selected_rois),
        molecular_cosine=mol_cosine,
        recon_pearson=recon_r,
        cluster_recall=cluster_recall,
        cluster_entropy_ratio=ent_ratio,
        rare_niche_recall=rare_recall,
        rare_niche_hit=rare_hit,
        overlap_violation_rate=ov_rate,
    )


def compute_aunrc(budgets: Sequence[int], recalls: Sequence[float]) -> float:
    """Area Under the Niche-Recovery Curve (AUNRC), normalized to [0, 1]."""
    valid = [(b, r) for b, r in zip(budgets, recalls) if not np.isnan(r)]
    if len(valid) < 2:
        return valid[0][1] if valid else float("nan")
    valid.sort(key=lambda t: t[0])
    xs = np.array([t[0] for t in valid], dtype=np.float64)
    ys = np.array([t[1] for t in valid], dtype=np.float64)
    span = float(xs[-1] - xs[0])
    if span <= 0:
        return float(np.mean(ys))
    area = float(np.trapezoid(ys, xs)) if hasattr(np, "trapezoid") else float(np.trapz(ys, xs))
    return area / span


def spearman_rank_corr(x: Sequence[float], y: Sequence[float]) -> float:
    """Spearman rank correlation in pure NumPy (for proxy-vs-sampling concordance)."""
    a = np.asarray(x, dtype=np.float64)
    b = np.asarray(y, dtype=np.float64)
    mask = ~(np.isnan(a) | np.isnan(b))
    a, b = a[mask], b[mask]
    if a.size < 3:
        return float("nan")
    ra = np.argsort(np.argsort(a)).astype(np.float64)
    rb = np.argsort(np.argsort(b)).astype(np.float64)
    if np.std(ra) < 1e-12 or np.std(rb) < 1e-12:
        return float("nan")
    return float(np.corrcoef(ra, rb)[0, 1])


def paired_bootstrap_ci(
    values: Sequence[float],
    n_boot: int = 2000,
    seed: int = 42,
) -> Dict[str, float]:
    """Compute mean, SD, and 95% bootstrap confidence interval across patients/slides."""
    arr = np.asarray([v for v in values if not np.isnan(v)], dtype=np.float64)
    if arr.size == 0:
        return {"mean": float("nan"), "std": float("nan"), "ci_low": float("nan"), "ci_high": float("nan")}
    rng = np.random.default_rng(seed)
    means = np.empty(n_boot, dtype=np.float64)
    for i in range(n_boot):
        sample = rng.choice(arr, size=arr.size, replace=True)
        means[i] = sample.mean()
    return {
        "mean": float(arr.mean()),
        "std": float(arr.std(ddof=1)) if arr.size > 1 else 0.0,
        "ci_low": float(np.percentile(means, 2.5)),
        "ci_high": float(np.percentile(means, 97.5)),
    }


def paired_wilcoxon_or_perm_pvalue(
    a: Sequence[float],
    b: Sequence[float],
    n_perm: int = 5000,
    seed: int = 42,
) -> float:
    """Two-sided paired Wilcoxon signed-rank p-value (scipy if available, else exact/Monte Carlo sign-flip test)."""
    xa = np.asarray(a, dtype=np.float64)
    xb = np.asarray(b, dtype=np.float64)
    mask = ~(np.isnan(xa) | np.isnan(xb))
    diff = xa[mask] - xb[mask]
    if diff.size < 2 or np.allclose(diff, 0.0):
        return 1.0

    try:
        from scipy.stats import wilcoxon  # type: ignore

        res = wilcoxon(diff, zero_method="wilcox", alternative="two-sided")
        return float(res.pvalue)
    except Exception:
        # Pure-NumPy paired sign-flip permutation test
        rng = np.random.default_rng(seed)
        obs = abs(float(diff.mean()))
        signs = rng.choice([-1.0, 1.0], size=(n_perm, diff.size))
        perm_means = np.abs((signs * diff[None, :]).mean(axis=1))
        return float((np.sum(perm_means >= obs - 1e-12) + 1) / (n_perm + 1))
