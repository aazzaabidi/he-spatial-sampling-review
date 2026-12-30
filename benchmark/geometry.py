"""Physical ROI / TMA core geometry and feasibility constraints (Section 3.3).

Constructs physically extractable candidate sampling units (rectangular ROIs/FOVs
or circular TMA cores) and enforces strict non-overlap and tissue-coverage feasibility (F).
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import List, Optional, Sequence, Tuple

import numpy as np

from .data import SlideData


@dataclass
class CandidateROI:
    """One physically feasible candidate sampling unit on a tissue slide."""

    roi_id: int
    center: np.ndarray  # (2,) spatial center (x, y)
    spot_indices: np.ndarray  # indices of spots physically contained inside this ROI
    shape: str  # "circle" or "square"
    size: float  # diameter (for circle) or side length (for square), in slide coord units
    tissue_fraction: float  # fraction of QC-valid spots inside candidate footprint
    mean_purity: float  # mean H&E purity/cellularity proxy inside ROI
    mean_he_feature: np.ndarray  # (D_feat,) mean H&E embedding of spots inside ROI
    saliency: float  # local morphological heterogeneity / saliency score
    cost: float = 1.0  # unit acquisition cost (can be customized per platform)


@dataclass
class CandidateSet:
    """Collection of feasible candidate ROIs for a slide plus their compatibility matrix."""

    slide_id: str
    rois: List[CandidateROI]
    shape: str
    size: float
    min_separation: float  # minimum center-to-center distance (or box clearance) for non-overlap
    overlap_matrix: np.ndarray  # (M, M) bool: True if candidate i and j physically overlap

    @property
    def n_candidates(self) -> int:
        return len(self.rois)

    @property
    def centers(self) -> np.ndarray:
        return np.vstack([r.center for r in self.rois])

    @property
    def he_matrix(self) -> np.ndarray:
        return np.vstack([r.mean_he_feature for r in self.rois])

    @property
    def purity_vector(self) -> np.ndarray:
        return np.array([r.mean_purity for r in self.rois], dtype=np.float64)

    @property
    def saliency_vector(self) -> np.ndarray:
        return np.array([r.saliency for r in self.rois], dtype=np.float64)


def build_candidate_rois(
    slide: SlideData,
    shape: str = "square",
    size: Optional[float] = None,
    stride: Optional[float] = None,
    margin: float = 0.0,
    min_spots_per_roi: int = 4,
    min_qc_fraction: float = 0.70,
) -> CandidateSet:
    """Construct a dense grid of physically extractable candidate ROIs / cores on a slide.

    Args:
        slide: Standardized SlideData object.
        shape: "square" (e.g., Visium/CosMx/Xenium FOV) or "circle" (e.g., TMA core / GeoMx ROI).
        size: Physical side length (square) or diameter (circle) in slide coordinate units.
              If None, automatically defaults to 14% of the slide's tissue bounding span.
        stride: Grid spacing between candidate centers. Defaults to 0.5 * size.
        margin: Extra physical clearance margin added to non-overlap separation.
        min_spots_per_roi: Minimum number of spots inside a valid candidate ROI.
        min_qc_fraction: Minimum fraction of QC-valid (non-necrotic, in-tissue) spots.
    """
    if shape not in ("square", "circle"):
        raise ValueError(f"Unsupported ROI shape '{shape}'. Expected 'square' or 'circle'.")

    coords = slide.coords
    x_min, y_min = coords.min(axis=0)
    x_max, y_max = coords.max(axis=0)
    span = float(max(x_max - x_min, y_max - y_min))
    if size is None:
        size = 0.14 * span
    if stride is None:
        stride = 0.50 * size

    half = 0.5 * size
    gx = np.arange(x_min + half * 0.5, x_max - half * 0.25 + 1e-6, stride)
    gy = np.arange(y_min + half * 0.5, y_max - half * 0.25 + 1e-6, stride)

    # Precompute spot-level local morphological saliency if not provided
    if slide.saliency_score is not None:
        spot_saliency = slide.saliency_score
    else:
        # Distance from slide mean H&E representation (morphological distinctiveness proxy)
        valid_feats = slide.he_features[slide.qc_valid]
        mu = valid_feats.mean(axis=0, keepdims=True)
        spot_saliency = np.linalg.norm(slide.he_features - mu, axis=1)

    rois: List[CandidateROI] = []
    roi_id = 0
    for cx in gx:
        for cy in gy:
            dx = coords[:, 0] - cx
            dy = coords[:, 1] - cy
            if shape == "circle":
                inside = (dx * dx + dy * dy) <= (half * half)
            else:
                inside = (np.abs(dx) <= half) & (np.abs(dy) <= half)

            idx = np.where(inside)[0]
            if idx.size < min_spots_per_roi:
                continue

            qc_frac = float(slide.qc_valid[idx].mean())
            if qc_frac < min_qc_fraction:
                continue

            valid_idx = idx[slide.qc_valid[idx]]
            if valid_idx.size < min_spots_per_roi:
                continue

            mean_feat = slide.he_features[valid_idx].mean(axis=0)
            # Combine morphological distinctiveness + within-ROI variance as saliency
            within_var = float(np.mean(np.var(slide.he_features[valid_idx], axis=0)))
            sal = float(spot_saliency[valid_idx].mean()) + 0.5 * np.sqrt(max(within_var, 0.0))

            rois.append(
                CandidateROI(
                    roi_id=roi_id,
                    center=np.array([cx, cy], dtype=np.float64),
                    spot_indices=valid_idx,
                    shape=shape,
                    size=float(size),
                    tissue_fraction=qc_frac,
                    mean_purity=float(slide.purity_score[valid_idx].mean()),
                    mean_he_feature=mean_feat,
                    saliency=sal,
                    cost=1.0,
                )
            )
            roi_id += 1

    if len(rois) == 0:
        raise ValueError(
            f"No feasible candidate ROIs constructed for slide {slide.slide_id}. "
            f"Try adjusting size ({size:.1f}) or min_spots_per_roi ({min_spots_per_roi})."
        )

    centers = np.vstack([r.center for r in rois])
    min_sep = float(size + margin)

    if shape == "circle":
        diff = centers[:, None, :] - centers[None, :, :]
        dist = np.linalg.norm(diff, axis=2)
        overlap = dist < (min_sep - 1e-9)
    else:
        dx = np.abs(centers[:, None, 0] - centers[None, :, 0])
        dy = np.abs(centers[:, None, 1] - centers[None, :, 1])
        overlap = (dx < (min_sep - 1e-9)) & (dy < (min_sep - 1e-9))
    np.fill_diagonal(overlap, True)

    return CandidateSet(
        slide_id=slide.slide_id,
        rois=rois,
        shape=shape,
        size=float(size),
        min_separation=min_sep,
        overlap_matrix=overlap,
    )


def is_feasible_addition(cands: CandidateSet, selected: Sequence[int], candidate_idx: int) -> bool:
    """Return True iff candidate_idx does not physically overlap any already-selected ROI."""
    for s in selected:
        if cands.overlap_matrix[s, candidate_idx]:
            return False
    return True


def check_overlap_violation_rate(cands: CandidateSet, selected: Sequence[int]) -> float:
    """Return fraction of selected ROI pairs violating physical non-overlap constraints."""
    k = len(selected)
    if k < 2:
        return 0.0
    violations = 0
    total_pairs = k * (k - 1) // 2
    for i in range(k):
        for j in range(i + 1, k):
            if cands.overlap_matrix[selected[i], selected[j]]:
                violations += 1
    return violations / total_pairs
