"""H&E patch feature extraction for real whole-slide images (Kaggle GPU or CPU).

Supports:
  1. Pretrained vision / computational pathology encoders via `timm` + `torch`
     (e.g., 'resnet50', 'convnext_small', or gated pathology foundation models
     such as 'hf-hub:MahmoodLab/uni' when authenticated with HuggingFace).
  2. Lightweight H&E color & texture histomorphometry (pure NumPy + PIL, no GPU needed).
"""

from __future__ import annotations

from pathlib import Path
from typing import Optional, Tuple

import numpy as np


def extract_patch_rgb(
    img_array: np.ndarray,
    center_xy: Tuple[float, float],
    patch_size: int = 224,
) -> np.ndarray:
    """Crop a centered (patch_size, patch_size, 3) uint8 RGB patch with white-background padding."""
    h, w = img_array.shape[:2]
    cx, cy = int(round(center_xy[0])), int(round(center_xy[1]))
    half = patch_size // 2
    x0, y0 = cx - half, cy - half
    x1, y1 = x0 + patch_size, y0 + patch_size

    patch = np.full((patch_size, patch_size, 3), 245, dtype=np.uint8)
    sx0, sy0 = max(0, x0), max(0, y0)
    sx1, sy1 = min(w, x1), min(h, y1)
    if sx1 > sx0 and sy1 > sy0:
        dx0, dy0 = sx0 - x0, sy0 - y0
        patch[dy0 : dy0 + (sy1 - sy0), dx0 : dx0 + (sx1 - sx0)] = img_array[sy0:sy1, sx0:sx1, :3]
    return patch


def extract_histomorphometry_features(
    image_path: str | Path,
    coords: np.ndarray,
    patch_size: int = 128,
) -> Tuple[np.ndarray, np.ndarray]:
    """Extract 24-dim H&E stain/color/texture descriptors + tissue cellularity proxy (CPU-fast).

    Returns:
        features: (N_spots, 24) float64 descriptors
        cellularity_proxy: (N_spots,) float64 in [0, 1] (approximating nuclear/hematoxylin density)
    """
    try:
        from PIL import Image  # type: ignore
    except ImportError as exc:
        raise ImportError("PIL/Pillow is required to read H&E images (`pip install Pillow`).") from exc

    Image.MAX_IMAGE_PIXELS = None
    img = np.asarray(Image.open(image_path).convert("RGB"), dtype=np.uint8)

    n = coords.shape[0]
    feats = np.zeros((n, 24), dtype=np.float64)
    cell_proxy = np.zeros(n, dtype=np.float64)

    for i in range(n):
        patch = extract_patch_rgb(img, (coords[i, 0], coords[i, 1]), patch_size=patch_size)
        rgb = patch.astype(np.float64) / 255.0
        # Optical density (Beer-Lambert approximation for H&E)
        od = -np.log(np.clip(rgb, 1e-3, 1.0))

        # Mean, std, 25th/75th percentiles across RGB and OD
        rgb_mean = rgb.mean(axis=(0, 1))
        rgb_std = rgb.std(axis=(0, 1))
        od_mean = od.mean(axis=(0, 1))
        od_std = od.std(axis=(0, 1))
        od_q25 = np.percentile(od, 25, axis=(0, 1))
        od_q75 = np.percentile(od, 75, axis=(0, 1))

        # Local gradient energy (texture / nuclear crowding proxy)
        gray = 0.299 * rgb[:, :, 0] + 0.587 * rgb[:, :, 1] + 0.114 * rgb[:, :, 2]
        gx = np.diff(gray, axis=1)
        gy = np.diff(gray, axis=0)
        grad_energy = np.array(
            [
                float(np.mean(np.abs(gx))),
                float(np.std(gx)),
                float(np.mean(np.abs(gy))),
                float(np.std(gy)),
            ]
        )

        # Hematoxylin-like purple/blue nuclear enrichment proxy (high red OD, moderate green OD)
        tissue_frac = float(np.mean(gray < 0.85))
        hema_score = float(np.mean((od[:, :, 0] > 0.35) & (od[:, :, 1] > 0.35)))
        feats[i] = np.concatenate(
            [rgb_mean, rgb_std, od_mean, od_std, od_q25, od_q75, grad_energy, [tissue_frac, hema_score]]
        )
        cell_proxy[i] = hema_score

    # Normalize cellularity proxy to [0, 1] per slide
    c_min, c_max = float(cell_proxy.min()), float(cell_proxy.max())
    if c_max > c_min:
        cell_proxy = (cell_proxy - c_min) / (c_max - c_min)
    return feats, cell_proxy


def extract_timm_embeddings(
    image_path: str | Path,
    coords: np.ndarray,
    model_name: str = "resnet50",
    patch_size: int = 224,
    batch_size: int = 64,
    device: Optional[str] = None,
) -> np.ndarray:
    """Extract deep H&E patch embeddings using any `timm` backbone (including UNI/Virchow on GPU).

    Examples of `model_name`:
      - 'resnet50' (ImageNet baseline, open access)
      - 'convnext_small.fb_in22k' (strong open-access vision backbone)
      - 'hf-hub:MahmoodLab/uni' (Pathology foundation model; requires HF login + gated approval)
    """
    try:
        import timm  # type: ignore
        import torch  # type: ignore
        from PIL import Image  # type: ignore
        from torchvision import transforms  # type: ignore
    except ImportError as exc:
        raise ImportError(
            "GPU/deep embedding extraction requires `torch`, `torchvision`, `timm`, and `Pillow`."
        ) from exc

    Image.MAX_IMAGE_PIXELS = None
    img = np.asarray(Image.open(image_path).convert("RGB"), dtype=np.uint8)

    dev = device or ("cuda" if torch.cuda.is_available() else "cpu")
    model = timm.create_model(model_name, pretrained=True, num_classes=0)
    model.eval().to(dev)

    data_cfg = timm.data.resolve_model_data_config(model)
    mean = data_cfg.get("mean", (0.485, 0.456, 0.406))
    std = data_cfg.get("std", (0.229, 0.224, 0.225))
    tf = transforms.Compose(
        [
            transforms.ToPILImage(),
            transforms.Resize((patch_size, patch_size)),
            transforms.ToTensor(),
            transforms.Normalize(mean=mean, std=std),
        ]
    )

    n = coords.shape[0]
    embs = []
    with torch.no_grad():
        for start in range(0, n, batch_size):
            end = min(n, start + batch_size)
            batch_tensors = [
                tf(extract_patch_rgb(img, (coords[i, 0], coords[i, 1]), patch_size=patch_size))
                for i in range(start, end)
            ]
            x = torch.stack(batch_tensors, dim=0).to(dev)
            out = model(x).detach().cpu().numpy().astype(np.float64)
            embs.append(out)
    return np.vstack(embs)
