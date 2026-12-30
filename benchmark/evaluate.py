"""End-to-end comparative benchmark runner, statistical evaluator, and table/plot exporter.

Usage examples:
  # 1. Pipeline smoke test on synthetic multi-patient cohort (for code verification ONLY)
  python -m benchmark.evaluate --synthetic --budgets 1 2 4 6 8 --eval-k 6 --out-dir benchmark/demo_output

  # 2. Real standardized cohort saved as .npz slides (from Her2ST, HEST-1k, Visium, or custom data)
  python -m benchmark.evaluate --npz-dir /path/to/slides_npz --budgets 1 2 4 6 8 --eval-k 6 --out-dir results_cohort

  # 3. Include external ROI selections from an official published tool (e.g., S2-omics or RECON)
  python -m benchmark.evaluate --npz-dir /path/to/slides_npz --external S2-omics=/path/to/s2omics_rois.csv --out-dir results_cohort
"""

from __future__ import annotations

import argparse
import csv
import json
from collections import defaultdict
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

from .data import SlideData, ensure_st_clusters, generate_synthetic_cohort, load_slide_npz
from .geometry import CandidateSet, build_candidate_rois
from .methods import (
    METHOD_REGISTRY,
    load_external_roi_selections,
    select_dpp_diversity,
    select_fm_clustering,
    select_gp_active,
    select_grid,
    select_molecular_proxy,
    select_oracle_st,
    select_purity,
    select_random,
    select_saliency_topk,
    select_submodular_fl,
)
from .metrics import (
    SlideMetrics,
    compute_aunrc,
    evaluate_selection,
    paired_bootstrap_ci,
    paired_wilcoxon_or_perm_pvalue,
    spearman_rank_corr,
)

DEFAULT_METHODS = [
    "random",
    "grid",
    "purity",
    "fm_clustering",
    "saliency_topk",
    "molecular_proxy",
    "submodular_fl",
    "dpp_diversity",
    "gp_active",
    "oracle_st",
]


def run_benchmark(
    slides: Sequence[SlideData],
    budgets: Sequence[int] = (1, 2, 4, 6, 8),
    eval_k: int = 6,
    methods: Sequence[str] = DEFAULT_METHODS,
    roi_shape: str = "square",
    roi_size: Optional[float] = None,
    roi_margin: float = 0.0,
    min_spots_per_roi: int = 4,
    n_random_seeds: int = 5,
    external_tools: Optional[Dict[str, str]] = None,
    out_dir: str | Path = "benchmark_results",
    seed: int = 42,
) -> Dict[str, object]:
    """Execute the full patient-disjoint comparative benchmark across all methods and budgets."""
    out_path = Path(out_dir)
    out_path.mkdir(parents=True, exist_ok=True)
    budgets = sorted(set(int(b) for b in budgets))
    if eval_k not in budgets:
        budgets.append(eval_k)
        budgets.sort()
    max_k = max(budgets)

    # Pre-compute ground-truth ST clusters & physically feasible candidate sets per slide
    cands_by_slide: Dict[str, CandidateSet] = {}
    for sl in slides:
        ensure_st_clusters(sl, seed=seed)
        cands_by_slide[sl.slide_id] = build_candidate_rois(
            sl,
            shape=roi_shape,
            size=roi_size,
            margin=roi_margin,
            min_spots_per_roi=min_spots_per_roi,
        )

    all_records: List[SlideMetrics] = []
    proxy_r_by_slide: Dict[str, float] = {}
    ext_map = external_tools or {}

    all_method_keys = list(methods) + [f"ext:{name}" for name in ext_map.keys()]

    for sl in slides:
        cands = cands_by_slide[sl.slide_id]
        # Strict patient-disjoint LOPO training split for F4 H&E-to-ST molecular proxy
        train_slides = [other for other in slides if other.patient_id != sl.patient_id]

        # Precompute nested/ordered selections up to max_k where method is greedy/ordered
        cached_full: Dict[str, List[int]] = {}
        if "grid" in methods:
            cached_full["grid"] = select_grid(cands, max_k)
        if "purity" in methods:
            cached_full["purity"] = select_purity(cands, max_k)
        if "saliency_topk" in methods:
            cached_full["saliency_topk"] = select_saliency_topk(cands, max_k)
        if "submodular_fl" in methods:
            cached_full["submodular_fl"] = select_submodular_fl(cands, max_k)
        if "dpp_diversity" in methods:
            cached_full["dpp_diversity"] = select_dpp_diversity(cands, max_k)
        if "gp_active" in methods:
            cached_full["gp_active"] = select_gp_active(cands, max_k)
        if "oracle_st" in methods:
            cached_full["oracle_st"] = select_oracle_st(sl, cands, max_k)
        if "molecular_proxy" in methods:
            sel_mp, proxy_r = select_molecular_proxy(sl, cands, train_slides, max_k)
            cached_full["molecular_proxy"] = sel_mp
            proxy_r_by_slide[sl.slide_id] = proxy_r

        for ext_name, csv_file in ext_map.items():
            cached_full[f"ext:{ext_name}"] = load_external_roi_selections(
                csv_file, cands, sl.slide_id, max_k=max_k
            )

        for k in budgets:
            for mkey in all_method_keys:
                if mkey == "random":
                    # Average over multiple random feasible placements
                    seed_metrics = [
                        evaluate_selection(
                            sl,
                            cands,
                            select_random(cands, k, seed=seed + 100 * r + k),
                            method_name="random",
                            budget_k=k,
                        )
                        for r in range(n_random_seeds)
                    ]
                    avg_rec = SlideMetrics(
                        slide_id=sl.slide_id,
                        patient_id=sl.patient_id,
                        method="random",
                        budget_k=k,
                        n_selected=int(round(np.mean([m.n_selected for m in seed_metrics]))),
                        molecular_cosine=float(np.mean([m.molecular_cosine for m in seed_metrics])),
                        recon_pearson=float(np.mean([m.recon_pearson for m in seed_metrics])),
                        cluster_recall=float(np.mean([m.cluster_recall for m in seed_metrics])),
                        cluster_entropy_ratio=float(np.mean([m.cluster_entropy_ratio for m in seed_metrics])),
                        rare_niche_recall=float(np.nanmean([m.rare_niche_recall for m in seed_metrics]))
                        if not all(np.isnan(m.rare_niche_recall) for m in seed_metrics)
                        else float("nan"),
                        rare_niche_hit=float(np.nanmean([m.rare_niche_hit for m in seed_metrics]))
                        if not all(np.isnan(m.rare_niche_hit) for m in seed_metrics)
                        else float("nan"),
                        overlap_violation_rate=float(np.mean([m.overlap_violation_rate for m in seed_metrics])),
                    )
                    all_records.append(avg_rec)
                elif mkey == "fm_clustering":
                    # K-means clustering is budget-specific (K clusters for budget K)
                    sel = select_fm_clustering(cands, k, seed=seed + k)
                    all_records.append(evaluate_selection(sl, cands, sel, method_name=mkey, budget_k=k))
                else:
                    sel = cached_full[mkey][:k]
                    all_records.append(evaluate_selection(sl, cands, sel, method_name=mkey, budget_k=k))

    # Save granular per-slide CSV
    _write_per_slide_csv(all_records, out_path / "results_per_slide.csv")

    # Patient-level aggregation at focal budget eval_k + AUNRC across budgets
    summary_rows, curve_data, concordance = _aggregate_patient_level(
        all_records,
        all_method_keys,
        budgets=budgets,
        eval_k=eval_k,
        proxy_r_by_slide=proxy_r_by_slide,
    )

    _write_comparison_csv(summary_rows, out_path / "comparison_table.csv")
    _write_comparison_md(summary_rows, eval_k, budgets, concordance, out_path / "comparison_table.md")
    _write_comparison_tex(summary_rows, eval_k, out_path / "comparison_table.tex")
    _write_budget_curves_svg(curve_data, budgets, out_path / "budget_curves.svg")

    # Optional PNG via matplotlib if installed (e.g., on Kaggle/Colab)
    _try_write_budget_curves_png(curve_data, budgets, out_path / "budget_curves.png")

    meta_summary = {
        "n_slides": len(slides),
        "n_patients": len(set(s.patient_id for s in slides)),
        "budgets": budgets,
        "eval_k": eval_k,
        "roi_shape": roi_shape,
        "methods": all_method_keys,
        "proxy_vs_sampling_concordance": concordance,
        "summary_rows": summary_rows,
    }
    (out_path / "benchmark_summary.json").write_text(
        json.dumps(meta_summary, indent=2), encoding="utf-8"
    )
    return meta_summary


def _display_info(mkey: str) -> Tuple[str, str]:
    if mkey in METHOD_REGISTRY:
        meta = METHOD_REGISTRY[mkey]
        return meta.display_name, meta.family
    if mkey.startswith("ext:"):
        return mkey[4:], "External Repo"
    return mkey, "Custom"


def _aggregate_patient_level(
    records: Sequence[SlideMetrics],
    method_keys: Sequence[str],
    budgets: Sequence[int],
    eval_k: int,
    proxy_r_by_slide: Dict[str, float],
) -> Tuple[List[Dict[str, object]], Dict[str, Dict[str, List[float]]], Dict[str, float]]:
    """Aggregate slide metrics to patient-level means (avoiding multi-slide pseudoreplication)."""
    # Group: (method, budget_k, patient_id) -> list of SlideMetrics
    grouped: Dict[Tuple[str, int, str], List[SlideMetrics]] = defaultdict(list)
    patients = sorted(set(r.patient_id for r in records))
    for r in records:
        grouped[(r.method, r.budget_k, r.patient_id)].append(r)

    def _patient_vec(mkey: str, k: int, attr: str) -> List[float]:
        out = []
        for p in patients:
            vals = [getattr(rec, attr) for rec in grouped[(mkey, k, p)]]
            valid = [v for v in vals if not np.isnan(v)]
            out.append(float(np.mean(valid)) if valid else float("nan"))
        return out

    # Budget curves (patient-level mean per method across K)
    curve_data: Dict[str, Dict[str, List[float]]] = {}
    for mkey in method_keys:
        curve_data[mkey] = {
            "cluster_recall": [float(np.nanmean(_patient_vec(mkey, k, "cluster_recall"))) for k in budgets],
            "rare_niche_recall": [
                float(np.nanmean(_patient_vec(mkey, k, "rare_niche_recall")))
                if not all(np.isnan(v) for v in _patient_vec(mkey, k, "rare_niche_recall"))
                else float("nan")
                for k in budgets
            ],
            "recon_pearson": [float(np.nanmean(_patient_vec(mkey, k, "recon_pearson"))) for k in budgets],
        }

    # Reference baselines for paired p-values & Oracle efficiency
    rand_cl = _patient_vec("random", eval_k, "cluster_recall") if "random" in method_keys else None
    oracle_cl = (
        float(np.nanmean(_patient_vec("oracle_st", eval_k, "cluster_recall")))
        if "oracle_st" in method_keys
        else float("nan")
    )

    summary_rows: List[Dict[str, object]] = []
    for mkey in method_keys:
        disp, fam = _display_info(mkey)
        mol_v = _patient_vec(mkey, eval_k, "molecular_cosine")
        rec_v = _patient_vec(mkey, eval_k, "recon_pearson")
        cl_v = _patient_vec(mkey, eval_k, "cluster_recall")
        ent_v = _patient_vec(mkey, eval_k, "cluster_entropy_ratio")
        rare_v = _patient_vec(mkey, eval_k, "rare_niche_recall")
        hit_v = _patient_vec(mkey, eval_k, "rare_niche_hit")
        ov_v = _patient_vec(mkey, eval_k, "overlap_violation_rate")

        # Patient-level AUNRC across budgets
        aunrc_patients = []
        for p_idx in range(len(patients)):
            p_recalls = [_patient_vec(mkey, k, "rare_niche_recall")[p_idx] for k in budgets]
            aunrc_patients.append(compute_aunrc(budgets, p_recalls))

        mol_ci = paired_bootstrap_ci(mol_v)
        rec_ci = paired_bootstrap_ci(rec_v)
        cl_ci = paired_bootstrap_ci(cl_v)
        ent_ci = paired_bootstrap_ci(ent_v)
        rare_ci = paired_bootstrap_ci(rare_v)
        hit_ci = paired_bootstrap_ci(hit_v)
        aunrc_ci = paired_bootstrap_ci(aunrc_patients)

        pval = (
            paired_wilcoxon_or_perm_pvalue(cl_v, rand_cl)
            if (rand_cl is not None and mkey != "random")
            else float("nan")
        )
        oracle_pct = (
            100.0 * cl_ci["mean"] / oracle_cl
            if (not np.isnan(oracle_cl) and oracle_cl > 1e-8)
            else float("nan")
        )

        summary_rows.append(
            {
                "method_key": mkey,
                "method": disp,
                "family": fam,
                "eval_k": eval_k,
                "mol_cosine_mean": mol_ci["mean"],
                "mol_cosine_sd": mol_ci["std"],
                "recon_r_mean": rec_ci["mean"],
                "recon_r_sd": rec_ci["std"],
                "cluster_recall_mean": cl_ci["mean"],
                "cluster_recall_sd": cl_ci["std"],
                "entropy_ratio_mean": ent_ci["mean"],
                "rare_recall_mean": rare_ci["mean"],
                "rare_recall_sd": rare_ci["std"],
                "rare_hit_mean": hit_ci["mean"],
                "aunrc_mean": aunrc_ci["mean"],
                "oracle_eff_pct": oracle_pct,
                "overlap_viol_pct": 100.0 * float(np.nanmean(ov_v)),
                "p_vs_random_cluster": pval,
            }
        )

    # Proxy-vs-Sampling concordance (Section 7.2 empirical test on molecular_proxy)
    concordance: Dict[str, float] = {
        "mean_proxy_gene_pearson_r": float("nan"),
        "spearman_proxy_r_vs_cluster_recall": float("nan"),
        "spearman_proxy_r_vs_rare_recall": float("nan"),
    }
    if proxy_r_by_slide:
        mp_recs = [r for r in records if r.method == "molecular_proxy" and r.budget_k == eval_k]
        pr_vals = [proxy_r_by_slide.get(r.slide_id, float("nan")) for r in mp_recs]
        cl_vals = [r.cluster_recall for r in mp_recs]
        rr_vals = [r.rare_niche_recall for r in mp_recs]
        valid_pr = [v for v in pr_vals if not np.isnan(v)]
        if valid_pr:
            concordance["mean_proxy_gene_pearson_r"] = float(np.mean(valid_pr))
        concordance["spearman_proxy_r_vs_cluster_recall"] = spearman_rank_corr(pr_vals, cl_vals)
        concordance["spearman_proxy_r_vs_rare_recall"] = spearman_rank_corr(pr_vals, rr_vals)

    return summary_rows, curve_data, concordance


def _fmt(val: float, sd: Optional[float] = None, pct: bool = False) -> str:
    if np.isnan(val):
        return "--"
    if pct:
        return f"{val:.1f}%"
    if sd is None or np.isnan(sd):
        return f"{val:.3f}"
    return f"{val:.3f} +/- {sd:.3f}"


def _write_per_slide_csv(records: Sequence[SlideMetrics], path: Path) -> None:
    fields = [
        "slide_id",
        "patient_id",
        "method",
        "budget_k",
        "n_selected",
        "molecular_cosine",
        "recon_pearson",
        "cluster_recall",
        "cluster_entropy_ratio",
        "rare_niche_recall",
        "rare_niche_hit",
        "overlap_violation_rate",
    ]
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        for r in records:
            w.writerow({f: getattr(r, f) for f in fields})


def _write_comparison_csv(rows: Sequence[Dict[str, object]], path: Path) -> None:
    if not rows:
        return
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)


def _write_comparison_md(
    rows: Sequence[Dict[str, object]],
    eval_k: int,
    budgets: Sequence[int],
    concordance: Dict[str, float],
    path: Path,
) -> None:
    lines = [
        f"# Comparative Spatial ROI Sampling Benchmark (Budget K = {eval_k})",
        "",
        f"Patient-level aggregated metrics across ROI budgets `K = {list(budgets)}` under identical physical non-overlap constraints (`F`).",
        "",
        "| Method | Family | Mol. Cosine | Recon. Pearson r | ST Cluster Recall@K | Rare-Niche Recall@K | Rare Hit@K | AUNRC | % Oracle | Overlap Viol. | p vs. Random |",
        "| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |",
    ]
    for r in rows:
        pval = float(r["p_vs_random_cluster"])
        p_str = "--" if np.isnan(pval) else (f"{pval:.3f}" if pval >= 0.001 else "<0.001")
        lines.append(
            f"| {r['method']} | {r['family']} "
            f"| {_fmt(float(r['mol_cosine_mean']), float(r['mol_cosine_sd']))} "
            f"| {_fmt(float(r['recon_r_mean']), float(r['recon_r_sd']))} "
            f"| {_fmt(float(r['cluster_recall_mean']), float(r['cluster_recall_sd']))} "
            f"| {_fmt(float(r['rare_recall_mean']), float(r['rare_recall_sd']))} "
            f"| {_fmt(float(r['rare_hit_mean']))} "
            f"| {_fmt(float(r['aunrc_mean']))} "
            f"| {_fmt(float(r['oracle_eff_pct']), pct=True)} "
            f"| {_fmt(float(r['overlap_viol_pct']), pct=True)} "
            f"| {p_str} |"
        )

    lines.extend(
        [
            "",
            "## Proxy-vs-Sampling Concordance Check (Section 7.2)",
            f"- Mean H&E-to-ST gene Pearson r (LOPO): `{_fmt(concordance['mean_proxy_gene_pearson_r'])}`",
            f"- Spearman rho (gene Pearson r vs. ST Cluster Recall@K): `{_fmt(concordance['spearman_proxy_r_vs_cluster_recall'])}`",
            f"- Spearman rho (gene Pearson r vs. Rare-Niche Recall@K): `{_fmt(concordance['spearman_proxy_r_vs_rare_recall'])}`",
        ]
    )
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def _write_comparison_tex(rows: Sequence[Dict[str, object]], eval_k: int, path: Path) -> None:
    def _tex_pm(mean: float, sd: float) -> str:
        if np.isnan(mean):
            return "--"
        if np.isnan(sd):
            return f"{mean:.3f}"
        return f"${mean:.3f} \\pm {sd:.3f}$"

    lines = [
        r"\begin{table*}[t]",
        r"\centering",
        f"\\caption{{Standardized patient-level comparison of published H\\&E-guided ROI-sampling paradigms at budget $K={eval_k}$ under identical physical non-overlap constraints ($\\mathcal{{F}}$). *Constrained ST Oracle uses ground-truth spatial transcriptomics expression as a retrospective upper bound.}}",
        r"\label{tab:empirical_benchmark}",
        r"\resizebox{\linewidth}{!}{%",
        r"\begin{tabular}{llccccccc}",
        r"\toprule",
        r"\textbf{Method} & \textbf{Family} & \textbf{Mol. Cosine} & \textbf{Recon. $r$} & \textbf{Cluster Recall} & \textbf{Rare Recall} & \textbf{AUNRC} & \textbf{\% Oracle} & \textbf{Viol.} \\",
        r"\midrule",
    ]
    for r in rows:
        name = str(r["method"]).replace("&", r"\&").replace("_", r"\_")
        fam = str(r["family"]).replace("&", r"\&")
        if r["method_key"] == "oracle_st":
            lines.append(r"\midrule")
        aunrc = "--" if np.isnan(float(r["aunrc_mean"])) else f"{float(r['aunrc_mean']):.3f}"
        opct = "--" if np.isnan(float(r["oracle_eff_pct"])) else f"{float(r['oracle_eff_pct']):.1f}\\%"
        vpct = f"{float(r['overlap_viol_pct']):.1f}\\%"
        lines.append(
            f"{name} & {fam} "
            f"& {_tex_pm(float(r['mol_cosine_mean']), float(r['mol_cosine_sd']))} "
            f"& {_tex_pm(float(r['recon_r_mean']), float(r['recon_r_sd']))} "
            f"& {_tex_pm(float(r['cluster_recall_mean']), float(r['cluster_recall_sd']))} "
            f"& {_tex_pm(float(r['rare_recall_mean']), float(r['rare_recall_sd']))} "
            f"& {aunrc} & {opct} & {vpct} \\\\"
        )
    lines.extend(
        [
            r"\bottomrule",
            r"\end{tabular}%",
            r"}",
            r"\end{table*}",
        ]
    )
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def _write_budget_curves_svg(
    curve_data: Dict[str, Dict[str, List[float]]],
    budgets: Sequence[int],
    path: Path,
) -> None:
    """Generate a clean, dependency-free two-panel SVG budget curve figure."""
    W, H = 980, 420
    palette = {
        "random": ("#94A3B8", "5,4"),
        "grid": ("#64748B", "2,2"),
        "purity": ("#D97706", "6,3"),
        "fm_clustering": ("#2563EB", ""),
        "saliency_topk": ("#7C3AED", "4,2"),
        "molecular_proxy": ("#0D9488", ""),
        "submodular_fl": ("#059669", ""),
        "dpp_diversity": ("#10B981", "4,2"),
        "gp_active": ("#E11D48", ""),
        "oracle_st": ("#111827", "8,3"),
    }

    panels = [
        ("A. ST Transcriptional Cluster Recall vs. Budget K", "cluster_recall", 65),
        ("B. Rare-Niche Recovery Recall vs. Budget K", "rare_niche_recall", 525),
    ]
    pw, ph = 390, 250
    top_y = 65

    svg = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}" font-family="Arial, sans-serif">',
        f'<rect width="{W}" height="{H}" fill="#FFFFFF"/>',
    ]

    min_k, max_k = min(budgets), max(budgets)
    k_span = max(max_k - min_k, 1)

    for title, metric_key, left_x in panels:
        svg.append(
            f'<text x="{left_x + pw/2:.1f}" y="38" text-anchor="middle" font-size="14" font-weight="bold" fill="#0F172A">{title}</text>'
        )
        # Gridlines
        for tick in (0.0, 0.25, 0.5, 0.75, 1.0):
            yy = top_y + ph * (1.0 - tick)
            svg.append(f'<line x1="{left_x}" y1="{yy:.1f}" x2="{left_x + pw}" y2="{yy:.1f}" stroke="#E2E8F0" stroke-width="1"/>')
            svg.append(f'<text x="{left_x - 8}" y="{yy + 4:.1f}" text-anchor="end" font-size="11" fill="#475569">{tick:.2f}</text>')
        for k in budgets:
            xx = left_x + pw * (k - min_k) / k_span
            svg.append(f'<line x1="{xx:.1f}" y1="{top_y}" x2="{xx:.1f}" y2="{top_y + ph}" stroke="#F1F5F9" stroke-width="1"/>')
            svg.append(f'<text x="{xx:.1f}" y="{top_y + ph + 18}" text-anchor="middle" font-size="11" fill="#475569">{k}</text>')
        svg.append(f'<rect x="{left_x}" y="{top_y}" width="{pw}" height="{ph}" fill="none" stroke="#94A3B8" stroke-width="1.2"/>')
        svg.append(
            f'<text x="{left_x + pw/2:.1f}" y="{top_y + ph + 38}" text-anchor="middle" font-size="12" fill="#334155">ROI Budget (K)</text>'
        )

        # Plot lines
        for mkey, series in curve_data.items():
            ys = series[metric_key]
            pts = []
            for k, yv in zip(budgets, ys):
                if np.isnan(yv):
                    continue
                xx = left_x + pw * (k - min_k) / k_span
                yy = top_y + ph * (1.0 - float(np.clip(yv, 0.0, 1.0)))
                pts.append((xx, yy))
            if not pts:
                continue
            color, dash = palette.get(mkey, ("#3B82F6", ""))
            dash_attr = f' stroke-dasharray="{dash}"' if dash else ""
            path_d = " ".join(f"{'M' if i == 0 else 'L'}{x:.1f},{y:.1f}" for i, (x, y) in enumerate(pts))
            svg.append(f'<path d="{path_d}" fill="none" stroke="{color}" stroke-width="2.2"{dash_attr}/>')
            for x, y in pts:
                svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.2" fill="{color}"/>')

    # Legend at bottom
    lx, ly = 50, 378
    for idx, mkey in enumerate(curve_data.keys()):
        col = idx % 5
        row = idx // 5
        x0 = lx + col * 182
        y0 = ly + row * 20
        color, dash = palette.get(mkey, ("#3B82F6", ""))
        dash_attr = f' stroke-dasharray="{dash}"' if dash else ""
        disp, _ = _display_info(mkey)
        short = disp[:22]
        svg.append(f'<line x1="{x0}" y1="{y0}" x2="{x0 + 18}" y2="{y0}" stroke="{color}" stroke-width="2.5"{dash_attr}/>')
        svg.append(f'<text x="{x0 + 23}" y="{y0 + 4}" font-size="10.5" fill="#1E293B">{short}</text>')

    svg.append("</svg>")
    path.write_text("\n".join(svg), encoding="utf-8")


def _try_write_budget_curves_png(
    curve_data: Dict[str, Dict[str, List[float]]],
    budgets: Sequence[int],
    path: Path,
) -> None:
    try:
        import matplotlib.pyplot as plt  # type: ignore
    except ImportError:
        return

    fig, axes = plt.subplots(1, 2, figsize=(11, 4.4), dpi=200)
    specs = [
        ("A. ST Cluster Recall vs. Budget K", "cluster_recall"),
        ("B. Rare-Niche Recall vs. Budget K", "rare_niche_recall"),
    ]
    for ax, (title, key) in zip(axes, specs):
        for mkey, series in curve_data.items():
            disp, _ = _display_info(mkey)
            ls = "--" if mkey in ("random", "oracle_st") else "-"
            lw = 2.2 if mkey == "oracle_st" else 1.8
            ax.plot(budgets, series[key], marker="o", linestyle=ls, linewidth=lw, label=disp)
        ax.set_title(title, fontsize=11, fontweight="bold")
        ax.set_xlabel("ROI Budget (K)")
        ax.set_ylabel("Patient-Level Mean Recall")
        ax.set_ylim(-0.02, 1.05)
        ax.grid(True, alpha=0.3)
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=5, fontsize=8, frameon=False, bbox_to_anchor=(0.5, -0.04))
    fig.tight_layout(rect=[0, 0.08, 1, 1])
    fig.savefig(path, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Standardized H&E-guided Spatial ROI Sampling Benchmark Suite"
    )
    parser.add_argument("--synthetic", action="store_true", help="Run smoke test on synthetic cohort (code verification only)")
    parser.add_argument("--npz-dir", type=str, default=None, help="Directory of standardized .npz SlideData files")
    parser.add_argument("--budgets", type=int, nargs="+", default=[1, 2, 4, 6, 8], help="ROI budget sweep values")
    parser.add_argument("--eval-k", type=int, default=6, help="Focal ROI budget K for the main comparison table")
    parser.add_argument("--shape", choices=["square", "circle"], default="square", help="Physical ROI geometry")
    parser.add_argument("--size", type=float, default=None, help="Physical ROI side/diameter in coordinate units")
    parser.add_argument("--margin", type=float, default=0.0, help="Extra physical separation margin")
    parser.add_argument("--min-spots", type=int, default=4, help="Minimum QC-valid spots per feasible ROI")
    parser.add_argument("--seeds", type=int, default=5, help="Random seeds for Random Feasible baseline")
    parser.add_argument(
        "--external",
        action="append",
        default=[],
        help="External tool ROI coordinates CSV as Name=/path/to/rois.csv (repeatable)",
    )
    parser.add_argument("--out-dir", type=str, default="benchmark_results", help="Output directory")
    args = parser.parse_args()

    if args.synthetic:
        print("[INFO] Running pipeline verification on SYNTHETIC multi-patient cohort (demo/smoke-test only).")
        slides = generate_synthetic_cohort(n_patients=6, seed=2026)
    elif args.npz_dir:
        npz_files = sorted(Path(args.npz_dir).glob("*.npz"))
        if not npz_files:
            raise FileNotFoundError(f"No .npz slide files found in {args.npz_dir}")
        slides = [load_slide_npz(f) for f in npz_files]
        print(f"[INFO] Loaded {len(slides)} real slides across {len(set(s.patient_id for s in slides))} patients.")
    else:
        raise ValueError("Specify either --synthetic (smoke test) or --npz-dir <folder_with_slides>.")

    ext_tools: Dict[str, str] = {}
    for item in args.external:
        if "=" not in item:
            raise ValueError(f"Invalid --external format '{item}'. Use Name=/path/to/file.csv")
        k_name, k_path = item.split("=", 1)
        ext_tools[k_name.strip()] = k_path.strip()

    run_benchmark(
        slides=slides,
        budgets=args.budgets,
        eval_k=args.eval_k,
        roi_shape=args.shape,
        roi_size=args.size,
        roi_margin=args.margin,
        min_spots_per_roi=args.min_spots,
        n_random_seeds=args.seeds,
        external_tools=ext_tools,
        out_dir=args.out_dir,
    )
    out_p = Path(args.out_dir)
    print(f"[DONE] Saved comparative results to: {out_p.resolve()}")
    print((out_p / "comparison_table.md").read_text(encoding="utf-8"))


if __name__ == "__main__":
    main()
