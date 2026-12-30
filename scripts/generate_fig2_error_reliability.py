"""Generate Figure 2 (Section 6): Error Propagation & Prediction-to-Sampling Reliability Disconnect.

Pure SVG rendered to crisp vector PDF + high-res PNG via headless Microsoft Edge,
matching the exact visual language of Figure 1 (no baked-in title/caption, no
hardcoded section numbers, true Unicode dashes, zero Paper-2 leakage).
"""

from __future__ import annotations

from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
OUT_DIR = ROOT / "figures"
OUT_DIR.mkdir(parents=True, exist_ok=True)
HTML_PATH = OUT_DIR / "fig2_error_reliability.html"
SVG_PATH = OUT_DIR / "fig2_error_reliability.svg"
PDF_PATH = OUT_DIR / "fig2_error_reliability.pdf"
PNG_PATH = OUT_DIR / "fig2_error_reliability.png"

W = 1600
H = 826


def esc(s: str) -> str:
    return (
        s.replace("&", "&amp;")
        .replace("<", "&lt;")
        .replace(">", "&gt;")
    )


def build_svg() -> str:
    parts: list[str] = []
    parts.append(
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}">'
    )
    parts.append(
        """<defs>
  <style>
    text { font-family: 'Segoe UI', 'Helvetica Neue', Arial, sans-serif; }
    .band-title { font-size: 15.5px; font-weight: 700; fill: #0F172A; }
    .stage-title { font-size: 13.5px; font-weight: 700; fill: #0F172A; }
    .stage-num { font-size: 13px; font-weight: 700; fill: #FFFFFF; }
    .bullet { font-size: 12.2px; fill: #334155; }
    .effect { font-size: 11.6px; font-style: italic; font-weight: 600; }
    .panel-hdr { font-size: 14.5px; font-weight: 700; }
    .sub-unit { font-size: 12.4px; font-weight: 700; }
    .card-title { font-size: 12.6px; font-weight: 700; fill: #0F172A; }
    .card-desc { font-size: 11.4px; fill: #475569; }
    .bar-title { font-size: 12.4px; font-weight: 700; fill: #92400E; }
    .bar-desc { font-size: 11.2px; fill: #334155; }
    .footnote { font-size: 11.2px; font-style: italic; fill: #64748B; }
  </style>
  <filter id="cardShadow" x="-3%" y="-4%" width="106%" height="110%">
    <feDropShadow dx="0" dy="1.5" stdDeviation="2.0" flood-color="#0F172A" flood-opacity="0.06"/>
  </filter>
  <marker id="arrowSlate" viewBox="0 0 10 10" refX="8.5" refY="5" markerWidth="7" markerHeight="7" orient="auto">
    <path d="M 0 1.2 L 9 5 L 0 8.8 z" fill="#64748B"/>
  </marker>
  <marker id="arrowTeal" viewBox="0 0 10 10" refX="8.5" refY="5" markerWidth="7" markerHeight="7" orient="auto">
    <path d="M 0 1.2 L 9 5 L 0 8.8 z" fill="#0F766E"/>
  </marker>
  <marker id="arrowRose" viewBox="0 0 10 10" refX="8.5" refY="5" markerWidth="7" markerHeight="7" orient="auto">
    <path d="M 0 1.2 L 9 5 L 0 8.8 z" fill="#9F1239"/>
  </marker>
</defs>"""
    )

    # White background
    parts.append(f'<rect x="0" y="0" width="{W}" height="{H}" fill="#FFFFFF"/>')

    # =========================================================================
    # BAND A: COMPOUNDING SOURCES OF ERROR (TOP)
    # =========================================================================
    parts.append(
        '<rect x="26" y="20" width="1548" height="278" rx="14" fill="#F8FAFC" stroke="#CBD5E1" stroke-width="1.3"/>'
    )
    parts.append(
        '<text x="50" y="50" class="band-title">A. Compounding Sources of Error Across the H&amp;E-to-Spatial-Omics Pipeline</text>'
    )

    stages = [
        {
            "num": "1",
            "title": "Pre-Analytical & Imaging",
            "color": "#1D4ED8",
            "bg": "#EFF6FF",
            "ec": "#93C5FD",
            "items": [
                "• Stain & scanner variability",
                "• Tissue folds, blur & pen marks",
                "• FFPE vs. fresh-frozen artifacts",
            ],
            "effect": "Distorts tile appearance & embeddings",
        },
        {
            "num": "2",
            "title": "Representation & Inference",
            "color": "#0F766E",
            "bg": "#F0FDFA",
            "ec": "#5EEAD4",
            "items": [
                "• Aleatoric & identifiability limits",
                "• Epistemic model uncertainty",
                "• Institutional site & cohort shift",
            ],
            "effect": "Biases rankings & virtual ST signals",
        },
        {
            "num": "3",
            "title": "Registration & Geometry",
            "color": "#B45309",
            "bg": "#FFFBEB",
            "ec": "#FCD34D",
            "items": [
                "• Adjacent-section offset (protocol-dep.)",
                "• Nonlinear tissue stretching",
                "• 3D drift of compact niches",
            ],
            "effect": "Misaligns digital ROI vs. target tissue",
        },
        {
            "num": "4",
            "title": "Physical Acquisition & Assay",
            "color": "#9F1239",
            "bg": "#FFF1F2",
            "ec": "#FDA4AF",
            "items": [
                "• Localized RNA degradation",
                "• Tissue detachment / low capture",
                "• Coring or FOV placement error",
            ],
            "effect": "Degrades realized molecular yield",
        },
    ]

    box_w = 348
    box_h = 208
    gap = 36
    start_x = 50
    box_y = 70

    for i, st in enumerate(stages):
        bx = start_x + i * (box_w + gap)
        # Main card
        parts.append(
            f'<rect x="{bx}" y="{box_y}" width="{box_w}" height="{box_h}" rx="10" '
            f'fill="#FFFFFF" stroke="{st["ec"]}" stroke-width="1.6" filter="url(#cardShadow)"/>'
        )
        # Header band
        parts.append(
            f'<path d="M {bx+10} {box_y} H {bx+box_w-10} Q {bx+box_w} {box_y} {bx+box_w} {box_y+10} '
            f'V {box_y+46} H {bx} V {box_y+10} Q {bx} {box_y} {bx+10} {box_y} Z" '
            f'fill="{st["bg"]}" stroke="{st["ec"]}" stroke-width="1.1"/>'
        )
        # Number pill
        parts.append(
            f'<rect x="{bx+12}" y="{box_y+10}" width="26" height="26" rx="6" fill="{st["color"]}"/>'
        )
        parts.append(
            f'<text x="{bx+25}" y="{box_y+28}" text-anchor="middle" class="stage-num">{st["num"]}</text>'
        )
        parts.append(
            f'<text x="{bx+48}" y="{box_y+28}" class="stage-title">{esc(st["title"])}</text>'
        )

        # Bullets
        for j, line in enumerate(st["items"]):
            parts.append(
                f'<text x="{bx+16}" y="{box_y+76 + j*31}" class="bullet">{esc(line)}</text>'
            )

        # Effect bar
        parts.append(
            f'<rect x="{bx+12}" y="{box_y+162}" width="{box_w-24}" height="34" rx="6" '
            f'fill="#F8FAFC" stroke="#E2E8F0" stroke-width="1.0"/>'
        )
        parts.append(
            f'<text x="{bx + box_w/2}" y="{box_y+183}" text-anchor="middle" class="effect" '
            f'fill="{st["color"]}">{esc(st["effect"])}</text>'
        )

        # Arrow to next stage
        if i < len(stages) - 1:
            ax1 = bx + box_w + 4
            ax2 = bx + box_w + gap - 5
            ay = box_y + box_h / 2
            parts.append(
                f'<line x1="{ax1}" y1="{ay}" x2="{ax2}" y2="{ay}" '
                f'stroke="#64748B" stroke-width="2.2" marker-end="url(#arrowSlate)"/>'
            )

    # =========================================================================
    # BAND B: STRUCTURAL DISCONNECT (BOTTOM)
    # =========================================================================
    parts.append(
        '<rect x="26" y="346" width="1548" height="462" rx="14" fill="#FFFFFF" stroke="#CBD5E1" stroke-width="1.3"/>'
    )
    parts.append(
        '<text x="800" y="376" text-anchor="middle" class="band-title">B. Structural Disconnect Between Prediction-Level Uncertainty and Sampling-Level Reliability</text>'
    )

    # Clean orthogonal connectors between Band A and Band B (zero text crossings!)
    # Stage 2 bottom center -> Band B Left Panel (Current UQ Scope)
    s2_x = start_x + 1 * (box_w + gap) + box_w / 2
    parts.append(
        f'<path d="M {s2_x} 278 V 322 H 279 V 392" '
        f'fill="none" stroke="#0F766E" stroke-width="1.9" stroke-dasharray="6,4" marker-end="url(#arrowTeal)"/>'
    )
    parts.append(
        '<rect x="352" y="309" width="212" height="24" rx="12" fill="#F0FDFA" stroke="#5EEAD4" stroke-width="1.1"/>'
    )
    parts.append(
        '<text x="458" y="325" text-anchor="middle" style="font-size:11.2px;font-weight:700;fill:#0F766E;">Current UQ operates here</text>'
    )

    # Stage 3 & Stage 4 bottoms -> bracket -> Band B Right Panel (Target Sampling Level)
    s3_x = start_x + 2 * (box_w + gap) + box_w / 2
    s4_x = start_x + 3 * (box_w + gap) + box_w / 2
    parts.append(
        f'<path d="M {s3_x} 278 V 292 H {s4_x} V 278" '
        f'fill="none" stroke="#9F1239" stroke-width="1.5" stroke-dasharray="4,3"/>'
    )
    s34_mid = (s3_x + s4_x) / 2
    parts.append(
        f'<path d="M {s34_mid} 292 V 322 H 1321 V 392" '
        f'fill="none" stroke="#9F1239" stroke-width="1.9" stroke-dasharray="6,4" marker-end="url(#arrowRose)"/>'
    )
    parts.append(
        '<rect x="1110" y="309" width="216" height="24" rx="12" fill="#FFF1F2" stroke="#FDA4AF" stroke-width="1.1"/>'
    )
    parts.append(
        '<text x="1218" y="325" text-anchor="middle" style="font-size:11.2px;font-weight:700;fill:#9F1239;">Sampling risk realized here</text>'
    )

    p_y = 396
    p_h = 396

    # --- LEFT PANEL: Current UQ Scope ---
    lp_x, lp_w = 50, 458
    parts.append(
        f'<rect x="{lp_x}" y="{p_y}" width="{lp_w}" height="{p_h}" rx="11" '
        f'fill="#F0FDFA" stroke="#0F766E" stroke-width="1.7" filter="url(#cardShadow)"/>'
    )
    parts.append(
        f'<path d="M {lp_x+11} {p_y} H {lp_x+lp_w-11} Q {lp_x+lp_w} {p_y} {lp_x+lp_w} {p_y+11} '
        f'V {p_y+46} H {lp_x} V {p_y+11} Q {lp_x} {p_y} {lp_x+11} {p_y} Z" fill="#0F766E"/>'
    )
    parts.append(
        f'<text x="{lp_x + lp_w/2}" y="{p_y+29}" text-anchor="middle" class="panel-hdr" fill="#FFFFFF">Current UQ Scope: Prediction Level</text>'
    )
    parts.append(
        f'<text x="{lp_x+18}" y="{p_y+72}" class="sub-unit" fill="#115E59">Unit of calibration: Patch, spot, cell, or gene</text>'
    )

    uq_cards = [
        ("Deep Ensembles & MC Dropout", "Epistemic vs. aleatoric variance on tiles or genes"),
        ("Pathology OOD Detection", "Artifact & unseen-domain screening (Linmans, 2023)"),
        ("Conformal Spatial Imputation", "Cell- and gene-level prediction intervals (TISSUE, 2024)"),
        ("Multiscale Virtual-ST Conformal", "Calibrated p-values & FDR scores (UTOPIA*, 2026)"),
    ]
    for idx, (ctitle, cdesc) in enumerate(uq_cards):
        cy = p_y + 88 + idx * 74
        parts.append(
            f'<rect x="{lp_x+16}" y="{cy}" width="{lp_w-32}" height="62" rx="8" '
            f'fill="#FFFFFF" stroke="#99F6E4" stroke-width="1.2"/>'
        )
        parts.append(
            f'<text x="{lp_x+30}" y="{cy+24}" class="card-title">{esc(ctitle)}</text>'
        )
        parts.append(
            f'<text x="{lp_x+30}" y="{cy+45}" class="card-desc">{esc(cdesc)}</text>'
        )

    # --- CENTER PANEL: Four Structural Barriers ---
    cp_x, cp_w = 556, 488
    parts.append(
        f'<rect x="{cp_x}" y="{p_y}" width="{cp_w}" height="{p_h}" rx="11" '
        f'fill="#FFFBEB" stroke="#D97706" stroke-width="1.7" stroke-dasharray="8,5" filter="url(#cardShadow)"/>'
    )
    parts.append(
        f'<path d="M {cp_x+11} {p_y} H {cp_x+cp_w-11} Q {cp_x+cp_w} {p_y} {cp_x+cp_w} {p_y+11} '
        f'V {p_y+46} H {cp_x} V {p_y+11} Q {cp_x} {p_y} {cp_x+11} {p_y} Z" '
        f'fill="#FEF3C7" stroke="#D97706" stroke-width="1.2"/>'
    )
    parts.append(
        f'<text x="{cp_x + cp_w/2}" y="{p_y+29}" text-anchor="middle" class="panel-hdr" fill="#92400E">Four Structural Translation Barriers</text>'
    )

    barriers = [
        (
            "1. Spatial Correlation & Scale Mismatch",
            "Neighboring patches inside a core/ROI are correlated;",
            "naive aggregation underestimates region uncertainty.",
        ),
        (
            "2. Unit of Exchangeability (Spots vs. Patients)",
            "Within-slide spots are dependent; certifying unseen patients",
            "requires patient-level calibration on modest cohorts.",
        ),
        (
            "3. Rarity vs. Epistemic Unreliability",
            "Genuine minority niches (e.g., TLS) and staining artifacts",
            "can both produce elevated model uncertainty.",
        ),
        (
            "4. Heuristic Budgets vs. Calibrated Abstention",
            "Most selectors fix K (or use uncalibrated heuristics) rather than",
            "adapting effort or abstaining via risk bounds.",
        ),
    ]
    for idx, (btitle, b1, b2) in enumerate(barriers):
        by = p_y + 58 + idx * 81
        parts.append(
            f'<rect x="{cp_x+16}" y="{by}" width="{cp_w-32}" height="71" rx="8" '
            f'fill="#FFFFFF" stroke="#FDE68A" stroke-width="1.2"/>'
        )
        parts.append(
            f'<text x="{cp_x+28}" y="{by+21}" class="bar-title">{esc(btitle)}</text>'
        )
        parts.append(
            f'<text x="{cp_x+28}" y="{by+41}" class="bar-desc">{esc(b1)}</text>'
        )
        parts.append(
            f'<text x="{cp_x+28}" y="{by+59}" class="bar-desc">{esc(b2)}</text>'
        )

    # Arrows linking Left -> Center -> Right
    mid_y = p_y + p_h / 2
    parts.append(
        f'<line x1="{lp_x+lp_w+5}" y1="{mid_y}" x2="{cp_x-7}" y2="{mid_y}" '
        f'stroke="#64748B" stroke-width="2.4" marker-end="url(#arrowSlate)"/>'
    )
    rp_x, rp_w = 1092, 458
    parts.append(
        f'<line x1="{cp_x+cp_w+5}" y1="{mid_y}" x2="{rp_x-7}" y2="{mid_y}" '
        f'stroke="#64748B" stroke-width="2.4" marker-end="url(#arrowSlate)"/>'
    )

    # --- RIGHT PANEL: Target Requirement (Sampling Level) ---
    parts.append(
        f'<rect x="{rp_x}" y="{p_y}" width="{rp_w}" height="{p_h}" rx="11" '
        f'fill="#FFF1F2" stroke="#9F1239" stroke-width="1.7" filter="url(#cardShadow)"/>'
    )
    parts.append(
        f'<path d="M {rp_x+11} {p_y} H {rp_x+rp_w-11} Q {rp_x+rp_w} {p_y} {rp_x+rp_w} {p_y+11} '
        f'V {p_y+46} H {rp_x} V {p_y+11} Q {rp_x} {p_y} {rp_x+11} {p_y} Z" fill="#9F1239"/>'
    )
    parts.append(
        f'<text x="{rp_x + rp_w/2}" y="{p_y+29}" text-anchor="middle" class="panel-hdr" fill="#FFFFFF">Target Requirement: Sampling Level</text>'
    )
    parts.append(
        f'<text x="{rp_x+18}" y="{p_y+72}" class="sub-unit" fill="#881337">Unit of decision: Physical ROI/core set &amp; patient</text>'
    )

    # Experimental decisions card
    parts.append(
        f'<rect x="{rp_x+16}" y="{p_y+88}" width="{rp_w-32}" height="92" rx="8" '
        f'fill="#FFFFFF" stroke="#FECDD3" stroke-width="1.2"/>'
    )
    parts.append(
        f'<text x="{rp_x+30}" y="{p_y+112}" class="card-title">Experimental Decisions Under Uncertainty</text>'
    )
    parts.append(
        f'<text x="{rp_x+30}" y="{p_y+138}" class="bullet">• Physically feasible subset <tspan font-style="italic">S</tspan> ∈ <tspan font-style="italic">F</tspan> (non-overlapping)</text>'
    )
    parts.append(
        f'<text x="{rp_x+30}" y="{p_y+163}" class="bullet">• Specimen-level budget <tspan font-style="italic">B</tspan> &amp; deferral / abstention</text>'
    )

    # Asymmetric cost card
    parts.append(
        f'<rect x="{rp_x+16}" y="{p_y+194}" width="{rp_w-32}" height="186" rx="8" '
        f'fill="#FFFFFF" stroke="#FDA4AF" stroke-width="1.3"/>'
    )
    parts.append(
        f'<text x="{rp_x+30}" y="{p_y+219}" class="sub-unit" fill="#9F1239">Asymmetric Cost of Sampling Errors</text>'
    )

    # FP sub-card
    parts.append(
        f'<rect x="{rp_x+30}" y="{p_y+234}" width="{rp_w-60}" height="60" rx="7" '
        f'fill="#FEF2F2" stroke="#FECACA" stroke-width="1.1"/>'
    )
    parts.append(
        f'<text x="{rp_x+44}" y="{p_y+257}" class="card-title" fill="#B91C1C">False Positive (Artifact / Redundant Zone)</text>'
    )
    parts.append(
        f'<text x="{rp_x+44}" y="{p_y+279}" class="card-desc">→ Wastes scarce assay cost &amp; archival FFPE tissue</text>'
    )

    # FN sub-card
    parts.append(
        f'<rect x="{rp_x+30}" y="{p_y+304}" width="{rp_w-60}" height="60" rx="7" '
        f'fill="#FFF1F2" stroke="#FDA4AF" stroke-width="1.1"/>'
    )
    parts.append(
        f'<text x="{rp_x+44}" y="{p_y+327}" class="card-title" fill="#881337">False Negative / Miss (Rare Niche, e.g., TLS)</text>'
    )
    parts.append(
        f'<text x="{rp_x+44}" y="{p_y+349}" class="card-desc">→ Irreversible biological omission for that patient</text>'
    )

    parts.append("</svg>")
    return "\n".join(parts)


def main() -> None:
    svg_str = build_svg()
    SVG_PATH.write_text(svg_str, encoding="utf-8")

    w_in = W / 96.0
    h_in = H / 96.0
    html_str = f"""<!DOCTYPE html>
<html>
<head>
<meta charset="utf-8"/>
<style>
  @page {{
    size: {w_in:.2f}in {h_in:.2f}in;
    margin: 0;
  }}
  html, body {{
    margin: 0;
    padding: 0;
    width: {w_in:.2f}in;
    height: {h_in:.2f}in;
    overflow: hidden;
    background: #FFFFFF;
  }}
  svg {{
    display: block;
    width: {w_in:.2f}in;
    height: {h_in:.2f}in;
  }}
</style>
</head>
<body>
{svg_str}
</body>
</html>
"""
    HTML_PATH.write_text(html_str, encoding="utf-8")

    edge_candidates = [
        Path(r"C:\Program Files (x86)\Microsoft\Edge\Application\msedge.exe"),
        Path(r"C:\Program Files\Microsoft\Edge\Application\msedge.exe"),
    ]
    edge_exe = next((p for p in edge_candidates if p.exists()), None)
    if edge_exe is None:
        print(f"SVG written to {SVG_PATH}, but Microsoft Edge not found for PDF export.", file=sys.stderr)
        sys.exit(1)

    cmd_pdf = [
        str(edge_exe),
        "--headless=new",
        "--disable-gpu",
        "--no-pdf-header-footer",
        f"--print-to-pdf={PDF_PATH.resolve()}",
        HTML_PATH.resolve().as_uri(),
    ]
    res = subprocess.run(cmd_pdf, capture_output=True, text=True, check=False)
    if res.returncode != 0 or not PDF_PATH.exists():
        cmd_pdf[1] = "--headless"
        subprocess.run(cmd_pdf, capture_output=True, text=True, check=True)

    cmd_png = [
        str(edge_exe),
        "--headless=new",
        "--disable-gpu",
        f"--window-size={W},{H}",
        "--hide-scrollbars",
        f"--screenshot={PNG_PATH.resolve()}",
        HTML_PATH.resolve().as_uri(),
    ]
    subprocess.run(cmd_png, capture_output=True, text=True, check=False)

    if HTML_PATH.exists():
        HTML_PATH.unlink()

    print(f"Generated Figure 2 PDF: {PDF_PATH} ({PDF_PATH.stat().st_size:,} bytes)")
    if PNG_PATH.exists():
        print(f"Generated Figure 2 PNG: {PNG_PATH} ({PNG_PATH.stat().st_size:,} bytes)")


if __name__ == "__main__":
    main()
