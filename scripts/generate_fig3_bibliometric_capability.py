"""Generate Figure 3 (Post-Revision): Strict 2016-2026 Bibliometrics & Re-Audited Capability Matrix.

Improvements addressing peer-review feedback:
  - Strict 2016-2026 window (n = 50 included primary studies; zero pre-2016 foundations mixed in).
  - Clean method-only denominators in Panel B (n = 35 computational method papers) using the
    exact 4 functional roles (no 4-vs-7 mismatch) plus explicit Tier 1-4 validation breakdown.
  - Panel C separates 13 Pre-Acquisition Frameworks (subtotals out of 13) from 3 Adjacent
    Non-Sampling Tools, with S2-omics accurately updated to Partial for heuristic adaptive ROI
    count and Partial for retrospective multi-platform evaluation.
  - Larger, print-legible font sizes throughout.
"""

from __future__ import annotations

import csv
import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PRISMA_DIR = ROOT / "prisma"
OUT_DIR = ROOT / "figures"
OUT_DIR.mkdir(parents=True, exist_ok=True)

HTML_PATH = OUT_DIR / "fig3_bibliometric_capability.html"
SVG_PATH = OUT_DIR / "fig3_bibliometric_capability.svg"
PDF_PATH = OUT_DIR / "fig3_bibliometric_capability.pdf"
PNG_PATH = OUT_DIR / "fig3_bibliometric_capability.png"

W = 1600
H = 1090


def esc(s: str) -> str:
    return s.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")


def status_badge(val: str, cx: float, cy: float) -> str:
    if val == "Yes":
        return (
            f'<circle cx="{cx}" cy="{cy}" r="9.5" fill="#059669" stroke="#047857" stroke-width="1.3"/>'
            f'<path d="M {cx-4.2} {cy+0.2} L {cx-1.1} {cy+3.3} L {cx+4.6} {cy-3.1}" '
            f'fill="none" stroke="#FFFFFF" stroke-width="2.1" stroke-linecap="round" stroke-linejoin="round"/>'
        )
    if val == "Partial":
        return (
            f'<circle cx="{cx}" cy="{cy}" r="9.5" fill="#FEF3C7" stroke="#D97706" stroke-width="1.5"/>'
            f'<path d="M {cx} {cy-9.5} A 9.5 9.5 0 0 0 {cx} {cy+9.5} Z" fill="#D97706"/>'
        )
    return (
        f'<circle cx="{cx}" cy="{cy}" r="8.2" fill="#F1F5F9" stroke="#CBD5E1" stroke-width="1.3"/>'
        f'<line x1="{cx-3.5}" y1="{cy}" x2="{cx+3.5}" y2="{cy}" stroke="#94A3B8" stroke-width="1.8" stroke-linecap="round"/>'
    )


def build_svg() -> str:
    summary = json.loads((PRISMA_DIR / "prisma_summary.json").read_text(encoding="utf-8"))
    cap_rows = list(csv.DictReader((PRISMA_DIR / "capability_matrix.csv").open(encoding="utf-8")))
    comp_rows = [r for r in cap_rows if r["band"] == "comp_preacq"]
    base_rows = [r for r in cap_rows if r["band"] == "baseline_ref"]
    adj_rows = [r for r in cap_rows if r["band"] == "adjacent"]

    parts: list[str] = []
    parts.append(
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}">'
    )
    parts.append(
        """<defs>
  <style>
    text { font-family: 'Segoe UI', 'Helvetica Neue', Arial, sans-serif; }
    .panel-title { font-size: 16.5px; font-weight: 700; fill: #0F172A; }
    .sub-title { font-size: 13.5px; font-weight: 700; fill: #334155; }
    .axis-lbl { font-size: 12.2px; fill: #475569; }
    .val-lbl { font-size: 12.4px; font-weight: 700; fill: #0F172A; }
    .bar-lbl { font-size: 12.6px; fill: #1E293B; }
    .tbl-hdr { font-size: 12.6px; font-weight: 700; fill: #0F172A; }
    .tbl-row { font-size: 12.8px; fill: #1E293B; }
    .fam-pill { font-size: 11.4px; font-weight: 700; }
    .legend-txt { font-size: 12.4px; fill: #334155; }
  </style>
  <filter id="sh" x="-2%" y="-3%" width="104%" height="108%">
    <feDropShadow dx="0" dy="1.5" stdDeviation="2" flood-color="#0F172A" flood-opacity="0.05"/>
  </filter>
</defs>"""
    )
    parts.append(f'<rect x="0" y="0" width="{W}" height="{H}" fill="#FFFFFF"/>')

    # =========================================================================
    # PANEL A (TOP-LEFT): STRICT 2016-2026 CORPUS BY YEAR (n = 50)
    # =========================================================================
    pa_x, pa_y, pa_w, pa_h = 24, 18, 665, 368
    parts.append(
        f'<rect x="{pa_x}" y="{pa_y}" width="{pa_w}" height="{pa_h}" rx="12" '
        f'fill="#F8FAFC" stroke="#CBD5E1" stroke-width="1.4" filter="url(#sh)"/>'
    )
    n_tot = summary["N_included_total"]
    parts.append(
        f'<text x="{pa_x+20}" y="{pa_y+32}" class="panel-title">A. Included 2016–2026 Studies (n = {n_tot})</text>'
    )

    # Legend
    parts.append(f'<rect x="{pa_x+384}" y="{pa_y+19}" width="14" height="14" rx="3" fill="#0F766E"/>')
    parts.append(f'<text x="{pa_x+404}" y="{pa_y+31}" class="legend-txt">Peer-reviewed ({summary["N_peer_reviewed"]})</text>')
    parts.append(f'<rect x="{pa_x+540}" y="{pa_y+19}" width="14" height="14" rx="3" fill="#F59E0B"/>')
    parts.append(f'<text x="{pa_x+560}" y="{pa_y+31}" class="legend-txt">Preprint* ({summary["N_preprints"]})</text>')

    years_order = [str(y) for y in range(2017, 2027)]
    by_year = summary["by_year"]
    max_y = 18
    chart_x0, chart_y0 = pa_x + 56, pa_y + 318
    chart_w, chart_h = pa_w - 82, 236

    for gv in [0, 4, 8, 12, 16]:
        gy = chart_y0 - (gv / max_y) * chart_h
        parts.append(
            f'<line x1="{chart_x0}" y1="{gy:.1f}" x2="{chart_x0+chart_w}" y2="{gy:.1f}" '
            f'stroke="#E2E8F0" stroke-width="1.1" {"" if gv == 0 else "stroke-dasharray=\"4,3\""}/>'
        )
        parts.append(f'<text x="{chart_x0-10}" y="{gy+4:.1f}" text-anchor="end" class="axis-lbl">{gv}</text>')

    bar_slot = chart_w / len(years_order)
    bar_w = 36
    for idx, yr in enumerate(years_order):
        d = by_year.get(yr, {"Peer-reviewed": 0, "Preprint": 0})
        pr = d.get("Peer-reviewed", 0)
        pp = d.get("Preprint", 0)
        tot = pr + pp
        cx = chart_x0 + idx * bar_slot + bar_slot / 2
        bx = cx - bar_w / 2
        h_pr = (pr / max_y) * chart_h
        h_pp = (pp / max_y) * chart_h
        if pr > 0:
            parts.append(f'<rect x="{bx:.1f}" y="{chart_y0 - h_pr:.1f}" width="{bar_w}" height="{h_pr:.1f}" rx="3" fill="#0F766E"/>')
        if pp > 0:
            parts.append(f'<rect x="{bx:.1f}" y="{chart_y0 - h_pr - h_pp:.1f}" width="{bar_w}" height="{h_pp:.1f}" rx="3" fill="#F59E0B"/>')
        if tot > 0:
            parts.append(f'<text x="{cx:.1f}" y="{chart_y0 - h_pr - h_pp - 7:.1f}" text-anchor="middle" class="val-lbl">{tot}</text>')
        parts.append(f'<text x="{cx:.1f}" y="{chart_y0 + 21}" text-anchor="middle" class="axis-lbl">{yr}</text>')

    # Dynamic callout badge
    n_2426 = sum(by_year[y]["Peer-reviewed"] + by_year[y]["Preprint"] for y in ("2024", "2025", "2026"))
    pct_2426 = 100.0 * n_2426 / n_tot
    n26_pp = by_year["2026"]["Preprint"]
    n26_tot = n26_pp + by_year["2026"]["Peer-reviewed"]
    pct_26_pp = 100.0 * n26_pp / n26_tot
    parts.append(f'<rect x="{pa_x+68}" y="{pa_y+56}" width="292" height="50" rx="8" fill="#FFFFFF" stroke="#99F6E4" stroke-width="1.3"/>')
    parts.append(f'<text x="{pa_x+82}" y="{pa_y+78}" style="font-size:12.8px;font-weight:700;fill:#0F766E;">{pct_2426:.1f}% ({n_2426} / {n_tot}) published in 2024–2026</text>')
    parts.append(f'<text x="{pa_x+82}" y="{pa_y+97}" style="font-size:11.6px;fill:#475569;">{pct_26_pp:.1f}% of 2026 studies remain preprints*</text>')

    # =========================================================================
    # PANEL B (TOP-RIGHT): METHOD-ONLY ROLES (4) & VALIDATION TIERS (n = 35)
    # =========================================================================
    pb_x, pb_y, pb_w, pb_h = 712, 18, 864, 368
    parts.append(
        f'<rect x="{pb_x}" y="{pb_y}" width="{pb_w}" height="{pb_h}" rx="12" '
        f'fill="#F8FAFC" stroke="#CBD5E1" stroke-width="1.4" filter="url(#sh)"/>'
    )
    n_meth = summary["N_methods_total"]
    n_db = summary["N_datasets_benchmarks"]
    parts.append(
        f'<text x="{pb_x+20}" y="{pb_y+32}" class="panel-title">B. Method-Paper Roles &amp; Validation Depth (n = {n_meth} methods; excl. {n_db} datasets/benchmarks)</text>'
    )

    # Sub-chart B1: Exact 4 Functional Roles (n = 35 methods)
    b1_x = pb_x + 20
    parts.append(f'<text x="{b1_x}" y="{pb_y+64}" class="sub-title">Four Functional Roles (n = {n_meth})</text>')
    m_roles = summary["by_role_methods"]
    roles_spec = [
        ("Signal generation", m_roles.get("Signal generation", 0), "#2563EB"),
        ("Region prioritization", m_roles.get("Region prioritization", 0), "#D97706"),
        ("Physical / exp. selection", m_roles.get("Physical / experimental selection", 0), "#059669"),
        ("Post-acq. subsampling", m_roles.get("Post-acq. subsampling", 0), "#64748B"),
    ]
    max_r = 26
    r_bar_x = b1_x + 165
    r_bar_maxw = 185
    for idx, (lbl, cnt, col) in enumerate(roles_spec):
        ry = pb_y + 92 + idx * 54
        bw = (cnt / max_r) * r_bar_maxw
        parts.append(f'<text x="{r_bar_x - 10}" y="{ry + 18}" text-anchor="end" class="bar-lbl">{esc(lbl)}</text>')
        parts.append(f'<rect x="{r_bar_x}" y="{ry}" width="{r_bar_maxw}" height="26" rx="5" fill="#E2E8F0" opacity="0.55"/>')
        if cnt > 0:
            parts.append(f'<rect x="{r_bar_x}" y="{ry}" width="{bw:.1f}" height="26" rx="5" fill="{col}"/>')
        pct = 100.0 * cnt / n_meth
        parts.append(f'<text x="{r_bar_x + bw + 8:.1f}" y="{ry + 18}" class="val-lbl">{cnt} ({pct:.0f}%)</text>')

    # Sensitivity note inside B1 bottom
    n_pm = summary["N_peer_methods"]
    pm_phys = summary["by_role_peer_methods"].get("Physical / experimental selection", 0)
    pm_sig = summary["by_role_peer_methods"].get("Signal generation", 0)
    parts.append(
        f'<rect x="{b1_x}" y="{pb_y+312}" width="420" height="38" rx="7" fill="#FFFFFF" stroke="#CBD5E1" stroke-width="1.1"/>'
    )
    parts.append(
        f'<text x="{b1_x+12}" y="{pb_y+335}" style="font-size:11.6px;fill:#334155;">'
        f'<tspan font-weight="700" fill="#0F172A">Peer-reviewed only (n={n_pm}):</tspan> {pm_sig} signal ({100*pm_sig/n_pm:.0f}%), {pm_phys} physical ({100*pm_phys/n_pm:.0f}%)</text>'
    )

    # Divider
    parts.append(f'<line x1="{pb_x+454}" y1="{pb_y+54}" x2="{pb_x+454}" y2="{pb_y+352}" stroke="#CBD5E1" stroke-width="1.2"/>')

    # Sub-chart B2: Highest Validation Tier among n = 35 method papers
    b2_x = pb_x + 474
    parts.append(f'<text x="{b2_x}" y="{pb_y+64}" class="sub-title">Highest Validation Tier (n = {n_meth} methods)</text>')
    m_tiers = summary["by_tier_methods"]
    tiers_spec = [
        ("Tier 1: Retrospective", m_tiers.get("Tier 1", 0), "#64748B"),
        ("Tier 2: Cross-cohort", m_tiers.get("Tier 2", 0), "#0284C7"),
        ("Tier 3: Orthogonal", m_tiers.get("Tier 3", 0), "#0D9488"),
        ("Tier 4: Prospective", m_tiers.get("Tier 4", 0), "#DC2626"),
        ("Theory / Simulation", m_tiers.get("Theory / Sim.", 0), "#7C3AED"),
        ("Software / Resource", m_tiers.get("Resource", 0), "#94A3B8"),
    ]
    max_t = 18
    t_bar_x = b2_x + 150
    t_bar_maxw = 152
    for idx, (lbl, cnt, col) in enumerate(tiers_spec):
        ty = pb_y + 88 + idx * 44
        bw = (cnt / max_t) * t_bar_maxw
        parts.append(f'<text x="{t_bar_x - 10}" y="{ty + 17}" text-anchor="end" class="bar-lbl">{esc(lbl)}</text>')
        parts.append(f'<rect x="{t_bar_x}" y="{ty}" width="{t_bar_maxw}" height="24" rx="5" fill="#E2E8F0" opacity="0.55"/>')
        if cnt > 0:
            parts.append(f'<rect x="{t_bar_x}" y="{ty}" width="{bw:.1f}" height="24" rx="5" fill="{col}"/>')
        pct = 100.0 * cnt / n_meth
        txt_col = "#B91C1C" if cnt == 0 else "#0F172A"
        parts.append(f'<text x="{t_bar_x + bw + 8:.1f}" y="{ty + 17}" style="font-size:12.4px;font-weight:700;fill:{txt_col};">{cnt} ({pct:.0f}%)</text>')

    # =========================================================================
    # PANEL C (BOTTOM): CAPABILITY MATRIX (11 COMP. PRE-ACQ + 2 REF + 3 ADJ)
    # =========================================================================
    pc_x, pc_y, pc_w, pc_h = 24, 404, 1552, 672
    parts.append(
        f'<rect x="{pc_x}" y="{pc_y}" width="{pc_w}" height="{pc_h}" rx="12" '
        f'fill="#FFFFFF" stroke="#CBD5E1" stroke-width="1.4" filter="url(#sh)"/>'
    )
    parts.append(
        f'<text x="{pc_x+20}" y="{pc_y+32}" class="panel-title">C. Capability Matrix: 11 Computational Frameworks (2016–2026), 2 Baselines &amp; 3 Adjacent Tools</text>'
    )

    leg_y = pc_y + 26
    parts.append(status_badge("Yes", pc_x + 1110, leg_y))
    parts.append(f'<text x="{pc_x+1127}" y="{leg_y+5}" class="legend-txt">Explicitly supported</text>')
    parts.append(status_badge("Partial", pc_x + 1278, leg_y))
    parts.append(f'<text x="{pc_x+1295}" y="{leg_y+5}" class="legend-txt">Partial / heuristic</text>')
    parts.append(status_badge("No", pc_x + 1425, leg_y))
    parts.append(f'<text x="{pc_x+1442}" y="{leg_y+5}" class="legend-txt">Not addressed</text>')

    col_method_x = pc_x + 22
    col_fam_x = pc_x + 264
    col_centers = [pc_x + 392 + i * 150 for i in range(8)]
    col_headers = [
        ("Single-Pass", "H&E Input"),
        ("Physical Geom.", "& Non-Overlap F"),
        ("Heterogeneous", "Cost C(S) ≤ B"),
        ("Rare-Niche", "Targeting"),
        ("Uncertainty in", "ROI Selection"),
        ("Calib. / Adapt.", "ROI Budgeting"),
        ("External / Cross-", "Cohort (Tier 2)"),
        ("Prospective", "Wet-Lab (Tier 4)"),
    ]

    hdr_y = pc_y + 46
    parts.append(f'<rect x="{pc_x+16}" y="{hdr_y}" width="{pc_w-32}" height="44" rx="6" fill="#F1F5F9" stroke="#CBD5E1" stroke-width="1.1"/>')
    parts.append(f'<text x="{col_method_x+6}" y="{hdr_y+27}" class="tbl-hdr">Representative Framework / Method</text>')
    parts.append(f'<text x="{col_fam_x+24}" y="{hdr_y+27}" text-anchor="middle" class="tbl-hdr">Family</text>')
    for cx, (h1, h2) in zip(col_centers, col_headers):
        parts.append(f'<text x="{cx}" y="{hdr_y+18}" text-anchor="middle" class="tbl-hdr">{esc(h1)}</text>')
        parts.append(f'<text x="{cx}" y="{hdr_y+35}" text-anchor="middle" class="tbl-hdr">{esc(h2)}</text>')

    fam_colors = {
        "F1": ("#EFF6FF", "#1D4ED8"),
        "F2": ("#F0FDFA", "#0F766E"),
        "F3": ("#FFFBEB", "#B45309"),
        "F4": ("#FDF2F8", "#BE185D"),
        "F5": ("#F5F3FF", "#6D28D9"),
        "F6": ("#ECFDF5", "#047857"),
        "Adj.1": ("#F1F5F9", "#475569"),
        "Adj.2": ("#FFF7ED", "#C2410C"),
    }
    keys = ["single_pass_he", "physical_geom", "heterog_cost", "rare_niche", "uq_in_selection", "adaptive_budget", "external_tier2", "prospective_tier4"]
    row_h = 31.0
    cur_y = hdr_y + 48

    def draw_rows(rows_subset):
        nonlocal cur_y
        for idx, row in enumerate(rows_subset):
            bg = "#F8FAFC" if idx % 2 == 1 else "#FFFFFF"
            parts.append(f'<rect x="{pc_x+16}" y="{cur_y}" width="{pc_w-32}" height="{row_h}" fill="{bg}"/>')
            cy = cur_y + row_h / 2
            parts.append(f'<text x="{col_method_x+6}" y="{cy+4.5}" class="tbl-row">{esc(row["method"])}</text>')
            fbg, ffg = fam_colors[row["family"]]
            parts.append(f'<rect x="{col_fam_x-4}" y="{cy-11}" width="56" height="22" rx="5" fill="{fbg}" stroke="{ffg}" stroke-width="1.0"/>')
            parts.append(f'<text x="{col_fam_x+24}" y="{cy+4}" text-anchor="middle" class="fam-pill" fill="{ffg}">{esc(row["family"])}</text>')
            for cx, k in zip(col_centers, keys):
                parts.append(status_badge(row[k], cx, cy))
            cur_y += row_h

    # Band 1: 11 Computational Pre-Acquisition Frameworks (2016-2026)
    draw_rows(comp_rows)

    # Subtotal row strictly for 2016-2026 computational pre-acquisition frameworks (Yes / 11)
    cur_y += 3
    parts.append(f'<rect x="{pc_x+16}" y="{cur_y}" width="{pc_w-32}" height="32" rx="5" fill="#EFF6FF" stroke="#93C5FD" stroke-width="1.1"/>')
    parts.append(f'<text x="{col_method_x+6}" y="{cur_y+21}" style="font-size:12.2px;font-weight:700;fill:#1E3A8A;">2016–2026 computational pre-acq. (Yes / 11)</text>')
    for cx, k in zip(col_centers, keys):
        ycnt = sum(1 for r in comp_rows if r[k] == "Yes")
        col = "#059669" if ycnt >= 4 else ("#B45309" if ycnt >= 2 else "#B91C1C")
        parts.append(f'<text x="{cx}" y="{cur_y+21}" text-anchor="middle" style="font-size:12.6px;font-weight:700;fill:{col};">{ycnt} / 11</text>')
    cur_y += 38

    # Band 2: Baseline & Pre-2016 Clinical Reference Workflows
    parts.append(f'<line x1="{pc_x+16}" y1="{cur_y}" x2="{pc_x+pc_w-16}" y2="{cur_y}" stroke="#94A3B8" stroke-width="1.3" stroke-dasharray="6,3"/>')
    cur_y += 4
    draw_rows(base_rows)

    # Band 3: Adjacent Non-Sampling Tools
    cur_y += 2
    parts.append(f'<line x1="{pc_x+16}" y1="{cur_y}" x2="{pc_x+pc_w-16}" y2="{cur_y}" stroke="#94A3B8" stroke-width="1.3" stroke-dasharray="6,3"/>')
    cur_y += 4
    draw_rows(adj_rows)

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
  @page {{ size: {w_in:.2f}in {h_in:.2f}in; margin: 0; }}
  html, body {{ margin: 0; padding: 0; width: {w_in:.2f}in; height: {h_in:.2f}in; overflow: hidden; background: #FFFFFF; }}
  svg {{ display: block; width: {w_in:.2f}in; height: {h_in:.2f}in; }}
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
        sys.exit(1)

    cmd_pdf = [str(edge_exe), "--headless=new", "--disable-gpu", "--no-pdf-header-footer", f"--print-to-pdf={PDF_PATH.resolve()}", HTML_PATH.resolve().as_uri()]
    res = subprocess.run(cmd_pdf, capture_output=True, text=True, check=False)
    if res.returncode != 0 or not PDF_PATH.exists():
        cmd_pdf[1] = "--headless"
        subprocess.run(cmd_pdf, capture_output=True, text=True, check=True)

    cmd_png = [str(edge_exe), "--headless=new", "--disable-gpu", f"--window-size={W},{H}", "--hide-scrollbars", f"--screenshot={PNG_PATH.resolve()}", HTML_PATH.resolve().as_uri()]
    subprocess.run(cmd_png, capture_output=True, text=True, check=False)
    if HTML_PATH.exists():
        HTML_PATH.unlink()
    print(f"Generated revised Figure 3 PDF: {PDF_PATH} ({PDF_PATH.stat().st_size:,} bytes)")


if __name__ == "__main__":
    main()
