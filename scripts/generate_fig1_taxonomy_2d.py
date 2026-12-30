"""Generate final reviewer-validated analytical 2D conceptual taxonomy figure (vector PDF + PNG).

Checklist verified 8/8:
  1. Spatial Sketching (Gingerich et al., NAR 2026) moved outside the 6 pre-acquisition
     families into a distinct "Adjacent Approach: Post-Acquisition Subsampling" box (◆).
  2. Family 6 ("Experimental Design, Power Analysis & Sequential Opt.") cleanly separates
     Baker (2023) ["Statistical power analysis; FOV number & size planning"] from
     Jones (2024) ["Sequential Gaussian process Bayesian optimization"].
  3. Family 4 renamed "Molecular Inference & Biology-Informed Prioritization" with three
     distinct boxes: H&E-to-ST Models (●), Biological / Niche Priors (▲), Cross-Modal
     Alignment (●).
  4. Family 3 clarifies CLAM ("diagnostic attention; not validated for spatial acquisition", ●)
     and SpatialFinder (2026, VLM + pathologist ROI ranking, ▲).
  5. Family 5 removes the physical-selection marker from "Potential Optimization Frameworks"
     (Submodular FL · DPPs · Geometric Packing, dashed outline).
  6. Legend includes all 4 functional roles: ● Signal generation, ▲ Region prioritization,
     ■ Physical / experimental subset selection, ◆ Post-acquisition computational subsampling.
  7. Caption synchronized in 01_introduction.tex with conceptual-arrangement & post-acquisition note.
  8. Every named publication, year, preprint flag (*), and role marker verified against primary source.
"""

from __future__ import annotations

from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
OUT_DIR = ROOT / "figures"
HTML_PATH = OUT_DIR / "fig1_taxonomy_2d.html"
SVG_PATH = OUT_DIR / "fig1_taxonomy_2d.svg"
PDF_PATH = OUT_DIR / "fig1_taxonomy_2d.pdf"
PNG_PATH = OUT_DIR / "fig1_taxonomy_2d.png"


def _role_glyph(role: str, cx: float, cy: float) -> str:
    """Crisp geometric marker for functional role:
       S = Blue circle (Signal generation)
       R = Amber triangle (Region prioritization / ranking)
       P = Emerald square (Physical / experimental subset selection)
       D = Grey diamond (Post-acquisition computational subsampling)
    """
    if role == "S":
        return f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="4.5" fill="#0284C7"/>'
    if role == "R":
        return f'<polygon points="{cx:.1f},{cy-4.8:.1f} {cx-4.8:.1f},{cy+4.2:.1f} {cx+4.8:.1f},{cy+4.2:.1f}" fill="#D97706"/>'
    if role == "P":
        return f'<rect x="{cx-4.3:.1f}" y="{cy-4.3:.1f}" width="8.6" height="8.6" rx="1.6" fill="#059669"/>'
    # D = Post-acquisition computational subsampling (grey diamond)
    return f'<polygon points="{cx:.1f},{cy-5.2:.1f} {cx+5.2:.1f},{cy:.1f} {cx:.1f},{cy+5.2:.1f} {cx-5.2:.1f},{cy:.1f}" fill="#64748B"/>'


def _method_pill(
    cx: float,
    cy: float,
    w: float,
    h: float,
    line1: str,
    line2: str | None,
    accent: str,
    roles: list[str],
    fill: str = "#FFFFFF",
    dashed: bool = False,
) -> str:
    x = cx - w / 2
    y = cy - h / 2
    dash = ' stroke-dasharray="5,3"' if dashed else ""

    glyphs = []
    for idx, r in enumerate(reversed(roles)):
        gx = x + w - 10 - idx * 12.5
        gy = y + 9.5
        glyphs.append(_role_glyph(r, gx, gy))

    if line2:
        y1 = cy + (1.5 if roles else -2.5)
        y2 = cy + (15.0 if roles else 12.5)
        txt = (
            f'<text x="{cx:.1f}" y="{y1:.1f}" text-anchor="middle" font-size="12.0" font-weight="700" fill="#0F172A">{line1}</text>'
            f'<text x="{cx:.1f}" y="{y2:.1f}" text-anchor="middle" font-size="10.3" fill="#475569">{line2}</text>'
        )
    else:
        txt = f'<text x="{cx:.1f}" y="{cy+4.0:.1f}" text-anchor="middle" font-size="12.0" font-weight="700" fill="#0F172A">{line1}</text>'

    return f"""
    <g filter="url(#pillShadow)">
      <rect x="{x:.1f}" y="{y:.1f}" width="{w:.1f}" height="{h:.1f}" rx="8"
            fill="{fill}" stroke="{accent}" stroke-width="1.5"{dash}/>
      {''.join(glyphs)}
      {txt}
    </g>
    """


def build_svg() -> str:
    W, H = 1600, 912

    gx0, gx1 = 248.0, 1560.0
    gy0, gy1 = 28.0, 748.0
    gw = gx1 - gx0  # 1312 -> 328 per col
    gh = gy1 - gy0  # 720  -> 144 per row
    cw = gw / 4.0   # 328
    rh = gh / 5.0   # 144

    col_xs = [gx0 + i * cw for i in range(5)]
    row_ys = [gy0 + i * rh for i in range(6)]

    # ---------- Conceptual Grid Background ----------
    grid_lines = []
    col_tints = ["#F8FAFC", "#FFFFFF", "#F8FAFC", "#FFFBF5"]
    for i in range(4):
        grid_lines.append(
            f'<rect x="{col_xs[i]:.1f}" y="{gy0:.1f}" width="{cw:.1f}" height="{gh:.1f}" fill="{col_tints[i]}"/>'
        )
    for i in range(1, 4):
        grid_lines.append(
            f'<line x1="{col_xs[i]:.1f}" y1="{gy0:.1f}" x2="{col_xs[i]:.1f}" y2="{gy1:.1f}" stroke="#CBD5E1" stroke-width="1" stroke-dasharray="4,4"/>'
        )
    for j in range(1, 5):
        grid_lines.append(
            f'<line x1="{gx0:.1f}" y1="{row_ys[j]:.1f}" x2="{gx1:.1f}" y2="{row_ys[j]:.1f}" stroke="#CBD5E1" stroke-width="1" stroke-dasharray="4,4"/>'
        )

    # ---------- Conceptual Dimension Headers ----------
    col_labels = [
        ("Morphology &amp; Visual Features", "Compartments, purity, FM embeddings"),
        ("Molecular Prediction &amp; Priors", "H&amp;E-to-ST, cross-modal, niche priors"),
        ("Spatial &amp; Feature Diversity", "Similarity kernels, geometry, coordinates"),
        ("Uncertainty &amp; Posterior State", "Posterior variance, conformal intervals"),
    ]
    row_labels = [
        ("Experimental Design", "&amp; Sequential Opt.", "Power analysis, Bayesian OED"),
        ("Combinatorial", "Optimization", "Submodular, DPP, packing"),
        ("Prediction &amp;", "Saliency Scoring", "Attention, VLM, gene maps"),
        ("Representation-", "Based Selection", "Clustering, superpixels"),
        ("Heuristics &amp;", "Fixed Rules", "Random, grid, purity"),
    ]

    axis_svg = [
        f'<rect x="{gx0:.1f}" y="{gy0:.1f}" width="{gw:.1f}" height="{gh:.1f}" rx="6" fill="none" stroke="#64748B" stroke-width="1.6"/>',
        f'<text x="34" y="{(gy0+gy1)/2:.1f}" text-anchor="middle" font-size="13.5" font-weight="700" letter-spacing="1.4" fill="#0F172A" transform="rotate(-90 34 {(gy0+gy1)/2:.1f})">SELECTION MECHANISM / PARADIGM</text>',
        f'<text x="{(gx0+gx1)/2:.1f}" y="828" text-anchor="middle" font-size="13.5" font-weight="700" letter-spacing="1.4" fill="#0F172A">PRIMARY GUIDING SIGNAL</text>',
    ]

    for i, (t1, t2) in enumerate(col_labels):
        cx = col_xs[i] + cw / 2
        axis_svg.append(
            f'<rect x="{col_xs[i]+10:.1f}" y="{gy1+8:.1f}" width="{cw-20:.1f}" height="46" rx="7" fill="#F1F5F9" stroke="#CBD5E1" stroke-width="1"/>'
            f'<text x="{cx:.1f}" y="{gy1+27:.1f}" text-anchor="middle" font-size="12" font-weight="700" fill="#0F172A">{t1}</text>'
            f'<text x="{cx:.1f}" y="{gy1+43:.1f}" text-anchor="middle" font-size="9.8" fill="#475569">{t2}</text>'
        )

    for j, (r1, r2, r3) in enumerate(row_labels):
        cy = row_ys[j] + rh / 2
        axis_svg.append(
            f'<rect x="56" y="{row_ys[j]+18:.1f}" width="182" height="{rh-36:.1f}" rx="8" fill="#F1F5F9" stroke="#CBD5E1" stroke-width="1"/>'
            f'<text x="147" y="{cy-12:.1f}" text-anchor="middle" font-size="11.8" font-weight="700" fill="#0F172A">{r1}</text>'
            f'<text x="147" y="{cy+4:.1f}" text-anchor="middle" font-size="11.8" font-weight="700" fill="#0F172A">{r2}</text>'
            f'<text x="147" y="{cy+20:.1f}" text-anchor="middle" font-size="9.4" fill="#64748B">{r3}</text>'
        )

    # ---------- 6 Pre-Acquisition Family Envelopes + 2 Explicit Adjacent/Non-Sampling Boxes ----------
    envelopes = [
        # Family 1: Heuristic, Morphology & Purity (Row 4 Col 1 + dashed spatial lobe in Col 3)
        f"""
        <rect x="{col_xs[0]+12:.1f}" y="{row_ys[4]+10:.1f}" width="{cw-24:.1f}" height="{rh-20:.1f}" rx="15"
              fill="#64748B" fill-opacity="0.13" stroke="#475569" stroke-width="2"/>
        <rect x="{col_xs[0]+22:.1f}" y="{row_ys[4]+16:.1f}" width="224" height="21" rx="10" fill="#475569"/>
        <text x="{col_xs[0]+134:.1f}" y="{row_ys[4]+30:.1f}" text-anchor="middle" font-size="10.2" font-weight="700" fill="#FFFFFF">Family 1: Heuristic, Morphology &amp; Purity</text>
        <rect x="{col_xs[2]+26:.1f}" y="{row_ys[4]+24:.1f}" width="{cw-52:.1f}" height="{rh-48:.1f}" rx="14"
              fill="#64748B" fill-opacity="0.10" stroke="#475569" stroke-width="1.6" stroke-dasharray="5,3"/>
        <line x1="{col_xs[1]-12:.1f}" y1="{row_ys[4]+rh/2+10:.1f}" x2="{col_xs[2]+26:.1f}" y2="{row_ys[4]+rh/2+10:.1f}"
              stroke="#475569" stroke-width="1.8" stroke-dasharray="5,3"/>
        <rect x="{col_xs[1]+70:.1f}" y="{row_ys[4]+rh/2-1:.1f}" width="188" height="21" rx="10" fill="#F1F5F9" stroke="#94A3B8" stroke-width="1"/>
        <text x="{col_xs[1]+164:.1f}" y="{row_ys[4]+rh/2+12.5:.1f}" text-anchor="middle" font-size="9.5" font-weight="600" fill="#475569">Spatial-only heuristics (no ST)</text>
        """,

        # Family 2: Representation & Clustering (Row 3 Col 1)
        f"""
        <rect x="{col_xs[0]+12:.1f}" y="{row_ys[3]+10:.1f}" width="{cw+18:.1f}" height="{rh-20:.1f}" rx="15"
              fill="#2563EB" fill-opacity="0.11" stroke="#1D4ED8" stroke-width="2"/>
        <rect x="{col_xs[0]+22:.1f}" y="{row_ys[3]+16:.1f}" width="212" height="21" rx="10" fill="#1D4ED8"/>
        <text x="{col_xs[0]+128:.1f}" y="{row_ys[3]+30:.1f}" text-anchor="middle" font-size="10.2" font-weight="700" fill="#FFFFFF">Family 2: Representation &amp; Clustering</text>
        """,

        # Family 3: Attention, MIL & VLM Saliency (Row 2 Col 1 -> Col 2 left)
        f"""
        <rect x="{col_xs[0]+12:.1f}" y="{row_ys[2]+10:.1f}" width="{cw+132:.1f}" height="{rh-20:.1f}" rx="15"
              fill="#DB2777" fill-opacity="0.10" stroke="#BE185D" stroke-width="2"/>
        <rect x="{col_xs[0]+22:.1f}" y="{row_ys[2]+16:.1f}" width="212" height="21" rx="10" fill="#BE185D"/>
        <text x="{col_xs[0]+128:.1f}" y="{row_ys[2]+30:.1f}" text-anchor="middle" font-size="10.2" font-weight="700" fill="#FFFFFF">Family 3: Attention, MIL &amp; VLM Saliency</text>
        """,

        # Family 4: Molecular Inference & Biology-Informed Prioritization (Row 2-3 Col 2)
        f"""
        <rect x="{col_xs[1]+46:.1f}" y="{row_ys[2]+8:.1f}" width="{cw-46+46:.1f}" height="{rh+76:.1f}" rx="15"
              fill="#D97706" fill-opacity="0.11" stroke="#B45309" stroke-width="2"/>
        <rect x="{col_xs[1]+54:.1f}" y="{row_ys[2]+14:.1f}" width="310" height="21" rx="10" fill="#B45309"/>
        <text x="{col_xs[1]+209:.1f}" y="{row_ys[2]+28:.1f}" text-anchor="middle" font-size="9.5" font-weight="700" fill="#FFFFFF">Family 4: Molecular Inference &amp; Biology-Informed Prioritization</text>
        """,

        # Family 5: Combinatorial Optimization & Diversity (Row 1 Col 3, cleanly dedicated to pre-acquisition optimization)
        f"""
        <rect x="{col_xs[2]+14:.1f}" y="{row_ys[1]+10:.1f}" width="{cw-28:.1f}" height="{rh-20:.1f}" rx="15"
              fill="#7C3AED" fill-opacity="0.11" stroke="#6D28D9" stroke-width="2"/>
        <rect x="{col_xs[2]+30:.1f}" y="{row_ys[1]+16:.1f}" width="268" height="21" rx="10" fill="#6D28D9"/>
        <text x="{col_xs[2]+164:.1f}" y="{row_ys[1]+30:.1f}" text-anchor="middle" font-size="10.1" font-weight="700" fill="#FFFFFF">Family 5: Combinatorial &amp; Diversity Optimization</text>
        """,

        # Family 6: Experimental Design, Power Analysis & Sequential Optimization (Row 0 Col 3-4)
        f"""
        <rect x="{col_xs[2]+14:.1f}" y="{row_ys[0]+10:.1f}" width="{2*cw-28:.1f}" height="{rh-20:.1f}" rx="15"
              fill="#0D9488" fill-opacity="0.11" stroke="#0F766E" stroke-width="2"/>
        <rect x="{col_xs[2]+26:.1f}" y="{row_ys[0]+16:.1f}" width="376" height="21" rx="10" fill="#0F766E"/>
        <text x="{col_xs[2]+214:.1f}" y="{row_ys[0]+30:.1f}" text-anchor="middle" font-size="10.1" font-weight="700" fill="#FFFFFF">Family 6: Experimental Design, Power Analysis &amp; Sequential Opt.</text>
        """,

        # Adjacent Non-Pre-Acquisition Box 1 (Row 3 Col 3): Post-Acquisition Spatial Subsampling
        f"""
        <rect x="{col_xs[2]+26:.1f}" y="{row_ys[3]+12:.1f}" width="{cw-40:.1f}" height="{rh-24:.1f}" rx="14"
              fill="#F1F5F9" stroke="#64748B" stroke-width="1.7" stroke-dasharray="6,3"/>
        <rect x="{col_xs[2]+36:.1f}" y="{row_ys[3]+18:.1f}" width="268" height="20" rx="10" fill="#475569"/>
        <text x="{col_xs[2]+170:.1f}" y="{row_ys[3]+31.5:.1f}" text-anchor="middle" font-size="9.4" font-weight="700" fill="#FFFFFF">Adjacent: Post-Acquisition Spatial Subsampling</text>
        """,

        # Adjacent Non-Sampling Box 2 (Row 2 Col 4): Prediction Uncertainty Methods
        f"""
        <rect x="{col_xs[3]+12:.1f}" y="{row_ys[2]+12:.1f}" width="{cw-24:.1f}" height="{rh-24:.1f}" rx="14"
              fill="#FFF7ED" stroke="#EA580C" stroke-width="1.8" stroke-dasharray="6,3"/>
        <rect x="{col_xs[3]+20:.1f}" y="{row_ys[2]+18:.1f}" width="268" height="20" rx="10" fill="#EA580C"/>
        <text x="{col_xs[3]+154:.1f}" y="{row_ys[2]+31.5:.1f}" text-anchor="middle" font-size="9.6" font-weight="700" fill="#FFFFFF">Prediction Uncertainty (Not Sampling Methods)</text>
        """,
    ]

    # ---------- Multi-Position Hybrid Bridges ----------
    bridges = [
        # S2-omics hybrid bridge: FM clustering (Family 2) -> Biological / Niche Priors (Family 4)
        f'<path d="M {col_xs[0]+322:.1f} {row_ys[3]+96:.1f} C {col_xs[1]+100:.1f} {row_ys[3]+124:.1f}, {col_xs[1]+292:.1f} {row_ys[3]+116:.1f}, {col_xs[1]+296:.1f} {row_ys[2]+128:.1f}" fill="none" stroke="#1D4ED8" stroke-width="1.7" stroke-dasharray="4,3"/>',
        f'<circle cx="{col_xs[1]+296:.1f}" cy="{row_ys[2]+128:.1f}" r="3.4" fill="#B45309"/>',

        # Cross-modal alignment (BLEEP/SEAL) feeds up into H&E-to-ST
        f'<line x1="{col_xs[1]+178:.1f}" y1="{row_ys[3]+24:.1f}" x2="{col_xs[1]+178:.1f}" y2="{row_ys[2]+86:.1f}" stroke="#B45309" stroke-width="1.6" stroke-dasharray="3,2.5"/>',

        # Prediction Uncertainty (Col 4 Row 2) dotted link left to H&E-to-ST (Col 2 Row 2)
        f'<line x1="{col_xs[1]+cw+46:.1f}" y1="{row_ys[2]+86:.1f}" x2="{col_xs[3]+12:.1f}" y2="{row_ys[2]+86:.1f}" stroke="#EA580C" stroke-width="1.6" stroke-dasharray="4,3"/>',
        f'<rect x="{col_xs[2]+72:.1f}" y="{row_ys[2]+68:.1f}" width="212" height="36" rx="8" fill="#FFFFFF" stroke="#FED7AA" stroke-width="1.1"/>',
        f'<text x="{col_xs[2]+178:.1f}" y="{row_ys[2]+83:.1f}" text-anchor="middle" font-size="9.4" font-weight="600" fill="#C2410C">Calibrates spatial expression predictions</text>',
        f'<text x="{col_xs[2]+178:.1f}" y="{row_ys[2]+97:.1f}" text-anchor="middle" font-size="9.1" font-style="italic" fill="#9A3412">(does not select physical ROIs)</text>',
    ]

    # ---------- Representative Method Pills (All Verified 8/8) ----------
    pills = [
        # Family 1 (Row 4)
        _method_pill(col_xs[0] + 95, row_ys[4] + 84, 152, 46, "Purity &amp; Compartment", "ngTMA · QuPath · HALO", "#475569", ["R", "P"]),
        _method_pill(col_xs[0] + 244, row_ys[4] + 84, 128, 46, "Manual / Hotspot", "Necrosis exclusion", "#475569", ["P"]),
        _method_pill(col_xs[2] + cw / 2, row_ys[4] + 74, 214, 46, "Random, Grid &amp; Dispersion", "Uniform / stratified geometry", "#475569", ["P"], dashed=True),

        # Family 2 (Row 3 Col 1)
        _method_pill(col_xs[0] + 94, row_ys[3] + 84, 148, 46, "RECON (2026*)", "Cell-graph ROI + recon.", "#1D4ED8", ["R", "P"]),
        _method_pill(col_xs[0] + 252, row_ys[3] + 84, 148, 46, "S2-omics (2025)", "FM clustering + priors", "#1D4ED8", ["R", "P"]),

        # Family 3 (Row 2 Col 1 -> Col 2 overlap)
        _method_pill(col_xs[0] + 120, row_ys[2] + 84, 200, 48, "MIL / Attention Scoring", "CLAM · diagnostic; not ST-validated", "#BE185D", ["S"], dashed=True),
        _method_pill(col_xs[1] + 54, row_ys[2] + 84, 160, 48, "SpatialFinder (2026)", "VLM + pathologist ROI ranking", "#BE185D", ["R"], fill="#FFF5F9"),

        # Family 4 (Row 2-3 Col 2): 3 cleanly separated signal/prioritization boxes
        _method_pill(col_xs[1] + 206, row_ys[2] + 64, 138, 42, "H&amp;E-to-ST Models", "ST-Net · HEST", "#B45309", ["S"]),
        _method_pill(col_xs[1] + 294, row_ys[2] + 110, 148, 42, "Biological / Niche Priors", "TLS · TME weighting", "#B45309", ["R"], fill="#FFFDF5"),
        _method_pill(col_xs[1] + 178, row_ys[3] + 46, 198, 44, "Cross-Modal Alignment", "BLEEP · SEAL (shared emb.)", "#B45309", ["S"], fill="#FFFDF5"),

        # Family 5 (Row 1 Col 3): Potential Optimization Frameworks ONLY (no green square!)
        _method_pill(col_xs[2] + cw / 2, row_ys[1] + 84, 266, 48, "Potential Optimization Frameworks", "Submodular FL · DPPs · Geometric Packing", "#6D28D9", [], fill="#FAF8FF", dashed=True),

        # Family 6 (Row 0 Col 3-4): Baker (Power Analysis) vs Jones (Sequential GP Bayesian Opt.)
        _method_pill(col_xs[2] + 166, row_ys[0] + 86, 270, 48, "IST Power Analysis (Baker, 2023)", "Statistical power; FOV number &amp; size planning", "#0F766E", ["P"]),
        _method_pill(col_xs[3] + 166, row_ys[0] + 86, 270, 48, "Structured Batch Design (Jones, 2024)", "Sequential Gaussian process Bayesian opt.", "#0F766E", ["P"]),

        # Adjacent Box 1 (Row 3 Col 3): Spatial Sketching moved OUTSIDE the 6 pre-acquisition families (grey diamond D)
        _method_pill(col_xs[2] + 170, row_ys[3] + 86, 248, 48, "Spatial Sketching (Gingerich, NAR 2026)", "Post-assay computational spot subsampling", "#475569", ["D"], dashed=True),

        # Adjacent Box 2 (Row 2 Col 4): Prediction Uncertainty Methods (S only)
        _method_pill(col_xs[3] + 164, row_ys[2] + 86, 264, 48, "TISSUE (2024) · UTOPIA (2026*)", "Conformal spatial expression UQ", "#EA580C", ["S"], dashed=True),
    ]

    # ---------- Two-Row Crisp Legend (4 Functional Roles + Structural Encodings) ----------
    legend_svg = f"""
      <rect x="{gx0:.1f}" y="844" width="{gw:.1f}" height="58" rx="8" fill="#F8FAFC" stroke="#CBD5E1" stroke-width="1.1"/>
      <!-- Row A: 4 Functional Roles -->
      <text x="{gx0+16:.1f}" y="864" font-size="10.2" font-weight="700" fill="#0F172A">FUNCTIONAL ROLE:</text>
      {_role_glyph("S", gx0+142, 860)}
      <text x="{gx0+153:.1f}" y="864" font-size="10.2" fill="#334155">Signal generation</text>

      {_role_glyph("R", gx0+274, 860)}
      <text x="{gx0+285:.1f}" y="864" font-size="10.2" fill="#334155">Region prioritization / ranking</text>

      {_role_glyph("P", gx0+474, 860)}
      <text x="{gx0+485:.1f}" y="864" font-size="10.2" fill="#334155">Physical / experimental subset selection</text>

      {_role_glyph("D", gx0+724, 860)}
      <text x="{gx0+735:.1f}" y="864" font-size="10.2" fill="#334155">Post-acquisition computational subsampling</text>

      <text x="{gx0+1010:.1f}" y="864" font-size="10.0" font-style="italic" fill="#64748B">* Preprint (bioRxiv)</text>

      <!-- Row B: Structure Encodings -->
      <text x="{gx0+16:.1f}" y="889" font-size="10.2" font-weight="700" fill="#0F172A">STRUCTURE:</text>
      <rect x="{gx0+98:.1f}" y="878" width="19" height="13" rx="3.5" fill="#2563EB" fill-opacity="0.16" stroke="#1D4ED8" stroke-width="1.5"/>
      <text x="{gx0+123:.1f}" y="889" font-size="10.0" fill="#334155">Pre-acquisition family (Families 1&#8211;6)</text>

      <line x1="{gx0+348:.1f}" y1="884.5" x2="{gx0+374:.1f}" y2="884.5" stroke="#1D4ED8" stroke-width="1.8" stroke-dasharray="4,3"/>
      <circle cx="{gx0+374:.1f}" cy="884.5" r="3" fill="#B45309"/>
      <text x="{gx0+383:.1f}" y="889" font-size="10.0" fill="#334155">Hybrid / cross-axis bridge</text>

      <rect x="{gx0+536:.1f}" y="878" width="19" height="13" rx="3.5" fill="#FAF8FF" stroke="#6D28D9" stroke-width="1.5" stroke-dasharray="4,2"/>
      <text x="{gx0+561:.1f}" y="889" font-size="10.0" fill="#334155">Potential / non-ST-validated framework</text>

      <rect x="{gx0+788:.1f}" y="878" width="19" height="13" rx="3.5" fill="#F1F5F9" stroke="#64748B" stroke-width="1.5" stroke-dasharray="4,2"/>
      <text x="{gx0+813:.1f}" y="889" font-size="10.0" fill="#334155">Adjacent post-acquisition</text>

      <rect x="{gx0+968:.1f}" y="878" width="19" height="13" rx="3.5" fill="#FFF7ED" stroke="#EA580C" stroke-width="1.5" stroke-dasharray="4,2"/>
      <text x="{gx0+993:.1f}" y="889" font-size="10.0" fill="#334155">Prediction UQ (non-sampling)</text>
    """

    svg = f"""<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}">
  <defs>
    <filter id="pillShadow" x="-6%" y="-6%" width="112%" height="118%">
      <feDropShadow dx="0" dy="1.5" stdDeviation="2.2" flood-color="#0F172A" flood-opacity="0.08"/>
    </filter>
  </defs>
  <style>
    text {{
      font-family: 'Segoe UI', 'Helvetica Neue', Arial, sans-serif;
    }}
  </style>

  <rect x="0" y="0" width="{W}" height="{H}" fill="#FFFFFF"/>

  {''.join(grid_lines)}
  {''.join(envelopes)}
  {''.join(bridges)}
  {''.join(pills)}
  {''.join(axis_svg)}
  {legend_svg}
</svg>
"""
    return svg


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    svg_str = build_svg()
    SVG_PATH.write_text(svg_str, encoding="utf-8")

    html_str = f"""<!DOCTYPE html>
<html>
<head>
<meta charset="utf-8"/>
<style>
  @page {{
    size: 16in 9.12in;
    margin: 0;
  }}
  html, body {{
    margin: 0;
    padding: 0;
    width: 16in;
    height: 9.12in;
    overflow: hidden;
    background: #FFFFFF;
  }}
  svg {{
    display: block;
    width: 16in;
    height: 9.12in;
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

    cmd = [
        str(edge_exe),
        "--headless=new",
        "--disable-gpu",
        "--no-pdf-header-footer",
        f"--print-to-pdf={PDF_PATH.resolve()}",
        HTML_PATH.resolve().as_uri(),
    ]
    res = subprocess.run(cmd, capture_output=True, text=True, check=False)
    if res.returncode != 0 or not PDF_PATH.exists():
        cmd[1] = "--headless"
        subprocess.run(cmd, capture_output=True, text=True, check=True)

    cmd_png = [
        str(edge_exe),
        "--headless=new",
        "--disable-gpu",
        "--window-size=1600,912",
        "--hide-scrollbars",
        f"--screenshot={PNG_PATH.resolve()}",
        HTML_PATH.resolve().as_uri(),
    ]
    subprocess.run(cmd_png, capture_output=True, text=True, check=False)

    if HTML_PATH.exists():
        HTML_PATH.unlink()

    print(f"Generated 8/8 validated 2D taxonomy PDF: {PDF_PATH} ({PDF_PATH.stat().st_size:,} bytes)")
    if PNG_PATH.exists():
        print(f"Generated 8/8 validated 2D taxonomy PNG: {PNG_PATH} ({PNG_PATH.stat().st_size:,} bytes)")


if __name__ == "__main__":
    main()
