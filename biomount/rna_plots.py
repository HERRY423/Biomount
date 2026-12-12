"""Offline diagnostic plots. Bin overlapping points deterministically for large count tables."""
from collections import Counter
from html import escape
import math
import unicodedata

from .rna_stats import effect

BLUE = "#13658f"
CORAL = "#c74a28"


def _short(label, limit=31):
    width = 0
    for i, char in enumerate(label):
        width += 2 if unicodedata.east_asian_width(char) in ("W", "F") else 1
        if width > limit:
            return label[:i] + "…"
    return label


def enrichment(results):
    """Static SVG with text labels only. Include all nonzero-hit rows in the TSV."""
    rows = sorted((r for r in results if r["hits"]), key=lambda r: (r["q_value"], r["p_value"]))[:16]
    height = 124 + 33 * max(1, len(rows))
    svg = [f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 920 {height}" width="920" height="{height}">',
           '<title>Directional gene set overlap, up to 16 rows with hits by adjusted P</title>',
           '<rect width="100%" height="100%" fill="#fafaf8"/>',
           '<g font-family="system-ui,sans-serif" fill="#163344" font-size="14">',
           '<text x="24" y="35" font-size="21" font-weight="bold">Gene set overlap</text>',
           '<text x="24" y="70">Group / pathway</text><text x="392" y="70">Direction</text>',
           '<text x="500" y="70">Hits / genes in background</text><text x="800" y="70">BH q</text>']
    if not rows:
        svg.append('<text x="24" y="110">No hits to plot. Check test status and selection in the study summary.</text>')
    for i, row in enumerate(rows):
        y = 104 + 33 * i
        label = row["cell_type"] + " / " + row["pathway"]
        short = _short(label)
        w = 192 * row["hits"] / row["in_background"]
        color = "#00746c" if row["direction"] == "up" else "#bd552c"
        svg += [f'<g><title>{escape(label)}</title><text x="24" y="{y}">{escape(short)}</text>',
                f'<text fill="{color}" x="392" y="{y}">{row["direction"]}</text>',
                f'<rect x="500" y="{y-12}" width="192" height="13" fill="#e2e9e6"/>',
                f'<rect x="500" y="{y-12}" width="{w:.3f}" height="13" fill="{color}"/>',
                f'<text x="705" y="{y}">{row["hits"]}/{row["in_background"]}</text>',
                f'<text x="800" y="{y}">{row["q_value"]:.3g}</text></g>']
    return "\n".join(svg + ["</g></svg>", ""])


def _panel(title, xname, yname, points, xlim, ylim, guides=()):
    x0, x1 = xlim
    y0, y1 = ylim

    def x(v):
        return 65 + 347 * (v - x0) / (x1 - x0)

    def y(v):
        return 234 - 167 * (v - y0) / (y1 - y0)

    lines = ['<rect width="444" height="290" rx="9" fill="white"/>',
             f'<text x="20" y="25" font-weight="bold" font-size="15">{escape(_short(title))}</text>',
             f'<text x="65" y="49">{yname}</text>',
             f'<text x="237" y="277" text-anchor="middle">{xname}</text>']
    if not points:
        return "".join(lines + ['<text x="65" y="150">No measurements available</text>'])
    for i in range(5):
        vx, vy = x0 + (x1 - x0) * i / 4, y0 + (y1 - y0) * i / 4
        lines.extend([f'<path d="M65 {y(vy)}H412 M{x(vx)} 67V234" stroke="#e1e8e9"/>',
                      f'<text x="56" y="{y(vy)+4}" text-anchor="end">{vy:.3g}</text>',
                      f'<text x="{x(vx)}" y="254" text-anchor="middle">{vx:.3g}</text>'])
    for axis, v in guides:
        path = f"M{x(v)} 67V234" if axis == "x" else f"M65 {y(v)}H412"
        lines.append(f'<path d="{path}" stroke="#685373" stroke-width="1.5" stroke-dasharray="4 4"/>')
    bins = Counter((flag, round(x(a)/3)*3, round(y(b)/3)*3) for a, b, flag in points)
    for (flag, cx, cy), n in sorted(bins.items()):
        color = CORAL if flag else BLUE
        radius = 3 + min(5, math.log2(n))
        lines.append(f'<circle cx="{cx}" cy="{cy}" r="{radius:.2f}" fill="{color}" fill-opacity=".8">'
                     f'<title>{n} observations</title></circle>')
    return "".join(lines)


def _figure(title, subtitle, panels):
    height = 92 + 300 * max(1, (len(panels)+1)//2)
    lines = [f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 920 {height}" width="920" height="{height}">',
             f'<title>{title}</title><rect width="100%" height="100%" fill="#f1f5f6"/>',
             '<g fill="#163344" font-size="12" font-family="DejaVu Sans,sans-serif">',
             f'<text x="20" y="32" font-size="21" font-weight="bold">{title}</text>',
             f'<text x="20" y="58" font-size="13">{subtitle}</text>']
    for i, panel in enumerate(panels):
        lines.append(f'<g transform="translate({12+452*(i%2)} {78+300*(i//2)})">{panel}</g>')
    if not panels:
        lines.append('<text x="20" y="135">No tested features. See design and coverage in summary.md.</text>')
    return "\n".join(lines + ["</g></svg>", ""])


def qc(cells, thresholds):
    xname = "log2(1 + total counts)"
    depth = [(math.log2(1 + r["total_counts"]), r) for r in cells.values()]
    detected = [(x, math.log2(1 + r["detected_genes"]), r["status"] != "ok") for x, r in depth]
    mt = [(x, 100 * r["mt_fraction"], r["status"] != "ok") for x, r in depth if r["mt_fraction"] is not None]
    lo, hi = min(t[0] for t in detected), max(t[0] for t in detected)
    x_guides, y_guides, mt_guides = [], [], []
    if thresholds.get("min_counts", 1) > 1:
        v = math.log2(1 + thresholds["min_counts"])
        x_guides.append(("x", v))
        lo, hi = min(lo, v), max(hi, v)
    xlim = lo - .1, hi + .1
    if thresholds.get("min_genes", 1) > 1:
        y_guides.append(("y", math.log2(1 + thresholds["min_genes"])))
    if "max_mt_fraction" in thresholds:
        mt_guides.append(("y", 100 * thresholds["max_mt_fraction"]))
    ys = [v[1] for v in detected] + [v for _, v in y_guides]
    max_mt = max([v[1] for v in mt] + [v for _, v in mt_guides] + [1])
    return _figure("Library quality", "Blue = retained   ·   Orange = excluded   ·   Dashed = QC cutoffs   ·   Larger dots group nearby observations",
                   [_panel("Detection", xname, "log2(1 + detected genes)", detected, xlim, (min(ys)-.1, max(ys)+.1), x_guides+y_guides),
                    _panel("Mitochondrial fraction", xname, "MT- counts (%)", mt, xlim, (0, max_mt*1.05), x_guides+mt_guides)])


def effects(group, rows, design):
    points = [(effect(r), -math.log10(max(r["q_value"], 1e-300)), effect(r) > 0)
              for r in rows if r["status"] == "tested"]
    width = max(1, max(abs(p[0]) for p in points)) * 1.05
    height = max(1.5, max(p[1] for p in points) * 1.08)
    label = f'{group} · {design["numerator"]} − {design["denominator"]}'
    panel = _panel(label, "log2 fold change" if "runtime" in design else "Difference in mean log2(1 + CPM)", "-log10(BH q)", points, (-width, width),
                   (0, height), [("y", -math.log10(.05)), ("x", 0)])
    top = sorted((r for r in rows if r["status"] == "tested"),
                 key=lambda r: (r["q_value"], r["p_value"], -abs(effect(r)), r["feature_id"]))[:7]
    return panel, top


def _leaders(rows):
    lines = ['<rect width="444" height="290" rx="9" fill="white"/>',
             '<text x="20" y="25" font-weight="bold" font-size="15">First genes by BH q, then p</text>',
             '<text x="20" y="52">Symbol</text><text x="270" y="52">Effect</text><text x="360" y="52">BH q</text>']
    for i, row in enumerate(rows):
        y = 82 + i * 31
        color = CORAL if effect(row) > 0 else BLUE
        lines.extend([f'<path d="M20 {y-19}H422" stroke="#e1e8e9"/>',
                      f'<text x="20" y="{y}">{escape(_short(row["symbol"]))}<title>{escape(row["feature_id"])}</title></text>',
                      f'<text x="270" y="{y}" fill="{color}">{effect(row):+.3g}</text>',
                      f'<text x="360" y="{y}">{row["q_value"]:.3g}</text>'])
    return "".join(lines)


def differential(plots, summaries):
    total = sum(g["tested"] > 0 for g in summaries.values())
    title = f"Donor contrasts    /    {len(plots)} of {total} tested groups"
    panels = [panel for panel, _ in plots]
    if len(panels) == 1:
        panels.append(_leaders(plots[0][1]))
    return _figure(title, "Blue = zero or negative   ·   Orange = positive   ·   Dashed = zero effect and q = 0.05   ·   Larger dots group nearby genes", panels)


def gsea(rows):
    """Compare within-stratum NES and q visually. Omitted tests have no color."""
    tested = [r for r in rows if r.get("q_value") is not None]
    cells = sorted({r["cell_type"] for r in rows})
    columns = cells[:8]
    order = sorted(tested, key=lambda r: (r["q_value"], -abs(r["nes"]), r["pathway"]))
    pathways = list(dict.fromkeys(r["pathway"] for r in order if r["cell_type"] in columns))[:24]
    values = {(r["pathway"], r["cell_type"]): r for r in tested}
    w = max(740, 288 + 116 * len(columns))
    h = 164 + 52 * max(1, len(pathways))
    svg = [f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {w} {h}" width="{w}" height="{h}">',
           '<title>Preranked GSEA by cell type, with BH adjustment within each column</title>',
           f'<rect width="{w}" height="{h}" fill="#f8fafb"/>',
           '<g font-family="system-ui,sans-serif" font-size="13" fill="#163344">',
           '<text x="22" y="34" font-weight="bold" font-size="20">Preranked GSEA</text>',
           f'<text x="224" y="33">Top {len(pathways)} sets by q  /  {len(columns)} of {len(cells)} groups</text>',
           '<text x="22" y="62">NES above BH q   ·   darker fill for q ≤ 0.05   ·   — untested</text>',
           '<text x="522" y="62" fill="#ac3e22">+ higher ranks</text>',
           '<text x="633" y="62" fill="#126388">− lower ranks</text>']
    if not pathways:
        svg.append('<text x="22" y="130">No ranked tests available. See study design and gsea.tsv.</text>')
    for j, cell in enumerate(columns):
        x = 320 + 116*j
        label = _short(cell, 13)
        svg.append(f'<text x="{x}" y="96" font-weight="bold" text-anchor="middle">{escape(label)}'
                   f'<title>{escape(cell)}</title></text>')
    for i, name in enumerate(pathways):
        y = 110 + i*52
        svg.append(f'<text x="22" y="{y+28}">{escape(_short(name))}<title>{escape(name)}</title></text>')
        for j, cell in enumerate(columns):
            x = 320 + 116*j
            r = values.get((name, cell))
            if not r:
                svg.append(f'<text text-anchor="middle" x="{x}" y="{y+26}">—</text>')
                continue
            nes, q = r["nes"], r["q_value"]
            strong = q <= .05
            fg = ("#ae4326" if nes > 0 else "#126388" if nes < 0 else "#536778")
            bg = fg if strong else "#ffebe1" if nes > 0 else "#e1f0f7" if nes < 0 else "#e7ebef"
            ink = "white" if strong else fg
            svg.extend([f'<rect x="{x-55}" y="{y}" width="110" height="48" rx="5" fill="{bg}"/>',
                        f'<g text-anchor="middle" fill="{ink}"><text x="{x}" y="{y+20}" font-size="15" '
                        f'font-weight="bold">{nes:+.2f}</text><text x="{x}" y="{y+37}">q {q:.3g}</text></g>'])
    svg.append(f'<text x="22" y="{h-18}">Each column is a donor contrast. Cross-group differences require a separate test.</text>')
    return "".join(svg) + "</g></svg>"
