"""Generate the FracPaQPy logo concepts (SVG) and their PNG previews.

Design files for the logo (2026-11-24).  Concept A2 was chosen and is used by
the GUI: its SVGs are copied to fracpaqpy/gui/resources/ as
fracpaqpy_wordmark.svg and fracpaqpy_icon.svg (title changed to "FracPaQPy"),
and tools/make_gui_icon.py builds the Dock icon from the icon SVG.  This
script does not update the GUI resources itself.  index.html compares all
the concepts; for_latex/ has vector PDFs of the A2 logo.

Run from the FracPaQPy repository root (it reads input/Souter_All.txt for
the rose of concept C):

    QT_QPA_PLATFORM=offscreen python docs/logo/make_logos.py

It rewrites svg/ and png/ in this folder.

Text is converted to outlines (matplotlib TextPath), so the SVGs do not need
the fonts installed.  A2 (the chosen direction) uses the traced FracPaQ
letters and Montserrat Black (SIL OFL 1.1, from TeX Live) for "Py".  The
other concepts use Arial Black (A, D) and DIN Alternate Bold (B, C), macOS
system fonts, and would need an open font too if they were taken further.
"""

from __future__ import annotations

import shutil
from pathlib import Path

import numpy as np
from matplotlib.font_manager import FontProperties
from matplotlib.path import Path as MPath
from matplotlib.textpath import TextPath

OUT = Path(__file__).resolve().parent
SVG = OUT / "svg"
PNG = OUT / "png"
SVG.mkdir(exist_ok=True)
PNG.mkdir(exist_ok=True)

FONTS = "/System/Library/Fonts/Supplemental/"
BLACK = FontProperties(fname=FONTS + "Arial Black.ttf")
DIN = FontProperties(fname=FONTS + "DIN Alternate Bold.ttf")
# Open-licence fonts for the final mark (from TeX Live, no system font needed)
TEXFONTS = "/usr/local/texlive/2023/texmf-dist/fonts/"
# Montserrat Black, SIL Open Font License 1.1 (OFL_Montserrat.txt here): the closest in
# weight to the original FracPaQ letters of the open heavy fonts compared
# (A2_py_font_candidates.png).
PY_FONT = FontProperties(fname=TEXFONTS + "opentype/public/montserrat/Montserrat-Black.otf")

INK = "#1d1f22"        # near-black
PAPER = "#ffffff"
DARK_BG = "#1e2227"    # preview background for the dark variants
ACCENT = "#e4572e"     # vermilion: the "Py" colour (not the Python blue/yellow)
NODE_I, NODE_Y, NODE_X = "#2f6bd8", "#2e9e44", "#d7263d"   # node-map colours


# --------------------------------------------------------------------------
# helpers
# --------------------------------------------------------------------------

def text_d(text, prop, size):
    """SVG path data of *text* (y up, baseline 0) and its (x0, x1, y0, y1)."""
    tp = TextPath((0, 0), text, size=size, prop=prop)
    parts = []
    for verts, code in tp.iter_segments(curves=True, simplify=False):
        v = [f"{a:.2f},{-b:.2f}" for a, b in verts.reshape(-1, 2)]
        if code == MPath.MOVETO:
            parts.append("M" + v[0])
        elif code == MPath.LINETO:
            parts.append("L" + v[0])
        elif code == MPath.CURVE3:
            parts.append("Q" + " ".join(v))
        elif code == MPath.CURVE4:
            parts.append("C" + " ".join(v))
        elif code == MPath.CLOSEPOLY:
            parts.append("Z")
    e = tp.get_extents()
    return "".join(parts), (e.x0, e.x1, e.y0, e.y1)


def text_el(text, prop, size, x, baseline, fill, extra=""):
    """<path> for *text* with its left ink edge at x; returns (svg, width)."""
    d, (x0, x1, y0, y1) = text_d(text, prop, size)
    el = (f'<path transform="translate({x - x0:.2f},{baseline:.2f})" '
          f'd="{d}" fill="{fill}" {extra}/>')
    return el, x1 - x0


def poly(pts):
    return "M" + " L".join(f"{x:.2f},{y:.2f}" for x, y in pts)


def cracks(seed, box, n, step, trend=62.0, spread=35.0, branches=0.5):
    """Deterministic fracture-like polylines in box = (x0, y0, x1, y1).

    Strikes scatter around *trend* (degrees from north, the NE-SW trend of
    Faults_LiDAR); about *branches* x n extra traces abut existing ones
    (Y junctions)."""
    rng = np.random.default_rng(seed)
    x0, y0, x1, y1 = box
    lines = []
    for _ in range(n):
        p = np.array([rng.uniform(x0, x1), rng.uniform(y0, y1)])
        a = np.radians(trend + rng.uniform(-spread, spread))
        pts = [p.copy()]
        for _ in range(rng.integers(2, 5)):
            a += np.radians(rng.normal(0, 12))
            p = p + rng.uniform(0.5, 1.2) * step * np.array([np.sin(a), -np.cos(a)])
            pts.append(p.copy())
        # extend backwards as well, so cracks cross the letters
        lines.append(pts)
    for _ in range(int(round(branches * n))):
        host = lines[rng.integers(len(lines))]
        k = rng.integers(len(host) - 1)
        t = rng.uniform(0.3, 0.7)
        p = host[k] + t * (host[k + 1] - host[k])
        a = np.radians(trend + 90 + rng.uniform(-40, 40))
        if rng.random() < 0.5:
            a += np.pi
        pts = [p.copy()]
        for _ in range(rng.integers(1, 3)):
            a += np.radians(rng.normal(0, 10))
            p = p + rng.uniform(0.3, 0.7) * step * np.array([np.sin(a), -np.cos(a)])
            pts.append(p.copy())
        lines.append(pts)
    return lines


def crack_strokes(lines, colour, widths, seed=0):
    rng = np.random.default_rng(seed)
    out = []
    for pts in lines:
        w = rng.uniform(*widths)
        out.append(f'<path d="{poly(pts)}" fill="none" stroke="{colour}" '
                   f'stroke-width="{w:.2f}" stroke-linecap="round" '
                   f'stroke-linejoin="round"/>')
    return "\n".join(out)


def svg_doc(w, h, body, title):
    return (f'<svg xmlns="http://www.w3.org/2000/svg" version="1.1" '
            f'width="{w:.0f}" height="{h:.0f}" viewBox="0 0 {w:.2f} {h:.2f}">\n'
            f'<title>{title}</title>\n{body}\n</svg>\n')


def save(name, w, h, body, title, folder=None):
    ((folder or SVG) / f"{name}.svg").write_text(svg_doc(w, h, body, title))


def jagged(x, y0, y1, seed, amp, n=7):
    """A vertical fracture line from (x, y0) to (x, y1) as a list of points."""
    rng = np.random.default_rng(seed)
    ys = np.linspace(y0, y1, n)
    xs = x + rng.uniform(-amp, amp, n)
    xs[0] = x + amp * 0.6
    xs[-1] = x - amp * 0.6
    return list(zip(xs, ys))


# --------------------------------------------------------------------------
# Concept A: Heritage.  The FracPaQ black cracked panel, with a vermilion
# "Py" block joined to it along a fracture.
# --------------------------------------------------------------------------

def concept_a():
    H = 100.0
    pad = 12.0
    size = 70.0
    base = 74.0
    letters, tw = text_el("FracPaQ", BLACK, size, pad + 4, base, PAPER)
    letters_mask = letters.replace(f'fill="{PAPER}"', 'fill="#ffffff"')
    split = pad + 4 + tw + 14
    py, pw = text_el("Py", BLACK, size, split + 16, base, PAPER)
    W = split + 16 + pw + 18
    edge = jagged(split, 0, H, seed=3, amp=5)
    black = poly([(0, 0)] + edge + [(0, H)]) + " Z"
    red = poly([(W, 0)] + edge + [(W, H)]) + " Z"
    cr = cracks(11, (pad, 8, split - 6, H - 8), 16, 26, branches=0.6)
    body = f"""
<defs><mask id="r" maskUnits="userSpaceOnUse" x="0" y="0" width="{W:.2f}" height="{H}"><rect x="0" y="0" width="{W:.2f}" height="{H}" rx="6" fill="#ffffff"/></mask>
<mask id="lt" maskUnits="userSpaceOnUse" x="0" y="0" width="{W:.2f}" height="{H}">{letters_mask}</mask></defs>
<g mask="url(#r)">
<path d="{black}" fill="{INK}"/>
<path d="{red}" fill="{ACCENT}"/>
<rect x="4" y="4" width="{W - 8:.2f}" height="{H - 8}" rx="3" fill="none" stroke="{PAPER}" stroke-width="1.6"/>
{letters}
<g mask="url(#lt)">{crack_strokes(cr, INK, (1.1, 2.2), seed=1)}</g>
{py}
<path d="{poly(edge)}" fill="none" stroke="{PAPER}" stroke-width="2.4" stroke-linejoin="round"/>
</g>"""
    save("A_heritage_wordmark", W, H, body, "FracPaQPy - concept A, heritage")

    # icon: cracked F (as the FracPaQ icon, without the gear) and a Py corner
    S = 64.0
    F, fw = text_el("F", BLACK, 54, 7, 47, PAPER)
    cr = cracks(5, (6, 6, 40, 48), 6, 14, branches=0.7)
    edge = [(0, 47), (14, 50.5), (26, 47.5), (40, 51.5), (52, 48), (64, 50.5)]
    lower = poly(edge + [(64, 64), (0, 64)]) + " Z"
    py, pw = text_el("Py", BLACK, 17.5, 0, 0, PAPER)
    py, pw = text_el("Py", BLACK, 17.5, (S - pw) / 2, 61.5, PAPER)
    body = f"""
<defs><mask id="t" maskUnits="userSpaceOnUse" x="0" y="0" width="{S}" height="{S}"><rect width="{S}" height="{S}" rx="9" fill="#ffffff"/></mask>
<mask id="ft" maskUnits="userSpaceOnUse" x="0" y="0" width="{S}" height="{S}">{F.replace(f'fill="{PAPER}"', 'fill="#ffffff"')}</mask></defs>
<g mask="url(#t)">
<rect width="{S}" height="{S}" fill="{INK}"/>
{F}
<g mask="url(#ft)">{crack_strokes(cr, INK, (1.0, 1.6), seed=2)}</g>
<path d="{lower}" fill="{ACCENT}"/>
<path d="{poly(edge)}" fill="none" stroke="{PAPER}" stroke-width="1.6" stroke-linejoin="round"/>
{py}
</g>
<rect x="1" y="1" width="{S - 2}" height="{S - 2}" rx="8" fill="none" stroke="{PAPER}" stroke-opacity="0.35" stroke-width="1"/>"""
    save("A_heritage_icon", S, S, body, "FracPaQPy icon - concept A")


# --------------------------------------------------------------------------
# Concept A2: Heritage with the original FracPaQ letters.  The cracked
# letters are traced from the FracPaQ 2.8 User Guide logo (957 px, the
# largest copy found), so the crack pattern is FracPaQ's own.
# --------------------------------------------------------------------------

TRACE_SRC = OUT / "source_fracpaq_logo_userguide_957px.png"


def _area(c):
    x, y = c[:, 0], c[:, 1]
    return 0.5 * abs(np.dot(x, np.roll(y, 1)) - np.dot(y, np.roll(x, 1)))


def _snap_straight(c, min_len=4.0, max_deg=4.0):
    """Make long, nearly horizontal or vertical edges exactly so (letter
    stems, bars and baselines); cracks are oblique and are left alone."""
    c = c.copy()
    n = len(c)
    for i in range(n):
        j = (i + 1) % n
        d = c[j] - c[i]
        L = np.hypot(*d)
        if L < min_len:
            continue
        ang = np.degrees(np.arctan2(abs(d[1]), abs(d[0])))
        if ang < max_deg:                      # horizontal
            c[i, 1] = c[j, 1] = 0.5 * (c[i, 1] + c[j, 1])
        elif ang > 90 - max_deg:               # vertical
            c[i, 0] = c[j, 0] = 0.5 * (c[i, 0] + c[j, 0])
    return c


def traced_letters(clean=True):
    """Contours of the cracked FracPaQ letters, in source pixels (y down),
    cropped inside the frame; returns (list of (n, 2) arrays, W, H).

    clean=False is the first, plain trace (4x, polygons).  clean=True traces
    at 8x, drops specks (bits of ink or crack smaller than 3 source px^2),
    simplifies to 0.5 source px (removes the pixel wobble along the cracks;
    0.7 starts flattening the letter curves), and snaps nearly straight
    letter edges; the curves are then drawn as
    Beziers by contours_d(smooth=True)."""
    from PIL import Image
    from skimage import filters, measure, transform
    im = np.asarray(Image.open(TRACE_SRC).convert("L")).astype(float) / 255
    crop = im[10:196, 11:837]                  # inside the black frame line
    k = 8 if clean else 4
    up = transform.resize(crop, (crop.shape[0] * k, crop.shape[1] * k), order=3)
    ink = 1 - filters.gaussian(up, sigma=0.3 * k)   # letters are black in the source
    out = []
    for c in measure.find_contours(np.pad(ink, 2), 0.5):
        c = (c - 2)[:, ::-1] / k
        poly_ = measure.approximate_polygon(c, tolerance=0.5 if clean else 0.225)
        if len(poly_) < 4 or _area(poly_) < (3.0 if clean else 1.9):
            continue                           # specks
        if clean:
            poly_ = _snap_straight(poly_[:-1])  # drop the repeated closing point
        out.append(poly_)
    return out, crop.shape[1], crop.shape[0]


def _smooth_d(p, corner_deg=45.0):
    """Closed path through the points p: sharp corners (crack tips, letter
    corners) stay corners, gentle bends become Catmull-Rom Beziers, and
    straight runs stay straight."""
    n = len(p)
    prev, nxt = np.roll(p, 1, 0), np.roll(p, -1, 0)
    a_in, a_out = p - prev, nxt - p
    turn = np.degrees(np.abs(np.arctan2(a_in[:, 0] * a_out[:, 1] - a_in[:, 1] * a_out[:, 0],
                                        (a_in * a_out).sum(1))))
    corner = turn > corner_deg
    straight = np.array([np.isclose(a_out[i, 0], 0) or np.isclose(a_out[i, 1], 0)
                         for i in range(n)])     # snapped edge i -> i+1
    tang = np.zeros_like(p)
    for i in range(n):
        if corner[i]:
            continue
        if straight[i]:
            tang[i] = a_out[i]
        elif straight[i - 1]:
            tang[i] = a_in[i]
        else:
            tang[i] = 0.5 * (nxt[i] - prev[i])
    parts = [f"M{p[0, 0]:.2f},{p[0, 1]:.2f}"]
    for i in range(n):
        j = (i + 1) % n
        seg = p[j] - p[i]
        if straight[i] or (corner[i] and corner[j]):
            parts.append(f"L{p[j, 0]:.2f},{p[j, 1]:.2f}")
            continue
        L = np.hypot(*seg)

        def ctl(t):
            tl = np.hypot(*t)
            return t * min(1.0, L / tl) / 3.0 if tl > 0 else seg / 3.0
        c1 = p[i] + (ctl(tang[i]) if not corner[i] else seg / 3.0)
        c2 = p[j] - (ctl(tang[j]) if not corner[j] else seg / 3.0)
        parts.append(f"C{c1[0]:.2f},{c1[1]:.2f} {c2[0]:.2f},{c2[1]:.2f} {p[j, 0]:.2f},{p[j, 1]:.2f}")
    return "".join(parts) + "Z"


def contours_d(contours, sx, sy, dx, dy, smooth=True):
    out = []
    for c in contours:
        p = c * np.array([sx, sy]) + np.array([dx, dy])
        out.append(_smooth_d(p) if smooth else
                   "M" + " ".join(f"{x:.2f},{y:.2f}" for x, y in p) + "Z")
    return "".join(out)


# Measured on the trace: cap top 14.9, baseline 165.8, P from x 423 to 545.
CAP_TOP, BASELINE, P_WIDTH = 14.9, 165.8, 122.0


def concept_a2(py_font=None, name="A2_heritage_original", folder=None):
    py_font = py_font or PY_FONT
    cs, tw, th = traced_letters()
    H = 100.0
    CAP = 62.0
    s = CAP / (BASELINE - CAP_TOP)             # cap height 62 in a 100 panel
    base = 78.0
    x0 = 12.0
    dy = base - BASELINE * s
    letters_d = contours_d(cs, s, s, x0 - 15.5 * s, dy)
    right = x0 + (814.8 - 15.5) * s
    # "Py" in an openly licensed heavy font, stretched to the proportions
    # of the traced "P"
    d, (px0, px1, py0, py1) = text_d("P", py_font, 100)
    cap = py1 - py0
    sy_ = CAP / cap
    sx_ = (P_WIDTH * s) / (px1 - px0)
    dpy, (a0, a1, b0, b1) = text_d("Py", py_font, 100)
    split = right + 14
    pyx = split + 16
    py = (f'<path transform="translate({pyx - a0 * sx_:.2f},{base:.2f}) scale({sx_:.4f},{sy_:.4f})" '
          f'd="{dpy}" fill="{PAPER}"/>')
    W = pyx + (a1 - a0) * sx_ + 16
    edge = jagged(split, 0, H, seed=3, amp=5)
    # rounded outer corners drawn in the shapes, so no mask or clip is needed
    # (masks make PDF exports raster)
    r_ = 6.0
    black = (poly(edge) + f" L{r_},{H} A{r_},{r_} 0 0 1 0,{H - r_} L0,{r_} "
             f"A{r_},{r_} 0 0 1 {r_},0 Z")
    red = (poly(edge) + f" L{W - r_:.2f},{H} A{r_},{r_} 0 0 0 {W:.2f},{H - r_} "
           f"L{W:.2f},{r_} A{r_},{r_} 0 0 0 {W - r_:.2f},0 Z")
    body = f"""
<g>
<path d="{black}" fill="{INK}"/>
<path d="{red}" fill="{ACCENT}"/>
<rect x="4" y="4" width="{W - 8:.2f}" height="{H - 8}" rx="3" fill="none" stroke="{PAPER}" stroke-width="1.6"/>
<path d="{letters_d}" fill="{PAPER}" fill-rule="evenodd"/>
{py}
<path d="{poly(edge)}" fill="none" stroke="{PAPER}" stroke-width="2.4" stroke-linejoin="round"/>
</g>"""
    save(f"{name}_wordmark", W, H, body,
         "FracPaQPy - concept A2, heritage with the original FracPaQ letters", folder)

    # icon: the original cracked F, and the Py strip
    S = 64.0
    F = [c for c in cs if c[:, 0].max() <= 130.5 and c[:, 0].min() < 120]
    fx0, fx1 = min(c[:, 0].min() for c in F), max(c[:, 0].max() for c in F)
    sf = 37.0 / (BASELINE - CAP_TOP)           # F cap height 37
    fw = (fx1 - fx0) * sf
    F_d = contours_d(F, sf, sf, (S - fw) / 2 - fx0 * sf, 41 - BASELINE * sf)
    edge = [(0, 44), (14, 47.5), (26, 44.5), (40, 48.5), (52, 45), (64, 47.5)]
    lower = poly(edge + [(64, 64), (0, 64)]) + " Z"
    # Py, descender included, fitted between y = 50.5 and 61.5 (no mask cuts
    # the tail of the y), a little wider than the wordmark's for small sizes
    syi = 11.0 / (b1 - b0)
    sxi = syi * (sx_ / sy_) * 1.15
    pw = (a1 - a0) * sxi
    pyi = (f'<path transform="translate({(S - pw) / 2 - a0 * sxi:.2f},{50.5 + b1 * syi:.2f}) '
           f'scale({sxi:.4f},{syi:.4f})" d="{dpy}" fill="{PAPER}"/>')
    r_ = 9.0
    lower = (poly(edge) + f" L64,{S - r_} A{r_},{r_} 0 0 1 {S - r_},{S} L{r_},{S} "
             f"A{r_},{r_} 0 0 1 0,{S - r_} Z")
    body = f"""
<g>
<rect width="{S}" height="{S}" rx="{r_}" fill="{INK}"/>
<path d="{F_d}" fill="{PAPER}" fill-rule="evenodd"/>
<path d="{lower}" fill="{ACCENT}"/>
<path d="{poly(edge)}" fill="none" stroke="{PAPER}" stroke-width="1.6" stroke-linejoin="round"/>
{pyi}
</g>
<rect x="1" y="1" width="{S - 2}" height="{S - 2}" rx="8" fill="none" stroke="{PAPER}" stroke-opacity="0.35" stroke-width="1"/>"""
    save(f"{name}_icon", S, S, body, "FracPaQPy icon - concept A2", folder)


# --------------------------------------------------------------------------
# Concept B: Nodes.  A three-trace network with I, Y and X nodes in the
# node-map colours; plain wordmark "FracPaQ" + vermilion "Py".
# --------------------------------------------------------------------------

def network_icon(S=64.0, tile=PAPER, line=INK, border=True):
    t1 = [(10, 54), (22, 40), (33, 31), (54, 10)]        # long trace, I-I
    t2 = [(11, 15), (24, 25), (40, 38), (50, 52)]        # crosses t1: X
    t3 = [(44, 24), (55, 31)]                            # abuts t1 ... no:
    # t3 abuts t2 (Y node on t2), free end I
    t3 = [(26, 53), (31, 43), (34.4, 34.6)]
    x_node = (30.0, 33.3)
    # exact X: intersection of t1 seg (22,40)-(33,31) with t2 seg (24,25)-(40,38)
    p, r = np.array(t1[1]), np.array(t1[2]) - np.array(t1[1])
    q, s = np.array(t2[1]), np.array(t2[2]) - np.array(t2[1])
    u = ((q - p)[0] * s[1] - (q - p)[1] * s[0]) / (r[0] * s[1] - r[1] * s[0])
    x_node = tuple(p + u * r)
    # Y: end of t3 on t2 seg (24,25)-(40,38) -> project
    a, b = np.array(t2[2]), np.array(t2[3])
    tt = 0.42
    y_node = tuple(a + tt * (b - a))
    t3 = [(25, 55), (30, 49.5), y_node]
    lw = 3.4
    r_n = 4.6
    ends = [t1[0], t1[-1], t2[0], t2[-1], t3[0]]
    nodes = "".join(
        f'<circle cx="{x:.2f}" cy="{y:.2f}" r="{r_n}" fill="{c}" stroke="{tile}" stroke-width="1.6"/>'
        for (x, y), c in [(e, NODE_I) for e in ends] + [(y_node, NODE_Y), (x_node, NODE_X)])
    lines = "".join(f'<path d="{poly(t)}" fill="none" stroke="{line}" stroke-width="{lw}" '
                    f'stroke-linecap="round" stroke-linejoin="round"/>' for t in (t1, t2, t3))
    frame = (f'<rect x="1.5" y="1.5" width="{S - 3}" height="{S - 3}" rx="10" fill="{tile}" '
             f'stroke="{line}" stroke-width="{3 if border else 0}"/>')
    return frame + lines + nodes


def concept_b():
    S = 64.0
    save("B_nodes_icon", S, S, network_icon(), "FracPaQPy icon - concept B")
    save("B_nodes_icon_dark", S, S, network_icon(tile="#2a2f36", line=PAPER),
         "FracPaQPy icon - concept B, dark")
    for variant, ink, tile, line in (("light", INK, PAPER, INK),
                                     ("dark", PAPER, "#2a2f36", PAPER)):
        H = 100.0
        icon = f'<g transform="translate(4,8) scale({84 / 64})">{network_icon(tile=tile, line=line)}</g>'
        x = 104
        name, nw = text_el("FracPaQ", DIN, 74, x, 76, ink)
        py, pw = text_el("Py", DIN, 74, x + nw + 3, 76, ACCENT)
        W = x + nw + 3 + pw + 6
        save(f"B_nodes_wordmark_{variant}", W, H, icon + name + py,
             f"FracPaQPy - concept B, nodes ({variant})")


# --------------------------------------------------------------------------
# Concept C: Strike rose.  Bidirectional rose of Souter_All segment
# strikes, petals in the romaO 10-degree classes used by the GUI.
# --------------------------------------------------------------------------

def rose_body(S=64.0, tile=PAPER, line=INK):
    from fracpaqpy.core.io import load_node_file
    from fracpaqpy.plotting.strike_colours import strike_colours
    net = load_node_file("input/Souter_All.txt")
    ang = np.array([s.angle for t in net.traces for s in t.segments])
    ln = np.array([s.length for t in net.traces for s in t.segments])
    counts, _ = np.histogram(ang, bins=18, range=(0, 180), weights=ln)
    rad = 0.22 + 0.78 * np.sqrt(counts / counts.max())   # equal-area petals, with a hub
    cols = strike_colours(np.arange(5, 180, 10))
    cx = cy = S / 2
    R = S * 0.41
    out = [f'<rect x="1.5" y="1.5" width="{S - 3}" height="{S - 3}" rx="10" fill="{tile}" '
           f'stroke="{line}" stroke-width="3"/>',
           ]
    for half in (0, 180):
        for i in range(18):
            a0, a1 = np.radians(half + 10 * i), np.radians(half + 10 * i + 10)
            r = max(rad[i], 0.06) * R
            c = cols[i]
            hexc = "#%02x%02x%02x" % tuple(int(round(255 * v)) for v in c[:3])
            p0 = (cx + r * np.sin(a0), cy - r * np.cos(a0))
            p1 = (cx + r * np.sin(a1), cy - r * np.cos(a1))
            out.append(f'<path d="M{cx},{cy} L{p0[0]:.2f},{p0[1]:.2f} '
                       f'A{r:.2f},{r:.2f} 0 0 1 {p1[0]:.2f},{p1[1]:.2f} Z" '
                       f'fill="{hexc}" stroke="{tile}" stroke-width="0.5"/>')
    return "".join(out)


def concept_c():
    S = 64.0
    save("C_rose_icon", S, S, rose_body(), "FracPaQPy icon - concept C")
    save("C_rose_icon_dark", S, S, rose_body(tile="#2a2f36", line=PAPER),
         "FracPaQPy icon - concept C, dark")
    for variant, ink, tile, line in (("light", INK, PAPER, INK),
                                     ("dark", PAPER, "#2a2f36", PAPER)):
        H = 100.0
        icon = f'<g transform="translate(4,8) scale({84 / 64})">{rose_body(tile=tile, line=line)}</g>'
        x = 104
        name, nw = text_el("FracPaQ", DIN, 74, x, 76, ink)
        py, pw = text_el("Py", DIN, 74, x + nw + 3, 76, ACCENT)
        W = x + nw + 3 + pw + 6
        save(f"C_rose_wordmark_{variant}", W, H, icon + name + py,
             f"FracPaQPy - concept C, strike rose ({variant})")


# --------------------------------------------------------------------------
# Concept D: Open cracked type.  The FracPaQ cracked letters without the
# panel (cracks cut through to the background with a mask), and an intact
# vermilion "Py".
# --------------------------------------------------------------------------

def concept_d():
    for variant, ink in (("light", INK), ("dark", PAPER)):
        H = 100.0
        size = 74.0
        base = 78.0
        x = 4
        letters, tw = text_el("FracPaQ", BLACK, size, x, base, ink)
        py, pw = text_el("Py", BLACK, size, x + tw + 4, base, ACCENT)
        W = x + tw + 4 + pw + 4
        cr = cracks(21, (0, 10, x + tw, H - 30), 11, 30, trend=40, spread=25, branches=0.4)
        body = f"""
<defs><mask id="m" maskUnits="userSpaceOnUse" x="0" y="0" width="{W:.2f}" height="{H}">
<rect width="{W:.2f}" height="{H}" fill="#ffffff"/>
{crack_strokes(cr, "#000000", (1.6, 2.6), seed=4)}
</mask></defs>
<g mask="url(#m)">{letters}</g>
{py}"""
        save(f"D_open_wordmark_{variant}", W, H, body,
             f"FracPaQPy - concept D, open cracked type ({variant})")
    # icon: vermilion tile, intact "Py" in white over a faint crack network
    S = 64.0
    py, pw = text_el("Py", BLACK, 36, 0, 0, PAPER)
    py, pw = text_el("Py", BLACK, 36, (S - pw) / 2 + 1, 43, PAPER)
    cr = cracks(8, (4, 4, 60, 60), 4, 18, branches=0.5)
    body = f"""
<defs><mask id="t" maskUnits="userSpaceOnUse" x="0" y="0" width="{S}" height="{S}"><rect width="{S}" height="{S}" rx="10" fill="#ffffff"/></mask></defs>
<rect x="0" y="0" width="{S}" height="{S}" rx="10" fill="{ACCENT}"/>
<g mask="url(#t)">{crack_strokes(cr, INK, (1.3, 1.9), seed=6)}</g>
{py}
<rect x="0.5" y="0.5" width="{S - 1}" height="{S - 1}" rx="9.5" fill="none" stroke="{INK}" stroke-opacity="0.25"/>"""
    save("D_open_icon", S, S, body, "FracPaQPy icon - concept D")


# --------------------------------------------------------------------------
# PNG previews with QtSvg
# --------------------------------------------------------------------------

def render_all():
    from PySide6.QtCore import QRectF, Qt
    from PySide6.QtGui import QColor, QGuiApplication, QImage, QPainter
    from PySide6.QtSvg import QSvgRenderer
    app = QGuiApplication.instance() or QGuiApplication([])  # noqa: F841

    def render(svg, height, bg, out):
        r = QSvgRenderer(str(svg))
        vb = r.viewBoxF()
        w = max(1, round(height * vb.width() / vb.height()))
        img = QImage(w, height, QImage.Format_ARGB32)
        img.fill(QColor(bg) if bg else Qt.transparent)
        p = QPainter(img)
        p.setRenderHint(QPainter.Antialiasing)
        r.render(p, QRectF(0, 0, w, height))
        p.end()
        img.save(str(out))

    for svg in sorted(SVG.glob("*.svg")):
        stem = svg.stem
        dark = stem.endswith("_dark")
        light = stem.endswith("_light")
        bgs = ([("on_dark", DARK_BG)] if dark else [("on_white", PAPER)] if light
               else [("on_white", PAPER), ("on_dark", DARK_BG)])
        sizes = (16, 32, 64, 128) if "icon" in stem else (46, 84, 200)
        for tag, bg in bgs:
            for h in sizes:
                render(svg, h, bg, PNG / f"{stem}_{h}px_{tag}.png")
        render(svg, sizes[-1] * 2 if "icon" in stem else 400, None,
               PNG / f"{stem}_transparent.png")


if __name__ == "__main__":
    for f in SVG.glob("*.svg"):
        f.unlink()
    for f in PNG.glob("*.png"):
        f.unlink()
    concept_a()
    concept_a2()
    concept_b()
    concept_c()
    concept_d()
    render_all()
    repo_res = Path("fracpaqpy/gui/resources")
    for name in ("fracpaq_wordmark.jpg", "fracpaq_icon.jpg"):
        shutil.copy(repo_res / name, OUT / f"current_{name}")
    print("done:", len(list(SVG.glob("*.svg"))), "SVG,", len(list(PNG.glob("*.png"))), "PNG")
