"""
make_defence_slides.py  -  M.Phil. defence presentation, built from the analysis results

What it does
    Builds a 16:9 PowerPoint for the thesis defence, section by section:
        1 Title and outline
        2 Introduction (background, problem, objectives)
        3 Data and methods (study area, data sources, workflow, length conversion)
        4 Results: fishery and sampling          5 Results: length frequency
        6 Results: variation in time and space   7 Results: growth and age
        8 Results: weight (observer and lab)     9 Results: mortality and stock indicators
       10 Results: laboratory biology           11 Discussion
       12 Limitations, recommendations, conclusions, thank you
       13 Backup slides (appendix figures and the key-results table) for examiner questions
    Every result slide has the figure from the thesis, a short key-message box, the data source in the footer
    and speaker notes (View > Notes in PowerPoint) with talking points.
    The key numbers are READ FROM THE RESULT TABLES when they exist (Output_Observers\\tables, Output_R\\tables,
    Output_Lab\\Tables); if a table is missing, the value from the final thesis is used and the console says so.

Where the figures come from
    1st choice: Thesis_figures\\  (written by Scripts_Observers\\14_thesis_figures.py, numbered as in the thesis)
    2nd choice: the original figure in Output_Observers\\figures|maps, Output_Lab\\Figures, Output_R\\figures|maps
    A missing figure gets a red placeholder box and is listed at the end, so nothing fails silently.

Run it LAST, after all Python scripts (00-14, L01-L06) and the R checks:
    VS Code: open this file and press "Run Python File";   notebook cell:  %run make_defence_slides.py
Output (same folder as this script):
    Mphil_defence_<date>.pptx        the presentation
    Mphil_defence_slide_list.csv     slide number, section, title, figure used, status

Needs: python-pptx and Pillow  (pip install python-pptx ; Pillow comes with matplotlib)
Edit the TEXT block below (names, date, wording) before the defence; the layout adapts.
"""
import datetime as _dt
import io
import os
import re
from pathlib import Path

import pandas as pd

try:
    from pptx import Presentation
    from pptx.dml.color import RGBColor
    from pptx.enum.shapes import MSO_SHAPE
    from pptx.enum.text import PP_ALIGN, MSO_ANCHOR
    from pptx.util import Emu, Inches, Pt
except ImportError:
    raise SystemExit("python-pptx is not installed. Run once in a terminal:  pip install python-pptx")

# =====================================================================================================
# SETTINGS
# =====================================================================================================
try:
    SLIDES_DIR = Path(__file__).resolve().parent
except NameError:                                   # inside a notebook
    SLIDES_DIR = Path(os.getcwd())
BASE_DIR = Path(os.environ.get("MPHIL_ROOT", SLIDES_DIR.parent))          # G:\Research_Projects\Mphil
OBS_OUT = Path(os.environ.get("CBOP_OUT", BASE_DIR / "Output_Observers"))
LAB_OUT = Path(os.environ.get("LAB_OUT_DIR", BASE_DIR / "Output_Lab"))
R_OUT = Path(os.environ.get("CBOP_R_OUT", BASE_DIR / "Output_R"))
THESIS_FIG = Path(os.environ.get("CBOP_THESIS_FIG", BASE_DIR / "Thesis_figures"))
INCLUDE_BACKUP = True          # appendix figures and key-results table after the "Thank you" slide
MAX_PIXELS = 2200              # images are reduced to this size to keep the file small

# ----------------------------------------------------------------------------------------- TEXT
TEXT = {
    "title": "Length Frequency of the Yellowfin Tuna",
    "subtitle": "Assessment of Third-Party Observations on Gillnet Tuna Fisheries of Pakistan",
    "candidate": "Shoaib Abdul Razzaque",
    "degree": "M.Phil. Marine Science",
    "supervisor": "Supervisor: Dr. Nuzhat Afsar, Associate Professor",
    "institute": "Institute of Marine Science, University of Karachi",
    "date": "[ADD: defence date]",
    "github": "https://github.com/[ADD: GitHub user name]/yellowfin-thesis-analysis",
}

# ----------------------------------------------------------------------------------------- COLOURS
NAVY = RGBColor(0x12, 0x3A, 0x5C)
TEAL = RGBColor(0x1B, 0x7F, 0x8C)
ORANGE = RGBColor(0xE0, 0x7A, 0x2F)
DARK = RGBColor(0x22, 0x22, 0x22)
GREY = RGBColor(0x70, 0x70, 0x70)
LIGHT = RGBColor(0xEE, 0xF3, 0xF6)
WHITE = RGBColor(0xFF, 0xFF, 0xFF)
RED = RGBColor(0xC0, 0x39, 0x2B)
FONT = "Calibri"

SRC_OBS = "Crew-based observer data, Pakistan tuna gillnet fishery, 2012/13-2017/18 (WWF-Pakistan)"
SRC_LAB = "Port sampling, Karachi Fish Harbour, Sep 2025 - May 2026 (smallest yellowfin landed each day)"
SRC_BOTH = "Observer data 2012/13-2017/18 and port sampling 2025-26"
SRC_R = "R analysis (fishblicc / TropFishR), observer data 2012/13-2017/18"


# =====================================================================================================
# 1. KEY NUMBERS: read from the result tables, thesis values as fall-back
# =====================================================================================================
K = {   # final thesis values (used only when a table is missing)
    "n_fish": "21,483", "n_counted": "229,322", "n_vessels": "30", "n_trips": "417", "n_sets": "10,931",
    "n_days": "9,896",
    "pct_below_L50": "95.8", "pct_below_L50_unw": "82.3", "pct_below_75": "66.7",
    "mean_fl": "71.2", "median_fl": "69.8",
    "trend": "+3.52", "trend_ci": "0.30-6.73", "trend_p": "0.011",
    "Z": "1.48", "Z_ci": "1.32-1.64", "M": "0.70", "F": "0.78", "E": "0.53", "E_range": "0.26-0.76",
    "Fk": "4.95", "Fk_ci": "3.77-6.23", "SPR": "1.5", "SPR_ci": "0.8-3.1",
    "Pmat": "4.2", "Pmat_ci": "3.0-5.3", "Popt": "2.6", "Pmega": "0.6", "Lopt": "118.9",
    "lab_n": "1,898", "lab_min": "38.0", "lab_max": "96.5", "lab_in_range": "93.4", "lab_mature": "0",
    "lwr": "W = 1.684e-5 · FL^3.040", "lwr_n": "1,886", "conv": "SFL = 0.781 + 0.9326 · CFL",
    "wt_ratio": "1.61", "wt_reported": "1,175,612", "wt_length": "1,887,589",
    "nat_catch": "6,943 t (2023) and 7,321 t (2024)",
}
FROM_TABLE = set()


def _csv(path):
    try:
        return pd.read_csv(path, encoding="utf-8-sig") if path.exists() else None
    except Exception as e:
        print(f"   could not read {path.name}: {e}")
        return None


def _set(key, value):
    K[key] = value
    FROM_TABLE.add(key)


def read_results():
    t = OBS_OUT / "tables"
    # mortality (script 09)
    h = _csv(t / "H03_mortality_summary.csv")
    if h is not None:
        d = dict(zip(h.iloc[:, 0].astype(str), h.iloc[:, 1].astype(str)))
        f2 = lambda k_: f"{float(d[k_]):.2f}"
        for key, col in [("Z", "Z_per_yr"), ("M", "M_main"), ("F", "F_main"), ("E", "E_main")]:
            if col in d:
                _set(key, f2(col))
        for key, col in [("Z_ci", "Z_95CI"), ("E_range", "E_range_over_M_options")]:
            if col in d:
                _set(key, d[col])
    # length-model trend (script 05)
    g = _csv(t / "T09g_length_model_trend.csv")
    if g is not None and len(g):
        r = g.iloc[0]
        _set("trend", f"{float(r['slope_cm_per_season']):+.2f}")
        _set("trend_ci", f"{float(r['CI95_low']):.2f}-{float(r['CI95_high']):.2f}")
        if "p_wild_cluster_bootstrap" in r:
            _set("trend_p", f"{float(r['p_wild_cluster_bootstrap']):.3f}")
    # Froese indicators (script 10): catch-weighted, resampled by vessel
    fr = _csv(t / "T11d_froese_indicators_bootstrap_CI.csv")
    if fr is not None:
        m = fr[(fr["role"].astype(str) == "MAIN") & (fr["resampling_unit"].astype(str) == "vessels")]
        if len(m):
            r = m.iloc[0]
            _set("Pmat", str(r["Pmat_%"])); _set("Pmat_ci", str(r["Pmat_95CI"]))
            _set("Popt", str(r["Popt_%"])); _set("Pmega", str(r["Pmega_%"]))
    # lab range vs observed catch (script 14 / TH03)
    lab = _csv(t / "TH03_observed_catch_vs_lab_length_range.csv")
    if lab is not None and len(lab):
        r = lab.iloc[0]
        _set("lab_n", f"{int(r['lab_fish']):,}")
        _set("lab_min", f"{float(r['lab_FL_min_cm']):.1f}"); _set("lab_max", f"{float(r['lab_FL_max_cm']):.1f}")
        _set("lab_in_range", f"{float(r['pct_observed_catch_in_lab_range']):.1f}")
        _set("lab_mature", str(int(r["lab_fish_at_or_above_L50"])))
    # key results (script 13)
    s = _csv(t / "S02_key_results.csv")
    if s is not None:
        for _, r in s.iterrows():
            res, val = str(r.iloc[1]), str(r.iloc[2])
            if res.startswith("fish below L50 = 101.7") and "catch-weighted" in res and "(MAIN)" in res:
                _set("pct_below_L50", val.rstrip("%"))
            elif res.startswith("fish below L50, unweighted"):
                _set("pct_below_L50_unw", val.rstrip("%"))
            elif res.startswith("fish below L50 = 75.0"):
                _set("pct_below_75", val.rstrip("%"))
            elif res.startswith("mean / median FL, catch-weighted"):
                mm = re.findall(r"[\d.]+", val)
                if len(mm) >= 2:
                    _set("mean_fl", mm[0]); _set("median_fl", mm[1])
            elif res.startswith("measured fish (n)"):
                _set("n_fish", f"{int(float(val)):,}")
    # BLICC (R14)
    b = _csv(R_OUT / "tables" / "R14_BLICC_summary.csv")
    if b is not None:
        b = b[(b["run"].astype(str) == "MAIN") & (b["source"].astype(str) == "dr_df")]
        for var, key, scale, fmt in [("SPR", "SPR", 100, "{:.1f}"), ("Fk", "Fk", 1, "{:.2f}")]:
            rr = b[b["variable"].astype(str) == var]
            if len(rr):
                r = rr.iloc[0]
                _set(key, fmt.format(float(r["median"]) * scale))
                _set(key + "_ci", fmt.format(float(r["q05"]) * scale) + "-" + fmt.format(float(r["q95"]) * scale))
    print(f"Key numbers: {len(FROM_TABLE)} read from result tables, {len(K) - len(FROM_TABLE)} from the thesis text.")
    missing = sorted(set(K) - FROM_TABLE)
    if missing:
        print("   thesis values used for:", ", ".join(missing))


# =====================================================================================================
# 2. FIGURES
# =====================================================================================================
SEARCH_DIRS = [OBS_OUT / "figures", OBS_OUT / "maps", LAB_OUT / "Figures", R_OUT / "figures", R_OUT / "maps"]
MISSING = []


def find_figure(key):
    """key = figure name without thesis number, e.g. 'F01_LF_overall' or 'M03_mean_FL_grid'."""
    if THESIS_FIG.exists():
        hits = sorted(p for p in THESIS_FIG.glob("Fig_*.png") if p.stem.split("_", 2)[-1] == key)
        if not hits:
            hits = sorted(p for p in THESIS_FIG.glob("Fig_*.png") if p.stem.endswith("_" + key))
        if hits:
            return hits[-1]
    for d in SEARCH_DIRS:
        if d.exists():
            p = d / f"{key}.png"
            if p.exists():
                return p
            hits = sorted(d.glob(f"{key}*.png"))
            if hits:
                return hits[0]
    return None


def thesis_number(path):
    m = re.match(r"Fig_([0-9A]+\.\d+)_", path.name) if path else None
    return f"Thesis Fig. {m.group(1)}" if m else (path.name if path else "")


def image_stream(path):
    from PIL import Image
    im = Image.open(path)
    if im.mode not in ("RGB", "RGBA"):
        im = im.convert("RGB")
    w, h = im.size
    if MAX_PIXELS and max(w, h) > MAX_PIXELS:
        s = MAX_PIXELS / max(w, h)
        im = im.resize((int(w * s), int(h * s)), Image.LANCZOS)
        w, h = im.size
    buf = io.BytesIO()
    im.save(buf, format="PNG", optimize=True)
    buf.seek(0)
    return buf, w, h


# =====================================================================================================
# 3. SLIDE BUILDING BLOCKS
# =====================================================================================================
prs = Presentation()
prs.slide_width, prs.slide_height = Inches(13.333), Inches(7.5)
SW, SH = prs.slide_width, prs.slide_height
BLANK = prs.slide_layouts[6]
LOG = []
STATE = {"section": "", "n": 0}


def _text(slide, x, y, w, h, text, size=18, bold=False, color=DARK, align=PP_ALIGN.LEFT,
          anchor=MSO_ANCHOR.TOP, font=FONT):
    tb = slide.shapes.add_textbox(x, y, w, h)
    tf = tb.text_frame
    tf.word_wrap = True
    tf.vertical_anchor = anchor
    lines = text if isinstance(text, list) else [text]
    for i, line in enumerate(lines):
        p = tf.paragraphs[0] if i == 0 else tf.add_paragraph()
        p.alignment = align
        r = p.add_run()
        r.text = line
        r.font.size, r.font.bold, r.font.color.rgb, r.font.name = Pt(size), bold, color, font
    return tb


def _bullets(slide, x, y, w, h, items, size=18, color=DARK, gap=6):
    """items: list of str or (str, level). '**text**' at the start of an item makes the lead-in bold."""
    tb = slide.shapes.add_textbox(x, y, w, h)
    tf = tb.text_frame
    tf.word_wrap = True
    for i, it in enumerate(items):
        txt, lvl = (it, 0) if isinstance(it, str) else it
        p = tf.paragraphs[0] if i == 0 else tf.add_paragraph()
        p.space_after = Pt(gap)
        bullet = "\u2022 " if lvl == 0 else "\u2013 "
        m = re.match(r"\*\*(.+?)\*\*(.*)", txt)
        parts = [(bullet + m.group(1), True), (m.group(2), False)] if m else [(bullet + txt, False)]
        for t_, b_ in parts:
            r = p.add_run()
            r.text = t_
            r.font.size = Pt(size - 2 * lvl)
            r.font.bold = b_
            r.font.color.rgb = color if lvl == 0 else GREY
            r.font.name = FONT
        if lvl:
            p.level = 1
    return tb


def _box(slide, x, y, w, h, fill=LIGHT, line=None):
    s = slide.shapes.add_shape(MSO_SHAPE.RECTANGLE, x, y, w, h)
    s.fill.solid()
    s.fill.fore_color.rgb = fill
    if line is None:
        s.line.fill.background()
    else:
        s.line.color.rgb = line
    s.shadow.inherit = False
    return s


def _notes(slide, notes):
    if notes:
        slide.notes_slide.notes_text_frame.text = notes if isinstance(notes, str) else "\n".join(notes)


def _frame(title, source=None, notes=None):
    """Blank slide with title bar, section tag and footer."""
    STATE["n"] += 1
    s = prs.slides.add_slide(BLANK)
    _box(s, 0, 0, SW, Inches(0.95), fill=NAVY)
    _text(s, Inches(0.45), Inches(0.12), Inches(10.6), Inches(0.75), title, size=26, bold=True, color=WHITE,
          anchor=MSO_ANCHOR.MIDDLE)
    _text(s, Inches(10.9), Inches(0.12), Inches(2.2), Inches(0.75), STATE["section"], size=12, color=WHITE,
          align=PP_ALIGN.RIGHT, anchor=MSO_ANCHOR.MIDDLE)
    _box(s, 0, SH - Inches(0.4), SW, Inches(0.4), fill=LIGHT)
    if source:
        _text(s, Inches(0.45), SH - Inches(0.38), Inches(11), Inches(0.35), source, size=10, color=GREY,
              anchor=MSO_ANCHOR.MIDDLE)
    _text(s, SW - Inches(1.2), SH - Inches(0.38), Inches(0.8), Inches(0.35), str(STATE["n"]), size=10, color=GREY,
          align=PP_ALIGN.RIGHT, anchor=MSO_ANCHOR.MIDDLE)
    _notes(s, notes)
    return s


def _picture(slide, key, x, y, w, h):
    """Put figure `key` into the box (x, y, w, h), keeping its aspect ratio; returns the file used."""
    p = find_figure(key)
    if p is None:
        MISSING.append(key)
        _box(slide, x, y, w, h, fill=WHITE, line=RED)
        _text(slide, x, y, w, h, f"Figure not found:\n{key}\n(run its script, then 14_thesis_figures.py)",
              size=14, color=RED, align=PP_ALIGN.CENTER, anchor=MSO_ANCHOR.MIDDLE)
        return None
    buf, pw, ph = image_stream(p)
    s = min(w / pw, h / ph)
    iw, ih = int(pw * s), int(ph * s)
    slide.shapes.add_picture(buf, x + (w - iw) // 2, y + (h - ih) // 2, iw, ih)
    _text(slide, x, y + h - Inches(0.05), w, Inches(0.3), thesis_number(p), size=9, color=GREY,
          align=PP_ALIGN.RIGHT)
    return p


def section(title, subtitle=""):
    STATE["section"] = title
    STATE["n"] += 1
    s = prs.slides.add_slide(BLANK)
    _box(s, 0, 0, SW, SH, fill=NAVY)
    _box(s, Inches(0.8), Inches(3.55), Inches(1.6), Inches(0.08), fill=ORANGE)
    _text(s, Inches(0.8), Inches(2.3), Inches(11.5), Inches(1.2), title, size=40, bold=True, color=WHITE)
    if subtitle:
        _text(s, Inches(0.8), Inches(3.8), Inches(11.5), Inches(1.0), subtitle, size=20, color=WHITE)
    LOG.append((STATE["n"], title, title, "", "section"))


def bullets(title, items, source=None, notes=None, size=20):
    s = _frame(title, source, notes)
    _bullets(s, Inches(0.7), Inches(1.3), Inches(12), Inches(5.6), items, size=size)
    LOG.append((STATE["n"], STATE["section"], title, "", "text"))
    return s


def figure(title, key, message, source=SRC_OBS, notes=None, fig_share=0.66):
    """One figure on the left, key-message box on the right."""
    s = _frame(title, source, notes)
    fx, fy, fh = Inches(0.35), Inches(1.1), SH - Inches(1.65)
    fw = int((SW - Inches(0.7)) * fig_share)
    p = _picture(s, key, fx, fy, fw, fh)
    bx = fx + fw + Inches(0.25)
    bw = SW - bx - Inches(0.35)
    _box(s, bx, Inches(1.3), bw, SH - Inches(2.0), fill=LIGHT)
    _box(s, bx, Inches(1.3), Inches(0.08), SH - Inches(2.0), fill=TEAL)
    _text(s, bx + Inches(0.25), Inches(1.4), bw - Inches(0.35), Inches(0.5), "Key message", size=14, bold=True,
          color=TEAL)
    _bullets(s, bx + Inches(0.25), Inches(1.9), bw - Inches(0.4), SH - Inches(2.8),
             message if isinstance(message, list) else [message], size=17)
    LOG.append((STATE["n"], STATE["section"], title, p.name if p else key, "ok" if p else "MISSING"))
    return s


def two_figures(title, key1, key2, message, source=SRC_OBS, notes=None):
    """Two figures side by side, one-line message underneath."""
    s = _frame(title, source, notes)
    top, h = Inches(1.1), SH - Inches(2.45)
    w = (SW - Inches(0.9)) // 2
    p1 = _picture(s, key1, Inches(0.35), top, w, h)
    p2 = _picture(s, key2, Inches(0.55) + w, top, w, h)
    _box(s, Inches(0.35), SH - Inches(1.3), SW - Inches(0.7), Inches(0.8), fill=LIGHT)
    _text(s, Inches(0.55), SH - Inches(1.3), SW - Inches(1.1), Inches(0.8), message, size=17, color=DARK,
          anchor=MSO_ANCHOR.MIDDLE)
    LOG.append((STATE["n"], STATE["section"], title,
                "; ".join((p.name if p else k) for p, k in [(p1, key1), (p2, key2)]),
                "ok" if (p1 and p2) else "MISSING"))
    return s


def big_numbers(title, items, source=SRC_OBS, notes=None):
    """Row(s) of large numbers: items = [(value, label), ...] (up to 8)."""
    s = _frame(title, source, notes)
    n = len(items)
    cols = min(4, n)
    rows = (n + cols - 1) // cols
    cw = (SW - Inches(1.0)) // cols
    ch = Inches(2.4)
    for i, (val, lab) in enumerate(items):
        cx = Inches(0.5) + (i % cols) * cw
        cy = Inches(1.4) + (i // cols) * (ch + Inches(0.3))
        _box(s, cx + Inches(0.1), cy, cw - Inches(0.2), ch, fill=LIGHT)
        _text(s, cx + Inches(0.1), cy + Inches(0.2), cw - Inches(0.2), Inches(1.1), val, size=40, bold=True,
              color=ORANGE if i == 0 else NAVY, align=PP_ALIGN.CENTER, anchor=MSO_ANCHOR.MIDDLE)
        _text(s, cx + Inches(0.2), cy + Inches(1.3), cw - Inches(0.4), Inches(1.0), lab, size=15, color=DARK,
              align=PP_ALIGN.CENTER)
    LOG.append((STATE["n"], STATE["section"], title, "", "numbers"))
    return s


def table(title, df, source=SRC_OBS, notes=None, col_widths=None, size=12):
    s = _frame(title, source, notes)
    nr, nc = len(df) + 1, len(df.columns)
    x, y, w = Inches(0.4), Inches(1.15), SW - Inches(0.8)
    shape = s.shapes.add_table(nr, nc, x, y, w, Inches(0.3) * nr)
    tb = shape.table
    if col_widths:
        tot = sum(col_widths)
        for j, cw_ in enumerate(col_widths):
            tb.columns[j].width = int(w * cw_ / tot)
    for j, c in enumerate(df.columns):
        cell = tb.cell(0, j)
        cell.text = str(c)
        cell.fill.solid(); cell.fill.fore_color.rgb = NAVY
        for p in cell.text_frame.paragraphs:
            for r in p.runs:
                r.font.size, r.font.bold, r.font.color.rgb, r.font.name = Pt(size), True, WHITE, FONT
    for i, (_, row) in enumerate(df.iterrows(), start=1):
        for j, v in enumerate(row):
            cell = tb.cell(i, j)
            cell.text = "" if pd.isna(v) else str(v)
            cell.fill.solid(); cell.fill.fore_color.rgb = WHITE if i % 2 else LIGHT
            for p in cell.text_frame.paragraphs:
                for r in p.runs:
                    r.font.size, r.font.color.rgb, r.font.name = Pt(size), DARK, FONT
    LOG.append((STATE["n"], STATE["section"], title, "", "table"))
    return s


def workflow(title, steps, source=None, notes=None):
    """Boxes joined by arrows: steps = [(heading, detail), ...]."""
    s = _frame(title, source, notes)
    n = len(steps)
    gap = Inches(0.35)
    bw = (SW - Inches(0.8) - gap * (n - 1)) // n
    y, bh = Inches(2.0), Inches(3.8)
    for i, (head, detail) in enumerate(steps):
        x = Inches(0.4) + i * (bw + gap)
        hb = _box(s, x, y, bw, Inches(0.9), fill=TEAL if i % 2 == 0 else NAVY)
        _text(s, x, y, bw, Inches(0.9), head, size=16, bold=True, color=WHITE, align=PP_ALIGN.CENTER,
              anchor=MSO_ANCHOR.MIDDLE)
        _box(s, x, y + Inches(0.9), bw, bh - Inches(0.9), fill=LIGHT)
        _text(s, x + Inches(0.1), y + Inches(1.0), bw - Inches(0.2), bh - Inches(1.1), detail, size=13)
        if i < n - 1:
            a = s.shapes.add_shape(MSO_SHAPE.RIGHT_ARROW, x + bw + Inches(0.03), y + Inches(0.25),
                                   gap - Inches(0.06), Inches(0.4))
            a.fill.solid(); a.fill.fore_color.rgb = ORANGE; a.line.fill.background()
    LOG.append((STATE["n"], STATE["section"], title, "", "diagram"))
    return s


# =====================================================================================================
# 4. THE PRESENTATION
# =====================================================================================================
def build():
    k = K
    # ------------------------------------------------------------------ title
    STATE["n"] += 1
    s = prs.slides.add_slide(BLANK)
    _box(s, 0, 0, SW, SH, fill=NAVY)
    _box(s, Inches(0.8), Inches(3.35), Inches(2.0), Inches(0.08), fill=ORANGE)
    _text(s, Inches(0.8), Inches(1.3), Inches(11.8), Inches(1.1), TEXT["title"], size=40, bold=True, color=WHITE)
    _text(s, Inches(0.8), Inches(2.35), Inches(11.8), Inches(0.9), TEXT["subtitle"], size=24, color=WHITE)
    _text(s, Inches(0.8), Inches(3.7), Inches(11.8), Inches(2.4),
          [TEXT["candidate"], TEXT["degree"], TEXT["supervisor"], TEXT["institute"], TEXT["date"]], size=18,
          color=WHITE)
    _notes(s, "Greet the committee. One sentence: this thesis tests whether crew-based observer data from "
              "Pakistan's tuna gillnet fleet can describe the yellowfin catch, and what that catch says about "
              "fishing pressure.")
    LOG.append((STATE["n"], "Title", TEXT["title"], "", "title"))

    bullets("Outline", [
        "**Introduction** - yellowfin, the gillnet fishery and why size data matter",
        "**Data and methods** - crew-based observer data 2012/13-2017/18 and port sampling 2025-26",
        "**Results** - fishery and sampling, length frequency, variation, growth and age, weight, "
        "mortality and indicators, laboratory biology",
        "**Discussion** - comparison with the Indian Ocean literature",
        "**Limitations, recommendations and conclusions**",
    ], notes="About 25 minutes of talk; backup slides at the end for questions.")

    # ------------------------------------------------------------------ introduction
    section("1  Introduction", "Yellowfin tuna and Pakistan's gillnet fishery")
    bullets("Background", [
        "**Yellowfin tuna** (Thunnus albacares) is the main tropical tuna caught by Pakistan's tuna gillnet fleet",
        "**Pakistan's reported yellowfin catch:** " + k["nat_catch"] + " (IOTC national report 2025)",
        "**Indian Ocean stock** managed by IOTC; yellowfin under an interim rebuilding plan (Resolution 21/01)",
        "**Gillnets catch many small fish**; size data from the fleet were missing",
        "**Crew-based observers** (WWF-Pakistan, from 2012): trained crew record catch, effort, position and "
        "lengths on their own vessels",
    ], notes="Keep this short. The gap: no description of the size of yellowfin caught by Pakistan's gillnets, "
             "and no test of whether crew-based observer data are usable for this.")
    bullets("Problem and objectives", [
        "**Problem:** the size structure of the yellowfin catch and the fishing pressure on it were not known",
        "**Objectives**",
        ("Describe the length frequency of the catch and its variation by season, month and area", 1),
        ("Assess the quality of crew-based observer length and weight data", 1),
        ("Estimate growth/age composition, mortality and exploitation from lengths", 1),
        ("Derive length-based indicators of fishing pressure (Froese 2004, BLICC)", 1),
        ("Provide a length-weight relationship and length conversion from laboratory samples", 1),
    ], notes="Point out that objectives 2 and 5 are about making the data usable for IOTC reporting.")

    # ------------------------------------------------------------------ methods
    section("2  Data and methods")
    figure("Study area", "M00c_study_area", [
        "Pakistan EEZ, Arabian Sea, 60-70°E, 17-26°N",
        "Positions of observed gillnet sets with yellowfin",
        "Maritime zones: territorial sea, contiguous zone, EEZ, beyond EEZ",
    ], notes="Maps use Marine Regions boundaries and IOTC grids.")
    two_figures("Two data sources", "M08_landing_ports", "L01_F01_samples_per_month",
                f"Observer data: {k['n_fish']} measured fish, {k['n_vessels']} vessels, {k['n_trips']} trips, "
                f"{k['n_sets']} sets (2012/13-2017/18).   Port sampling: {k['lab_n']} yellowfin, Karachi Fish "
                "Harbour, Sep 2025 - May 2026 (smallest fish landed each day).", source=SRC_BOTH,
                notes="Stress that the lab sample was size-targeted (smallest fish of the day), not random.")
    workflow("Analysis workflow", [
        ("Clean & QC", "Lengths, positions, digit preference, duplicates, trip definition; curved length "
                       "converted to straight FL"),
        ("Weight", "Each measured fish raised to the catch it represents (catch-weighted = main; "
                   "unweighted = comparison)"),
        ("Length frequency", "Catch-at-length, seasons, months, zones; mixed length model with "
                             "vessel-clustered wild bootstrap"),
        ("Growth & mortality", "ELEFAN check; Farley et al. 2023 growth; catch curve (Z); IOTC 2024 M; "
                               "BLICC (SPR)"),
        ("Indicators", "Froese Pmat, Popt, Pmega; ICES WKLIFE ratios; CPUE"),
        ("Validation", "All main numbers re-calculated independently in R: 1,560 values matched, 0 differed"),
    ], notes="Python for data preparation, R for fisheries models and validation. Code on GitHub: "
             + TEXT["github"])
    figure("Curved to straight fork length", "L02_F01_SFL_CFL", [
        "Crew measured curved fork length (CFL)",
        f"Lab conversion: {k['conv']}",
        "All lengths in the thesis are straight fork length (FL)",
    ], source=SRC_LAB, notes="This conversion and the length-weight relationship are the first for "
                             "yellowfin from Pakistani waters.")

    # ------------------------------------------------------------------ results: fishery
    section("3  Results", "Fishery and sampling")
    big_numbers("The observer data set", [
        (k["n_fish"], "yellowfin measured"), (k["n_counted"], "yellowfin counted"),
        (k["n_vessels"], "vessels"), (k["n_trips"], "trips"), (k["n_sets"], "sets"),
        (k["n_days"], "fishing days"), ("6", "fishing seasons 2012/13-2017/18"),
        ("V01-V34", "vessels coded; no vessel identified"),
    ])
    figure("Fishing effort by season", "F11_effort_by_fishing_season", [
        "Effort grew as more vessels joined the programme",
        "June-July closed season: no fishing",
    ])
    figure("Where the fleet fished", "M05_fishing_days_grid", [
        "Fishing days per grid cell",
        "Shows where the observed effort (and so the length samples) came from",
    ])
    figure("How much of the catch was measured", "F18_sampling_intensity_fish_per_1000kg", [
        "Fish measured per 1,000 kg of yellowfin caught",
        "Sampling intensity varied by season, so lengths were weighted by catch",
    ])

    # ------------------------------------------------------------------ results: length frequency
    section("3  Results", "Length frequency")
    figure("Length frequency of the catch", "F01_LF_overall", [
        f"**{k['pct_below_L50']}%** of the catch below L50 = 101.7 cm FL (catch-weighted)",
        f"Mean {k['mean_fl']} cm, median {k['median_fl']} cm FL",
        f"Unweighted: {k['pct_below_L50_unw']}% below L50",
        f"With L50 = 75 cm: {k['pct_below_75']}% below",
    ], notes="L50 = 101.7 cm FL from Zudaire et al. 2022 (functional maturity); 75 cm as sensitivity.")
    figure("Why catch weighting matters", "F19_weighting_comparison", [
        "Large fish were measured more often than their share of the catch",
        "Unweighted data over-state the size of the catch",
        "Catch-weighted = main result; unweighted = comparison",
    ])
    figure("Catch at length by fishing season", "F02b_catch_at_length_by_fishing_season", [
        "Juveniles dominate in every season",
        "Main mode about 70 cm FL (Bhattacharya)",
    ])
    figure("Length frequency by month", "F14_LF_by_month_all_years", [
        "Small fish in all months",
        "Juveniles are the majority in every month",
    ])

    # ------------------------------------------------------------------ results: variation
    section("3  Results", "Variation in time and space")
    figure("Length model: season, month and zone", "F22_length_model_effects_and_trend", [
        f"Trend {k['trend']} cm FL per season (95% CI {k['trend_ci']}; bootstrap p = {k['trend_p']})",
        "Effects of season, month and zone are significant but small",
        "Trend depends on weighting and on which vessels were observed",
    ], notes="Model: mean FL ~ season + month + maritime zone + vessel, weighted, SE clustered by vessel, "
             "wild cluster bootstrap because only 27 vessels with lengths.")
    two_figures("Where the small fish are caught", "M03_mean_FL_grid", "M04_pct_below_L50_grid",
                "Mean fork length (left) and share of fish below L50 (right) per grid cell: juveniles dominate "
                "across the whole fishing area.")

    # ------------------------------------------------------------------ results: growth and age
    section("3  Results", "Growth and age")
    figure("Growth could not be estimated from lengths", "R07_F02_Rn_response_surface_TropFishR", [
        "ELEFAN response surface is flat: many Linf-K pairs fit equally well",
        "Published otolith growth used instead: Farley et al. (2023)",
    ], source=SRC_R, notes="This is a finding, not a failure: length frequency of a gillnet catch dominated by "
                           "one or two age classes cannot resolve growth.")
    figure("Age composition of the catch", "A_F04_age_composition_by_curve", [
        "About 93% of the catch in its first two years of life",
        "Result is robust to the growth curve used",
    ])

    # ------------------------------------------------------------------ results: weight
    section("3  Results", "Weight: observer records and laboratory samples")
    figure("Reported vs length-based catch weight", "W_F05_reported_vs_length_based_catch", [
        f"Length-based catch weight = {k['wt_ratio']} x reported",
        f"{k['wt_length']} kg vs {k['wt_reported']} kg",
        "Reported weights are rounded estimates, lowest for large catches",
        "Recommendation: report catch in numbers",
    ])
    figure("Length-weight relationship (laboratory)", "L03_F01_LWR", [
        f"{k['lwr']}  (n = {k['lwr_n']})",
        "b slightly above 3 (95% CI 3.025-3.055)",
        f"Range {k['lab_min']}-{k['lab_max']} cm FL",
    ], source=SRC_LAB)
    figure("Lab samples vs the observed catch", "TH_F01_observed_catch_vs_lab_sample_lengths", [
        f"Lab range covers {k['lab_in_range']}% of the catch",
        f"{k['lab_mature']} lab fish at or above L50",
        "Lab sample = smallest fish of the day: good for the length-weight relationship, not for size "
        "composition",
    ], source=SRC_BOTH)

    # ------------------------------------------------------------------ results: mortality and status
    section("3  Results", "Mortality, exploitation and stock indicators")
    figure("Length-converted catch curve", "H_F01_catch_curve", [
        f"Z = {k['Z']} /yr (95% CI {k['Z_ci']})",
        f"M = {k['M']} (IOTC 2024), F = {k['F']}, E = {k['E']}",
        f"E range {k['E_range']} over M choices",
        "Gillnet dome selectivity: Z probably over-estimated",
    ])
    two_figures("BLICC: Bayesian length-interval catch curve", "R14_BLICC_MAIN_fit", "R14_BLICC_MAIN_selectivity",
                f"F/K = {k['Fk']} ({k['Fk_ci']});  spawning potential ratio SPR = {k['SPR']}% "
                f"({k['SPR_ci']}%): far below the 20-40% usually used as limit/target (Rhat <= 1.002).",
                source=SRC_R, notes="BLICC models selectivity, so it complements the catch curve. "
                                    "SPR is per-recruit for the fishery's catch, not a stock assessment.")
    figure("Length-based indicators (Froese 2004)", "F10e_length_based_indicators_traffic_light", [
        f"Pmat {k['Pmat']}% ({k['Pmat_ci']}) mature fish in the catch",
        f"Popt {k['Popt']}% near Lopt = {k['Lopt']} cm",
        f"Pmega {k['Pmega']}% mega-spawners",
        "All far below Froese targets (Pmat 100%, Popt 100%, Pmega 30-40%)",
    ])
    figure("Juvenile share by season", "F10d_juvenile_share_by_fishing_season", [
        "Juvenile share high in every season",
        "Share fell slightly over the seasons, but depends on weighting and vessels",
    ])
    two_figures("Catch rates (CPUE)", "C_F05_nominal_vs_standardised_cpue", "C_M03_cpue_numbers_1deg",
                "Standardised CPUE by season (left) and yellowfin per set by 1° cell (right): catch rates are "
                "an index of the observed fleet, not of stock abundance.")

    # ------------------------------------------------------------------ results: lab biology
    section("3  Results", "Laboratory biology")
    two_figures("Sex ratio and maturity of the lab fish", "L04_F01_sex_ratio_month", "L04_F02_maturity_month",
                f"All {k['lab_n']} lab fish were small (≤ {k['lab_max']} cm FL); almost all immature, consistent "
                "with the juvenile catch.", source=SRC_LAB)

    # ------------------------------------------------------------------ discussion
    section("4  Discussion")
    two_figures("Comparison with the Indian Ocean literature", "L_F02_growth_curves_literature",
                "L_F03_mortality_comparison",
                "Growth curves (left) and mortality estimates (right) from this study and published studies: "
                "Pakistan's gillnet catch is similar in size to Iran's gillnet fishery and smaller than "
                "purse-seine/longline catches.", source=SRC_BOTH)
    bullets("What the results mean", [
        "**The catch is mostly juvenile:** most fish are caught before they spawn once",
        "**High fishing pressure on young fish:** F > M on the descending limb; SPR about 1.5%",
        "**Crew-based observer data work** for size composition when weighted by catch and checked for "
        "digit preference, positions and rounding",
        "**Reported weights are not reliable** for large catches; numbers and lengths are",
        "**Consistent with neighbouring gillnet fisheries** (Iran, Oman Sea) and with IOTC concern over "
        "juvenile catch",
    ])

    # ------------------------------------------------------------------ end
    section("5  Conclusions")
    bullets("Limitations", [
        "Observed vessels are not a random sample of the fleet; results describe the observed fleet",
        "Data end in 2018; the fishery may have changed since",
        "Crew lengths show digit preference; positions needed correction",
        "Gillnet dome-shaped selectivity: large fish under-represented; Z over-estimated",
        "Lab sample size-targeted (smallest fish), not random; only small fish weighed",
        "Growth taken from the literature, not estimated locally",
    ])
    bullets("Recommendations", [
        "**Management:** measures that increase size at capture (mesh size, depth of net, area/season "
        "measures for juvenile hot spots)",
        "**Monitoring:** continue and expand crew-based observers; regular length sampling with training "
        "on measuring straight FL",
        "**Reporting:** report yellowfin catch in numbers as well as weight to IOTC",
        "**Research:** random port sampling across all sizes, maturity of large fish, otolith ageing, "
        "length-based assessments (LB-SPR, LBB) with dome-shaped selectivity",
    ])
    bullets("Conclusions", [
        f"Pakistan's gillnet yellowfin catch is dominated by juveniles: {k['pct_below_L50']}% below L50",
        f"Mortality is high relative to natural mortality (E = {k['E']}); SPR about {k['SPR']}%",
        f"First length-weight relationship and length conversion for yellowfin in Pakistani waters",
        "Crew-based observer data are a usable, low-cost source of length data when carefully checked "
        "and weighted",
    ], size=22)
    STATE["n"] += 1
    s = prs.slides.add_slide(BLANK)
    _box(s, 0, 0, SW, SH, fill=NAVY)
    _text(s, Inches(0.8), Inches(2.0), Inches(11.8), Inches(1.2), "Thank you", size=48, bold=True, color=WHITE)
    _text(s, Inches(0.8), Inches(3.3), Inches(11.8), Inches(2.5), [
        "WWF-Pakistan crew-based observers, skippers and crews; Karachi Fish Harbour staff",
        TEXT["supervisor"] + ", " + TEXT["institute"],
        "Code, documentation and figures: " + TEXT["github"],
    ], size=18, color=WHITE)
    LOG.append((STATE["n"], STATE["section"], "Thank you", "", "end"))

    # ------------------------------------------------------------------ backup
    if not INCLUDE_BACKUP:
        return
    section("Backup slides", "For questions")
    backup = [
        ("Digit preference in crew lengths", "QC_digit_preference", "Data quality"),
        ("Position checks and corrections", "M_QC_position_checks_and_corrections", "Data quality"),
        ("Trips by vessel", "F13_trip_timeline_by_vessel", "Data quality"),
        ("Bhattacharya modes", "F05_bhattacharya_overall", "Length frequency"),
        ("Length by fishing method", "F15_LF_by_fishing_method", "Length frequency"),
        ("Trend and vessel turnover", "F20_trend_vessel_turnover", "Variation"),
        ("ELEFAN K scan", "R07_F01_K_scan_TropFishR", "Growth"),
        ("Growth curves used for age", "A_F01_growth_curves_age", "Growth"),
        ("Z and E across runs", "H_F04_Z_and_E_across_runs", "Mortality"),
        ("BLICC sensitivity runs", "H_F05_BLICC_sensitivity_runs", "Mortality"),
        ("BLICC residuals", "R14_BLICC_MAIN_residuals", "Mortality"),
        ("Froese indicators with CI", "F10c_froese_indicators_CI", "Indicators"),
        ("Weight cross-check", "W_F02_weight_crosscheck", "Weight"),
        ("LWR compared with published", "L05_F01_LWR_vs_published", "Weight"),
        ("Maturity ogive (lab)", "L04_F05_maturity_ogive", "Lab biology"),
        ("Auximetric plot", "L_F01_auximetric_plot", "Discussion"),
    ]
    for title, key, tag in backup:
        src = SRC_LAB if key.startswith("L0") else SRC_R if key.startswith("R") else SRC_OBS
        figure(f"Backup - {title}", key, [tag], source=src, fig_share=0.82)
    s2 = _csv(OBS_OUT / "tables" / "S02_key_results.csv")
    if s2 is not None:
        s2 = s2.iloc[:, :3].copy()
        s2.columns = ["Section", "Result", "Value"]
        s2["Result"] = s2["Result"].astype(str).str.slice(0, 110)
        s2["Value"] = s2["Value"].astype(str).str.slice(0, 70)
        for i in range(0, len(s2), 12):
            table(f"Backup - key results ({i // 12 + 1})", s2.iloc[i:i + 12], col_widths=[2, 6, 3], size=11)


# =====================================================================================================
# 5. RUN
# =====================================================================================================
if __name__ == "__main__" or True:
    print("Building the defence presentation ...")
    print("   figures from:", THESIS_FIG if THESIS_FIG.exists() else "(Thesis_figures not found: using Output_* folders)")
    read_results()
    build()
    stamp = _dt.date.today().isoformat()
    out = SLIDES_DIR / f"Mphil_defence_{stamp}.pptx"
    prs.save(out)
    pd.DataFrame(LOG, columns=["slide", "section", "title", "figure", "status"]).to_csv(
        SLIDES_DIR / "Mphil_defence_slide_list.csv", index=False, encoding="utf-8-sig")
    print(f"Saved {out.name}: {STATE['n']} slides  ->  {out}")
    if MISSING:
        print(f"MISSING figures ({len(MISSING)}): " + ", ".join(sorted(set(MISSING))))
        print("   run the script that makes them, then Scripts_Observers/14_thesis_figures.py, and run this again.")
    else:
        print("All figures found.")
