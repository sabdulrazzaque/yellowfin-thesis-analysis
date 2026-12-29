"""
make_figure_slides.py  -  graphs and maps in PowerPoint: Python results, R results, or both

Which slides (SLIDE_SET):
    "python"  observer and lab figures and maps made by Python   -> Mphil_Python_figures_and_maps_<date>.pptx
    "r"       BLICC and the other R figures and maps              -> Mphil_R_figures_and_maps_<date>.pptx
    "all"     both in one file                                     -> Mphil_figures_and_maps_<date>.pptx
Set it with the environment variable SLIDE_SET, a command-line argument (python make_figure_slides.py r), or simply
run make_slides_python.py / make_slides_R.py (same folder), which set it for you.
Run the Python deck after the Python scripts; run the R deck after the R scripts.

Put this script in its own folder, for example
    G:\\Research_Projects\\Mphil\\Scripts_Slides\\make_figure_slides.py
and run it LAST: after the observer scripts (00-13), the lab scripts (L01-L06) and the R scripts
(run_all_R_checks.R or run_R_checks.ipynb; the R notebook runs this script in its last cell).
The PowerPoint file is saved in the same folder as this script:
    Mphil_figures_and_maps_<date>.pptx

Slides (16:9, one figure per slide):
    title slide
    section  Observer data 2012-18: figures   (Output_Observers\\figures)
    section  Observer data 2012-18: maps      (Output_Observers\\maps)
    section  Laboratory sampling 2025-26: figures   (Output_Lab\\Figures)
    section  R: BLICC Bayesian length-interval catch curve   (Output_R\\figures, R14_*)
    section  R: figures of the R analyses and checks          (Output_R\\figures, R04_ ... R12_, RL_)
    section  R: maps                                          (Output_R\\maps, R06_*)
The R copies of the Python figures (RF scripts, same file names as Python) are left out unless
INCLUDE_R_COPIES = True, so no figure appears twice. Sections whose folder is missing are skipped.
Each slide shows the figure title (from _figure_titles.csv written by the scripts), the figure scaled to fit,
and a footer with the data source and the file name, so observer and lab results are never mixed on a slide.

Needs: python-pptx  (once:  pip install python-pptx)   and Pillow (installed with matplotlib).
Run in VS Code: open this file and press "Run Python File", or in a notebook cell:  %run make_figure_slides.py
"""
import datetime as _dt
import io
import os
import re
import sys
from pathlib import Path

import pandas as pd

try:
    from pptx import Presentation
    from pptx.dml.color import RGBColor
    from pptx.util import Emu, Pt
except ImportError:
    raise SystemExit("python-pptx is not installed. Run once in a terminal:  pip install python-pptx")

# ---------------------------------------------------------------- settings
SLIDE_SET = (os.environ.get("SLIDE_SET")
             or next((a_ for a_ in sys.argv[1:] if a_.lower() in ("python", "r", "all")), None) or "all").lower()
try:
    SLIDES_DIR = Path(__file__).resolve().parent             # the folder of this script
except NameError:                                             # run inside a notebook: use the current folder
    SLIDES_DIR = Path(os.getcwd())
BASE_DIR = SLIDES_DIR.parent                                  # G:\Research_Projects\Mphil
OBS_OUT = Path(os.environ.get("CBOP_OUT", BASE_DIR / "Output_Observers"))
LAB_OUT = Path(os.environ.get("LAB_OUT", BASE_DIR / "Output_Lab"))
R_OUT = Path(os.environ.get("R_OUT", BASE_DIR / "Output_R"))
INCLUDE_R_COPIES = False       # True: also the R redraws of the Python figures (RF scripts), in their own section
R_OWN = r"^R(\d|L_)"           # file names of R's own figures: R04_..., R07b_..., R14_..., RL_...

SECTIONS = [   # (section title, footer source text, folder, file-name prefixes in the order shown[, name filter])
    ("Observer data 2012-18: figures", "Observer data (crew-based observers, Pakistan tuna gillnet), 2012-18",
     OBS_OUT / "figures",
     ["QC_", "F", "W_", "G_", "H_", "A_", "C_", "L_"]),
    ("Observer data 2012-18: maps", "Observer data (crew-based observers, Pakistan tuna gillnet), 2012-18",
     OBS_OUT / "maps",
     ["M00", "M0", "M_QC", "C_M", "A_M"]),
    ("Laboratory sampling 2025-26: figures", "Laboratory sampling, Karachi, 2025-26",
     LAB_OUT / "Figures",
     ["L01", "L02", "L03", "L04", "L05", "L06"]),
    ("R: BLICC Bayesian length-interval catch curve", "R analysis (fishblicc), observer data 2012-18",
     R_OUT / "figures", ["R14_BLICC_MAIN", "R14_BLICC_S", "R14_"], r"^R14_"),
    ("R: figures of the R analyses and checks", "R analysis (checks of the Python results), observer and lab data",
     R_OUT / "figures", ["R04", "R05", "R07_", "R07b", "R08", "R09", "R10", "R12", "RL_"], r"^R(?!14_)(\d|L_)"),
    ("R: maps", "R analysis, observer data 2012-18", R_OUT / "maps", ["R06"], R_OWN),
]
if INCLUDE_R_COPIES:
    SECTIONS += [("R copies of the Python figures", "R redraw (RF scripts) of the Python figures", R_OUT / "figures",
                  ["QC_", "F", "W_", "G_", "H_", "A_", "C_", "L_"], r"^(?!R(\d|L_))"),
                 ("R copies of the Python maps", "R redraw (RF scripts) of the Python maps", R_OUT / "maps",
                  ["M00", "M0", "M_QC", "C_M", "A_M"], r"^(?!R(\d|L_))")]
if SLIDE_SET in ("python", "r"):        # keep only the sections of one program (R sections start with "R")
    SECTIONS = [s_ for s_ in SECTIONS if s_[0].startswith("R") == (SLIDE_SET == "r")]
TITLE = "Yellowfin tuna length frequency, Pakistan gillnet fishery"
SUBTITLE = {"python": "MPhil thesis, University of Karachi: figures and maps (Python analysis)",
            "r": "MPhil thesis, University of Karachi: figures and maps (R analysis: BLICC and R checks)",
            "all": "MPhil thesis, University of Karachi: figures and maps (Python and R)"}[SLIDE_SET]
FILE_TAG = {"python": "Mphil_Python_figures_and_maps", "r": "Mphil_R_figures_and_maps", "all": "Mphil_figures_and_maps"}[SLIDE_SET]
MAX_PIXELS = 2400               # images are reduced to this width / height to keep the file small (None = keep)
DARK, GREY, ORANGE, GREEN = RGBColor(0x1F, 0x1F, 0x1F), RGBColor(0x6E, 0x6E, 0x6E), RGBColor(0xF2, 0x8E, 0x5B), RGBColor(0x1B, 0x9E, 0x77)
BLUE = RGBColor(0x5B, 0x9B, 0xD5)


# ---------------------------------------------------------------- helpers
def read_titles(folder):
    """figure name -> title, from the _figure_titles.csv the analysis scripts write (empty if missing)."""
    f = folder / "_figure_titles.csv"
    if not f.exists():
        return {}
    try:
        t = pd.read_csv(f, encoding="utf-8-sig")
        return dict(zip(t.iloc[:, 0].astype(str), t.iloc[:, 1].astype(str)))
    except Exception as e:
        print(f"   could not read {f.name}: {e}")
        return {}


def natural_key(name):
    return [int(x) if x.isdigit() else x.lower() for x in re.split(r"(\d+)", name)]


def ordered_images(folder, prefixes, name_filter=None):
    files = sorted([p for p in folder.glob("*.png") if not p.name.startswith("_")
                    and (name_filter is None or re.match(name_filter, p.stem))], key=lambda p: natural_key(p.stem))
    out, used = [], set()
    for pre in prefixes:                                       # most specific prefixes are listed first
        for p in files:
            if p not in used and p.stem.startswith(pre):
                out.append(p); used.add(p)
    out += [p for p in files if p not in used]                 # anything new at the end
    return out


def image_stream(path):
    """PNG as a stream, reduced to MAX_PIXELS (keeps the pptx small); returns (stream, width_px, height_px)."""
    from PIL import Image
    im = Image.open(path)
    w, h = im.size
    if MAX_PIXELS and max(w, h) > MAX_PIXELS:
        s = MAX_PIXELS / max(w, h)
        im = im.resize((int(w * s), int(h * s)), Image.LANCZOS)
        w, h = im.size
    buf = io.BytesIO()
    im.save(buf, format="PNG", optimize=True)
    buf.seek(0)
    return buf, w, h


def add_text(slide, x, y, w, h, text, size, color=DARK, bold=False, align=None):
    tb = slide.shapes.add_textbox(x, y, w, h)
    tf = tb.text_frame
    tf.word_wrap = True
    p = tf.paragraphs[0]
    p.text = text
    p.font.size = Pt(size); p.font.bold = bold; p.font.color.rgb = color; p.font.name = "Arial"
    if align is not None:
        p.alignment = align
    return tb


# ---------------------------------------------------------------- build
prs = Presentation()
prs.slide_width, prs.slide_height = Emu(12192000), Emu(6858000)          # 16:9, 13.33 x 7.5 in
SW, SH = prs.slide_width, prs.slide_height
blank = prs.slide_layouts[6]
M = Emu(int(0.35 * 914400))                                                # margin 0.35 in

s = prs.slides.add_slide(blank)                                            # title slide
add_text(s, M, Emu(int(SH * 0.34)), SW - 2 * M, Emu(900000), TITLE, 32, bold=True)
add_text(s, M, Emu(int(SH * 0.48)), SW - 2 * M, Emu(600000), SUBTITLE, 18, GREY)
add_text(s, M, Emu(int(SH * 0.56)), SW - 2 * M, Emu(500000), f"Generated {_dt.date.today():%d %B %Y}", 12, GREY)

n_total = 0
for sec_title, source, folder, prefixes, *flt in SECTIONS:
    if not folder.exists():
        print(f"   folder not found, section skipped: {folder}")
        continue
    imgs = ordered_images(folder, prefixes, flt[0] if flt else None)
    if not imgs:
        print(f"   no PNG files in {folder}")
        continue
    titles = read_titles(folder)
    accent = GREEN if "Laboratory" in sec_title else BLUE if sec_title.startswith("R") else ORANGE
    s = prs.slides.add_slide(blank)                                        # section slide
    bar = s.shapes.add_shape(1, M, Emu(int(SH * 0.40)), Emu(120000), Emu(900000))
    bar.fill.solid(); bar.fill.fore_color.rgb = accent; bar.line.fill.background()
    add_text(s, M + Emu(250000), Emu(int(SH * 0.40)), SW - 3 * M, Emu(600000), sec_title, 28, bold=True)
    add_text(s, M + Emu(250000), Emu(int(SH * 0.40) + 560000), SW - 3 * M, Emu(400000),
             f"{len(imgs)} slides  |  {folder}", 11, GREY)
    for p in imgs:
        s = prs.slides.add_slide(blank)
        title = titles.get(p.stem, p.stem.replace("_", " "))
        add_text(s, M, Emu(150000), SW - 2 * M, Emu(550000), title, 18, bold=True)
        top, bottom = Emu(780000), Emu(380000)                            # room for title and footer
        box_w, box_h = SW - 2 * M, SH - top - bottom
        try:
            stream, w, h = image_stream(p)
        except Exception as e:
            print(f"   {p.name} skipped ({e})")
            continue
        scale = min(box_w / w, box_h / h)
        pw, ph = int(w * scale), int(h * scale)
        s.shapes.add_picture(stream, M + (box_w - pw) // 2, top + (box_h - ph) // 2, pw, ph)
        bar = s.shapes.add_shape(1, 0, SH - Emu(60000), SW, Emu(60000))   # colour strip: orange observer, green lab, blue R
        bar.fill.solid(); bar.fill.fore_color.rgb = accent; bar.line.fill.background()
        add_text(s, M, SH - bottom + Emu(40000), SW - 2 * M, Emu(300000), f"{source}   |   {p.name}", 9, GREY)
        n_total += 1
    print(f"   {sec_title}: {len(imgs)} slides")

out = SLIDES_DIR / f"{FILE_TAG}_{_dt.date.today():%Y-%m-%d}.pptx"
try:
    prs.save(out)
except PermissionError:                                                    # the file is open in PowerPoint
    out = SLIDES_DIR / f"{FILE_TAG}_{_dt.datetime.now():%Y-%m-%d_%H%M}.pptx"
    prs.save(out)
if n_total == 0:
    print(f"   no figures found for SLIDE_SET = '{SLIDE_SET}' - run the {'R' if SLIDE_SET == 'r' else 'Python'} scripts first")
print(f"saved {out}  ({n_total} figure slides, {out.stat().st_size / 1e6:.1f} MB)")
