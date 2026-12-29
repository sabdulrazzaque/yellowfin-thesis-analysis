"""
fig_style.py  -  one scientific figure style for the observer and lab scripts (same file in observer/ and lab/)

Style of fisheries-science and management figures (e.g. Fish and Fisheries, ICES J. Mar. Sci., IOTC papers):
  - open axes (left and bottom only), very light grid, ticks pointing outwards, white background
  - a short bold title at the top left (long titles wrapped onto two lines); every title is also saved in
    _figure_titles.csv in the figure folder (and in the figure index of Chapter4_summary.xlsx) for the caption
  - multi-panel figures: bold panel letters at the top left, "a  2012/13", "b  2013/14", ...
  - small legends sit inside the plot in the emptiest corner; long legends go below the plot
  - colours: juvenile orange / mature blue in every size figure, one colour per meaning (cbop_config.py)
  - sans-serif font (Arial if installed), units in brackets
  - maps: longitude and latitude ticks written as 62°E / 24°N
  - 300 dpi PNG; set FIG_FORMATS = ("png", "pdf") for vector copies for a journal
Imported by cbop_config.py and lab_tools.py; nothing to run.
"""
import csv
from pathlib import Path

import os
import matplotlib
import matplotlib.figure
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter

FIG_STYLE_VERSION = "2026-12-03c legend placement fixed for maps with two legends"
FIG_FORMATS = ("png",)            # add "pdf" (vector) or "tiff" if a journal asks for them
matplotlib.rcdefaults()           # start from clean defaults, so an older style left in the Jupyter kernel is replaced

matplotlib.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
    "font.size": 9.5, "axes.titlesize": 10, "axes.labelsize": 10, "xtick.labelsize": 9, "ytick.labelsize": 9,
    "legend.fontsize": 8.5, "legend.title_fontsize": 8.5, "figure.titlesize": 11,
    "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": "#333333", "axes.linewidth": 0.8,
    "axes.labelcolor": "black", "text.color": "black", "axes.facecolor": "white",
    "xtick.direction": "out", "ytick.direction": "out", "xtick.top": False, "ytick.right": False,
    "xtick.major.size": 3, "ytick.major.size": 3, "xtick.minor.size": 1.5, "ytick.minor.size": 1.5,
    "xtick.major.width": 0.6, "ytick.major.width": 0.6, "xtick.color": "#333333", "ytick.color": "#333333",
    "axes.grid": True, "grid.color": "#ececec", "grid.linewidth": 0.6, "grid.linestyle": "-",
    "axes.axisbelow": True, "axes.titlelocation": "left", "axes.titleweight": "bold", "axes.titlepad": 8,
    "legend.frameon": False, "legend.framealpha": 0.9, "legend.edgecolor": "none", "legend.fancybox": False,
    "legend.handlelength": 1.8, "legend.borderaxespad": 0.5,
    "lines.linewidth": 1.4, "lines.markersize": 5, "errorbar.capsize": 2.5,
    "figure.dpi": 110, "savefig.dpi": 300, "savefig.bbox": "tight", "savefig.pad_inches": 0.05,
    "pdf.fonttype": 42, "ps.fonttype": 42,                      # editable text in vector copies
    "boxplot.medianprops.color": "black", "boxplot.medianprops.linewidth": 1.2,
    "boxplot.flierprops.marker": "o", "boxplot.flierprops.markersize": 2.5,
    "boxplot.flierprops.markeredgecolor": "#6e6e6e", "boxplot.flierprops.markerfacecolor": "none",
    "boxplot.whiskerprops.color": "black", "boxplot.capprops.color": "black",
})


def light_cmap(name, lo=0.1, hi=0.72):
    """Lighter version of a matplotlib colour scale: the darkest part is cut off (hi < 1), so maps and heat tables
    use soft colours while light = low and darker = high still holds."""
    import numpy as np
    from matplotlib.colors import LinearSegmentedColormap
    base = matplotlib.colormaps[name] if isinstance(name, str) else name
    cm = LinearSegmentedColormap.from_list(f"{getattr(base, 'name', 'cmap')}_light", base(np.linspace(lo, hi, 256)))
    return cm


def _deg(v, hemi_pos, hemi_neg):
    v = round(v, 2)
    return f"{abs(v):g}°{hemi_pos if v >= 0 else hemi_neg}"


def style_map_axes(ax):
    """Degree tick labels and a light graticule on a map (called by base_map)."""
    ax._is_map = True
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: _deg(v, "E", "W")))
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: _deg(v, "N", "S")))
    ax.grid(True, color="#d9d9d9", lw=0.5, ls="-", zorder=0.4)
    ax.set_xlabel(""); ax.set_ylabel("")


def _is_colorbar(ax):
    return hasattr(ax, "_colorbar") or ax.get_label() == "<colorbar>"


def _panel_axes(fig):
    """Visible data axes, one per panel (twin axes and colour bars not counted)."""
    out, pos = [], []
    for ax in fig.axes:
        if not ax.get_visible() or _is_colorbar(ax) or not ax.axison or getattr(ax, "_is_inset", False):
            continue
        p = tuple(round(v, 3) for v in ax.get_position().bounds)
        if p in pos:                      # twinx / twiny axis on the same panel
            continue
        pos.append(p); out.append(ax)
    return out


def _log_title(folder, name, text):
    if not text:
        return
    p = Path(folder) / "_figure_titles.csv"
    rows = {}
    if p.exists():
        with open(p, newline="", encoding="utf-8-sig") as fh:
            rows = {r["figure"]: r["title (use in the caption)"] for r in csv.DictReader(fh)}
    rows[name] = text
    with open(p, "w", newline="", encoding="utf-8-sig") as fh:
        w = csv.writer(fh); w.writerow(["figure", "title (use in the caption)"])
        for k in sorted(rows):
            w.writerow([k, rows[k]])


def _short(t, n):
    """Short on-figure title: the part before the first ' (', ':' or ';' when the full title is longer than n
    characters (the full title is kept for the caption)."""
    t = " ".join(t.split())
    if len(t) <= n:
        return t
    cut = [i for i in (t.find(sep) for sep in (": ", " (", "; ", " - ", ", ")) if 12 <= i <= n]
    if cut:
        return t[:min(cut)]                          # the earliest break: never ends inside brackets
    return t[:n].rsplit(" ", 1)[0]


def check_overlaps(fig):
    """
    Measure every text and legend of a drawn figure and return a list of problems:
      text-text   two pieces of text overlap (titles, labels, tick labels, annotations, legends)
      legend-data a legend inside a plot covers plotted points / line vertices / bars
      text-data   a text label inside a plot covers plotted points / line vertices
    Used by the test run (FIG_CHECK=1) to prove that no figure has overlapping text.
    """
    import numpy as np
    from matplotlib.collections import PathCollection, PolyCollection, QuadMesh
    from matplotlib.lines import Line2D
    from matplotlib.patches import Rectangle
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    items = []                                     # (name, bbox, owner_axes or None, group)

    def add(t, name, ax, grp):
        if t is None or not t.get_visible() or not t.get_text().strip():
            return
        try:
            bb = t.get_window_extent(r)
        except Exception:
            return
        rot = t.get_rotation() % 180
        if rot not in (0, 90) and bb.width > 0:          # rotated tick label: its own narrow band, not the
            import numpy as _np                          # axis-aligned box (which always looks overlapping)
            h_ = t.get_fontsize() * fig.dpi / 72
            cx_ = (bb.x0 + bb.x1) / 2; cy_ = (bb.y0 + bb.y1) / 2
            from matplotlib.transforms import Bbox as _B
            w_ = h_ / max(_np.sin(_np.radians(rot)), 0.2)
            bb = _B.from_bounds(cx_ - w_ / 2, cy_ - h_ / 2, w_ * 0.9, h_)
        if bb.width > 0 and bb.height > 0:
            items.append((name + ": " + t.get_text().strip().replace("\n", " ")[:40], bb, ax, grp))
    legends = []
    for k, ax in enumerate(fig.axes):
        if not ax.get_visible():
            continue
        for loc in ("center", "left", "right"):
            add(ax.title if loc == "center" else getattr(ax, "_left_title" if loc == "left" else "_right_title"),
                "title", ax, f"t{k}{loc}")
        add(ax.xaxis.label, "xlabel", ax, f"xl{k}"); add(ax.yaxis.label, "ylabel", ax, f"yl{k}")
        x0_, x1_ = sorted(ax.get_xlim()); y0_, y1_ = sorted(ax.get_ylim())
        for i, (tk, tl) in enumerate(zip(ax.get_xticks(), ax.get_xticklabels())):
            if tl.get_visible() and ax.xaxis.get_visible() and x0_ - 1e-9 <= tk <= x1_ + 1e-9:   # only ticks shown
                add(tl, "xtick", ax, f"xt{k}_{i}")
        for i, (tk, tl) in enumerate(zip(ax.get_yticks(), ax.get_yticklabels())):
            if tl.get_visible() and ax.yaxis.get_visible() and y0_ - 1e-9 <= tk <= y1_ + 1e-9:
                add(tl, "ytick", ax, f"yt{k}_{i}")
        for i, t in enumerate(ax.texts):
            add(t, "text", ax, f"tx{k}_{i}")
        lg = ax.get_legend()
        for lg_ in [lg] + [a for a in ax.artists if a.__class__.__name__ == "Legend"]:
            if lg_ is not None and lg_.get_visible():
                legends.append((lg_, ax))
    for i, t in enumerate(fig.texts):
        if t is not getattr(fig, "_suptitle", None):
            add(t, "figtext", None, f"ft{i}")
    if getattr(fig, "_suptitle", None) is not None:
        add(fig._suptitle, "suptitle", None, "st")
    for lg_ in fig.legends:
        legends.append((lg_, None))
    seen_ = set(); legends = [x for x in legends if not (id(x[0]) in seen_ or seen_.add(id(x[0])))]
    for j, (lg_, ax) in enumerate(legends):
        items.append(("legend: " + (lg_.get_title().get_text() or ", ".join(t.get_text() for t in lg_.get_texts()[:2]))[:40],
                      lg_.get_window_extent(r), ax, f"lg{j}"))
    probs = []
    for i in range(len(items)):
        for j in range(i + 1, len(items)):
            n1, b1, a1, g1 = items[i]; n2, b2, a2, g2 = items[j]
            if b1.expanded(0.98, 0.9).overlaps(b2.expanded(0.98, 0.9)):
                probs.append(("text-text", n1, n2))
    # legends and text labels inside a plot must not cover the data
    for ax in fig.axes:
        if not ax.get_visible() or getattr(ax, "_is_map", False) and False:
            continue
        pts = []
        for ln in ax.get_lines():
            if ln.get_zorder() < 1:                       # background guide lines (isolines, grids) do not count
                continue
            if ln.get_visible() and len(ln.get_xydata()) > 1 or (ln.get_marker() not in (None, "None", "", " ")):
                xy = ln.get_xydata()
                if len(xy) and ln.get_visible():
                    # lines that span the whole plot (reference lines) are drawn behind and do not count
                    tr = ln.get_transform()
                    d = tr.transform(xy)
                    if ln.get_linestyle() not in ("None", "") and len(xy) > 2:
                        # densify the line so a legend over a line segment is caught
                        dd = [d[0]]
                        for p0, p1 in zip(d[:-1], d[1:]):
                            m = int(min(40, max(1, np.hypot(*(p1 - p0)) / 6)))
                            dd += list(p0 + (p1 - p0) * (np.arange(1, m + 1) / m)[:, None])
                        d = np.array(dd)
                    if len(xy) == 2 and (np.allclose(xy[:, 0], xy[0, 0]) or np.allclose(xy[:, 1], xy[0, 1])):
                        continue                      # axhline / axvline reference line
                    pts.append(d)
        for c in ax.collections:
            if isinstance(c, PathCollection) and c.get_visible():
                off = c.get_offsets()
                if len(off):
                    pts.append(c.get_offset_transform().transform(off))
        pts_txt = list(pts)                         # text labels may sit inside bars (value labels): bars not counted
        for p in ax.patches:
            if isinstance(p, Rectangle) and p.get_visible() and p.get_height() and abs(p.get_height()) > 0 and p.get_width() > 0:
                bb = p.get_window_extent(r)
                if bb.width < 0.9 * ax.get_window_extent(r).width:         # bars, not background spans
                    pts.append(np.array([[bb.x0 + bb.width / 2, bb.y1], [bb.x0 + bb.width / 2, (bb.y0 + bb.y1) / 2]]))
        if not pts:
            continue
        axb = ax.get_window_extent(r)
        inside = lambda Q: Q[(Q[:, 0] >= axb.x0) & (Q[:, 0] <= axb.x1) & (Q[:, 1] >= axb.y0) & (Q[:, 1] <= axb.y1)]
        P = inside(np.vstack(pts))
        if getattr(ax, "_is_map", False):
            P = _data_xy(ax, r)                    # maps: zone/land layers may sit under a legend
        PT = inside(np.vstack(pts_txt)) if pts_txt else np.zeros((0, 2))
        for lg_, lax in legends:
            if lax is ax:
                bb = lg_.get_window_extent(r)
                if bb.overlaps(axb):
                    n = int(((P[:, 0] > bb.x0) & (P[:, 0] < bb.x1) & (P[:, 1] > bb.y0) & (P[:, 1] < bb.y1)).sum())
                    if n:
                        probs.append(("legend-data", "legend in " + (ax.get_title() or ax.get_ylabel())[:30], f"{n} data points"))
        for t in ax.texts:
            if t.get_visible() and t.get_text().strip():
                bb = t.get_window_extent(r)
                n = int(((PT[:, 0] > bb.x0) & (PT[:, 0] < bb.x1) & (PT[:, 1] > bb.y0) & (PT[:, 1] < bb.y1)).sum())
                on_map_label = getattr(ax, "_is_map", False) and (t.get_bbox_patch() is not None or t.get_zorder() >= 6)
                if n and not getattr(t, "_on_marker", False) and not on_map_label:   # map labels sit on purpose
                    probs.append(("text-data", "text: " + t.get_text()[:40].replace("\n", " "), f"{n} data points"))
    for a in _panel_axes(fig):                     # legends still outside a plot (no free corner was found)
        axb = a.get_window_extent(r)
        for lg_ in [a.get_legend()] + [x for x in a.artists if x.__class__.__name__ == "Legend"]:
            if lg_ is not None and lg_.get_visible():
                bb = lg_.get_window_extent(r)
                if not (bb.x0 >= axb.x0 - 1 and bb.x1 <= axb.x1 + 1 and bb.y0 >= axb.y0 - 1 and bb.y1 <= axb.y1 + 1):
                    probs.append(("legend-outside", "legend of " + (a.get_title() or a.get_ylabel() or "panel")[:30],
                                  "no free corner inside"))
    for lg_ in fig.legends:
        probs.append(("legend-outside", "figure legend", "no free corner inside"))
    return probs


def _data_xy(ax, r, include_ref=False):
    """Display coordinates of everything a legend must not hide in this axes: points, curve vertices, bars,
    grid cells, pie wedges and text labels. Map layers (zones, land: geopandas collections) are not counted."""
    import numpy as np
    from matplotlib.collections import PathCollection, QuadMesh, PolyCollection, LineCollection
    from matplotlib.patches import Rectangle, Wedge, Polygon as _Poly
    is_map = getattr(ax, "_is_map", False)
    P = []
    axb = ax.get_window_extent(r)
    for ln in ax.get_lines():
        if not ln.get_visible() or ln.get_zorder() < 1 or getattr(ln, "_is_layer", False):
            continue
        xy = ln.get_xydata()
        if len(xy) == 0:
            continue
        if is_map and ln.get_marker() in (None, "None", "", " "):
            continue                                  # map: plain lines are layers (zones, coast)
        ref = len(xy) == 2 and ln.get_transform() is not ax.transData   # axhline / axvline (axes-fraction)
        if ref and not include_ref:
            continue                                  # axhline / axvline reference lines
        d = ln.get_transform().transform(xy)
        if ref:                                       # axes-fraction coordinates: draw the visible segment
            d = np.clip(d, [axb.x0, axb.y0], [axb.x1, axb.y1])
        if ln.get_linestyle() not in ("None", "") and len(d) > 1:
            dd = [d[0]]
            for p0, p1 in zip(d[:-1], d[1:]):
                if not (np.isfinite(p0).all() and np.isfinite(p1).all()):
                    continue
                m = int(min(60, max(1, np.hypot(*(p1 - p0)) / 5)))
                dd += list(p0 + (p1 - p0) * (np.arange(1, m + 1) / m)[:, None])
            d = np.array(dd)
        P.append(d)
    for c in ax.collections:
        if not c.get_visible():
            continue
        if isinstance(c, PathCollection) and len(c.get_offsets()):
            P.append(c.get_offset_transform().transform(c.get_offsets()))
        elif isinstance(c, QuadMesh):
            try:
                co = c.get_coordinates(); arr = c.get_array()
                lo_, hi_ = co[:-1, :-1], co[1:, 1:]
                nc_ = lo_.shape[0] * lo_.shape[1]
                ok = np.ones(lo_.shape[:2], bool)
                if arr is not None:                       # works for 2-D and flattened arrays (all matplotlib versions)
                    a_ = np.ma.masked_invalid(np.ma.asarray(arr, dtype=float))
                    m_ = np.ma.getmaskarray(a_).ravel()
                    if m_.size == nc_:
                        ok = ~m_.reshape(lo_.shape[:2])
                # points per cell incl. its edges, at most ~10 px apart (large 5-degree cells too): no legend or
                # place name can sit inside a coloured cell between the sample points
                try:
                    px_ = np.abs(c.get_transform().transform(hi_[ok].reshape(-1, 2)) -
                                 c.get_transform().transform(lo_[ok].reshape(-1, 2))).max() if ok.any() else 0
                except Exception:
                    px_ = 0
                fr_ = np.linspace(0.0, 1.0, int(min(41, max(5, np.ceil(px_ / 10) + 1))))
                for fx in fr_:
                    for fy in fr_:
                        q = lo_.copy(); q[..., 0] += fx * (hi_[..., 0] - lo_[..., 0]); q[..., 1] += fy * (hi_[..., 1] - lo_[..., 1])
                        pts_ = c.get_transform().transform(q[ok])
                        cp_ = c.get_clip_path()              # cells clipped to the sea: their parts on land are not drawn,
                        if cp_ is not None and len(pts_):   # so names and keys may sit there (e.g. PAKISTAN on land)
                            try:
                                pth_, aff_ = cp_.get_transformed_path_and_affine()
                                pts_ = pts_[aff_.transform_path(pth_).contains_points(pts_)]
                            except Exception:
                                pass
                        P.append(pts_)
            except Exception:
                pass
        elif isinstance(c, LineCollection) and not is_map:
            for pth in c.get_paths():                 # hlines / vlines / error bars: points along each segment
                v = c.get_transform().transform(pth.vertices)
                for p0, p1 in zip(v[:-1], v[1:]):
                    m = int(min(80, max(1, np.hypot(*(p1 - p0)) / 5)))
                    P.append(p0 + (p1 - p0) * (np.arange(0, m + 1) / m)[:, None])
        elif is_map and c.get_array() is not None and len(c.get_paths()):
            for pth in c.get_paths():                 # colour-coded grid cells drawn as polygons
                v = pth.vertices
                if len(v):
                    ctr = v.mean(0); P.append(c.get_transform().transform(np.vstack([v, ctr])))
        elif isinstance(c, PolyCollection) and not is_map:
            for pth in c.get_paths():                 # fill_between bands: their outline counts
                P.append(c.get_transform().transform(pth.vertices[::max(1, len(pth.vertices) // 200)]))
    for p in ax.patches:
        if not p.get_visible() or getattr(p, "_is_layer", False):
            continue
        bb = p.get_window_extent(r)
        if isinstance(p, Wedge) or (isinstance(p, Rectangle) and bb.width < 0.9 * axb.width and bb.height < 0.95 * axb.height
                                     and abs(p.get_height()) > 0):
            nx_ = int(min(60, max(5, bb.width / 15))); ny_ = int(min(60, max(5, bb.height / 15)))   # <= 15 px apart:
            xs = np.linspace(bb.x0, bb.x1, nx_); ys = np.linspace(bb.y0, bb.y1, ny_)               # no legend fits
            P.append(np.array([[x, y] for x in xs for y in ys]))                                     # inside a wide bar
    for t in ax.texts:
        if t.get_visible() and t.get_text().strip():
            bb = t.get_window_extent(r)
            P.append(np.array([[bb.x0, bb.y0], [bb.x1, bb.y1], [bb.x0, bb.y1], [bb.x1, bb.y0],
                               [(bb.x0 + bb.x1) / 2, (bb.y0 + bb.y1) / 2]]))
    for ca in getattr(ax, "child_axes", []):      # inset maps: nothing may be placed over them
        bb = ca.get_window_extent(r); xs = np.linspace(bb.x0, bb.x1, 7); ys = np.linspace(bb.y0, bb.y1, 7)
        P.append(np.array([[x, y] for x in xs for y in ys]))
    for im in ax.images:
        bb = im.get_window_extent(r); P.append(np.array([[bb.x0 + 2, bb.y0 + 2], [bb.x1 - 2, bb.y1 - 2],
                                                          [(bb.x0 + bb.x1) / 2, (bb.y0 + bb.y1) / 2]]))
    if not P:
        return np.zeros((0, 2))
    P = np.vstack([p for p in P if len(p)])
    P = P[np.isfinite(P).all(1)]
    return P[(P[:, 0] >= axb.x0) & (P[:, 0] <= axb.x1) & (P[:, 1] >= axb.y0) & (P[:, 1] <= axb.y1)]


_LOCS = ["upper right", "upper left", "lower right", "lower left", "center right", "center left",
         "upper center", "lower center"]


def _rebuild(ax, lg, loc, ncol, fs, fig=None):
    """A copy of legend lg inside ax at loc (white box), returned; lg itself is not touched."""
    h = lg.legend_handles if hasattr(lg, "legend_handles") else lg.legendHandles
    lab = [t.get_text() for t in lg.get_texts()]
    ttl = lg.get_title().get_text() or None
    from matplotlib.legend import Legend
    new = Legend(ax, list(h), lab, loc=loc, ncol=ncol, fontsize=fs, title=ttl, title_fontsize=fs,
                 frameon=True, facecolor="white", edgecolor="#cccccc", framealpha=0.92, borderaxespad=0.6,
                 handlelength=1.6, columnspacing=1.0, labelspacing=0.35)
    new.set_figure(ax.figure)
    new.set_zorder(20)
    return new


def legends_inside(fig):
    """
    Move every legend that sits outside a plot (beside it, below it, or under several panels) INTO the plot, in the
    corner where it hides no data, no labels and no other legend. If no corner of any panel is free, the legend
    stays where the script put it (so data are never hidden). Colour bars stay beside maps (usual practice).
    """
    import numpy as np
    fig.canvas.draw(); r = fig.canvas.get_renderer()
    panels = [a for a in fig.axes if a.get_visible() and a.axison and not _is_colorbar(a)
              and not getattr(a, "_is_inset", False)]
    if not panels:
        return 0
    occupied = {id(a): [] for a in panels}           # legends already inside each panel
    outside = []
    for a in panels:
        lgs = [a.get_legend()] + [x for x in a.artists if x.__class__.__name__ == "Legend"]
        seen = set()
        for lg in lgs:
            if lg is None or id(lg) in seen or not lg.get_visible() or getattr(lg, "_keep_outside", False):
                continue
            seen.add(id(lg))
            bb = lg.get_window_extent(r); axb = a.get_window_extent(r)
            inside = bb.x0 >= axb.x0 - 1 and bb.x1 <= axb.x1 + 1 and bb.y0 >= axb.y0 - 1 and bb.y1 <= axb.y1 + 1
            if inside:
                occupied[id(a)].append(lg)                # a legend (not a pair): its box is compared below
            else:
                outside.append((lg, a))
    for lg in list(fig.legends):
        if not getattr(lg, "_keep_outside", False):   # multi-panel map legends stay under the panels
            outside.append((lg, None))
    moved = 0
    outside.sort(key=lambda t: -t[0].get_window_extent(r).width * t[0].get_window_extent(r).height)  # big first

    def _search(lg, ax, locs, maxw=0.62, maxh=0.62):
        if not getattr(ax, "_is_map", False):    # first try to keep reference lines (L50 ...) visible too
            res = _search1(lg, ax, locs, maxw, maxh, _data_xy(ax, r, include_ref=True))
            if res:
                return res
        return _search1(lg, ax, locs, maxw, maxh, _data_xy(ax, r))

    def _search1(lg, ax, locs, maxw, maxh, P):
        axb = ax.get_window_extent(r)
        fs0 = lg.get_texts()[0].get_fontsize() if lg.get_texts() else 8
        n_items = len(lg.get_texts())
        for ncol in sorted({1, min(2, n_items)}):
            for fs in sorted({max(fs0, 7.5), max(fs0, 7.0), fs0, max(6.5, fs0 - 1)}, reverse=True):   # readable first
                for loc in locs:
                    bb = _rebuild(ax, lg, loc, ncol, fs).get_window_extent(r)
                    if bb.width > maxw * axb.width or bb.height > maxh * axb.height:
                        continue                          # too big for this panel
                    if any(bb.overlaps(o.get_window_extent(r)) for o in occupied[id(ax)]):
                        continue
                    if len(P) and ((P[:, 0] > bb.x0 - 3) & (P[:, 0] < bb.x1 + 3) & (P[:, 1] > bb.y0 - 3) &
                                   (P[:, 1] < bb.y1 + 3)).any():
                        continue
                    return (ax, loc, ncol, fs)
        return None

    def _filled(ax):                                      # heat maps: the plot area is all data
        from matplotlib.collections import QuadMesh
        return bool(ax.images) or any(isinstance(c, QuadMesh) for c in ax.collections)

    for lg, home in outside:
        cand_axes = [home] if home is not None else panels
        best = None
        for ax in cand_axes:
            best = _search(lg, ax, _LOCS)
            if best:
                break
        if best is None:                                  # make head-room above the data (bar and line plots)
            for ax in cand_axes:
                if getattr(ax, "_is_map", False) or _filled(ax) or ax.get_yscale() != "linear":
                    continue
                y0, y1 = ax.get_ylim(); ticks = [t for t in ax.get_yticks() if min(y0, y1) - 1e-9 <= t <= max(y0, y1) + 1e-9]
                for frac in (0.12, 0.25, 0.4):
                    ax.set_ylim(y0, y1 + frac * (y1 - y0)); ax.set_yticks(ticks); fig.canvas.draw()
                    best = _search(lg, ax, ["upper right", "upper left", "upper center"], maxw=0.92, maxh=0.4)
                    if best:
                        break
                if best:
                    break
                ax.set_ylim(y0, y1); ax.set_yticks(ticks); fig.canvas.draw()
        if best is None:
            continue
        ax, loc, ncol, fs = best
        try:
            lg.remove()
        except Exception:
            pass
        if home is not None:
            if home.legend_ is lg:
                home.legend_ = None
            if lg in home._children:
                home._children.remove(lg)
        if lg in fig.legends:
            fig.legends.remove(lg)
        lg.set_visible(False)                     # whatever still refers to it, it is not drawn
        new = _rebuild(ax, lg, loc, ncol, fs)
        ax.add_artist(new)
        occupied[id(ax)].append(new)
        fig.canvas.draw()
        moved += 1
    return moved


# SHOW_TITLES: True = short bold title in each figure (for checking); False = no figure titles (final thesis / paper:
# the title goes in the caption below the figure; every title is still saved in _figure_titles.csv and the figure
# index). Set in cbop_config.py / lab_config.py (FIG_TITLES) or with the environment variable FIG_TITLES=0.
SHOW_TITLES = os.environ.get("FIG_TITLES", "1") not in ("0", "false", "False", "no")


def place_map_labels(fig):
    """Write country and sea names (ax._place_labels from cbop_config.base_map) on maps, each at the first candidate
    position that is inside the map and covers no data (grid cells, points, pies, labels); otherwise not written."""
    fig.canvas.draw(); r = fig.canvas.get_renderer()
    for ax in fig.axes:
        if not getattr(ax, "_is_map", False) or not getattr(ax, "_place_labels", None) or getattr(ax, "_labels_done", 0):
            continue
        ax._labels_done = 1
        axb = ax.get_window_extent(r)
        for txt, kind, cands in ax._place_labels:
            for lon, lat in cands:
                t = ax.text(lon, lat, txt, ha="center", va="center", zorder=6, clip_on=True,
                            fontsize=8 if kind == "land" else 8.5, color="#8a8984" if kind == "land" else "#7f9fbf",
                            style="normal" if kind == "land" else "italic",
                            fontweight="bold" if kind == "land" else "normal")
                t._place_label = True
                bb = t.get_window_extent(r)
                inside = bb.x0 >= axb.x0 + 2 and bb.x1 <= axb.x1 - 2 and bb.y0 >= axb.y0 + 2 and bb.y1 <= axb.y1 - 2
                ok = inside
                if ok:
                    t.set_visible(False)
                    P = _data_xy(ax, r)
                    t.set_visible(True)
                    ok = not (len(P) and ((P[:, 0] > bb.x0 - 4) & (P[:, 0] < bb.x1 + 4) &
                                          (P[:, 1] > bb.y0 - 4) & (P[:, 1] < bb.y1 + 4)).any())
                if ok:                                    # and no legend
                    lgs_ = [ax.get_legend()] + [x for x in ax.artists if x.__class__.__name__ == "Legend"]
                    ok = not any(l_ is not None and l_.get_visible() and bb.overlaps(l_.get_window_extent(r))
                                 for l_ in lgs_)
                if ok:
                    break
                t.remove()


def _month_tick_labels(fig):
    """Category tick labels written as year-month ("2025-09") are shown as "Sep 2025" (same style as the observer
    figures). Only axes whose tick labels are ALL year-months are changed; data and tables are not touched."""
    import re
    import calendar
    pat = re.compile(r"^(\d{4})-(\d{2})$")
    fig.canvas.draw()
    for ax in fig.axes:
        for axis_, get_, set_ in ((ax.xaxis, ax.get_xticklabels, ax.set_xticklabels),
                                  (ax.yaxis, ax.get_yticklabels, ax.set_yticklabels)):
            labs = get_()
            txt = [t.get_text() for t in labs]
            if not txt or not all(pat.match(t_) for t_ in txt):
                continue
            new_ = [f"{calendar.month_abbr[int(pat.match(t_).group(2))]} {pat.match(t_).group(1)}" for t_ in txt]
            ticks_ = axis_.get_ticklocs()
            if len(ticks_) == len(new_):
                axis_.set_ticks(ticks_)
                set_(new_, rotation=labs[0].get_rotation(), ha=labs[0].get_ha(), fontsize=labs[0].get_fontsize())


def finish_figure(fig, path):
    """Apply the publication layout to a finished figure (titles -> caption log, panel letters, map ticks)."""
    if getattr(fig, "_sci_done", False):
        return
    fig._sci_done = True
    import textwrap
    _month_tick_labels(fig)                 # "2025-09" -> "Sep 2025" on category axes (lab figures)
    titles = []
    st_ = getattr(fig, "_suptitle", None)
    if st_ is not None and st_.get_text():
        titles.append(st_.get_text().replace("\n", " "))
        st_.set_text(_short(st_.get_text().replace("\n", " "), 80))
        st_.set_fontsize(11); st_.set_fontweight("bold"); st_.set_x(0.01); st_.set_ha("left")
        # above all panels (bottom of the text at the top edge of the axes area): never over panel letters/titles
        top_ = max([a.get_position().y1 for a in fig.axes if a.get_visible()] + [0.0])
        st_.set_y(top_ + (0.06 if len(_panel_axes(fig)) > 1 else 0.02)); st_.set_va("bottom")
    panels = _panel_axes(fig)
    letters = "abcdefghijklmnopqrstuvwxyz"
    if len(panels) <= 1:
        for ax in fig.axes:
            t = " ".join(ax.get_title(loc) for loc in ("center", "left", "right") if ax.get_title(loc)).strip()
            if t:
                titles.append(t.replace("\n", " "))
                for loc in ("left", "right"):
                    ax.set_title("", loc=loc)
                ax.set_title(_short(t.replace("\n", " "), 72), loc="left", fontsize=10.5, fontweight="bold")
    else:
        k = 0
        for ax in panels:
            t = " ".join(ax.get_title(loc) for loc in ("center", "left", "right") if ax.get_title(loc)).strip()
            for loc in ("center", "left", "right"):
                ax.set_title("", loc=loc)
            if not t and len(panels) > 6:
                continue
            t = t.replace("\n", " ")
            if t.startswith("(") and ")" in t[:4]:              # "(a) text" -> "a  text"
                t = t[1:].replace(")", "", 1).strip(); lt_, rest_ = t[0], t[1:].strip()
            else:
                lt_, rest_ = letters[k % 26], t
            ax.set_title(f"{lt_}   {_short(rest_, 60)}".strip(), loc="left", fontsize=9.5, fontweight="bold", pad=5)
            k += 1
    removed = titles
    if not SHOW_TITLES:                           # final thesis: the title goes in the caption, not in the figure
        if st_ is not None:
            st_.set_text("")
        if len(panels) <= 1:
            for ax in fig.axes:
                ax.set_title("", loc="left")
        else:                                     # keep only the panel letter and the panel's own short label
            pass
    try:
        legends_inside(fig)                       # legends outside a plot are moved into a free corner
    except Exception as e:                        # never stop a script because of the layout
        print(f"   (legend placement skipped: {type(e).__name__}: {e})")
    try:
        place_map_labels(fig)                     # country / sea names where they hide no data and no legend
    except Exception as e:
        print(f"   (place names skipped: {type(e).__name__}: {e})")
    # rotated x tick labels are turned back to horizontal when they fit side by side (easier to read)
    try:
        fig.canvas.draw(); r_ = fig.canvas.get_renderer()
        for ax in fig.axes:
            tl_ = [t for t in ax.get_xticklabels() if t.get_visible() and t.get_text()]
            if tl_ and any(t.get_rotation() % 180 not in (0,) for t in tl_):
                w_ = sum(max(t.get_window_extent(r_).width, 1) for t in tl_)
                rot_ = tl_[0].get_rotation()
                import numpy as _np
                w_h = sum(t.get_fontsize() * fig.dpi / 72 * 0.6 * len(t.get_text()) for t in tl_)
                if w_h < 0.85 * ax.get_window_extent(r_).width:
                    for t in tl_:
                        t.set_rotation(0); t.set_ha("center")
    except Exception:
        pass
    for ax in fig.axes:
        if getattr(ax, "_is_map", False):
            ax.set_xlabel(""); ax.set_ylabel("")
    p = Path(path)
    _log_title(p.parent, p.stem, " | ".join(removed))
    import os
    if os.environ.get("FIG_CHECK"):                        # test run: write every overlap found to a report
        import csv as _csv
        rows = check_overlaps(fig)
        rp = Path(os.environ["FIG_CHECK"])
        new = not rp.exists()
        with open(rp, "a", newline="", encoding="utf-8") as fh:
            w = _csv.writer(fh)
            if new:
                w.writerow(["figure", "problem", "item 1", "item 2"])
            for r_ in rows:
                w.writerow([p.name] + list(r_))


# keep matplotlib's own savefig once, so re-importing this file (Jupyter) never wraps an old wrapper
if not hasattr(matplotlib.figure, "_savefig_original"):
    if getattr(matplotlib.figure.Figure.savefig, "__module__", "") != "matplotlib.figure":
        raise RuntimeError("An older figure style is still loaded in this Jupyter kernel. "
                           "Click 'Restart' (kernel) and run the notebook again from the first cell.")
    matplotlib.figure._savefig_original = matplotlib.figure.Figure.savefig
_orig_savefig = matplotlib.figure._savefig_original


def _savefig(self, fname, *args, **kwargs):
    """Every fig.savefig (observer and lab) gets the publication layout and the extra formats in FIG_FORMATS."""
    if isinstance(fname, (str, Path)):
        finish_figure(self, fname)
        if kwargs.get("bbox_extra_artists") is not None:     # legends moved inside are now hidden: they must not
            kwargs["bbox_extra_artists"] = [a for a in kwargs["bbox_extra_artists"]   # widen the saved area
                                            if a.get_visible() and (a.figure is self)]
        _orig_savefig(self, fname, *args, **kwargs)
        p = Path(fname)
        for ext in FIG_FORMATS:
            if ext != p.suffix.lstrip(".").lower():
                kw = {k: v for k, v in kwargs.items() if k != "format"}
                _orig_savefig(self, p.with_suffix("." + ext), *args, **kw)
        return None
    return _orig_savefig(self, fname, *args, **kwargs)


matplotlib.figure.Figure.savefig = _savefig          # always this version of the style (also after a reload)
print(f"figure style: {FIG_STYLE_VERSION}")
