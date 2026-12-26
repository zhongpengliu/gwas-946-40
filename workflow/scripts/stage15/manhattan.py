"""The single, all-trait and within-trait model panels share one set of axes and symbols."""
import math
from collections import Counter
import textwrap

import numpy as np
from matplotlib.font_manager import FontProperties
from matplotlib.lines import Line2D
from matplotlib.path import Path
from matplotlib.ticker import MaxNLocator
from matplotlib.transforms import Bbox

from .catalog_view import KEYS as CATALOG_KEYS
from .genome import CENTER, span
from .peaks import KEYS, WARN, Scale
from .style import INK, LIGHT, MODEL, RED, SLATE, fit_line, plt, save, title, write_tsv


# Tower, peak, symbol, area and label.
STYLE = dict(zip(KEYS, [
    ("#d32f2f", "#b71c1c", "*", 166, "Tier 1 consensus"),
    ("#f57c00", "#e65100", "D", 65, "Tier 2 multi-model"),
    ("#00897b", "#00695c", "^", 54, "Tier 3 exploratory"),
    ("#9665c0", "#754297", "X", 49, "Tier 3 interchromosomal LD"),
]))


STYLE["Catalog"] = (RED, RED, "*", 162, "Catalog overlap · interval peak")
STYLE["TierA"] = ("#2467ab", "#2467ab", "D", 59, "Tier A · midpoint ±150 kb")


def legend(opts, bonf, eff, records=None, catalog=False):
    counts = Counter(r["Plot_Tier_Key"] for r in records or [] if r["Status"] == "OK")
    handles = []
    for i, key in enumerate(CATALOG_KEYS if catalog else KEYS):
        if (not catalog and min(i+1, 3) not in opts.tiers) or (key == WARN and (opts.hide_interchr_ld or
                (records is not None and not counts[key]))):
            continue
        _, color, marker, area, name = STYLE[key]
        label = name+(f"  ({counts[key]})" if records is not None else "")
        handles.append(Line2D([], [], marker=marker, lw=0, color=color, markersize=area**.5*.85, label=label))
    return handles + [Line2D([], [], ls="--", color=RED, label=f"Bonferroni  {bonf:.2f}"),
                      Line2D([], [], ls=":", color=SLATE, label=f"M_eff  {eff:.2f}")]


def chosen(peaks, opts, count):
    pins = {s.lower() for s in opts.pin_labels if s}
    selected = []
    for r in peaks:
        if opts.no_labels or r["Status"] != "OK":
            continue
        if r["Plot_Tier_Key"] in CATALOG_KEYS:
            if (pins and not r["Pinned"]) or (opts.no_candidate_labels and r["Kind"]=="TierA"):
                continue
            selected.append((CATALOG_KEYS.index(r["Kind"]), -r["Model_Peak_mlogP"],
                             int(r["Model_Peak_GX"]), r["Label"], r))
            continue
        priority = KEYS.index(r["Plot_Tier_Key"])
        score = r["Model_Peak_mlogP"]
        symbols = [x for x in r["All_Known_Genes_50kb"].split("; ") if x]
        tier_a = [] if opts.no_candidate_labels else [g for g in r.get("TierA_Genes", "").split("; ") if g]
        pinned = [s for s in symbols if s.lower() in pins] + ["A · "+g for g in tier_a if g.lower() in pins]
        if pins:
            if not pinned and r["QTL_ID"].lower() not in pins:
                continue
        elif score < opts.mins[priority]:
            continue
        known = r["Matched_Known_Gene"].split("; ")[0]
        lines = pinned or ([known] if known else []) + ["A · "+g for g in tier_a]
        selected.append((priority, -score, int(r["Model_Peak_GX"]), "\n".join(lines[:3]), r))
    return sorted(selected, key=lambda x: x[:3])[:min(opts.max_labels, count)]


def place_labels(ax, tr, scale, opts, bonf, eff, count, small):
    """Place boxes in physical points so font size, chart width and Y scale all matter."""
    selected = chosen(tr.peaks, opts, count)
    if not selected:
        return []
    fig = ax.figure
    width, height = ax.get_window_extent().size*72/fig.dpi
    size = 6.5 if small else 7.7
    font = FontProperties(size=size, weight="bold")
    renderer = fig.canvas.get_renderer()
    occupied, arrows, rows = [], [], []
    envelope = np.zeros(math.ceil(width)+1)
    x0, x1 = ax.get_xlim()
    np.maximum.at(envelope, ((tr.x-x0)/(x1-x0)*width).astype(int), scale(tr.y)*height/scale.limit)
    rules = [scale(val)*height/scale.limit for val in (bonf, eff)]
    if scale.split:
        rules.extend(s*height/scale.limit for s in (scale.split, scale.split+scale.gap))
    for _, neg, gx, gene, r in selected:
        number = len(rows)+1
        loc = f"Chr{r['CHR']}·{r['Model_Peak_BP']/1e6:.2f} Mb"
        label = "\n".join([line[:23] for line in gene.splitlines()]+[loc])
        text = str(number) if opts.label_style == "number" else label
        lines = text.splitlines()
        box_w = max(renderer.get_text_width_height_descent(line, font, False)[0] for line in lines)*72/fig.dpi + 10
        box_h = len(lines)*size*1.30+6
        x, y = (gx-x0)*width/(x1-x0), scale(-neg)*height/scale.limit
        found = None
        # Prefer short, upward leaders. Reject overlap with the point cloud or a previous label.
        for dy in np.arange(10+box_h/2, height-y+1, 5):
            for step in [0, 1, -1, 2, -2, 3, -3, 4, -4]:
                cx = min(width-box_w/2, max(box_w/2, x+step*box_w*.30))
                cy = y+dy
                box = Bbox.from_bounds(cx-box_w/2, cy-box_h/2, box_w, box_h)
                if box.y1 > height or box.x0 < 0 or any(box.y0 < u < box.y1 for u in rules):
                    continue
                if np.max(envelope[int(box.x0):math.ceil(box.x1)+1])+4 > box.y0:
                    continue
                line = Path([(x, y+3), (cx, cy)])
                if (any(box.overlaps(b) or line.intersects_bbox(b, filled=False) for b in occupied)
                        or any(a.intersects_bbox(box, filled=False) or a.intersects_path(line, filled=False)
                               for a in arrows)):
                    continue
                found = box, line, cx, cy
                break
            if found:
                break
        if not found:
            continue
        box, line, cx, cy = found
        occupied.append(box)
        arrows.append(line)
        color = STYLE[r["Plot_Tier_Key"]][1]
        ax.annotate(text, xy=(gx, scale(-neg)), xytext=(cx/width, cy/height),
                    textcoords="axes fraction", ha="center", va="center", fontproperties=font, color=color,
                    bbox=dict(boxstyle="round,pad=.19", fc="white", ec=color, lw=.85),
                    arrowprops=dict(arrowstyle="-", lw=.85, color=color, shrinkA=0, shrinkB=5), zorder=15)
        rows.append(dict(Trait=tr.trait, Model=tr.model, Number=number, QTL_ID=r["QTL_ID"],
                         Label=label.replace("\n", " "), SNP=r["Model_Peak_SNP"]))
    return rows


def panel(ax, tr, opts, bonf, eff, *, small=False, count=10, peak=None):
    highest = max(float(tr.y.max()), peak or 0)
    scale = Scale(highest, opts.y_break, bonf)
    if not opts.no_labels and opts.max_labels:
        height = ax.get_window_extent().height*72/ax.figure.dpi
        margin = 32 if opts.label_style == "number" else 43
        if not opts.no_candidate_labels and any(r.get("TierA_Genes") for r in tr.peaks):
            margin += 20
        scale.limit = max(scale.limit, scale(max(highest, bonf))/(1-min(.41, margin/height)))
    y = scale(tr.y)
    ax.set(xlim=(-.005*span(), 1.005*span()), ylim=(0, scale.limit), ylabel="−log₁₀(P)")
    ax.set_xticks(CENTER, [str(i) if small else f"Chr{i}" for i in range(1, 13)], weight="bold")
    ax.tick_params(labelsize=8 if small else 9)
    if scale.split:
        ticks = MaxNLocator(nbins=6, integer=scale.split > 4).tick_values(0, scale.split)
        upper = MaxNLocator(nbins=4, integer=True).tick_values(scale.split, scale.raw_top)
        raw = [t for t in ticks if 0 <= t <= scale.split] + [t for t in upper if scale.split < t <= scale.raw_top]
        ax.set_yticks([scale(t) for t in raw], [f"{t:g}" for t in raw])
        for tick in (scale.split, scale.split+scale.gap):
            ax.axhline(tick, ls=(0, (3, 4)), lw=.6, color=LIGHT, zorder=1)
            ax.plot([0], [tick], transform=ax.get_yaxis_transform(), marker=[(-1, -.42), (1, .42)],
                    markersize=13, mew=1.2, color=INK, clip_on=False, zorder=10)
    ax.grid(axis="y", color="#e1e6ec", ls=":", lw=.8)
    ax.set_rasterization_zorder(0)
    for code in range(-1, 5):
        mask = tr.code == code
        if not mask.any():
            continue
        color = SLATE if code == -1 else LIGHT if code == 0 else STYLE[KEYS[4-code]][0]
        size = (2.7 if code <= 0 else 6.)*(.62 if small else 1.)
        ax.scatter(tr.x[mask], y[mask], color=color, alpha=.58 if code <= 0 else .87,
                   s=size, lw=0, zorder=-7+code)
    ax.axhline(scale(bonf), color=RED, ls="--", lw=.95, zorder=.5)
    ax.axhline(scale(eff), color=SLATE, ls=":", lw=1., zorder=.5)
    keys = CATALOG_KEYS if tr.catalog else KEYS
    for key in reversed(keys):
        rows = [r for r in tr.peaks if r["Status"] == "OK" and r["Plot_Tier_Key"] == key]
        if not rows:
            continue
        _, color, marker, size, _ = STYLE[key]
        ax.scatter([r["Model_Peak_GX"] for r in rows], [scale(r["Model_Peak_mlogP"]) for r in rows],
                   color=color, marker=marker, s=size*(.56 if small else 1.), edgecolors="white", lw=.7,
                   zorder=9-keys.index(key))
    return place_labels(ax, tr, scale, opts, bonf, eff, count, small), scale.split


def thresholds(qc):
    return -math.log10(qc["bonf_p"]), -math.log10(qc["p_eff"])


def write_key(ax, rows, opts, width):
    if rows and opts.label_style == "number":
        items = "    ".join(f"{r['Number']}. {r['Label']}" for r in rows)
        ax.text(0, -.18, textwrap.fill(items, width), fontsize=7.2, va="top",
                transform=ax.transAxes, linespacing=1.5)


def key_table(stem, rows):
    write_tsv(stem.parent/(stem.name+"_Labels.tsv"), ["Trait", "Model", "Number", "QTL_ID", "Label", "SNP"], rows)


def single(tr, qc, atlas, dest):
    opts = atlas.opts
    b, e = thresholds(qc)
    suffix = "".join(map(str, opts.tiers))
    stem = dest/"02_Single_Trait_Manhattans"/f"{tr.trait}_{tr.model}_T{suffix}_Manhattan"
    if tr.catalog:
        stem = dest/"11_Catalog"/f"{tr.trait}_rMVP_Manhattan"
    fig, ax = plt.subplots(figsize=(14.8, 5.55))
    fig.subplots_adjust(left=.055, right=.99, bottom=.105, top=.769)
    rows, split = panel(ax, tr, opts, b, e, count=opts.max_labels)
    info = f"{tr.n:,} markers     λGC = {tr.lam:.3f}    {tr.gate}"
    if split:
        info += f"     //   Scale changes above {split:g}"
    if tr.catalog:
        info += "     Positional annotations only    ·    observed P ≤ 0.01"
    elif not opts.no_candidate_labels and any(r.get("TierA_Genes") for r in tr.peaks):
        info += "     A · catalog-unmatched candidate in this region"
    title(fig, f"{atlas.title(tr.trait)}    |    {MODEL[tr.model]}", info)
    fig.legend(handles=legend(opts, b, e, tr.peaks, tr.catalog), loc="upper left", bbox_to_anchor=(.047, .89),
               ncol=6, columnspacing=1.6, fontsize=8.7)
    write_key(ax, rows, opts, 178)
    key_table(stem, rows)
    save(fig, stem, opts)


def multi(tracks, qc, opts, stem, heading, compare=False):
    """Use the same Y range within each comparison. Paginate the cohort grid by row."""
    b, e = thresholds(qc)
    n = len(tracks)
    cols = 1 if compare else min(n, opts.grid_cols or (1 if n <= 5 else 2 if n <= 9 else 3))
    nr = math.ceil(n/cols)
    width = 14.6 if cols < 3 else 5.8*cols
    height = 1.24 + nr*((3.32 if cols == 1 else 2.88)+(.65 if opts.label_style == "number" else 0))
    fig, axes = plt.subplots(nr, cols, figsize=(width, height), squeeze=False)
    fig.subplots_adjust(top=1-1.32/height, left=.055, right=.99, bottom=.6/height,
                        wspace=.19, hspace=.86 if opts.label_style == "number" else .52)
    headline = fig.text(.055, 1-.1/height, heading, fontsize=13, weight="bold", va="top")
    fit_line(headline, fig.bbox.width*.90)
    fig.legend(handles=legend(opts, b, e, catalog=tracks[0].catalog), loc="upper left", bbox_to_anchor=(.047, 1-.39/height),
               ncol=6, columnspacing=1.7, fontsize=8.5)
    cap = max(float(t.y.max()) for t in tracks) if compare else None
    key = []
    for ax, tr in zip(axes.flat, tracks):
        rows, split = panel(ax, tr, opts, b, e, small=True, count=8 if cols == 1 else 4, peak=cap)
        key.extend(rows)
        text = MODEL[tr.model] if compare else tr.trait
        note = f"λGC {tr.lam:.3f}" + ("  // " if split else "") + ("  QC warning" if tr.gate != "PASS" else "")
        lhs = ax.set_title(text, loc="left", fontsize=9, pad=6)
        rhs = ax.set_title(note, loc="right", fontsize=8, color=SLATE, weight="normal", pad=6)
        fit_line(lhs, ax.get_window_extent().width-rhs.get_window_extent().width-10)
        write_key(ax, rows, opts, int(170/cols))
    for ax in axes.flat[n:]:
        ax.set_axis_off()
    key_table(stem, key)
    save(fig, stem, opts)


def grids(tracks, batch, opts, dest):
    catalog = tracks[0].catalog
    model = tracks[0].model
    folder = dest/("11_Catalog" if catalog else "03_Multi_Trait_Grids")
    group = list(tracks)
    size = max(12, opts.grid_cols) if opts.grid_cols != 1 else 6
    for start in range(0, len(group), size):
        page = group[start:start+size]
        multi(page, batch.qc, opts, folder/f"Grid_{start//size+1:02d}_{model}",
              f"{MODEL[model]}    |    Traits {start+1}–{start+len(page)} of {len(group)}")
    if len(group) > 12:
        def evidence(tr):
            if catalog:
                return tuple(-sum(r["Kind"]==k for r in tr.peaks) for k in CATALOG_KEYS)+(-float(tr.y.max()), tr.trait)
            return tuple(-sum(r["Evidence_Tier"] == k and r["Status"] == "OK"
                              for r in tr.peaks) for k in KEYS[:2])+(-float(tr.y.max()), tr.trait)
        best = sorted(group, key=evidence)[:12]
        criteria = "displayed catalog and Tier A peaks" if catalog else "Tier 1 count, Tier 2 count"
        multi(best, batch.qc, opts, folder/f"Summary_Top12_{model}",
              f"{MODEL[model]}    |    Twelve traits ranked by {criteria} and highest peak")
