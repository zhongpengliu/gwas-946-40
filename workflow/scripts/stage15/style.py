"""Publication style. Text stays editable in PDF/SVG, dense scatter layers are rasterized."""
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
from matplotlib import font_manager, pyplot as plt
import numpy as np


INK = "#192d3f"
SLATE = "#58748c"
LIGHT = "#a9bdce"
TEAL = "#007d78"
GOLD = "#d77128"
RED = "#ba2936"
PURPLE = "#7754a6"
PALETTE = [TEAL, GOLD, PURPLE, "#477399", "#cb4761", "#637b33", "#89735a"]
MODEL = {"gemma_lmm": "GEMMA Exact LMM", "rmvp_mlm": "rMVP MLM",
         "emmax": "EMMAX", "emmax_cov": "EMMAX with covariates"}

cjk = next((name for name in ("Noto Sans CJK SC", "PingFang SC", "Microsoft YaHei",
                              "Noto Sans CJK JP", "Arial Unicode MS")
            if name in {f.name for f in font_manager.fontManager.ttflist}), None)
plt.rcParams.update({
    "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none", "svg.hashsalt": "rice-gwas",
    "font.family": ["DejaVu Sans"] + ([cjk] if cjk else []), "font.size": 9,
    "text.color": INK, "text.parse_math": False, "axes.labelcolor": INK, "axes.titleweight": "bold",
    "axes.titlesize": 10, "axes.titlelocation": "left", "axes.titlepad": 9,
    "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": SLATE,
    "axes.axisbelow": True, "xtick.color": INK, "ytick.color": INK,
    "savefig.facecolor": "white", "legend.frameon": False,
})


def save(fig, stem, opts):
    stem.parent.mkdir(parents=True, exist_ok=True)
    try:
        for ext in opts.formats:
            filename = Path(str(stem)+"."+ext)
            with filename.open("xb") as file:
                options = {}
                if ext in ("tif","tiff"):
                    options["pil_kwargs"] = {"compression": "tiff_lzw"}
                if ext in ("jpg","jpeg"):
                    options["pil_kwargs"] = {"quality": 95, "subsampling": 0}
                fig.savefig(file, format=ext, dpi=opts.dpi, bbox_inches="tight", pad_inches=.15, **options)
    finally:
        plt.close(fig)


def write_tsv(path, fields, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("x", encoding="utf-8", newline="") as file:
        out = csv.DictWriter(file, fields, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        out.writeheader()
        out.writerows(rows)


def fit_line(text, max_pixels):
    """Keep the start and suffix of long labels. Full names stay in the tables."""
    original = text.get_text()
    width = text.get_window_extent().width
    if width > max_pixels:
        size = text.get_fontsize()
        text.set_fontsize(max(min(size, 8), size*max_pixels/width*.98))
    length = len(original)
    while length > 6 and text.get_window_extent().width > max_pixels:
        length = int(length*.9)
        text.set_text(original[:length//2]+"…"+original[-length//2:])


def title(fig, label, note=""):
    heading = fig.text(.055, .986, label, fontsize=13, fontweight="bold", va="top")
    fit_line(heading, fig.bbox.width*.90)
    if note:
        sub = fig.text(.055, .935, note, fontsize=9, color=SLATE, va="top")
        fit_line(sub, fig.bbox.width*.90)


def empty(ax, label):
    ax.set_axis_off()
    ax.text(.5, .5, label, transform=ax.transAxes, ha="center", va="center", color=SLATE)


def boxes(ax, labels, vectors, seed, colors=PALETTE):
    rng = np.random.default_rng(seed)
    arrays = [np.asarray(v, dtype=float) for v in vectors]
    bp = ax.boxplot(arrays, widths=.53, showfliers=False, patch_artist=True, zorder=2,
                    medianprops=dict(color=INK, lw=1.5), whiskerprops=dict(color=SLATE),
                    capprops=dict(color=SLATE))
    ticks = []
    for i, (patch, arr) in enumerate(zip(bp["boxes"], arrays)):
        color = colors[i % len(colors)]
        patch.set(facecolor=matplotlib.colors.to_rgba(color, .20), edgecolor=color, linewidth=1.2)
        ax.scatter(i+1+rng.uniform(-.19, .19, len(arr)), arr, s=6, lw=0, color=color, alpha=.32,
                   rasterized=True, zorder=1)
        ticks.append(f"{labels[i]}\nn={len(arr)}")
    ax.set_xticks(range(1, len(arrays)+1), ticks, fontsize=8,
                  rotation=32 if len(arrays) > 6 or max(map(len, labels)) > 14 else 0)
    ax.grid(axis="y", color="#e3e9ed", lw=.7)


def display_p(p):
    if p is None or str(p) in ("NA", "nan", ""):
        return "NA"
    return f"{float(p):.3g}"
