"""
FLIM Interactive Point Picker + Crop Viewer
================================================

Purpose
-------
Inspect individual cells from the FLIM Analysis Pipeline. Every
QC-passed cell is plotted in an E1 vs E2 scatter; click a point to see the
image crops behind it (intensity, lifetime and a per-pixel efficiency
map), registered to t0 and outlined with the cell's segmentation mask.
Read-only: nothing is saved, recomputed or re-filtered.

Input
-----
- valid_cells.csv from the pipeline output folder
    * required: prefix, E1_median, E2_median
    * needed for alignment and outlines (written by the segmentation
      script): shift_t1_y/x, shift_t2_y/x, labels_file, label
    * used when present: cell_id, prefix_original, position, source_t0/t1/t2,
      centroids, t0_ch0_ptau/mtau_median, atto_pos_*, pop_*, *_coverage,
      threshold_factor
- run_config.json next to the csv (optional but recommended): supplies the
  default lifetime type and the normalization scale factors, so E maps match
  the csv's E1/E2. If missing, scale factors = 1 and a warning is printed.
- Dataset root folder: parent directory of all raw .tif files (searched
  recursively, indexed once at start-up)
- Labels folder: folder containing the *_labels.tif files written by the
  segmentation script (searched recursively, indexed once at start-up).
  Each cell's label image is found by the filename stored in labels_file,
  falling back to <prefix_original>_<position>_labels.tif, so the folder
  can be moved or renamed. CSVs from older segmentation runs, without the
  shift/label columns, still open but show unaligned t1/t2 crops and no
  outline (warnings are printed).

Interactive prompts
-------------------
1. Dataset root folder
2. valid_cells.csv
3. Labels folder (defaults to opening in the csv's folder)
4. Settings dialog: dark / light mode, lifetime type (ptau / mtau)

Viewer
------
- Scatter coloured by condition (pipeline order and palette), or by
  EXTRA_HUE (e.g. "pop_E", "atto_pos_any").
- Click a point: the nearest cell is highlighted, its metadata is printed to
  the console, and a crop window opens (replacing the previous one).
- Crop window (CROP_SIZE px, missing images show "N/A"):
    row 1: donor (ch0) intensity      t0 / t1 / t2
    row 2: acceptor (ch1) intensity   t1 / t2 (t0 is always N/A)
    row 3: donor lifetime             t0 / t1 / t2
    row 4: Efficiency (E) map         t1 / t2 (t0 is always N/A)
- Alignment: all crops are centred on the cell's t0 centroid. t1/t2 images
  are first shifted by the shift stored in the csv (the same call the
  pipeline used), so every tile shows the same region as the t0 image and
  the segmentation.
- Outline: the cell's mask (from labels_file / label) is drawn in cyan on
  every available tile.
- Masking: lifetime and E rows show only pixels inside the mask (and with
  tau > 0); everything else is dark gray. Intensity rows are not masked, so
  signal just outside the outline stays visible.
- Lifetime and E rows show only pixels that survived the phasor script's
  intensity threshold; the intensity rows show the full signal, so a cell
  can look much smaller in the lifetime row.  

E map
-----
Per pixel: E = 1 - tau_pixel / (tau0 * scale_t)
  tau0    = the cell's baseline (t0) median donor lifetime (csv)
  scale_t = pipeline normalization scale factor (run_config.json; 1 if none)
Same definition as the pipeline's E1 / E2, applied pixel by pixel.
Pixels with tau <= 0 or non-finite are masked in both the lifetime and E rows.

Image matching
--------------
Files are expected as <base>_<ch0|ch1>_<i|ptau|mtau>.tif. The base name comes
from source_tX or is built from prefix + timepoint + position, with a fuzzy
fallback that refuses to guess if the condition name doesn't match.

Outputs
-------
None (console output only).

Requirements
------------
Spyder / IPython with Qt5 backend (PyQt5), tkinter, numpy, scipy, pandas,
seaborn, matplotlib, tifffile.
"""

# ============================================================
#  USER SETTINGS
# ============================================================
# Fixed settings (not asked interactively)
CROP_SIZE = 64

# Lifetime colour scale of the crop viewer [ns]
TAU_VMIN_NS = 0.5
TAU_VMAX_NS = 3.0

# Efficiency colour scale of the E maps
E_MAP_RANGE = (-0.2, 0.8)
E_MAP_CMAP = "plasma"

# Scatter axes
XCOL = "E1_median"
YCOL = "E2_median"
AXIS_LIMITS = {
    "E1_median": (-0.2, 0.8),
    "E2_median": (-0.2, 0.8),
}

# Optional: colour points by a different column, e.g. "pop_E" or "atto_pos_any"
# (None = colour by condition / prefix)
EXTRA_HUE = None

# DEFAULTS for the interactive settings dialog
DARK_MODE = False
TAU_KIND = "ptau"        # "ptau" | "mtau"

# set after the dialog
LINE_COLOR = "white" if DARK_MODE else "black"
BG_COLOR = "#121212" if DARK_MODE else "white"

# Dark gray used for N/A tiles and for masked pixels in the lifetime and E maps
NA_COLOR = "#0d0d0d"      # = gray level 0.05

# ============================================================
# IMPORTS
# ============================================================
import os
import sys
import re
import glob
import json
import numpy as np
import pandas as pd
import seaborn as sns
import matplotlib
matplotlib.use("Qt5Agg")  # for Spyder
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
import matplotlib.gridspec as gridspec
import tkinter as tk
from tkinter import filedialog, ttk
import tifffile as tiff
from PyQt5 import QtWidgets
from scipy.ndimage import shift as nd_shift


#%%
# ============================================================
# PLOTTING STYLE (applied AFTER the settings dialog)
# ============================================================
POINT_SIZE = 4
POINT_ALPHA = 0.4

LEGEND_KWARGS = dict(
    bbox_to_anchor=(1.02, 1),
    loc="upper left",
    borderaxespad=0,
    frameon=False
)

GRID_STYLE = {}

def apply_plot_style():
    """Apply the seaborn/matplotlib theme. Depends on DARK_MODE."""
    global LINE_COLOR, BG_COLOR, GRID_STYLE
    LINE_COLOR = "white" if DARK_MODE else "black"
    BG_COLOR = "#121212" if DARK_MODE else "white"

    GRID_STYLE = dict(
        linestyle="-",
        linewidth=0.4,
        color=LINE_COLOR,
        alpha=0.3
    )

    sns.set_theme(
        context="paper",
        style="ticks",
        rc={
            "figure.dpi": 300,
            "savefig.dpi": 300,
            "savefig.transparent": True,

            "figure.facecolor": BG_COLOR,
            "axes.facecolor": BG_COLOR,
            "savefig.facecolor": BG_COLOR,

            "text.color": LINE_COLOR,
            "axes.labelcolor": LINE_COLOR,
            "axes.titlecolor": LINE_COLOR,
            "xtick.color": LINE_COLOR,
            "ytick.color": LINE_COLOR,

            "font.family": "sans-serif",
            "font.sans-serif": "Arial",

            "axes.edgecolor": LINE_COLOR,
            "axes.linewidth": 0.8,
            "xtick.major.width": 0.8,
            "ytick.major.width": 0.8,

            "axes.labelsize": 8,
            "axes.titlesize": 9,
            "xtick.labelsize": 7,
            "ytick.labelsize": 7,
            "legend.fontsize": 7,
            "legend.title_fontsize": 7,
        }
    )

#%%
# ============================================================
# AXIS LABELS
# ============================================================
AXIS_LABELS = {
    "E_median": "Efficiency (E)",
    "E1_median": "E1",
    "E2_median": "E2",
    "dE_median": r"$\Delta$E",
}

def pretty_label(name):
    return AXIS_LABELS.get(name, name)

# ============================================================
# CONDITION ORDER + PALETTE (same as the pipeline)
# ============================================================
DATASET_ORDER = ["Saline Control", "PNA Control", "8APNA Control", "8TAPNA Control",
                 "PNAP Control", "PNA ATTO", "8APNA ATTO", "8TAPNA ATTO", "PNAP ATTO",
                 "Saline", "PNA Ctrl", "1a-PNA Ctrl", "1b-PNA Ctrl", "POC Ctrl",
                 "PNA", "1a-PNA", "1b-PNA", "POC"]

_BASE_PALETTE = {
    "PNA ATTO":       "#1f77b4",
    "8APNA ATTO":     "#ff7f0e",
    "8TAPNA ATTO":    "#2ca02c",
    "PNAP ATTO":      "#d62728",
    "PNA":            "#1f77b4",
    "1a-PNA":         "#ff7f0e",
    "1b-PNA":         "#2ca02c",
    "POC":            "#d62728",

    "PNA Control":    "#6baed6",
    "8APNA Control":  "#f5a45d",
    "8TAPNA Control": "#74c476",
    "PNAP Control":   "#ed6a6a",
    "PNA Ctrl":       "#6baed6",
    "1a-PNA Ctrl":    "#f5a45d",
    "1b-PNA Ctrl":    "#74c476",
    "POC Ctrl":       "#ed6a6a",

    "Saline Control": "#9467bd",
    "Saline":         "#9467bd",
}

def build_order_and_palette(df, group_col="prefix"):
    """Known conditions first (pipeline order), unknown / renamed ones after,
    with automatic colours for anything not in the base palette."""
    present = list(pd.unique(df[group_col].dropna()))
    order = [p for p in DATASET_ORDER if p in present] + \
            sorted(p for p in present if p not in DATASET_ORDER)
    palette = {k: v for k, v in _BASE_PALETTE.items() if k in order}
    extra = [p for p in order if p not in palette]
    for p, c in zip(extra, sns.color_palette("husl", max(len(extra), 1))):
        palette[p] = mcolors.to_hex(c)
    return order, palette

# ============================================================
# HELPERS TO PLOT FUNCTIONS
# ============================================================
def place_fig(fig, x_frac, y_frac, w_frac, h_frac):
    app = QtWidgets.QApplication.instance()
    if app is None:
        app = QtWidgets.QApplication(sys.argv)

    screen = app.primaryScreen().geometry()
    sw, sh = screen.width(), screen.height()

    fig.canvas.manager.window.setGeometry(
        int(sw * x_frac), int(sh * y_frac), int(sw * w_frac), int(sh * h_frac)
    )

def clean_legend(ax, title=None):
    """Removes duplicated seaborn legend entries while preserving order."""
    handles, labels = ax.get_legend_handles_labels()
    uniq = {}
    for h, l in zip(handles, labels):
        if l not in uniq:
            uniq[l] = h
    if ax.legend_:
        ax.legend_.remove()
    ax.legend(uniq.values(), uniq.keys(), title=title, **LEGEND_KWARGS)

def style_legend_text(legend):
    if legend is None:
        return
    for text in legend.get_texts():
        text.set_color(LINE_COLOR)
    legend.get_title().set_color(LINE_COLOR)

def add_full_grid(ax):
    ax.grid(True, which="major", **GRID_STYLE)
    ax.set_axisbelow(True)

# ============================================================
# FILE PICKERS + SETTINGS DIALOG
# ============================================================
def pick_csv_file():
    root = tk.Tk()
    root.withdraw()
    path = filedialog.askopenfilename(
        title="Select valid_cells.csv (from the pipeline output folder)",
        filetypes=[("CSV files", "*.csv")]
    )
    root.destroy()
    return path

def pick_dataset_root():
    root = tk.Tk()
    root.withdraw()
    path = filedialog.askdirectory(
        title="Select dataset root folder (parent directory containing all tif files)"
    )
    root.destroy()
    return path

def pick_labels_folder(initialdir=None):
    root = tk.Tk()
    root.withdraw()
    path = filedialog.askdirectory(
        title="Select folder containing the *_labels.tif files (segmentation output)",
        initialdir=initialdir
    )
    root.destroy()
    return path

def ask_viewer_settings(tau_options, defaults):
    """Dialog: dark / light mode and lifetime type (ptau / mtau).
    Returns a dict, or None if the window was closed / cancelled."""
    result = {}

    root = tk.Tk()
    root.title("FLIM viewer settings")
    root.resizable(False, False)

    dark_var = tk.BooleanVar(value=defaults["dark"])
    tau_var = tk.StringVar(value=defaults["tau"])
    pad = dict(padx=10, pady=4, anchor="w")

    f1 = ttk.LabelFrame(root, text="Plot appearance")
    f1.pack(fill="x", padx=10, pady=(10, 4))
    ttk.Radiobutton(f1, text="Dark mode (white axes/text)",
                    variable=dark_var, value=True).pack(**pad)
    ttk.Radiobutton(f1, text="Light mode (black axes/text)",
                    variable=dark_var, value=False).pack(**pad)

    f2 = ttk.LabelFrame(root, text="Lifetime type (images + E map)")
    f2.pack(fill="x", padx=10, pady=4)
    tau_labels = {"ptau": "ptau (phase lifetime)", "mtau": "mtau (modulation lifetime)"}
    for t in ("ptau", "mtau"):
        ttk.Radiobutton(
            f2, text=tau_labels[t], variable=tau_var, value=t,
            state=("normal" if t in tau_options else "disabled")
        ).pack(**pad)
    if len(tau_options) < 2:
        ttk.Label(f2, text="(other type not found in the csv)",
                  foreground="gray").pack(padx=10, pady=(0, 4), anchor="w")

    def on_ok():
        result.update(dark=dark_var.get(), tau=tau_var.get())
        root.destroy()

    def on_cancel():
        result.clear()
        root.destroy()

    bf = ttk.Frame(root)
    bf.pack(fill="x", padx=10, pady=10)
    ttk.Button(bf, text="Cancel", command=on_cancel).pack(side="right", padx=4)
    ttk.Button(bf, text="Run", command=on_ok).pack(side="right", padx=4)

    root.protocol("WM_DELETE_WINDOW", on_cancel)
    root.mainloop()

    return dict(result) if result else None

# ============================================================
# run_config.json (normalization scale factors)
# ============================================================
SCALE = {"t0": 1.0, "t1": 1.0, "t2": 1.0}

def load_run_config(csv_path):
    """Read run_config.json from the same folder as valid_cells.csv."""
    p = os.path.join(os.path.dirname(csv_path), "run_config.json")
    if not os.path.exists(p):
        print("\nWarning: run_config.json not found next to the csv.")
        print("         E maps will use scale factors = 1 (no normalization correction),")
        print("         so they may be offset from the E1/E2 values in the csv.")
        return {}
    with open(p, "r", encoding="utf-8") as fh:
        cfg = json.load(fh)
    print(f"\nLoaded run_config.json: normalization = {cfg.get('normalization_mode')}, "
          f"lifetime type = {cfg.get('tau_type')}")
    return cfg

# ============================================================
# CENTROIDS
# ============================================================
# Column-name schemes tried in order, per timepoint. The first pair that
# exists (and is not NaN for the row) wins.
CENTROID_CANDIDATES = {
    "t0": [("t0_centroid_x", "t0_centroid_y"),
           ("centroid_x_t0", "centroid_y_t0"),
           ("centroid_x_x", "centroid_y_x")],       # old pandas-merge suffixes
    "t1": [("t1_centroid_x", "t1_centroid_y"),
           ("centroid_x_t1", "centroid_y_t1"),
           ("centroid_x_y", "centroid_y_y")],
    "t2": [("t2_centroid_x", "t2_centroid_y"),
           ("centroid_x_t2", "centroid_y_t2"),
           ("centroid_x", "centroid_y")],
}

def check_centroid_columns(df):
    """Fail early (with a useful message) if centroids can't be found."""
    problems = []
    for t, pairs in CENTROID_CANDIDATES.items():
        found = [p for p in pairs if p[0] in df.columns and p[1] in df.columns]
        if found:
            print(f"  centroid columns {t}: {found[0]}")
        else:
            problems.append(t)
    if problems:
        cols = [c for c in df.columns if "centroid" in c.lower()]
        raise ValueError(
            f"No centroid columns found for timepoint(s) {problems}.\n"
            f"Centroid-like columns in the csv: {cols}\n"
            f"Add the right names to CENTROID_CANDIDATES at the top of the script."
        )

def get_centroid(row, timepoint):
    for cx_col, cy_col in CENTROID_CANDIDATES[timepoint]:
        if cx_col in row.index and cy_col in row.index:
            cx, cy = row[cx_col], row[cy_col]
            if pd.notna(cx) and pd.notna(cy):
                return float(cx), float(cy)
    raise ValueError(f"No valid centroid for timepoint {timepoint} (cell {row.get('cell_id')})")

# ============================================================
# IMAGE LOOKUP
# ============================================================
TIF_INDEX = {}   # lower-case filename -> [paths]
TIF_NAMES = []   # list of (lower-case filename, path)

def index_tifs(dataset_root):
    """Scan the dataset root ONCE (instead of on every click)."""
    TIF_INDEX.clear()
    TIF_NAMES.clear()
    tifs = glob.glob(os.path.join(dataset_root, "**", "*.tif"), recursive=True)
    tifs += glob.glob(os.path.join(dataset_root, "**", "*.tiff"), recursive=True)
    for p in tifs:
        name = os.path.basename(p).lower()
        TIF_INDEX.setdefault(name, []).append(p)
        TIF_NAMES.append((name, p))
    print(f"\nIndexed {len(tifs)} tif files under {dataset_root}")

def _tokens(s):
    return [t for t in re.split(r"[^a-z0-9]+", str(s).lower()) if t]

def _has_token(stem, token):
    return re.search(rf"(^|[^a-z0-9]){re.escape(token)}([^a-z0-9]|$)", stem) is not None

def _candidate_bases(row, timepoint):
    """Likely image base names (no channel/kind suffix) for this cell."""
    position = str(row["position"]).strip().lower() if "position" in row.index else ""
    bases = []

    src = f"source_{timepoint}"
    if src in row.index and pd.notna(row[src]):
        bases.append(str(row[src]).strip())

    names = []
    for col in ("prefix_original", "prefix"):
        if col in row.index and pd.notna(row[col]):
            n = str(row[col]).strip()
            names += [n, n.replace(" ", "_"), n.replace(" ", "")]
    for n in names:
        if position:
            bases.append(f"{n}_{timepoint}_{position}")
            bases.append(f"{n}_+syto_0p62uM_{timepoint}_{position}")

    seen = set()
    return [b for b in bases if not (b.lower() in seen or seen.add(b.lower()))]

def build_image_path(row, timepoint, channel, kind):
    suffix = f"_{channel}_{kind}".lower()
    bases = _candidate_bases(row, timepoint)

    # 1) exact (case-insensitive) match
    for b in bases:
        hits = TIF_INDEX.get(f"{b}{suffix}.tif".lower())
        if hits:
            if len(hits) > 1:
                print(f"Warning: {len(hits)} files named {os.path.basename(hits[0])}, using first")
            return hits[0]

    # 2) fuzzy fallback: right channel/kind suffix + timepoint token +
    #    position token, ranked by overlap with the condition name
    position = str(row["position"]).strip().lower() if "position" in row.index else ""
    prefix_src = row["prefix_original"] if "prefix_original" in row.index else row.get("prefix", "")
    ptoks = _tokens(prefix_src)

    scored = []
    for name, path in TIF_NAMES:
        stem, _ = os.path.splitext(name)
        if not stem.endswith(suffix):
            continue
        stem = stem[: -len(suffix)]
        if not _has_token(stem, timepoint):
            continue
        if position and not _has_token(stem, position):
            continue
        score = sum(_has_token(stem, t) for t in ptoks)
        scored.append((score, path))

    if scored:
        scored.sort(key=lambda s: -s[0])
        best = scored[0][0]
        top = [p for s, p in scored if s == best]
        if not (best == 0 and ptoks):   # nothing matched the condition name: don't guess
            if len(top) > 1:
                print("Warning: ambiguous image match, using first of:")
                for m in top:
                    print("   ", m)
            return top[0]

    raise FileNotFoundError(
        f"Image not found: prefix={row.get('prefix')}, position={position or '(none)'}, "
        f"timepoint={timepoint}, channel={channel}, kind={kind}\n"
        f"Tried base names: {bases}"
    )

# ============================================================
# CROPPING
# ============================================================
def crop_centered(img, cx, cy, size=64):
    half = size // 2
    h, w = img.shape[:2]

    x1 = int(round(cx)) - half
    x2 = x1 + size
    y1 = int(round(cy)) - half
    y2 = y1 + size

    x1_clip, x2_clip = max(0, x1), min(w, x2)
    y1_clip, y2_clip = max(0, y1), min(h, y2)

    crop = img[y1_clip:y2_clip, x1_clip:x2_clip]

    out = np.zeros((size, size), dtype=img.dtype)
    ox, oy = x1_clip - x1, y1_clip - y1
    out[oy:oy + crop.shape[0], ox:ox + crop.shape[1]] = crop
    return out

def apply_pipeline_shift(img, row, timepoint):
    """Same shift the pipeline applied to t1/t2 (ch0-derived, all channels)."""
    if timepoint == "t0":
        return img
    sy = row.get(f"shift_{timepoint}_y", np.nan)
    sx = row.get(f"shift_{timepoint}_x", np.nan)
    if pd.notna(sy) and pd.notna(sx):
        return nd_shift(img, (sy, sx), mode="nearest")   # identical call to the pipeline
    print(f"[warn] no shift stored for {timepoint}; image left unaligned")
    return img

LABEL_INDEX = {}    # lower-case filename -> [paths]
_LABEL_CACHE = {}   # path -> label image (avoids re-reading on every click)

def index_labels(labels_root):
    """Scan the labels folder ONCE."""
    LABEL_INDEX.clear()
    _LABEL_CACHE.clear()
    paths = glob.glob(os.path.join(labels_root, "**", "*_labels.tif"), recursive=True)
    for p in paths:
        LABEL_INDEX.setdefault(os.path.basename(p).lower(), []).append(p)
    print(f"\nIndexed {len(paths)} label images under {labels_root}")

def find_labels_path(row):
    """Locate this cell's label image in the chosen folder. Tries the filename
    stored in labels_file first, then <prefix_original>_<position>_labels.tif."""
    names = []
    if "labels_file" in row.index and pd.notna(row["labels_file"]):
        names.append(os.path.basename(str(row["labels_file"]).replace("\\", "/")))
    if "position" in row.index:
        pre = row["prefix_original"] if "prefix_original" in row.index else row["prefix"]
        names.append(f"{pre}_{row['position']}_labels.tif")

    for n in names:
        hits = LABEL_INDEX.get(n.lower())
        if hits:
            if len(hits) > 1:
                print(f"Warning: {len(hits)} files named {n}, using first")
            return hits[0]

    # last resort: the absolute path stored in the csv
    if "labels_file" in row.index and pd.notna(row["labels_file"]) \
            and os.path.isfile(str(row["labels_file"])):
        return str(row["labels_file"])
    raise FileNotFoundError(f"Label image not found (tried names: {names})")

def load_mask_crop(row, crop_size):
    try:
        path = find_labels_path(row)
        if path not in _LABEL_CACHE:
            _LABEL_CACHE[path] = np.squeeze(tiff.imread(path))
        cx, cy = get_centroid(row, "t0")
        return crop_centered(_LABEL_CACHE[path], cx, cy, crop_size) == int(row["label"])
    except Exception as e:
        print(f"[load_mask_crop] {e}")
        return None

def nearest_cell(df, x, y, xcol, ycol):
    d2 = (df[xcol] - x) ** 2 + (df[ycol] - y) ** 2
    return df.loc[d2.idxmin()]

def load_crop(row, timepoint, channel, kind, crop_size=64):
    try:
        img_path = build_image_path(row, timepoint, channel, kind)
        cx, cy = get_centroid(row, "t0")          # aligned frame, not timepoint
    except Exception as e:
        print(f"\n[load_crop] {timepoint} {channel} {kind}: {e}")
        return None, None

    img = np.squeeze(tiff.imread(img_path))
    if img.ndim > 2:
        img = img[0]
    img = apply_pipeline_shift(img, row, timepoint)
    return crop_centered(img, cx, cy, size=crop_size), img_path

# ============================================================
# E MAP
# ============================================================
def get_tau0_ps(row):
    """Cell baseline (t0) median donor lifetime [ps] for the chosen lifetime type."""
    for col in (f"t0_ch0_{TAU_KIND}_median", "t0_ch0_tau_median"):
        if col in row.index and pd.notna(row[col]) and float(row[col]) > 0:
            return float(row[col])
    return None

def tau_crop_to_E(tau_crop_ps, tau0_ps, timepoint):
    """Pixel-wise E = 1 - tau / (tau0 * scale_t). Pixels with tau <= 0 or
    non-finite are masked. Same definition as the pipeline's E1/E2."""
    tau = np.asarray(tau_crop_ps, dtype=float)
    E = 1.0 - tau / (tau0_ps * SCALE[timepoint])
    E[~(np.isfinite(tau) & (tau > 0))] = np.nan
    return np.ma.masked_invalid(E)

# ============================================================
# CSV CHECKS
# ============================================================
def prepare_dataframe(df):
    df = df.copy()
    df.columns = [c.strip() for c in df.columns]

    required = ["prefix", XCOL, YCOL]
    missing = [c for c in required if c not in df.columns]
    if missing:
        raise ValueError(
            f"Missing required columns: {missing}\n"
            f"Is this the pipeline's valid_cells.csv? Columns found:\n{list(df.columns)}"
        )

    if "prefix_original" not in df.columns:
        df["prefix_original"] = df["prefix"]
    if "position" not in df.columns:
        print("Warning: no 'position' column - image matching will rely on source_t* columns / names.")
    if "cell_id" not in df.columns:
        df["cell_id"] = df["prefix"].astype(str) + "_" + \
            df.groupby("prefix").cumcount().astype(str)

    df[XCOL] = pd.to_numeric(df[XCOL], errors="coerce")
    df[YCOL] = pd.to_numeric(df[YCOL], errors="coerce")
    df = df.replace([np.inf, -np.inf], np.nan).dropna(subset=[XCOL, YCOL])
    return df.reset_index(drop=True)

# ============================================================
# INTERACTIVE VIEWER
# ============================================================
def draw_na_tile(ax, shape=(64, 64)):
    """Placeholder for missing crops."""
    ax.imshow(np.full(shape, 0.05), cmap="gray", vmin=0, vmax=1)
    ax.plot([0, shape[1] - 1], [0, shape[0] - 1], color="white", lw=0.5, alpha=0.2)
    ax.plot([0, shape[1] - 1], [shape[0] - 1, 0], color="white", lw=0.5, alpha=0.2)
    ax.text(shape[1] / 2, shape[0] / 2, "N/A",
            ha="center", va="center", color="white", fontsize=10)
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_frame_on(False)
    ax._is_na = True

_CROP_FIG = {"fig": None}   # reuse one crop window instead of opening a new one per click

def show_multiview_crop(row, crop_size=64):
    timepoints = ["t0", "t1", "t2"]
    row_labels = ["ch0", "ch1", TAU_KIND, "E"]      # row titles (left side)
    shape = (crop_size, crop_size)

    if _CROP_FIG["fig"] is not None:
        plt.close(_CROP_FIG["fig"])

    fig = plt.figure(figsize=(9, 11.5), facecolor=BG_COLOR)
    _CROP_FIG["fig"] = fig

    gs = gridspec.GridSpec(
        nrows=5, ncols=4,                           # title + 4 image rows, 3 image cols + colorbars
        height_ratios=[0.5, 1, 1, 1, 1],
        width_ratios=[1, 1, 1, 0.08],
        hspace=0.25, wspace=0.01
    )
    # extra room on the left for the row titles
    fig.subplots_adjust(left=0.09, right=0.82, bottom=0.04, top=0.98)

    # TITLE
    title_ax = fig.add_subplot(gs[0, :])
    title_ax.axis("off")
    pos = row["position"] if "position" in row.index else "-"
    title_ax.text(
        0.5, 0.5, f'{row["cell_id"]} | {row["prefix"]} | {pos}',
        ha="center", va="center", color=LINE_COLOR, fontsize=12, fontweight="bold"
    )

    axes = np.empty((4, 3), dtype=object)
    for i in range(4):
        for j in range(3):
            axes[i, j] = fig.add_subplot(gs[i + 1, j])
            axes[i, j].set_facecolor(BG_COLOR)
            axes[i, j].axis("off")

    # COLUMN TITLES (t0 / t1 / t2): only above the first row
    for j, t in enumerate(timepoints):
        axes[0, j].set_title(t, color=LINE_COLOR, fontsize=11,
                             fontweight="bold", pad=8)

    # ROW TITLES (ch0 / ch1 / tau kind / E): only left of the first column
    for i, label in enumerate(row_labels):
        axes[i, 0].text(-0.08, 0.5, label, transform=axes[i, 0].transAxes,
                        rotation=90, ha="right", va="center",
                        color=LINE_COLOR, fontsize=11, fontweight="bold")

    cax_intensity = fig.add_subplot(gs[1:3, 3])   # rows 1-2 (ch0 / ch1 intensity)
    cax_tau = fig.add_subplot(gs[3, 3])           # row 3 (lifetime)
    cax_E = fig.add_subplot(gs[4, 3])             # row 4 (E)

    # Intensity scale: 2x the max of the t1 crop
    t1_ch0_crop, _ = load_crop(row, "t1", "ch0", "i", crop_size)
    t1_ch1_crop, _ = load_crop(row, "t1", "ch1", "i", crop_size)
    t1_ch0_vmax = float(np.nanmax(t1_ch0_crop)) * 2 if t1_ch0_crop is not None else 1
    t1_ch1_vmax = float(np.nanmax(t1_ch1_crop)) * 2 if t1_ch1_crop is not None else 1
    t1_ch0_vmax = t1_ch0_vmax or 1
    t1_ch1_vmax = t1_ch1_vmax or 1

    mask = load_mask_crop(row, crop_size)

    # row 1: ch0 intensity
    ch0_im = None
    for j, t in enumerate(timepoints):
        ax = axes[0, j]
        crop, _ = load_crop(row, t, "ch0", "i", crop_size)
        if crop is None:
            draw_na_tile(ax, shape)
            continue
        ch0_im = ax.imshow(crop, cmap="gray", vmin=0, vmax=t1_ch0_vmax)

    # row 2: ch1 intensity (no acceptor at t0)
    ch1_im = None
    for j, t in enumerate(timepoints):
        ax = axes[1, j]
        if t == "t0":
            draw_na_tile(ax, shape)
            continue
        crop, _ = load_crop(row, t, "ch1", "i", crop_size)
        if crop is None:
            draw_na_tile(ax, shape)
            continue
        ch1_im = ax.imshow(crop, cmap="gray", vmin=0, vmax=t1_ch1_vmax)

    # row 3: ch0 lifetime (crops kept for the E maps)
    tau_im = None
    tau_crops = {}
    tau_cmap = plt.get_cmap("viridis").copy()
    tau_cmap.set_bad(NA_COLOR)
    for j, t in enumerate(timepoints):
        ax = axes[2, j]
        crop, _ = load_crop(row, t, "ch0", TAU_KIND, crop_size)
        if crop is None:
            draw_na_tile(ax, shape)
            continue
        tau_crops[t] = crop                      # raw ps values, used for the E maps
        valid = np.isfinite(crop) & (crop > 0)
        if mask is not None:
            valid &= mask
        tau_ns = np.ma.masked_where(~valid, crop / 1000.0)
        tau_im = ax.imshow(tau_ns, cmap=tau_cmap,
                           vmin=TAU_VMIN_NS, vmax=TAU_VMAX_NS)
    
    # row 4: Efficiency maps (t1, t2) from lifetime / cell baseline lifetime
    E_im = None
    tau0 = get_tau0_ps(row)
    e_cmap = plt.get_cmap(E_MAP_CMAP).copy()
    e_cmap.set_bad(NA_COLOR)
    for j, t in enumerate(timepoints):
        ax = axes[3, j]
        if t == "t0" or t not in tau_crops or tau0 is None:
            draw_na_tile(ax, shape)
            continue
        E_map = tau_crop_to_E(tau_crops[t], tau0, t)
        if mask is not None:
            E_map = np.ma.masked_where(~mask, E_map)
        E_im = ax.imshow(E_map, cmap=e_cmap,
                         vmin=E_MAP_RANGE[0], vmax=E_MAP_RANGE[1])
    
    # outline the t0-defined cell on every real tile
    if mask is not None and mask.any():
        for ax in axes.flat:
            if not getattr(ax, "_is_na", False):
                ax.contour(mask.astype(float), levels=[0.5],
                           colors="cyan", linewidths=0.6)        
        
    # colorbars
    ref = ch0_im if ch0_im is not None else ch1_im
    for im, cax, label in ((ref, cax_intensity, "Intensity [a.u.]"),
                           (tau_im, cax_tau, "Lifetime [ns]"),
                           (E_im, cax_E, "Efficiency")):
        if im is None:
            cax.axis("off")
            continue
        cb = fig.colorbar(im, cax=cax)
        cb.set_label(label)
        cax.yaxis.label.set_color(LINE_COLOR)
        cax.tick_params(colors=LINE_COLOR)

    place_fig(fig, x_frac=0.42, y_frac=0.03, w_frac=0.45, h_frac=0.90)
    plt.show(block=False)
    fig.canvas.draw_idle()

def interactive_crop_view(df, xcol, ycol, crop_size=64):
    order, palette = build_order_and_palette(df, "prefix")
    df = df.copy()
    df["prefix"] = pd.Categorical(df["prefix"], categories=order, ordered=True)

    hue_col = EXTRA_HUE if (EXTRA_HUE and EXTRA_HUE in df.columns) else "prefix"
    if hue_col == "prefix":
        hue_kwargs = dict(hue="prefix", hue_order=order, palette=palette)
    else:
        hue_kwargs = dict(hue=hue_col)

    fig, ax = plt.subplots(figsize=(6, 6), constrained_layout=True)
    place_fig(fig, x_frac=0.01, y_frac=0.03, w_frac=0.40, h_frac=0.58)

    sns.scatterplot(data=df, x=xcol, y=ycol, s=POINT_SIZE, alpha=POINT_ALPHA,
                    ax=ax, **hue_kwargs)

    ax.set_xlabel(pretty_label(xcol))
    ax.set_ylabel(pretty_label(ycol))
    if xcol in AXIS_LIMITS:
        ax.set_xlim(AXIS_LIMITS[xcol])
    if ycol in AXIS_LIMITS:
        ax.set_ylim(AXIS_LIMITS[ycol])

    clean_legend(ax, title="Condition" if hue_col == "prefix" else hue_col)
    style_legend_text(ax.legend_)
    add_full_grid(ax)
    sns.despine(ax=ax)

    selected_artist = {"artist": None}

    def onclick(event):
        # ignore clicks while zoom/pan toolbar tools are active
        if fig.canvas.toolbar is not None and fig.canvas.toolbar.mode != "":
            return
        if event.inaxes != ax or event.xdata is None or event.ydata is None:
            return

        row = nearest_cell(df, event.xdata, event.ydata, xcol=xcol, ycol=ycol)

        if selected_artist["artist"] is not None:
            try:
                selected_artist["artist"].remove()
            except Exception:
                pass

        selected_artist["artist"] = ax.scatter(
            row[xcol], row[ycol],
            s=POINT_SIZE * 3, facecolors="none",
            edgecolors=LINE_COLOR, linewidths=1.5, zorder=10
        )
        fig.canvas.draw_idle()

        print("\n==============================")
        print("Selected cell")
        print("==============================")
        for c in ("cell_id", "prefix", "prefix_original", "position",
                  "E1_median", "E2_median", "dE_median",
                  "atto_pos_t1", "atto_pos_t2", "atto_pos_any",
                  "pop_E", "pop_acceptor"):
            if c in row.index:
                print(f"{c:<16}: {row[c]}")

        show_multiview_crop(row=row, crop_size=crop_size)

    fig.canvas.mpl_connect("button_press_event", onclick)
    plt.show()

# ============================================================
# MAIN
# ============================================================
dataset_root = pick_dataset_root()
if not dataset_root:
    sys.exit("No dataset folder selected.")

csv_path = pick_csv_file()
if not csv_path:
    sys.exit("No CSV file selected.")

labels_root = pick_labels_folder(initialdir=os.path.dirname(csv_path))
if not labels_root:
    sys.exit("No labels folder selected.")

print("\nSelected CSV file:")
print(csv_path)

df_all = prepare_dataframe(pd.read_csv(csv_path))
cfg = load_run_config(csv_path)

# normalization scale factors used by the pipeline (needed for the E maps)
if cfg.get("scale_factors"):
    SCALE = {t: float(cfg["scale_factors"].get(t, 1.0)) for t in ("t0", "t1", "t2")}
print(f"E map scale factors: {SCALE}")

# --- settings dialog (dark mode + lifetime type) ---
tau_options = [t for t in ("ptau", "mtau") if f"t0_ch0_{t}_median" in df_all.columns]
if not tau_options:
    print("Warning: no t0_ch0_ptau/mtau_median column in the csv - E maps may be N/A.")
    tau_options = ["ptau", "mtau"]

_default_tau = cfg.get("tau_type", TAU_KIND)
if _default_tau not in tau_options:
    _default_tau = tau_options[0]

settings = ask_viewer_settings(
    tau_options=tau_options,
    defaults=dict(dark=DARK_MODE, tau=_default_tau),
)
if settings is None:
    sys.exit("Settings dialog cancelled.")

DARK_MODE = settings["dark"]
TAU_KIND = settings["tau"]
apply_plot_style()

print(f"\nDark mode : {DARK_MODE}")
print(f"Lifetime  : {TAU_KIND}")

print("\nCentroid columns:")
check_centroid_columns(df_all)

index_tifs(dataset_root)
index_labels(labels_root)

print("\nCells per condition:")
print(df_all["prefix"].value_counts().to_string())

if "position" in df_all.columns:
    print("\nUnique positions:")
    print(df_all["position"].unique())

print("\nExample rows:")
print(df_all[["cell_id", "prefix", XCOL, YCOL]].head())

interactive_crop_view(df=df_all, xcol=XCOL, ycol=YCOL, crop_size=CROP_SIZE)