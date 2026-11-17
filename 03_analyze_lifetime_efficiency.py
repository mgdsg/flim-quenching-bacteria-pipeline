"""
FLIM Analysis Pipeline
===========================

Purpose
-------
Combine per-cell FLIM feature tables (as produced by the
bacterial segmentation pipeline) across conditions and timepoints,
apply QC filtering, compute efficiency metrics, run statistics
at the cell and field-of-view (FOV) level, and generate exploratory
and publication-ready figures.

Input
-----
- One CSV feature table per dataset, all in a single folder
  (the 'prefix' column, or the filename text if that column is empty,
  is used as the condition label). Analyse each experimental set
  (e.g. labelled and unlabelled) in its own folder: pooling sets adds
  cross-set pairs and inflates the all-pairs Holm family.
- Each table must include, per timepoint (t0, t1, t2):
    * donor (ch0) intensity and lifetime, mean and median
    * acceptor (ch1) intensity and lifetime, mean and median (t1/t2 only)
  Lifetimes can be phase ("ptau") or modulation ("mtau");
  you choose which one to analyze in the settings dialog.
- A column identifying the field of view (FOV_COLUMN, default "position",
  e.g. p1-p6). Optional: without it the FOV-level analyses are skipped and
  all tests fall back to the cell level.
- Optional columns (used if present):
    * threshold_factor: intensity-threshold factor used in the phasor step
      (recorded in stats_report.txt and run_config.json)
    * tX_ch0_<ptau|mtau>_coverage: fraction of a cell's pixels with a valid
      lifetime (used by the optional MIN_COVERAGE filter)
    * morphology columns (area, eccentricity, solidity, circularity, ...)
      for the correlation matrices and the area histogram
- Optional packages: scikit-learn (population check)
- Requires seaborn >= 0.13 (stripplot legend=False), plus numpy, pandas,
  scipy, matplotlib and tkinter (for the dialogs).

Interactive prompts
-------------------
1. Input folder
2. Run settings (one dialog, shown after the CSVs are loaded so the
   reference dropdown can list the conditions actually present):
    - dark / light plot mode
    - normalization mode: none / pre / post
    - normalization / statistics reference condition
    - lifetime type: ptau (phase) or mtau (modulation)
3. Optional sample renaming

The output folder name is generated automatically from these settings
(e.g. "flim_results_dark_post_Saline_Control_ptau"), so runs with
different settings never overwrite each other.

Processing
----------
- Loads and concatenates all CSVs, tagging each row with its condition
  (the 'prefix' column, or the filename if that column is empty) and a
  unique FOV id (file + FOV_COLUMN)
- Optional sample renaming (dialog): new names are applied to 'prefix'
  and used in all figures, CSVs and the report; the original name is kept
  in 'prefix_original'. The normalization/stats reference follows the renaming.
- Builds generic "tau" columns (tX_chY_tau_mean / _median) from the
  chosen lifetime type (ptau or mtau); everything downstream uses these
- Stores RAW acceptor intensities (raw_t1/t2_ch1_i_median) before any
  normalization, used for ATTO detection
- Optional reference-based normalization (NORMALIZATION_MODE), to
  correct for instrument/acquisition drift across timepoints using the
  untreated reference condition:
    - "none" - no correction; E computed from raw data
    - "pre"  - tau/intensity columns rescaled BEFORE E is computed
    - "post" - E computed from raw data, then the E values themselves
      are rescaled (mathematically equivalent to "pre" for E, but
      leaves raw tau/intensity - and the DONOR_THRESHOLD filtering,
      which runs on intensity - untouched)
- Computes efficiency, E = 1 - tau / tau0 (tau0 = donor lifetime at t0):
    - E1 (t0->t1), E2 (t0->t2), and delta E = E2 - E1
      (mean- and median-based versions)
- QC filtering:
    - donor intensity >= DONOR_THRESHOLD at t0, and > 0 at t1 and t2
    - donor lifetime > TAU_MIN_VALID at t1 and t2 (lifetime could be determined)
    - baseline (t0) donor lifetime > BASELINE_THRESHOLD
    - E1 and E2 within VALID_E_RANGE
    - failures are counted per criterion, and removed_cells.csv lists
      the reason(s) each cell was excluded ('qc_fail_reasons')
    - (optional) lifetime coverage at t1 and t2 >= MIN_COVERAGE (0 = off)
- Generates unique cell IDs per prefix
- Flags ATTO detection per cell: raw acceptor intensity >
  ACCEPTOR_DETECTION_THRESHOLD at t1, t2, either or both
- Flags RESPONDERS per cell: E1 / E2 above a threshold taken from the
  reference condition (RESPONDER_PERCENTILE of the reference's E at that
  timepoint, or fixed values via RESPONDER_FIXED_THR); the reference's own
  responder fraction is ~(100 - percentile)% by construction
- Checks intensity columns for saturation/clipping in the data itself
- Data-driven threshold suggestions (from the reference condition; NOT applied
  automatically - run with normalization "none", then set the constants by hand).
  Run them only after the phasor threshold factor is fixed: the baseline-tau and
  noise-based donor suggestions are computed from lifetimes, which depend on it.
- Reshapes the filtered dataset into long format (one row per
  cell x timepoint) for time-resolved plotting
- Statistics, cell level (non-parametric, Holm-corrected; descriptive, because
  cells within a FOV are not independent):
    - per-condition E1/E2/dE summaries, Kruskal-Wallis, pairwise
      Mann-Whitney U + Cliff's delta (CI by bootstrapping whole FOVs)
    - paired E1 -> E2 change within each condition (Wilcoxon)
    - ATTO detection: n and % positive, Wilson CIs, Fisher's exact vs. reference
    - Responders by E: n and % responders, Wilson CIs, Fisher's exact for ALL
      pairs of conditions (Holm within each timepoint)
    - ATTO-positive cells that do not respond (candidates for "associated with
      the cell but not translocated"; an upper bound, since weak responses
      below the threshold count as non-responders)
    - E of ATTO-positive minus ATTO-negative cells within each condition
      (mixed model with FOV as random effect)
- Statistics, FOV level (cells are nested in FOVs, so FOVs are the unit):
    - FOV QC table (cells, donor intensity/lifetime, E per FOV)
    - E per FOV: Kruskal-Wallis and each condition vs. reference
      (Mann-Whitney U on FOV medians)
    - E per FOV, ALL pairs of conditions (Mann-Whitney U on FOV medians), with
      Holm over all pairs and over the vs-reference comparisons separately, and
      'min_p_possible' (the smallest p attainable with that many FOVs; if
      min_p_possible x number of pairs > 0.05, the test cannot reach significance
      after Holm; only exact without tied values)
    - random-intercept mixed model (FOV as random effect) for E1/E2/dE vs. the
      reference, with the share of variance that lies between FOVs (ICC)
    - ALL pairs from mixed models, each pair fitted as its own two-group model
      (avoids borrowing variance from heterogeneous groups), with 95% CIs
    - baseline donor lifetime (t0) per FOV, all pairs
    - ATTO detection per FOV (% positive cells per FOV, tests vs. reference)
    - Responders per FOV (% responders per FOV, all pairs)
- Population check: Gaussian mixture (1 vs 2 components by BIC) per
  condition on E and on ATTO uptake; 2 populations are only called if
  BIC(1) - BIC(2) > GMM_DELTA_BIC, the smaller population holds
  >= GMM_MIN_FRACTION of the cells and the components are
  >= GMM_MIN_SEPARATION apart; cells tagged pop_E / pop_acceptor;
  the split is cross-tabulated against FOV to show whether it is
  biological or follows individual FOVs
- Boxplots: significance stars (tests on FOV medians when available) and
  n/s/m/l effect-size labels vs. reference, plus brackets for the paired
  within-condition comparison (t1/t2 vs t0 for donor metrics, else t2 vs t1);
  FOV medians are drawn on top of the cells (superplot)
- Forest plots of effect sizes (vs. reference and within condition)
- Produces distribution, scatter, acceptor-vs-donor, detection-rate,
  responder-fraction, population (one figure per condition), correlation and
  histogram figures in either QC (PNG) or publication (SVG) mode
- Optional summary figures (SUMMARY_FIGS): FOV medians over the cells, and E
  of ATTO-negative vs ATTO-positive cells
- Saves run_config.json with the settings actually used (incl. the phasor
  threshold factor and MIN_COVERAGE)

Outputs (auto-named folder, e.g. flim_results_dark_none_ptau)
--------------------------------------------------------------------------
Data tables
- threshold_estimates.csv           suggested donor / baseline-tau / acceptor thresholds
- acceptor_threshold_check.csv      % above suggested vs. current acceptor threshold
- removed_cells.csv                 QC-excluded cells, with 'qc_fail_reasons'
- valid_cells.csv                   QC-passed cells, wide format, with cell_id, fov_id,
                                    prefix_original, raw acceptor intensities, ATTO flags,
                                    responder flags (resp_*), lifetime coverage and
                                    pop_* labels
- df_long.csv                       QC-passed cells, long format (cell x timepoint)
- tau_summary_by_dataset.csv        donor lifetime summary statistics
- fov_summary.csv                   one row per condition x FOV

Statistics
- stats_report.txt                  human-readable report (run settings, cell-level
                                    and FOV-level results, populations, effect sizes,
                                    responders, suggested figure captions, caveats)
- E_group_summary.csv               cell-level n, mean, median, SD, SEM, 95% CI
- E_omnibus_tests.csv               Kruskal-Wallis across conditions (cells)
- E_pairwise_tests.csv              Mann-Whitney U, Cliff's delta (+ CI), Holm p (cells)
- E_paired_change_tests.csv         within-condition E1 -> E2 (Wilcoxon, Holm)
- E_fov_group_summary.csv           per-condition spread of FOV medians
- E_fov_omnibus_tests.csv           Kruskal-Wallis on FOV medians
- E_fov_tests_vs_reference.csv      Mann-Whitney U on FOV medians vs. reference (Holm)
- E_fov_all_pairs_tests.csv         Mann-Whitney U on FOV medians, all pairs (+ min_p_possible)
- E_mixed_model.csv                 mixed model (random FOV intercept) vs. reference + ICC
- E_mixed_all_pairs.csv             all pairs, one two-group mixed model each (+ 95% CI)
- tau0_fov_all_pairs.csv            baseline donor lifetime (t0), FOV medians, all pairs
- acceptor_detection_summary.csv    n and % ATTO-positive (cells), Wilson CIs
- acceptor_detection_tests.csv      Fisher's exact test vs. reference (Holm)
- acceptor_detection_by_fov.csv     % positive per FOV
- acceptor_detection_fov_tests.csv  tests on per-FOV % positive vs. reference
- E_by_atto_detection.csv           E1 / E2 / dE by condition and detection status
- E_atto_pos_vs_neg.csv             E of ATTO-positive minus ATTO-negative cells (mixed model)
- responder_summary.csv             n and % responders (cells), Wilson CIs
- responder_tests.csv               Fisher's exact, all pairs (Holm all pairs / vs. reference)
- responder_by_fov.csv              % responders per FOV
- responder_fov_tests.csv           Mann-Whitney U on per-FOV % responders, all pairs
- atto_positive_nonresponders.csv   ATTO-positive cells with E below the responder threshold
- population_summary.csv            1 vs 2 populations per condition and feature set
- population_by_fov.csv             share of each population in every FOV
- boxplot_significance_tests.csv    tests behind the stars / effect labels (vs. reference)
- within_condition_tests.csv        paired within-condition tests behind the brackets

Reproducibility
- run_config.json                   settings actually used (incl. responder thresholds)

Figures (PNG if PLOT_MODE == "qc", SVG if PLOT_MODE == "pub")
- FIG_noise_vs_donor_intensity, FIG_threshold_baseline_tau, FIG_threshold_acceptor
- FIG_<metric>_over_time            boxplot + cells + FOV medians per condition/timepoint
- FIG_<metric>_over_time_stats      with significance stars and brackets
- FIG_<metric>_over_time_effect     with n/s/m/l effect-size labels and brackets
- FIG_<metric>_effect_size_vs_reference / _within_condition
                                    forest plots (same size)
- FIG_<y>_vs_<x>                    scatter plots (per timepoint / population level)
- FIG_acceptor_t1_t2_vs_donor_t0 (+ _by_condition)
- FIG_ATTO_detection_rate
- FIG_responder_fraction            % responders (E above reference threshold), t1 / t2
- FIG_E_fov[_<SET_LABEL>]           cells + FOV medians per condition, t1 and t2 panels
- FIG_E_by_ATTO_status              E of ATTO-negative vs ATTO-positive cells, t1 and t2 panels
- FIG_populations_<set>_<feature>_<condition>
                                    one figure per condition and timepoint:
                                    histogram with the fitted mixture
- corr_all_datasets, corr_<condition>, hist_area

"""

#%%
# ============================================================
# USER SETTINGS
# ============================================================
# Fixed settings (not asked interactively)
PLOT_MODE = "qc"                # "qc" = PNG, "pub" = SVG

TAU_MIN_VALID = 1               # ps; tau <= this = lifetime could not be determined

BASELINE_THRESHOLD = 750        # minimum median tau in t0 to consider
DONOR_THRESHOLD = 85            # minimum median donor intensity at t0 (t1/t2 only need to be > 0)
VALID_E_RANGE = (-0.2, 1.2)     # valid efficiency range
MIN_COVERAGE = 0.0              # min fraction of the cell with a valid lifetime at t1 and t2 (0 = off)

# ATTO (acceptor) detection: a cell is "ATTO positive" at a timepoint if its
# acceptor median intensity (RAW, i.e. before any normalization) is ABOVE this.
ACCEPTOR_DETECTION_THRESHOLD = 12
ACC_INTENSITY_LOG = False       # True = log y-axis on the acceptor-vs-donor plots

# Threshold estimation
THR_K = 4                       # baseline tau: median - K x robust SD
ACC_PERCENTILE = 99.9           # acceptor: percentile of the reference cells (1 - this = false-positive rate)
ACC_MIN_REF_CELLS = 100         # warn if the reference has fewer cells than this (percentile gets unreliable)

# Responders by E: a cell "responds" at t1/t2 if its E is ABOVE a threshold.
# Threshold = this percentile of the reference condition's E at that timepoint
# (1 - percentile/100 = false-positive rate). Set RESPONDER_FIXED_THR to override,
# e.g. {"E1": 0.10, "E2": 0.10}.
RESPONDER_PERCENTILE = 99
RESPONDER_FIXED_THR = None

STATS_ALPHA = 0.05

# Effect size (Cliff's delta) confidence intervals - percentile bootstrap over cells
N_BOOT = 2000                   # resamples per CI (more = smoother, slower)
CI_ALPHA = 0.05                 # 0.05 -> 95% CI
CI_ALL_PAIRS = False            # True = CIs for ALL pairwise comparisons (slower);
                                # False = only for comparisons vs. the reference
BOOT_SEED = 1
EMBED_STAR_LEGEND = False       # footnote under the starred boxplots
EMBED_EFFECT_LEGEND = False     # footnote under the effect-size boxplots (the caption
                                # text is written to stats_report.txt instead)
EFFECT_SHOW_SIGN = True         # label "+ l" / "\u2212 m" (direction); False = letter only
EFFECT_LABEL_SIZE = 6           # font size of the n/s/m/l labels (same as the "ns" label)
POP_HIST_BINS = 50              # histogram bins in the population figures (more = narrower)

# Population figure axes
POP_SHARE_X = True              # same x-range in every panel
POP_XLIM = {"E": (-0.2, 1.2),   # fixed x-range per feature set; None = automatic
            "acceptor": (0, 3)}
POP_XRANGE_PCT = (0.5, 99.5)    # automatic x-range = these percentiles of the pooled data (None = min/max)

POP_SHARE_Y = True              # same y-range in every panel
POP_Y_FROM_HIST = True          # y-range set by the histogram bars only (fitted curves may run off the top)
POP_Y_SHARE_PCT = 100           # shared ymax = this percentile of the per-panel peaks (e.g. 75 clips spiky panels)
POP_Y_HEADROOM = 1.15           # space above the tallest bar
POP_YLIM = {"E": (0, 10),       # fixed y-range (density) per feature set; None = automatic
            "acceptor": (0, 10)}

# Optional summary figures (layout)
SUMMARY_FIGS = True             # True = also make the FOV-median and E-by-ATTO-status figures
SET_LABEL = ""                  # used in file names, e.g. "Set2" -> fig_E_fov_Set2
E_AXIS_LIMITS = (-0.2,0.8)      # e.g. (-0.2, 0.8): axis range for E1/E2 in scatters and FOV figures
E_OVERVIEW_YLIM = (-0.2,1.0)    # e.g. (-0.2, 1.0): y-range of the E-over-time boxplots, so sets can share it
OPEN_FOVS = []                  # FOVs drawn as open symbols, e.g. [("POC", "p3", "E2")]
                                # = (condition, value of FOV_COLUMN, "E1"/"E2")

# Field of view (FOV) handling
FOV_COLUMN = "position"         # CSV column that identifies the field of view (e.g. p1-p6)
FOV_MIN_FOVS = 3                # minimum FOVs per condition for FOV-level tests / bootstraps
FOV_MIN_CELLS = 10              # FOVs with fewer cells are flagged in the report
STAR_TEST = "fov"               # stars/brackets: "fov" = tests on FOV medians (recommended),
                                # "cell" = tests on individual cells
CLUSTER_BOOT = True             # effect-size CIs: resample whole FOVs (True) or cells (False)
SHOW_FOV_POINTS = True          # superplot: FOV medians drawn on top of the cells

SCATTER_CELL_SIZE = 6           # size of single-cell dots in the E1-vs-E2 type scatters (was POINT_SIZE = 4)
SCATTER_SHOW_FOV = True         # overlay FOV medians (one outlined dot per condition x FOV)
SCATTER_FOV_SIZE = 12           # size of the FOV-median dots
SCATTER_SHOW_MEAN = False       # also draw the old condition-mean marker

# Population check (Gaussian mixture, 1 vs 2 components chosen by BIC)
GMM_MIN_CELLS = 25              # skip conditions with fewer cells
GMM_MIN_FRACTION = 0.05         # the smaller population must hold >= 5% of cells
GMM_DELTA_BIC = 10              # BIC(1) - BIC(2) must exceed this to call 2 populations
GMM_MIN_SEPARATION = 3          # ...and the two components must be this far apart
                                # (Mahalanobis distance; guards against splitting one skewed/noisy peak)
GMM_FEATURE_SETS = {            # fitted separately per condition and feature set
    "E":        ["E1_median", "E2_median"],        # efficiency response
    "acceptor": ["log10_acc_t1", "log10_acc_t2"],  # ATTO uptake (log raw intensity)
}
# Columns averaged within each population in population_summary.csv
POP_SUMMARY_COLS = ["E1_median", "E2_median", "raw_t1_ch1_i_median",
                    "raw_t2_ch1_i_median", "t0_ch0_i_median", "area"]
OUTPUT_NAME_BASE = "flim_results"

# Canonical condition order (used for plots and dialogs). Conditions not
# listed here are appended automatically.
DATASET_ORDER = ["Saline Control", "PNA Control", "8APNA Control", "8TAPNA Control",
                 "PNAP Control", "PNA ATTO", "8APNA ATTO", "8TAPNA ATTO", "PNAP ATTO"]

# DEFAULTS for the interactive settings dialog (you can change them there)
DARK_MODE = True
NORMALIZATION_MODE = "none"     # "none" | "pre" | "post"
NORMALIZATION_REFERENCE = "Saline Control"
TAU_TYPE = "ptau"               # "ptau" | "mtau"

LINE_COLOR = "white" if DARK_MODE else "black"   # re-set after the dialog





#%%
# ============================================================
# IMPORTS & SETUP
# ============================================================
import os, sys, glob, json, itertools, datetime, math, re
import numpy as np
import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
import tkinter as tk
from tkinter import filedialog, ttk
from scipy import stats as sps
try:
    from sklearn.mixture import GaussianMixture   # pip install scikit-learn
    HAVE_SKLEARN = True
except ImportError:
    HAVE_SKLEARN = False

os.environ["KMP_DUPLICATE_LIB_OK"] = "TRUE"

#%%
# ============================================================
# PLOTTING STYLE
# ============================================================
def apply_plot_style():
    """Apply the seaborn/matplotlib theme. Called AFTER the settings
    dialog, because it depends on DARK_MODE (via LINE_COLOR)."""
    sns.set_theme(
        context="paper",
        style="ticks",
        rc={
            "figure.dpi": 300,
            "savefig.dpi": 300,
            "savefig.transparent": True,

            "figure.facecolor": (0, 0, 0, 0),
            "axes.facecolor": (0, 0, 0, 0),
            "savefig.facecolor": (0, 0, 0, 0),

            "text.color": LINE_COLOR,
            "axes.labelcolor": LINE_COLOR,
            "axes.titlecolor": LINE_COLOR,
            "xtick.color": LINE_COLOR,
            "ytick.color": LINE_COLOR,

            "font.family": "sans-serif",
            "font.sans-serif": ["Arial", "DejaVu Sans"],
            "svg.fonttype": "none",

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

# ============================================================
# GLOBAL PLOT SETTINGS
# ============================================================
PLOT_SIZE = (3, 3)

# Per-condition width budget for plots whose x-axis is the condition
WIDTH_PER_CONDITION = 0.9
MIN_CONDITION_PLOT_WIDTH = PLOT_SIZE[0]

POINT_SIZE = 4
POINT_ALPHA = 0.4

BOX_WIDTH = 0.8
LINE_WIDTH = 0.5

STRIP_SIZE = 1.5
STRIP_ALPHA = 0.4

LEGEND_KWARGS = dict(
    bbox_to_anchor=(1.02, 1),
    loc="upper left",
    borderaxespad=0,
    frameon=False
)


#%%
# ============================================================
# HELPER FUNCTIONS
# ============================================================
def pick_folder():
    root = tk.Tk()
    root.withdraw()
    folder = filedialog.askdirectory(title="Select folder with CSV files")
    root.destroy()
    return folder


def ask_run_settings(prefixes, tau_options, defaults):
    """
    Single dialog asking for: dark/light mode, normalization mode,
    normalization reference (dropdown of the prefixes actually present),
    and lifetime type (ptau / mtau).

    Returns a dict, or None if the window was closed / cancelled.
    """
    result = {}

    root = tk.Tk()
    root.title("FLIM analysis settings")
    root.resizable(False, False)

    dark_var = tk.BooleanVar(value=defaults["dark"])
    norm_var = tk.StringVar(value=defaults["norm"])
    tau_var = tk.StringVar(value=defaults["tau"])

    ref_default = defaults["ref"] if defaults["ref"] in prefixes else prefixes[0]
    ref_var = tk.StringVar(value=ref_default)

    pad = dict(padx=10, pady=4, anchor="w")

    f1 = ttk.LabelFrame(root, text="Plot appearance")
    f1.pack(fill="x", padx=10, pady=(10, 4))
    ttk.Radiobutton(f1, text="Dark mode (white axes/text)",
                    variable=dark_var, value=True).pack(**pad)
    ttk.Radiobutton(f1, text="Light mode (black axes/text)",
                    variable=dark_var, value=False).pack(**pad)

    f2 = ttk.LabelFrame(root, text="Lifetime type")
    f2.pack(fill="x", padx=10, pady=4)
    tau_labels = {"ptau": "ptau (phase lifetime)", "mtau": "mtau (modulation lifetime)"}
    for t in ("ptau", "mtau"):
        ttk.Radiobutton(
            f2, text=tau_labels[t], variable=tau_var, value=t,
            state=("normal" if t in tau_options else "disabled")
        ).pack(**pad)
    if len(tau_options) < 2:
        ttk.Label(f2, text="(other type not found in all columns)",
                  foreground="gray").pack(padx=10, pady=(0, 4), anchor="w")

    f3 = ttk.LabelFrame(root, text="Normalization / statistics reference")
    f3.pack(fill="x", padx=10, pady=4)

    ref_row = ttk.Frame(f3)
    ref_label = ttk.Label(ref_row, text="Reference condition:")
    ref_box = ttk.Combobox(ref_row, textvariable=ref_var, values=list(prefixes),
                           state="readonly", width=24)

    for text, val in [("none  - use raw data", "none"),
                      ("pre   - rescale tau/intensity before E", "pre"),
                      ("post  - rescale E after it is computed", "post")]:
        ttk.Radiobutton(f3, text=text, variable=norm_var, value=val).pack(**pad)

    ref_row.pack(fill="x", padx=10, pady=(4, 8))
    ref_label.pack(side="left")
    ref_box.pack(side="left", padx=6)
    # The reference stays selectable in "none" mode too: it is also the
    # comparison group for the statistics.

    def on_ok():
        result.update(
            dark=dark_var.get(),
            norm=norm_var.get(),
            ref=ref_var.get(),
            tau=tau_var.get(),
        )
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


def ask_rename_samples(prefixes):
    """
    Optional dialog: edit any sample name to rename it in all graphs/outputs.
    Entries left unchanged (or blank) keep their original name.

    Returns {old_name: new_name} for the names that changed ({} = none).
    Closing the window or pressing 'Keep original names' returns {}.
    """
    out = {}

    root = tk.Tk()
    root.title("Rename samples (optional)")
    root.resizable(False, False)

    ttk.Label(
        root,
        text="Edit a name to rename that sample everywhere (graphs, CSVs, stats).\n"
             "Leave it unchanged to keep the original name.",
        justify="left"
    ).pack(padx=10, pady=(10, 4), anchor="w")

    frame = ttk.Frame(root)
    frame.pack(padx=10, pady=4)

    vars_ = {}
    ttk.Label(frame, text="Current name").grid(row=0, column=0, sticky="w", padx=6)
    ttk.Label(frame, text="New name").grid(row=0, column=2, sticky="w", padx=6)
    for i, p in enumerate(prefixes, start=1):
        ttk.Label(frame, text=p).grid(row=i, column=0, sticky="w", padx=6, pady=2)
        ttk.Label(frame, text="->").grid(row=i, column=1)
        v = tk.StringVar(value=p)
        ttk.Entry(frame, textvariable=v, width=32).grid(row=i, column=2, padx=6, pady=2)
        vars_[p] = v

    def on_apply():
        for old, v in vars_.items():
            new = v.get().strip()
            if new and new != old:
                out[old] = new
        root.destroy()

    def on_skip():
        out.clear()
        root.destroy()

    bf = ttk.Frame(root)
    bf.pack(fill="x", padx=10, pady=10)
    ttk.Button(bf, text="Apply", command=on_apply).pack(side="right", padx=4)
    ttk.Button(bf, text="Keep original names", command=on_skip).pack(side="right", padx=4)

    root.protocol("WM_DELETE_WINDOW", on_skip)
    root.mainloop()

    return dict(out)


def save_figure(fig, basename):
    ext = "png" if PLOT_MODE == "qc" else "svg"
    safe = basename.replace(" ", "_")
    fig.savefig(
        os.path.join(output_path, f"{safe}.{ext}"),
        bbox_inches="tight"
    )
    plt.close(fig)
    print_success(f"Saved: {safe}.{ext}")

def print_header(title):
    print("\n" + "=" * 60)
    print(title)
    print("=" * 60)

def print_step(message):
    print(f"  {message}")

def print_success(message):
    print(f"  ✓ {message}")

def print_warning(message):
    print(f"  ⚠ {message}")

def print_error(message):
    print(f"  ✗ {message}")

#%%
# ============================================================
# PATH SETUP
# ============================================================
base_path = pick_folder()
if not base_path:
    sys.exit("No folder selected.")

os.chdir(base_path)

print_header("FLIM ANALYSIS PIPELINE")
print_step(f"Input folder     : {base_path}")

# ============================================================
# LOAD & CLEAN DATA
# ============================================================
print_header("LOAD & CLEAN DATA")

csv_files = sorted(glob.glob("*.csv"))
if not csv_files:
    sys.exit("No CSV files found.")

print_step(f"CSV files found: {len(csv_files)}")

dfs = []
for f in csv_files:
    df = pd.read_csv(f)
    prefix_values = df["prefix"].dropna().astype(str).unique()

    if len(prefix_values) == 1:
        prefix = prefix_values[0]
    elif len(prefix_values) == 0:
        prefix = os.path.splitext(os.path.basename(f))[0]
        print_warning(
            f"{f}: 'prefix' column is empty. "
            f"Using filename-derived prefix '{prefix}'."
        )
    else:
        raise ValueError(
            f"{f} contains multiple prefix values: {prefix_values}"
        )

    df["prefix"] = prefix
    df["source_file"] = f
    dfs.append(df)
    print_step(f"Loaded {f}: {len(df)} rows -> prefix '{prefix}'")

df_all = pd.concat(dfs, ignore_index=True)
df_all.columns = [c.strip() for c in df_all.columns]

print_success(
    f"Combined dataset: {len(df_all)} cells across "
    f"{df_all['prefix'].nunique()} datasets "
    f"({', '.join(sorted(df_all['prefix'].unique()))})"
)

# ------------------------------------------------------------
# Field of view (FOV) identifier: unique per file + position
# ------------------------------------------------------------
if FOV_COLUMN in df_all.columns and df_all[FOV_COLUMN].notna().any():
    df_all["fov_id"] = (df_all["source_file"].astype(str) + "::"
                        + df_all[FOV_COLUMN].astype(str)).where(df_all[FOV_COLUMN].notna())
    HAVE_FOV = True
    _nf = df_all.groupby("prefix")["fov_id"].nunique()
    print_success(f"FOV column '{FOV_COLUMN}' found - FOVs per dataset: "
                  + ", ".join(f"{k}: {v}" for k, v in _nf.items()))
else:
    df_all["fov_id"] = np.nan
    HAVE_FOV = False
    print_warning(f"FOV column '{FOV_COLUMN}' not found - FOV-level analyses skipped; tests use cells.")

#%%
# ============================================================
# RUN SETTINGS (INTERACTIVE)
# ============================================================
print_header("RUN SETTINGS")

def _tau_columns(tau):
    return [
        f"{t}_ch0_{tau}_{stat}"
        for t in ("t0", "t1", "t2") for stat in ("mean", "median")
    ]

tau_options = [
    tau for tau in ("ptau", "mtau")
    if all(c in df_all.columns for c in _tau_columns(tau))
]
if not tau_options:
    sys.exit(
        "Neither ptau nor mtau donor lifetime columns were found for all "
        "timepoints (expected e.g. 't0_ch0_ptau_median')."
    )

_default_tau = TAU_TYPE if TAU_TYPE in tau_options else tau_options[0]

# Conditions in canonical order first, then any unknown ones alphabetically
_present = list(df_all["prefix"].unique())
ordered_prefixes = [p for p in DATASET_ORDER if p in _present] + \
                   sorted(p for p in _present if p not in DATASET_ORDER)

settings = ask_run_settings(
    prefixes=ordered_prefixes,
    tau_options=tau_options,
    defaults=dict(
        dark=DARK_MODE,
        norm=NORMALIZATION_MODE,
        ref=NORMALIZATION_REFERENCE,
        tau=_default_tau,
    ),
)
if settings is None:
    sys.exit("Settings dialog cancelled.")

DARK_MODE = settings["dark"]
NORMALIZATION_MODE = settings["norm"]
NORMALIZATION_REFERENCE = settings["ref"]
TAU_TYPE = settings["tau"]
LINE_COLOR = "white" if DARK_MODE else "black"

apply_plot_style()

# ------------------------------------------------------------
# Optional renaming of samples
# ------------------------------------------------------------
RENAME_MAP = ask_rename_samples(ordered_prefixes)

df_all["prefix_original"] = df_all["prefix"]
if RENAME_MAP:
    df_all["prefix"] = df_all["prefix"].replace(RENAME_MAP)
    NORMALIZATION_REFERENCE = RENAME_MAP.get(NORMALIZATION_REFERENCE, NORMALIZATION_REFERENCE)

    print_success("Samples renamed:")
    for old, new in RENAME_MAP.items():
        print_step(f"   {old}  ->  {new}")

    # Two samples renamed to the same name get merged - flag it.
    _final = [RENAME_MAP.get(p, p) for p in ordered_prefixes]
    _dups = sorted({n for n in _final if _final.count(n) > 1})
    if _dups:
        print_warning(f"Several samples now share the name(s) {_dups}: they are MERGED into one group.")
else:
    print_step("No samples renamed.")

# Symbol used in axis labels
TAU_SYMBOL = "$\\tau_{\\phi}$" if TAU_TYPE == "ptau" else "$\\tau_{m}$"

print_step(f"Plot mode        : {PLOT_MODE} ({'PNG' if PLOT_MODE == 'qc' else 'SVG'})")
print_step(f"Dark mode        : {DARK_MODE}")
print_step(f"Lifetime type    : {TAU_TYPE} ({'phase' if TAU_TYPE == 'ptau' else 'modulation'})")
print_step(f"Donor threshold  : {DONOR_THRESHOLD}")
print_step(f"Baseline (t0) thr: {BASELINE_THRESHOLD}")
print_step(f"Valid E range    : {VALID_E_RANGE}")
print_step(f"ATTO detection   : acceptor intensity > {ACCEPTOR_DETECTION_THRESHOLD}")
print_step(
    f"Normalization    : {NORMALIZATION_MODE}"
    + (f" (reference: {NORMALIZATION_REFERENCE})" if NORMALIZATION_MODE != "none" else "")
)
print_step(f"Stats reference  : {NORMALIZATION_REFERENCE}")

# ------------------------------------------------------------
# Build generic "tau" columns from the chosen lifetime type.
# ------------------------------------------------------------
_n_alias = 0
for _t in ("t0", "t1", "t2"):
    for _ch in ("ch0", "ch1"):
        for _stat in ("mean", "median"):
            _src = f"{_t}_{_ch}_{TAU_TYPE}_{_stat}"
            if _src in df_all.columns:
                df_all[f"{_t}_{_ch}_tau_{_stat}"] = df_all[_src]
                _n_alias += 1
print_success(f"Using {TAU_TYPE} as 'tau' ({_n_alias} lifetime columns mapped)")

# ------------------------------------------------------------
# Keep RAW acceptor intensities (before any normalization) for ATTO
# detection. Named "raw_..." so the normalization loop below (which
# matches columns starting with t0/t1/t2) leaves them untouched.
# ------------------------------------------------------------
for _t in ("t1", "t2"):
    _c = f"{_t}_ch1_i_median"
    if _c in df_all.columns:
        df_all[f"raw_{_c}"] = df_all[_c]

#%%
# ============================================================
# NORMALIZATION (REFERENCE-BASED, PER TIMEPOINT)
# ============================================================
# The reference condition is the untreated one: its own donor lifetime
# should stay constant across timepoints, so any drift measured in it
# reflects instrument/acquisition drift and is used to rescale everything.
#   "none" - no correction
#   "pre"  - tau/intensity columns rescaled BEFORE E is computed
#   "post" - E computed from raw data, then E itself rescaled
print_header("NORMALIZATION")
print_step(f"Normalization mode: {NORMALIZATION_MODE}")

scale = {"t0": 1.0, "t1": 1.0, "t2": 1.0}
df_raw = None

if NORMALIZATION_MODE == "none":
    print_step("No normalization applied - using raw data as-is.")

else:
    ref_mask = (
        df_all["prefix"].astype(str).str.strip().str.lower()
        == NORMALIZATION_REFERENCE.strip().lower()
    )
    ref = df_all[ref_mask]

    if ref.empty:
        print_warning(
            f"No '{NORMALIZATION_REFERENCE}' dataset found - cannot compute "
            f"normalization scale factors. Falling back to no normalization."
        )
        NORMALIZATION_MODE = "none"

    else:
        ref_medians = {
            t: ref[f"{t}_ch0_tau_median"].median()
            for t in ["t0", "t1", "t2"]
        }

        scale = {
            "t0": 1.0,
            "t1": ref_medians["t1"] / ref_medians["t0"],
            "t2": ref_medians["t2"] / ref_medians["t0"],
        }

        print_step(f"Normalization reference:              '{NORMALIZATION_REFERENCE}'")
        print_step(f"Lifetime type                       : {TAU_TYPE}")
        print_step(f"Median donor lifetime per timepoint : {ref_medians}")
        print_step(f"Scale factors (relative to t0)      : {scale}")

        if NORMALIZATION_MODE == "pre":
            print_step("Rescaling tau/intensity columns BEFORE E calculation.")

            df_raw = df_all.copy(deep=True)

            for col in df_all.columns:
                for t in ["t0", "t1", "t2"]:
                    if col.startswith(t) and any(x in col for x in ["_tau_", "_i_"]):
                        df_all[col] = df_all[col] / scale[t]

            print_success("Applied normalization to tau/intensity columns.")

            print_step(f"{NORMALIZATION_REFERENCE} median tau AFTER normalization:")
            print(
                df_all[ref_mask][[
                    "t0_ch0_tau_median",
                    "t1_ch0_tau_median",
                    "t2_ch0_tau_median"
                ]].median()
            )

        elif NORMALIZATION_MODE == "post":
            print_step("Scale factors stored - E will be normalized AFTER it is calculated.")

# ============================================================
# FINALIZE OUTPUT FOLDER
# ============================================================
print_header("OUTPUT FOLDER")

_dark_suffix = "dark" if DARK_MODE else "light"
output_name = f"{OUTPUT_NAME_BASE}_{_dark_suffix}_{NORMALIZATION_MODE}"

if NORMALIZATION_MODE != "none":
    _ref_suffix = NORMALIZATION_REFERENCE.strip().replace(" ", "_")
    output_name += f"_{_ref_suffix}"

output_name += f"_{TAU_TYPE}"

output_path = os.path.join(base_path, output_name)
os.makedirs(output_path, exist_ok=True)

print_step(f"Output folder    : {output_path}")

#%%
# ============================================================
# E CALCULATION
# ============================================================
print_header("EFFICIENCY CALCULATION")

eps = 1e-6

df_all["E1_median"] = 1 - df_all["t1_ch0_tau_median"] / (df_all["t0_ch0_tau_median"] + eps)
df_all["E2_median"] = 1 - df_all["t2_ch0_tau_median"] / (df_all["t0_ch0_tau_median"] + eps)
df_all["dE_median"] = df_all["E2_median"] - df_all["E1_median"]

df_all["E1_mean"] = 1 - df_all["t1_ch0_tau_mean"] / (df_all["t0_ch0_tau_mean"] + eps)
df_all["E2_mean"] = 1 - df_all["t2_ch0_tau_mean"] / (df_all["t0_ch0_tau_mean"] + eps)
df_all["dE_mean"] = df_all["E2_mean"] - df_all["E1_mean"]

print_success(f"E1, E2, and delta E computed from {TAU_TYPE} (mean- and median-based)")

# ============================================================
# NORMALIZE E (POST-CALCULATION)
# ============================================================
e_raw_snapshot = None

if NORMALIZATION_MODE == "post":
    print_header("NORMALIZE E (POST-CALCULATION)")

    e_cols = ["E1_median", "E2_median", "dE_median", "E1_mean", "E2_mean", "dE_mean"]
    e_raw_snapshot = df_all[["prefix"] + e_cols].copy()

    for suffix in ("median", "mean"):
        e1_col, e2_col, de_col = f"E1_{suffix}", f"E2_{suffix}", f"dE_{suffix}"
        e1_raw = df_all[e1_col].copy()
        e2_raw = df_all[e2_col].copy()

        df_all[e1_col] = 1 - (1 - e1_raw) / scale["t1"]
        df_all[e2_col] = 1 - (1 - e2_raw) / scale["t2"]
        df_all[de_col] = df_all[e2_col] - df_all[e1_col]

        print_step(f"{e1_col}: median {e1_raw.median():.3f} -> {df_all[e1_col].median():.3f}")
        print_step(f"{e2_col}: median {e2_raw.median():.3f} -> {df_all[e2_col].median():.3f}")

    print_success(
        f"E values normalized using '{NORMALIZATION_REFERENCE}'-derived "
        f"per-timepoint scale factors."
    )

#%%
# ============================================================
# NORMALIZATION QUALITY CHECK
# ============================================================
print_header("NORMALIZATION QUALITY CHECK")

if NORMALIZATION_MODE == "none":
    print_step("Normalization mode is 'none' - nothing to check.")

elif NORMALIZATION_MODE == "pre" and df_raw is not None:
    cols_to_check = [
        "t1_ch1_i_mean", "t2_ch1_i_mean",
        "t1_ch1_i_median", "t2_ch1_i_median",
        "t1_ch0_tau_median", "t2_ch0_tau_median"
    ]
    cols_to_check = [
        c for c in cols_to_check
        if c in df_raw.columns and c in df_all.columns
    ]

    for col in cols_to_check:
        print_step(f"--- {col} ---")
        print("RAW:")
        print(df_raw.groupby("prefix")[col].agg(["nunique", "mean", "std"]))
        print("NORMALIZED:")
        print(df_all.groupby("prefix")[col].agg(["nunique", "mean", "std"]))

elif NORMALIZATION_MODE == "post" and e_raw_snapshot is not None:
    e_cols = ["E1_median", "E2_median", "dE_median", "E1_mean", "E2_mean", "dE_mean"]

    for col in e_cols:
        print_step(f"--- {col} ---")
        print("RAW (pre-normalization):")
        print(e_raw_snapshot.groupby("prefix")[col].agg(["nunique", "mean", "std"]))
        print("NORMALIZED:")
        print(df_all.groupby("prefix")[col].agg(["nunique", "mean", "std"]))


#%%
# ============================================================
# FILTERING
# ============================================================
print_header("QC FILTERING")

df_pre_qc = df_all.copy()   # all cells, before QC filtering (for the noise plot)
qc_pass = {
    "donor intensity t0 < threshold": df_all["t0_ch0_i_median"] >= DONOR_THRESHOLD,
    "no valid donor signal at t1":    df_all["t1_ch0_i_median"] > 0,
    "no valid donor signal at t2":    df_all["t2_ch0_i_median"] > 0,
    "donor tau t1 not determined":    df_all["t1_ch0_tau_median"] > TAU_MIN_VALID,
    "donor tau t2 not determined":    df_all["t2_ch0_tau_median"] > TAU_MIN_VALID,
    "baseline tau (t0) too low":      df_all["t0_ch0_tau_median"] > BASELINE_THRESHOLD,
    "E1 out of range":                df_all["E1_median"].between(*VALID_E_RANGE, inclusive="both"),
    "E2 out of range":                df_all["E2_median"].between(*VALID_E_RANGE, inclusive="both"),
}

if MIN_COVERAGE > 0:
    for _t in ("t1", "t2"):
        _c = f"{_t}_ch0_{TAU_TYPE}_coverage"
        if _c in df_all.columns:
            qc_pass[f"lifetime coverage {_t} < {MIN_COVERAGE}"] = df_all[_c] >= MIN_COVERAGE
        else:
            print_warning(f"{_c} not found - coverage QC skipped for {_t}")

keep = pd.Series(True, index=df_all.index)
for _cond in qc_pass.values():
    keep &= _cond

print_step(f"Cells before filtering : {len(df_all)}")
print_step(f"Cells after filtering  : {keep.sum()} ({keep.sum() / len(df_all):.1%})")
print_warning(f"Cells removed by QC    : {(~keep).sum()}")
print_step("Failures per criterion (a cell can fail several):")
for _name, _cond in qc_pass.items():
    print_step(f"   {_name:<34}: {(~_cond).sum()}")

removed = df_all[~keep].copy()
if len(removed):
    _fail = pd.DataFrame({n: ~c for n, c in qc_pass.items()}).loc[removed.index]
    removed["qc_fail_reasons"] = _fail.apply(lambda r: "; ".join(r.index[r]), axis=1)
removed.to_csv(os.path.join(output_path, "removed_cells.csv"), index=False)
print_success(f"Saved: removed_cells.csv ({len(removed)} rows, with 'qc_fail_reasons')")

df_all = df_all[keep].reset_index(drop=True)

# Assign unique IDs
df_all["cell_id"] = df_all.groupby("prefix").cumcount().astype(str)
df_all["cell_id"] = df_all["prefix"] + "_" + df_all["cell_id"]

# ------------------------------------------------------------
# ATTO detection flags (RAW acceptor intensity > threshold)
# ------------------------------------------------------------
HAVE_DETECTION = all(f"raw_{t}_ch1_i_median" in df_all.columns for t in ("t1", "t2"))
if HAVE_DETECTION:
    for _t in ("t1", "t2"):
        df_all[f"atto_pos_{_t}"] = df_all[f"raw_{_t}_ch1_i_median"] > ACCEPTOR_DETECTION_THRESHOLD
    df_all["atto_pos_any"] = df_all["atto_pos_t1"] | df_all["atto_pos_t2"]
    df_all["atto_pos_both"] = df_all["atto_pos_t1"] & df_all["atto_pos_t2"]
    for _t in ("t1", "t2"):   # log scale for the population check (floor at 1 a.u.)
        df_all[f"log10_acc_{_t}"] = np.log10(np.clip(df_all[f"raw_{_t}_ch1_i_median"], 1, None))
    print_success(
        f"ATTO flags added (raw acceptor intensity > {ACCEPTOR_DETECTION_THRESHOLD}): "
        f"{int(df_all['atto_pos_any'].sum())} / {len(df_all)} cells positive at t1 and/or t2"
    )
else:
    print_warning("Acceptor intensity columns (t1/t2_ch1_i_median) missing - detection analysis skipped.")

# ------------------------------------------------------------
# Responder flags (E above a threshold set from the reference condition)
# ------------------------------------------------------------
HAVE_RESP = False
RESP_THR = {}
RESP_BASIS = ("fixed values" if RESPONDER_FIXED_THR
              else f"{RESPONDER_PERCENTILE}th percentile of {NORMALIZATION_REFERENCE}")
_refm = df_all["prefix"] == NORMALIZATION_REFERENCE
if _refm.any():
    if _refm.sum() < ACC_MIN_REF_CELLS:
        print_warning(f"Only {_refm.sum()} reference cells: responder threshold is poorly determined.")
    for _k in ("1", "2"):
        if RESPONDER_FIXED_THR:
            _thr = float(RESPONDER_FIXED_THR[f"E{_k}"])
        else:
            _thr = float(np.nanpercentile(df_all.loc[_refm, f"E{_k}_median"], RESPONDER_PERCENTILE))
        RESP_THR[f"t{_k}"] = _thr
        df_all[f"resp_t{_k}"] = df_all[f"E{_k}_median"] > _thr
    df_all["resp_any"] = df_all["resp_t1"] | df_all["resp_t2"]
    df_all["resp_both"] = df_all["resp_t1"] & df_all["resp_t2"]
    HAVE_RESP = True
    print_success(f"Responder thresholds (E > x): t1 {RESP_THR['t1']:.3f}, t2 {RESP_THR['t2']:.3f} "
                  f"({RESP_BASIS}); {int(df_all['resp_any'].sum())} / {len(df_all)} cells "
                  f"respond at t1 and/or t2")
else:
    print_warning(f"Reference '{NORMALIZATION_REFERENCE}' not in data - responder analysis skipped.")
    
df_all.to_csv(os.path.join(output_path, "valid_cells.csv"), index=False)
print_success(f"Saved: valid_cells.csv ({len(df_all)} rows)")

#%%
# ============================================================
# SATURATION / CLIPPING CHECK
# ============================================================
# If many cells share exactly the maximum value of an intensity column,
# the DATA itself is clipped/saturated (acquisition or export), which no
# plotting setting can fix.
print_header("INTENSITY SATURATION CHECK")

for _col in ["t0_ch0_i_median", "t1_ch0_i_median", "t2_ch0_i_median",
             "raw_t1_ch1_i_median", "raw_t2_ch1_i_median"]:
    if _col not in df_all.columns:
        continue
    _mx = df_all[_col].max()
    _n_at_max = int((df_all[_col] == _mx).sum())
    msg = f"{_col:<22}: max = {_mx:.1f}, cells at max = {_n_at_max}"
    if _n_at_max >= 10:
        print_warning(msg + "  <-- possible saturation/clipping in the data")
    else:
        print_step(msg)

if HAVE_DETECTION:
    print_step("Max RAW acceptor intensity per condition:")
    print(df_all.groupby("prefix")[["raw_t1_ch1_i_median", "raw_t2_ch1_i_median"]].max().round(1))

#%%
# ============================================================
# RESHAPE TO LONG FORMAT
# ============================================================
print_header("RESHAPE TO LONG FORMAT")

def extract_timepoint(base, t):
    record = {
        "cell_id": base["cell_id"],
        "prefix": base["prefix"],
        "fov_id": base.get("fov_id", np.nan),
        "fov": base.get(FOV_COLUMN, np.nan),
        "time": t,
        "E_mean": np.nan,
        "E_median": np.nan,
        "ch0_intensity_mean": base.get(f"{t}_ch0_i_mean", np.nan),
        "ch0_intensity_median": base.get(f"{t}_ch0_i_median", np.nan),
        "ch0_tau_mean": base.get(f"{t}_ch0_tau_mean", np.nan),
        "ch0_tau_median": base.get(f"{t}_ch0_tau_median", np.nan),
        "ch1_intensity_mean": np.nan,
        "ch1_intensity_median": np.nan,
        "ch1_tau_mean": np.nan,
        "ch1_tau_median": np.nan,
    }
    if t in ("t1", "t2"):
        record["E_mean"] = base.get(f"E{t[-1]}_mean", np.nan)
        record["E_median"] = base.get(f"E{t[-1]}_median", np.nan)
        record["ch1_intensity_mean"] = base.get(f"{t}_ch1_i_mean", np.nan)
        record["ch1_intensity_median"] = base.get(f"{t}_ch1_i_median", np.nan)
        record["ch1_tau_mean"] = base.get(f"{t}_ch1_tau_mean", np.nan)
        record["ch1_tau_median"] = base.get(f"{t}_ch1_tau_median", np.nan)
    return record

records = []
for _, row in df_all.iterrows():
    base = row.to_dict()
    for t in ("t0", "t1", "t2"):
        records.append(extract_timepoint(base, t))

df_long = pd.DataFrame(records)
df_long = df_long.dropna(
    subset=[
        "E_mean", "E_median",
        "ch0_tau_mean", "ch0_tau_median",
        "ch0_intensity_mean", "ch0_intensity_median",
        "ch1_tau_mean", "ch1_tau_median",
        "ch1_intensity_mean", "ch1_intensity_median"
    ],
    how="all")
df_long.to_csv(os.path.join(output_path, "df_long.csv"), index=False)
print_success(f"Saved: df_long.csv ({len(df_long)} rows)")

#%%
# ============================================================
# TAU SUMMARY PER DATASET
# ============================================================
print_header("TAU SUMMARY BY DATASET")

tau_summary = (
    df_all.groupby("prefix")[[
        "t0_ch0_tau_mean", "t1_ch0_tau_mean", "t2_ch0_tau_mean",
        "t0_ch0_tau_median", "t1_ch0_tau_median", "t2_ch0_tau_median"
    ]]
    .agg(["mean", "median", "std", "count"])
)

tau_summary.to_csv(os.path.join(output_path, "tau_summary_by_dataset.csv"))
print_success(f"Saved: tau_summary_by_dataset.csv (lifetime type: {TAU_TYPE})")
print(tau_summary)

#%%
# ============================================================
# AXIS LABELS
# ============================================================
AXIS_LABELS = {

    # MORPHOLOGY
    "area": "Cell area [px²]",
    "perimeter": "Cell perimeter [px]",
    "circularity": "Circularity",
    "eccentricity": "Eccentricity",
    "solidity": "Solidity",
    "extent": "Extent",
    "major_axis_length": "Major axis length [px]",
    "minor_axis_length": "Minor axis length [px]",

    # FLIM
    "E_median": "Efficiency ($E$)",
    "E1_median": "$E_1$",
    "E2_median": "$E_2$",
    "dE_median": "$\\Delta E$",

    # Donor
    "ch0_tau_median": "Donor lifetime $\\tau$ [ps]",
    "ch0_intensity_median": "Donor intensity [a.u.]",
    "t0_ch0_tau_median": "Baseline donor lifetime t0 $\\tau$  [ps]",
    "t1_ch0_tau_median": "Donor lifetime t1 $\\tau$ [ps]",
    "t2_ch0_tau_median": "Donor lifetime t2 $\\tau$ [ps]",
    "t0_ch0_i_median": "Baseline donor intensity t0 [a.u.]",
    "t1_ch0_i_median": "Donor intensity t1 [a.u.]",
    "t2_ch0_i_median": "Donor intensity t2 [a.u.]",

    # Acceptor
    "ch1_tau_median": "Acceptor lifetime $\\tau$ [ps]",
    "ch1_intensity_median": "Acceptor intensity [a.u.]",
    "t0_ch1_tau_median": "Baseline acceptor lifetime $\\tau$₀ [ps]",
    "t1_ch1_tau_median": "Acceptor lifetime t1 $\\tau$ [ps]",
    "t2_ch1_tau_median": "Acceptor lifetime t2 $\\tau$ [ps]",
    "t1_ch1_i_median": "Acceptor intensity t1 [a.u.]",
    "t2_ch1_i_median": "Acceptor intensity t2 [a.u.]",
    "log10_acc_t1": "log$_{10}$ acceptor intensity t1",
    "log10_acc_t2": "log$_{10}$ acceptor intensity t2",
}

def pretty_label(name):
    label = AXIS_LABELS.get(name, name)
    return fmt_time(label.replace("$\\tau$", TAU_SYMBOL))

# Only E axes are fixed. INTENSITY LIMITS ARE DELIBERATELY NOT SET so that
# high-intensity ATTO cells are never clipped (matplotlib autoscales).
# E limits follow VALID_E_RANGE so nothing that passed QC is cut off.
AXIS_LIMITS = {
    "E1_median": VALID_E_RANGE,
    "E2_median": VALID_E_RANGE,
}
if E_AXIS_LIMITS:
    AXIS_LIMITS.update({"E1_median": E_AXIS_LIMITS, "E2_median": E_AXIS_LIMITS})

# ============================================================
# GLOBAL CATEGORICAL ORDERING (after optional renaming)
# ============================================================
DATASET_ORDER = [RENAME_MAP.get(p, p) for p in DATASET_ORDER]
for _p in sorted(df_all["prefix"].unique()):
    if _p not in DATASET_ORDER:
        DATASET_ORDER.append(_p)        # unknown / newly named conditions

present_datasets = [p for p in DATASET_ORDER if p in df_all["prefix"].unique()]

TIME_ORDER = ["t0", "t1", "t2"]

# ============================================================
# PALETTES
# ============================================================
_BASE_PALETTE = {
    "PNA ATTO":       "#1f77b4",
    "8APNA ATTO":     "#ff7f0e",
    "8TAPNA ATTO":    "#2ca02c",
    "PNAP ATTO":      "#e377c2",   # pink (was #d62728)

    "PNA Control":    "#6baed6",
    "8APNA Control":  "#f5a45d",
    "8TAPNA Control": "#74c476",
    "PNAP Control":   "#f7b6d2",   # light pink (was #ed6a6a)

    "Saline Control": "#9467bd",
}
# colours follow the sample when it is renamed
DATASET_PALETTE = {RENAME_MAP.get(k, k): v for k, v in _BASE_PALETTE.items()}
_extra = [p for p in DATASET_ORDER if p not in DATASET_PALETTE]
for _p, _c in zip(_extra, sns.color_palette("husl", max(len(_extra), 1))):
    DATASET_PALETTE[_p] = mcolors.to_hex(_c)

TIME_PALETTE = {
    "t0": "#17becf",   # cyan
    "t1": "#bcbd22",   # olive
    "t2": "#8c564b"    # brown
}   

def fmt_time(s):
    """'t1' -> '$t_1$', also inside longer labels such as 't2 vs t0'."""
    return re.sub(r"\bt([012])\b", r"$t_\1$", str(s))    
    
#     "t0": "#4c78a8",
#     "t1": "#f58518",
#     "t2": "#54a24b"
# }

GRID_STYLE = dict(
    linestyle="-",
    linewidth=0.4,
    color=LINE_COLOR,
    alpha=0.3
)

# ============================================================
# HELPERS TO PLOT FUNCTIONS
# ============================================================
def enforce_categorical_order(df):
    df = df.copy()

    df["prefix"] = pd.Categorical(
        df["prefix"],
        categories=DATASET_ORDER,
        ordered=True
    )

    if "time" in df.columns:
        df["time"] = pd.Categorical(
            df["time"],
            categories=TIME_ORDER,
            ordered=True
        )

    return df

def clean_legend(ax, title=None):
    """Removes duplicated seaborn legend entries while preserving order."""
    handles, labels = ax.get_legend_handles_labels()

    uniq = {}
    for h, l in zip(handles, labels):
        if l not in uniq:
            uniq[l] = h

    if ax.legend_:
        ax.legend_.remove()

    ax.legend(uniq.values(), [fmt_time(k) for k in uniq.keys()], title=title, **LEGEND_KWARGS)
    
def style_legend_text(legend):
    if legend is None:
        return
    for text in legend.get_texts():
        text.set_color(LINE_COLOR)
    legend.get_title().set_color(LINE_COLOR)
    legend._legend_box.align = "left"      # ragged-left title instead of centred

def add_full_grid(ax):
    ax.grid(True, which="major", **GRID_STYLE)
    ax.set_axisbelow(True)

def add_horizontal_grid(ax):
    ax.yaxis.grid(True, which="major", **GRID_STYLE)
    ax.xaxis.grid(False)
    ax.set_axisbelow(True)

def wrap_condition_labels(ax):
    """Put each word of a condition tick label on its own line."""
    ticks = ax.get_xticks()
    labels = [t.get_text() for t in ax.get_xticklabels()]
    wrapped = [l.replace(" ", "\n") for l in labels]
    ax.set_xticks(ticks)
    ax.set_xticklabels(wrapped, rotation=0, ha="center")

def holm_adjust(pvals):
    """Holm-Bonferroni adjusted p-values (NaN-safe, same order as input)."""
    p = np.asarray(pvals, dtype=float)
    adj = np.full_like(p, np.nan)
    ok = ~np.isnan(p)
    if not ok.any():
        return adj
    pv = p[ok]
    m = len(pv)
    order = np.argsort(pv)
    out = np.empty(m)
    running = 0.0
    for rank, idx in enumerate(order):
        running = max(running, (m - rank) * pv[idx])
        out[idx] = min(1.0, running)
    adj[ok] = out
    return adj

def p_to_stars(p):
    """ns: p>0.05; *: p<=0.05; **: p<=0.01; ***: p<=0.001; ****: p<=0.0001"""
    if p is None or np.isnan(p):
        return "n/a"
    if p > 0.05:
        return "ns"
    return "****" if p <= 0.0001 else "***" if p <= 0.001 else "**" if p <= 0.01 else "*"

def wilson_ci(k, n, alpha=0.05):
    """Wilson score interval for a proportion, returned in percent."""
    if n == 0:
        return (np.nan, np.nan)
    z = sps.norm.ppf(1 - alpha / 2)
    p = k / n
    denom = 1 + z**2 / n
    centre = (p + z**2 / (2 * n)) / denom
    half = z * np.sqrt(p * (1 - p) / n + z**2 / (4 * n**2)) / denom
    return (100 * max(0.0, centre - half), 100 * min(1.0, centre + half))

def cliffs_delta(a, b):
    """Cliff's delta (-1..1), computed from ranks. Positive = values of `a`
    tend to be larger than values of `b`."""
    a = np.asarray(a, float); b = np.asarray(b, float)
    n1, n2 = len(a), len(b)
    ranks = sps.rankdata(np.concatenate([a, b]))
    U = ranks[:n1].sum() - n1 * (n1 + 1) / 2
    return 2 * U / (n1 * n2) - 1

def cliffs_delta_ci(a, b):
    """Cliff's delta with a percentile-bootstrap CI (cells resampled with
    replacement, separately within each group). Returns (delta, low, high)."""
    a = np.asarray(a, float); b = np.asarray(b, float)
    rng = np.random.default_rng(BOOT_SEED)
    boots = np.empty(N_BOOT)
    for i in range(N_BOOT):
        boots[i] = cliffs_delta(rng.choice(a, len(a)), rng.choice(b, len(b)))
    lo, hi = np.percentile(boots, [100 * CI_ALPHA / 2, 100 * (1 - CI_ALPHA / 2)])
    return cliffs_delta(a, b), lo, hi

def cliffs_magnitude(d):
    d = abs(d)
    return "negligible" if d < 0.147 else "small" if d < 0.33 else "medium" if d < 0.474 else "large"

def _clusters(vals, ids):
    """Split values into one array per cluster (FOV)."""
    vals = np.asarray(vals, float)
    ids = np.asarray(ids)
    return [vals[ids == c] for c in pd.unique(ids)]

def _usable_clusters(ids):
    return ids is not None and not pd.isna(ids).any() and len(pd.unique(ids)) >= FOV_MIN_FOVS

def cliffs_delta_ci_cluster(a, fa, b, fb):
    """Cliff's delta with a bootstrap CI that resamples whole FOVs (cells stay
    together inside their FOV) - the CI then reflects between-FOV variability."""
    ga, gb = _clusters(a, fa), _clusters(b, fb)
    rng = np.random.default_rng(BOOT_SEED)
    boots = np.empty(N_BOOT)
    for i in range(N_BOOT):
        ia = rng.integers(0, len(ga), len(ga))
        ib = rng.integers(0, len(gb), len(gb))
        boots[i] = cliffs_delta(np.concatenate([ga[k] for k in ia]),
                                np.concatenate([gb[k] for k in ib]))
    lo, hi = np.percentile(boots, [100 * CI_ALPHA / 2, 100 * (1 - CI_ALPHA / 2)])
    return cliffs_delta(a, b), lo, hi

def delta_ci(a, b, fa=None, fb=None):
    """Cliff's delta + CI; resamples whole FOVs when FOV ids are available."""
    if CLUSTER_BOOT and _usable_clusters(fa) and _usable_clusters(fb):
        return cliffs_delta_ci_cluster(a, fa, b, fb)
    return cliffs_delta_ci(a, b)

STAR_BASIS = "fov" if (STAR_TEST == "fov" and HAVE_FOV) else "cell"
_between = "Mann-Whitney U on FOV medians" if STAR_BASIS == "fov" else "Mann-Whitney U on cells"
_within = ("paired t-test on FOV-median differences" if STAR_BASIS == "fov"
           else "paired Wilcoxon signed-rank on cells")
_ci_unit = "FOVs resampled" if (CLUSTER_BOOT and HAVE_FOV) else "cells resampled"
STAR_LEGEND = (f"vs. reference: {_between}; brackets: {_within}, within condition; Holm-adjusted p\n"
               "ns p > 0.05;  * p \u2264 0.05;  ** p \u2264 0.01;  *** p \u2264 0.001;  **** p \u2264 0.0001")
EFFECT_LEGEND = ("Effect size: n negligible, s small, m medium, l large; + / \u2212 = higher / lower than reference "
                 "(within a condition: later timepoint higher / lower).\n"
                 "vs. reference: Cliff's \u03b4; brackets (paired, within condition): matched-pairs rank-biserial r; "
                 "|effect| < 0.147 n, < 0.33 s, < 0.474 m, else l; "
                 f"{100 * (1 - CI_ALPHA):.0f}% bootstrap CIs ({N_BOOT} resamples, {_ci_unit}) in stats_report.txt")

MAGNITUDE_LETTER = {"negligible": "n", "small": "s", "medium": "m", "large": "l"}

def effect_label(d):
    """n / s / m / l, with a '+ ' / '\u2212 ' prefix for the direction (not for negligible)."""
    letter = MAGNITUDE_LETTER[cliffs_magnitude(d)]
    if letter == "n" or not EFFECT_SHOW_SIGN:
        return letter
    return ("+" if d > 0 else "\u2212") + " " + letter

EFFECT_CACHE = {}   # (channel, reference) -> vs-reference results; computed once
WITHIN_CACHE = {}   # channel -> within-condition (paired) results; computed once

def _fov_medians(sub_t, channel, c):
    s = sub_t[sub_t["prefix"] == c].dropna(subset=[channel, "fov_id"])
    return s.groupby("fov_id")[channel].median().to_numpy()

def compute_vs_reference(sub, channel, conditions, times, ref):
    """Each condition vs. the reference at the SAME timepoint. p-value: Mann-Whitney U
    on FOV medians (STAR_TEST="fov") or on cells; Holm-adjusted within the timepoint.
    Effect: Cliff's delta on cells with a bootstrap CI (whole FOVs resampled)."""
    key = (channel, ref)
    if key in EFFECT_CACHE:
        return EFFECT_CACHE[key]
    rows = []
    for t in times:
        sub_t = sub[sub["time"] == t]
        rcell = sub_t[sub_t["prefix"] == ref].dropna(subset=[channel])
        ref_vals, ref_fov = rcell[channel].to_numpy(), rcell["fov_id"].to_numpy()
        if len(ref_vals) < 3:
            continue
        ref_fm = _fov_medians(sub_t, channel, ref)
        block_ = []
        for c in conditions:
            if c == ref:
                continue
            ccell = sub_t[sub_t["prefix"] == c].dropna(subset=[channel])
            v, fv = ccell[channel].to_numpy(), ccell["fov_id"].to_numpy()
            if len(v) < 3:
                continue
            _, p_cell = sps.mannwhitneyu(v, ref_vals, alternative="two-sided")
            fm = _fov_medians(sub_t, channel, c)
            if STAR_BASIS == "fov" and len(fm) >= FOV_MIN_FOVS and len(ref_fm) >= FOV_MIN_FOVS:
                _, pv = sps.mannwhitneyu(fm, ref_fm, alternative="two-sided")
                basis = "fov"
            else:
                pv, basis = p_cell, "cell"
            d, lo, hi = delta_ci(v, ref_vals, fv, ref_fov)
            block_.append(dict(metric=channel, time=t, group=c, reference=ref,
                               n_group=len(v), n_ref=len(ref_vals),
                               n_fov_group=len(fm), n_fov_ref=len(ref_fm),
                               p_basis=basis, p_raw=pv, p_cell=p_cell,
                               cliffs_delta=d, ci_low=lo, ci_high=hi,
                               magnitude=cliffs_magnitude(d), label=effect_label(d),
                               _ymax=float(np.max(v))))
        adj = holm_adjust([r["p_raw"] for r in block_])
        for r, pa in zip(block_, adj):
            r["p_holm"] = pa
            r["stars"] = p_to_stars(pa)
        rows.extend(block_)
    EFFECT_CACHE[key] = rows
    return rows

def rank_biserial(d):
    """Matched-pairs rank-biserial correlation of paired differences d
    (-1..1; positive = later timepoint tends to be higher)."""
    d = np.asarray(d, float)
    d = d[d != 0]
    if len(d) == 0:
        return 0.0
    r = sps.rankdata(np.abs(d))
    pos, neg = r[d > 0].sum(), r[d < 0].sum()
    return (pos - neg) / (pos + neg)

def rank_biserial_ci(d, ids=None):
    """Rank-biserial r with a percentile-bootstrap CI: whole FOVs are resampled
    when FOV ids are available, otherwise cell pairs."""
    d = np.asarray(d, float)
    rng = np.random.default_rng(BOOT_SEED)
    if CLUSTER_BOOT and _usable_clusters(ids):
        g = _clusters(d, ids)
        boots = np.array([rank_biserial(np.concatenate([g[k] for k in rng.integers(0, len(g), len(g))]))
                          for _ in range(N_BOOT)])
    else:
        boots = np.array([rank_biserial(rng.choice(d, len(d))) for _ in range(N_BOOT)])
    lo, hi = np.percentile(boots, [100 * CI_ALPHA / 2, 100 * (1 - CI_ALPHA / 2)])
    return rank_biserial(d), lo, hi

def within_pairs(times):
    """(earlier, later) pairs compared within each condition: t1 and t2 vs t0 when
    the metric has a t0 (donor lifetime / donor intensity), otherwise t2 vs t1."""
    pairs = [("t0", "t1"), ("t0", "t2")] if "t0" in times else [("t1", "t2")]
    return [(a, b) for a, b in pairs if a in times and b in times]

def compute_within(sub, channel, conditions, times):
    """Paired comparison of the SAME cells across timepoints, per condition.
    p-value: one-sample t-test on per-FOV median differences (STAR_TEST="fov"; a
    signed-rank test on ~6 FOVs cannot go below p = 0.03) or Wilcoxon signed-rank on
    cells. Holm-adjusted across conditions. Effect: matched-pairs rank-biserial r."""
    if channel in WITHIN_CACHE:
        return WITHIN_CACHE[channel]
    rows = []
    for a, b in within_pairs(times):
        block_ = []
        for c in conditions:
            sc = sub[sub["prefix"] == c]
            w = sc.pivot(index="cell_id", columns="time", values=channel)
            if a not in w.columns or b not in w.columns:
                continue
            x = w[[a, b]].dropna()
            if len(x) < 5:
                continue
            d = x[b] - x[a]
            fov_of = sc.drop_duplicates("cell_id").set_index("cell_id")["fov_id"].reindex(x.index)
            try:
                _, p_cell = sps.wilcoxon(d.to_numpy())
            except ValueError:
                p_cell = np.nan
            dfov = d.groupby(fov_of).median()
            if STAR_BASIS == "fov" and len(dfov) >= FOV_MIN_FOVS:
                _, pv = sps.ttest_1samp(dfov.to_numpy(), 0.0)
                basis = "fov"
            else:
                pv, basis = p_cell, "cell"
            r, lo, hi = rank_biserial_ci(d.to_numpy(), fov_of.to_numpy())
            block_.append(dict(metric=channel, group=c, comparison=f"{b} vs {a}",
                               earlier=a, later=b, n=len(x), n_fov=len(dfov),
                               median_diff=float(np.median(d)), p_basis=basis,
                               p_raw=pv, p_cell=p_cell, effect=r, ci_low=lo, ci_high=hi,
                               magnitude=cliffs_magnitude(r), label=effect_label(r)))
        adj = holm_adjust([r["p_raw"] for r in block_])
        for r, pa in zip(block_, adj):
            r["p_holm"] = pa
            r["stars"] = p_to_stars(pa)
        rows.extend(block_)
    WITHIN_CACHE[channel] = rows
    return rows

def _annot_size(label, annotate):
    return EFFECT_LABEL_SIZE if annotate == "effect" else (6 if label in ("ns", "n/a") else 8)

def add_within_brackets(ax, sub, channel, conditions, times, annotate, has_ref_labels, rng):
    """Brackets between the boxes of one condition showing the paired
    within-condition comparison. Returns the y needed to fit them."""
    rows = compute_within(sub, channel, conditions, times)
    top = ax.get_ylim()[1]
    if not rows:
        return top
    n_t = len(times)
    slot = BOX_WIDTH / n_t
    ymax = sub.groupby(["prefix", "time"])[channel].max()
    for c in conditions:
        crow = [r for r in rows if r["group"] == c]
        if not crow:
            continue
        base = max(ymax.get((c, t), -np.inf) for t in times) + (0.14 if has_ref_labels else 0.04) * rng
        for lvl, r in enumerate(crow):
            i = conditions.index(c)
            xa = i + (times.index(r["earlier"]) - (n_t - 1) / 2) * slot
            xb = i + (times.index(r["later"]) - (n_t - 1) / 2) * slot
            y = base + lvl * 0.11 * rng
            tick = 0.015 * rng
            ax.plot([xa, xa, xb, xb], [y - tick, y, y, y - tick],
                    color=LINE_COLOR, lw=LINE_WIDTH, clip_on=False)
            label = r["stars"] if annotate == "stars" else r["label"]
            ax.text((xa + xb) / 2, y, label, ha="center", va="bottom",
                    fontsize=_annot_size(label, annotate), color=LINE_COLOR)
            top = max(top, y + 0.08 * rng)
    return top

def add_significance_stars(ax, sub, channel, conditions, times, ref, annotate="stars"):
    """annotate="stars"  -> significance stars (Holm-adjusted p)
       annotate="effect" -> n/s/m/l effect-size letters (+/- = direction)
    Above each box: condition vs. reference. Brackets: paired t-vs-t within a condition."""
    rows = []
    if ref in conditions:
        rows = compute_vs_reference(sub, channel, conditions, times, ref)
    else:
        print_warning(f"Reference '{ref}' not present for {channel}: no vs-reference labels.")
    n_t = len(times)
    slot = BOX_WIDTH / n_t
    y0, y1 = ax.get_ylim()
    rng = y1 - y0
    top = y1
    for r in rows:
        x = conditions.index(r["group"]) + (times.index(r["time"]) - (n_t - 1) / 2) * slot
        y = r["_ymax"] + 0.02 * rng
        label = r["stars"] if annotate == "stars" else r["label"]
        ax.text(x, y, label, ha="center", va="bottom",
                fontsize=_annot_size(label, annotate), color=LINE_COLOR)
        top = max(top, y + 0.10 * rng)
    top = max(top, add_within_brackets(ax, sub, channel, conditions, times,
                                       annotate, bool(rows), rng))
    ax.set_ylim(y0, top)
    if (annotate == "stars" and EMBED_STAR_LEGEND) or \
       (annotate == "effect" and EMBED_EFFECT_LEGEND):
        ax.annotate(STAR_LEGEND if annotate == "stars" else EFFECT_LEGEND,
                    xy=(0, 0), xycoords="axes fraction",
                    xytext=(0, -52), textcoords="offset points",
                    ha="left", va="top", fontsize=6, color=LINE_COLOR)

def _forest_figsize():
    """Same figure size for every forest plot (depends only on the number of conditions)."""
    n = len([p for p in DATASET_ORDER if p in set(df_all["prefix"])])
    return (3.4, max(2.2, 0.5 * n + 0.9))

def _draw_forest(d, conds, series, colors, xlabel, title, legend_title, filename):
    """d columns: group, series, est, ci_low, ci_high. Shaded band = negligible effect."""
    n_s = len(series)
    slot = 0.7 / n_s
    fig, ax = plt.subplots(figsize=_forest_figsize())
    ax.axvspan(-0.147, 0.147, color=LINE_COLOR, alpha=0.08, lw=0)
    ax.axvline(0, color=LINE_COLOR, lw=LINE_WIDTH)
    for j, s in enumerate(series):
        ds = d[d["series"] == s].set_index("group").reindex(conds)
        y = np.arange(len(conds)) + (j - (n_s - 1) / 2) * slot
        est, lo, hi = (ds[c].to_numpy(float) for c in ("est", "ci_low", "ci_high"))
        ok = ~np.isnan(est)
        ax.errorbar(est[ok], y[ok],
                    xerr=[np.clip(est - lo, 0, None)[ok], np.clip(hi - est, 0, None)[ok]],
                    fmt="o", ms=3, color=colors[s], ecolor=colors[s],
                    elinewidth=LINE_WIDTH * 1.5, capsize=1.5, label=fmt_time(s))
    ax.set_yticks(range(len(conds)))
    ax.set_yticklabels(conds)
    ax.invert_yaxis()
    ax.set_xlim(-1.05, 1.05)
    ax.set_xlabel(xlabel)
    ax.set_title(title)
    leg = ax.legend(title=legend_title, **LEGEND_KWARGS)
    style_legend_text(leg)
    ax.xaxis.grid(True, **GRID_STYLE)
    ax.set_axisbelow(True)
    sns.despine(ax=ax)
    save_figure(fig, filename)

def plot_effect_forest(channel, ref, filename=None):
    """Forest plot: Cliff's delta (+ bootstrap CI) of every condition vs. the reference."""
    rows = [r for (ch, rf), rs in EFFECT_CACHE.items() if ch == channel and rf == ref for r in rs]
    if not rows:
        return
    d = pd.DataFrame(rows).rename(columns={"time": "series", "cliffs_delta": "est"})
    conds = [c for c in DATASET_ORDER if c in set(d["group"])]
    series = [t for t in TIME_ORDER if t in set(d["series"])]
    _draw_forest(d, conds, series, TIME_PALETTE,
                 f"Cliff's $\\delta$ vs. {ref}  ({100 * (1 - CI_ALPHA):.0f}% bootstrap CI)",
                 pretty_label(channel), "Time",
                 filename or f"FIG_{channel}_effect_size_vs_reference")

def plot_effect_forest_within(channel, filename=None):
    """Forest plot of the paired within-condition effect (matched-pairs rank-biserial r)."""
    rows = WITHIN_CACHE.get(channel, [])
    if not rows:
        return
    d = pd.DataFrame(rows).rename(columns={"comparison": "series", "effect": "est"})
    conds = [c for c in DATASET_ORDER if c in set(d["group"])]
    series = list(dict.fromkeys(d["series"]))
    colors = {r["comparison"]: TIME_PALETTE[r["later"]] for r in rows}
    _draw_forest(d, conds, series, colors,
                 f"Paired effect size r  ({100 * (1 - CI_ALPHA):.0f}% bootstrap CI)",
                 pretty_label(channel), "Comparison",
                 filename or f"FIG_{channel}_effect_size_within_condition")


# ============================================================
# ============================================================
# PLOT FUNCTIONS
# ============================================================
# ============================================================

def plot_channel_over_time(channel, stats_ref=None, annotate="stars"):
    """Boxplot+strip per condition/time. With stats_ref, significance stars
    vs. that reference are added and the file gets a '_stats' suffix."""

    if channel not in df_long.columns:
        print_warning(f"Skipping {channel}, column not found.")
        return

    sub = df_long.dropna(subset=[channel])

    if sub.empty:
        return

    present_times = [t for t in TIME_ORDER if t in sub["time"].dropna().unique()]
    present_conditions = [p for p in DATASET_ORDER if p in sub["prefix"].dropna().unique()]

    if not present_conditions:
        return

    fig_width = max(MIN_CONDITION_PLOT_WIDTH, WIDTH_PER_CONDITION * len(present_conditions))
    fig, ax = plt.subplots(figsize=(fig_width, PLOT_SIZE[1]))

    sns.boxplot(
        data=sub, x="prefix", y=channel, hue="time",
        order=present_conditions, hue_order=present_times,
        palette=TIME_PALETTE, dodge=True, width=BOX_WIDTH,
        linewidth=LINE_WIDTH, showfliers=False, ax=ax
    )

    for patch in ax.patches:
        fc = patch.get_facecolor()
        patch.set_facecolor(mcolors.to_rgba(fc, 0.30))

    sns.stripplot(
        data=sub, x="prefix", y=channel, hue="time",
        order=present_conditions, hue_order=present_times,
        palette=TIME_PALETTE, dodge=True, size=STRIP_SIZE,
        alpha=STRIP_ALPHA, ax=ax, legend=False
    )

    # Superplot: FOV medians (larger, outlined) on top of the individual cells
    if SHOW_FOV_POINTS and sub["fov_id"].notna().any():
        fm = (sub.dropna(subset=["fov_id"])
              .groupby(["prefix", "time", "fov_id"])[channel].median().reset_index())
        n_t_, slot_ = len(present_times), BOX_WIDTH / len(present_times)
        jit = np.random.default_rng(0)
        for _, r_ in fm.iterrows():
            if r_["prefix"] not in present_conditions or r_["time"] not in present_times:
                continue
            x_ = (present_conditions.index(r_["prefix"])
                  + (present_times.index(r_["time"]) - (n_t_ - 1) / 2) * slot_
                  + jit.uniform(-0.05, 0.05))
            ax.scatter(x_, r_[channel], s=10, color=TIME_PALETTE[r_["time"]],
                       edgecolor=LINE_COLOR, linewidth=LINE_WIDTH, zorder=6)

    ax.set_xlabel("Condition")
    ax.set_ylabel(pretty_label(channel))

    wrap_condition_labels(ax)

    clean_legend(ax, title="Time")
    style_legend_text(ax.legend_)

    add_horizontal_grid(ax)
    sns.despine(ax=ax)

    if stats_ref is not None:
        add_significance_stars(ax, sub, channel, present_conditions,
                               present_times, stats_ref, annotate)

    suffix = "" if stats_ref is None else ("_stats" if annotate == "stars" else "_effect")
    if channel == "E_median" and E_OVERVIEW_YLIM:
        ax.set_ylim(E_OVERVIEW_YLIM)
    save_figure(fig, f"FIG_{channel}_over_time{suffix}")

# ============================================================
# SCATTER PLOTTERS
# ============================================================

def plot_scatter(data, channel_x, channel_y, facet_time=True,
                 add_regression=True, filename=None):

    if channel_x not in data.columns or channel_y not in data.columns:
        print_warning(f"Skipping {channel_x} vs {channel_y}, column(s) not found.")
        return

    sub = data.copy()
    sub = sub.replace([np.inf, -np.inf], np.nan)
    sub = enforce_categorical_order(sub)

    drop_cols = [channel_x, channel_y]
    if facet_time:
        drop_cols.append("time")

    sub = sub.dropna(subset=drop_cols)

    if sub.empty:
        return

    present_ds = [t for t in DATASET_ORDER if t in sub["prefix"].dropna().unique()]

    g = sns.FacetGrid(
        sub, col="time", hue="prefix", hue_order=present_ds,
        palette=DATASET_PALETTE,
        col_order=[t for t in TIME_ORDER if t in sub["time"].unique()],
        sharey=True, sharex=False, height=PLOT_SIZE[1], aspect=1
    )

    g.map_dataframe(sns.scatterplot, x=channel_x, y=channel_y,
                    s=POINT_SIZE, alpha=POINT_ALPHA, zorder=3)

    if add_regression:
        g.map_dataframe(sns.regplot, x=channel_x, y=channel_y, scatter=False,
                        line_kws={"lw": LINE_WIDTH, "zorder": 2})

    g.set_axis_labels(pretty_label(channel_x), pretty_label(channel_y))
    g.set_titles(col_template="{col_name}")

    for ax in g.axes.flat:
        ax.set_title(fmt_time(ax.get_title()))    

    g.add_legend(title="Condition")
    g._legend.set_bbox_to_anchor((1.02, 0.5))
    g._legend.set_frame_on(False)
    style_legend_text(g._legend)

    for ax in g.axes.flat:
        ax.spines["bottom"].set_zorder(0)
        ax.spines["left"].set_zorder(0)
        add_full_grid(ax)

    for ax in g.axes.flat:
        if channel_x in AXIS_LIMITS:
            ax.set_xlim(AXIS_LIMITS[channel_x])
        if channel_y in AXIS_LIMITS:
            ax.set_ylim(AXIS_LIMITS[channel_y])
        ax.set_box_aspect(0.8)

    save_figure(g.fig, filename or f"FIG_{channel_y}_vs_{channel_x}")


def plot_scatter_pop(data, channel_x, channel_y, filename=None, xlim=None, ylim=None):

    if channel_x not in data.columns or channel_y not in data.columns:
        print_warning(f"Skipping {channel_x} vs {channel_y}, column(s) not found.")
        return

    sub = data.copy()
    sub = sub.replace([np.inf, -np.inf], np.nan)
    sub = enforce_categorical_order(sub)
    sub = sub.dropna(subset=[channel_x, channel_y, "prefix"])

    if sub.empty:
        return

    present_ds = [t for t in DATASET_ORDER if t in sub["prefix"].dropna().unique()]

    fig, ax = plt.subplots(figsize=PLOT_SIZE)

    # single cells (background)
    sns.scatterplot(
        data=sub, x=channel_x, y=channel_y, hue="prefix",
        hue_order=present_ds, palette=DATASET_PALETTE,
        s=SCATTER_CELL_SIZE, alpha=POINT_ALPHA, linewidth=0, ax=ax, zorder=3
    )

    # FOV medians (highlighted): one dot per condition x FOV
    if SCATTER_SHOW_FOV and HAVE_FOV and sub["fov_id"].notna().any():
        fm = (sub.dropna(subset=["fov_id"])
                 .groupby(["prefix", "fov_id"], observed=True)[[channel_x, channel_y]]
                 .median().reset_index())
        for _, r in fm.iterrows():
            ax.scatter(r[channel_x], r[channel_y],
                       s=SCATTER_FOV_SIZE, marker="o",
                       color=DATASET_PALETTE[r["prefix"]],
                       edgecolor=LINE_COLOR, linewidth=LINE_WIDTH * 1.5,
                       alpha=1, zorder=5)

    # optional condition means (old behaviour)
    if SCATTER_SHOW_MEAN:
        centers = (sub.groupby("prefix", observed=True)[[channel_x, channel_y]]
                      .mean().reset_index())
        for _, row in centers.iterrows():
            ax.scatter(row[channel_x], row[channel_y],
                       s=SCATTER_FOV_SIZE * 1.5, marker="D",
                       color=DATASET_PALETTE[row["prefix"]],
                       edgecolor=LINE_COLOR, linewidth=LINE_WIDTH,
                       alpha=1, zorder=6)

    ax.set_xlabel(pretty_label(channel_x))
    ax.set_ylabel(pretty_label(channel_y))

    if channel_x in AXIS_LIMITS:
        ax.set_xlim(AXIS_LIMITS[channel_x])
    if channel_y in AXIS_LIMITS:
        ax.set_ylim(AXIS_LIMITS[channel_y])

    leg = ax.legend(title="Condition", frameon=False,
                    bbox_to_anchor=(1.02, 1), loc="upper left")
    style_legend_text(leg)

    add_full_grid(ax)
    ax.spines["bottom"].set_zorder(0)
    ax.spines["left"].set_zorder(0)
    sns.despine(ax=ax)

    save_figure(fig, filename or f"FIG_{channel_y}_vs_{channel_x}")

# ============================================================
# ACCEPTOR (ATTO) INTENSITY at t1/t2  vs  DONOR INTENSITY at t0
# ============================================================
def _acceptor_vs_donor_long(data):
    """Wide df_all -> long: one row per cell x {t1, t2} with acceptor
    intensity and the cell's donor intensity at t0."""
    x = "t0_ch0_i_median"
    ycols = {"t1": "t1_ch1_i_median", "t2": "t2_ch1_i_median"}
    needed = [x] + list(ycols.values())
    if any(c not in data.columns for c in needed):
        print_warning("Acceptor-vs-donor plots skipped: intensity column(s) missing.")
        return None

    long = data.melt(
        id_vars=["prefix", x], value_vars=list(ycols.values()),
        var_name="time", value_name="acceptor_i"
    )
    long["time"] = long["time"].map({v: k for k, v in ycols.items()})
    long = long.replace([np.inf, -np.inf], np.nan).dropna(subset=[x, "acceptor_i"])
    if ACC_INTENSITY_LOG:
        long = long[long["acceptor_i"] > 0]
    return enforce_categorical_order(long)

def _thr_line(t):
    """Detection threshold in the units that are plotted (pre mode divides intensity by scale)."""
    return ACCEPTOR_DETECTION_THRESHOLD / scale[t] if NORMALIZATION_MODE == "pre" else ACCEPTOR_DETECTION_THRESHOLD

def plot_acceptor_vs_donor_t0(data, filename="FIG_acceptor_t1_t2_vs_donor_t0"):
    """ONE panel (same size/style as the E1-vs-E2 plot): acceptor intensity at
    t1 (circles) and t2 (triangles) vs donor intensity at t0, coloured by
    condition, condition medians as outlined markers, detection threshold dashed.
    No fixed intensity axis limits."""
    long = _acceptor_vs_donor_long(data)
    if long is None or long.empty:
        return
    x = "t0_ch0_i_median"
    present_ds = [p for p in DATASET_ORDER if p in long["prefix"].dropna().unique()]
    markers = {"t1": "o", "t2": "^"}

    fig, ax = plt.subplots(figsize=PLOT_SIZE)

    sns.scatterplot(
        data=long, x=x, y="acceptor_i",
        hue="prefix", hue_order=present_ds, palette=DATASET_PALETTE,
        style="time", style_order=["t1", "t2"], markers=markers,
        s=POINT_SIZE, alpha=POINT_ALPHA, ax=ax, zorder=3, legend=False
    )

    # Condition medians per timepoint (same look as the population centres)
    med = (long.groupby(["prefix", "time"], observed=True)[[x, "acceptor_i"]]
           .median().reset_index())
    for _, r in med.iterrows():
        ax.scatter(r[x], r["acceptor_i"], s=POINT_SIZE * 3,
                   marker=markers[r["time"]], color=DATASET_PALETTE[r["prefix"]],
                   edgecolor=LINE_COLOR, linewidth=LINE_WIDTH, alpha=1, zorder=5)
        
    for _t in ("t1", "t2"):
        ax.axhline(_thr_line(_t), color=LINE_COLOR, linestyle="--",
                   linewidth=LINE_WIDTH, alpha=0.7, zorder=2)    
    

    if ACC_INTENSITY_LOG:
        ax.set_yscale("log")
    # (do NOT call ax.relim() here - it ignores scatter collections)
    ax.autoscale(enable=True, axis="both")
    ax.margins(x=0.03, y=0.05)

    ax.set_xlabel("Donor intensity at t0 [a.u.]")
    ax.set_ylabel("Acceptor intensity at t1 / t2 [a.u.]")

    # Two titled legends, styled like the E1-vs-E2 plot: Condition, then Time
    from matplotlib.lines import Line2D
    def _handle(marker, color, label):
        # same artist seaborn draws in the legend of the E1-vs-E2 plot
        return Line2D([], [], linestyle="", marker=marker, markersize=np.sqrt(POINT_SIZE),
                      markerfacecolor=color, markeredgewidth=0, color=color,
                      alpha=POINT_ALPHA, label=label)
    cond_handles = [_handle("o", DATASET_PALETTE[p], p) for p in present_ds]
    time_handles = [_handle(markers[t], LINE_COLOR, fmt_time(t)) for t in ("t1", "t2")]
    leg_kw = dict(frameon=False, loc="upper left")
    leg1 = ax.legend(handles=cond_handles, title="Condition",
                     bbox_to_anchor=(1.02, 1), **leg_kw)
    ax.add_artist(leg1)
    leg1.set_clip_on(False)   # add_artist() clips to the axes; the legend sits outside
    fig.canvas.draw()
    y_below = leg1.get_window_extent().transformed(ax.transAxes.inverted()).y0 - 0.04
    leg2 = ax.legend(handles=time_handles, title="Time",
                     bbox_to_anchor=(1.02, y_below), **leg_kw)
    style_legend_text(leg1)
    style_legend_text(leg2)

    add_full_grid(ax)
    ax.spines["bottom"].set_zorder(0)
    ax.spines["left"].set_zorder(0)
    sns.despine(ax=ax)
    save_figure(fig, filename)


def plot_acceptor_vs_donor_t0_by_condition(data, filename="FIG_acceptor_t1_t2_vs_donor_t0_by_condition"):
    """Small multiples: one panel per condition, t1 vs t2 coloured by time,
    shared axes so conditions are directly comparable (and unclipped)."""
    long = _acceptor_vs_donor_long(data)
    if long is None or long.empty:
        return
    x = "t0_ch0_i_median"
    present_ds = [p for p in DATASET_ORDER if p in long["prefix"].dropna().unique()]

    g = sns.FacetGrid(
        long, col="prefix", col_order=present_ds,
        col_wrap=min(4, len(present_ds)),
        hue="time", hue_order=["t1", "t2"], palette=TIME_PALETTE,
        sharex=True, sharey=True, height=2.2, aspect=1
    )
    g.map_dataframe(sns.scatterplot, x=x, y="acceptor_i",
                    s=POINT_SIZE, alpha=POINT_ALPHA, linewidth=0)
    g.set_titles("{col_name}")
    g.set_axis_labels("Donor intensity t0 [a.u.]", "Acceptor intensity [a.u.]")
    g.add_legend(title="Time")
    style_legend_text(g._legend)
    
    for txt in g._legend.get_texts():
        txt.set_text(fmt_time(txt.get_text()))

    for ax in g.axes.flat:
        if ACC_INTENSITY_LOG:
            ax.set_yscale("log")
        for _t in ("t1", "t2"):
            ax.axhline(_thr_line(_t), color=LINE_COLOR, linestyle="--",
                       linewidth=LINE_WIDTH, alpha=0.7, zorder=2)    
        add_full_grid(ax)

    save_figure(g.fig, filename)


def plot_detection_rates(summary, filename="FIG_ATTO_detection_rate", ylabel=None):
    """Grouped bars: % of cells with acceptor intensity above threshold at
    t1 and t2 per condition, with Wilson 95% CIs."""
    conds = [p for p in DATASET_ORDER if p in summary.index]
    if not conds:
        return
    fig_width = max(MIN_CONDITION_PLOT_WIDTH, WIDTH_PER_CONDITION * len(conds))
    fig, ax = plt.subplots(figsize=(fig_width, PLOT_SIZE[1]))

    w = 0.38
    xs = np.arange(len(conds))
    for k, t in enumerate(("t1", "t2")):
        pos = xs + (k - 0.5) * w
        pct = summary.loc[conds, f"pct_pos_{t}"].to_numpy()
        lo = summary.loc[conds, f"ci_low_{t}"].to_numpy()
        hi = summary.loc[conds, f"ci_high_{t}"].to_numpy()
        ax.bar(pos, pct, width=w, color=TIME_PALETTE[t], alpha=0.6,
               edgecolor=LINE_COLOR, linewidth=LINE_WIDTH, label=fmt_time(t))
        ax.errorbar(pos, pct, yerr=[np.clip(pct - lo, 0, None), np.clip(hi - pct, 0, None)], fmt="none",
                    ecolor=LINE_COLOR, elinewidth=LINE_WIDTH, capsize=2)

    ax.set_xticks(xs)
    ax.set_xticklabels(conds)
    wrap_condition_labels(ax)
    ax.set_ylim(0, 105)
    ax.set_xlabel("Condition")
    ax.set_ylabel(ylabel or f"Cells with acceptor intensity\n> {ACCEPTOR_DETECTION_THRESHOLD} [%]")
    leg = ax.legend(title="Time", **LEGEND_KWARGS)
    style_legend_text(leg)

    add_horizontal_grid(ax)
    sns.despine(ax=ax)
    save_figure(fig, filename)

def plot_noise_vs_intensity(df_pre, ref, n_bins=8, tol=1.25, min_cells=25):
    """Noise-based donor threshold. In the reference condition, E should be ~0,
    so the spread of E at a given intensity is measurement noise. The x-axis is
    the limiting donor intensity, min(t0, tk). Returns {timepoint: suggested threshold}."""
    d = df_pre[df_pre["prefix"] == ref]
    if len(d) < min_cells:
        print_warning(f"Only {len(d)} reference cells: noise plot skipped.")
        return {}

    fig, axes = plt.subplots(2, 2, figsize=(6.5, 5), sharex="col")
    suggestions = {}

    for j, k in enumerate(("1", "2")):
        x = np.minimum(d["t0_ch0_i_median"], d[f"t{k}_ch0_i_median"]).to_numpy(float)
        y = d[f"E{k}_median"].to_numpy(float)
        ok = np.isfinite(x) & np.isfinite(y) & (x > 0) & (y < 0.99)   # drop NaN, zeros, E~1 artefacts
        x, y = x[ok], y[ok]

        edges = np.unique(np.quantile(x, np.linspace(0, 1, n_bins + 1)))
        idx = np.clip(np.digitize(x, edges[1:-1]), 0, len(edges) - 2)
        xc, med, sd = [], [], []
        for b in range(len(edges) - 1):
            yb = y[idx == b]
            if len(yb) < 5:
                continue
            xc.append(np.median(x[idx == b]))
            med.append(np.median(yb))
            sd.append(1.4826 * np.median(np.abs(yb - np.median(yb))))   # robust SD (MAD)
        xc, med, sd = map(np.array, (xc, med, sd))

        # plateau = median SD of the upper half of the bins; threshold = lowest bin
        # from which all higher bins stay within `tol` x plateau
        plateau = np.median(sd[len(sd) // 2:])
        thr = None
        for i in range(len(sd)):
            if np.all(sd[i:] <= tol * plateau):
                thr = float(edges[i])
                break
        suggestions[f"t{k}"] = thr

        ax = axes[0, j]
        ax.scatter(x, y, s=POINT_SIZE, alpha=POINT_ALPHA, color=DATASET_PALETTE.get(ref, "gray"))
        ax.errorbar(xc, med, yerr=sd, fmt="o-", ms=3, color=LINE_COLOR, lw=LINE_WIDTH, capsize=2)
        ax.axhline(0, color=LINE_COLOR, lw=LINE_WIDTH, ls=":")
        ax.set_title(f"$E_{k}$ in {ref}")
        ax.set_ylabel(f"$E_{k}$")
        add_full_grid(ax); sns.despine(ax=ax)

        ax = axes[1, j]
        ax.plot(xc, sd, "o-", ms=3, color=LINE_COLOR, lw=LINE_WIDTH)
        ax.axhline(tol * plateau, color=LINE_COLOR, ls="--", lw=LINE_WIDTH, alpha=0.7)
        if thr is not None:
            ax.axvline(thr, color="#d62728", lw=LINE_WIDTH * 1.5)
            ax.text(thr, ax.get_ylim()[1], f" {thr:.0f}", color="#d62728", va="top", fontsize=7)
        ax.set_xscale("log")
        ax.set_xlabel("Limiting donor intensity min($t_0$, $t_%s$) [a.u.]" % k)
        ax.set_ylabel("Robust SD of E")
        add_full_grid(ax); sns.despine(ax=ax)

    fig.tight_layout()
    save_figure(fig, "FIG_noise_vs_donor_intensity")
    for t, v in suggestions.items():
        print_step(f"Suggested donor threshold from {t}: {v if v is not None else 'no plateau found'}")
    return suggestions

def robust_sd(v):
    v = np.asarray(v, float); v = v[np.isfinite(v)]
    return 1.4826 * np.median(np.abs(v - np.median(v)))

def suggest_baseline_tau(df_pre, k=THR_K):
    """Lower bound for the t0 donor lifetime: median - k x robust SD, using cells that
    already pass the t0 donor-intensity threshold. t0 is donor-only, so every condition
    should have the same lifetime; per-condition medians are printed to check that."""
    d = df_pre.replace([np.inf, -np.inf], np.nan)
    d = d[(d["t0_ch0_i_median"] >= DONOR_THRESHOLD) & (d["t0_ch0_tau_median"] > 0)]
    tau = d["t0_ch0_tau_median"].dropna()
    if len(tau) < 20:
        print_warning("Too few cells for the baseline-lifetime estimate.")
        return {}
    thr = float(tau.median() - k * robust_sd(tau))

    fig, ax = plt.subplots(figsize=PLOT_SIZE)
    for p in [p for p in DATASET_ORDER if p in set(d["prefix"])]:
        ax.hist(d.loc[d["prefix"] == p, "t0_ch0_tau_median"].dropna(), bins=40, density=True,
                histtype="step", lw=LINE_WIDTH * 2, color=DATASET_PALETTE.get(p, "gray"), label=p)
    ax.axvline(thr, color="#d62728", lw=LINE_WIDTH * 1.5)
    ax.axvline(BASELINE_THRESHOLD, color=LINE_COLOR, ls="--", lw=LINE_WIDTH)
    ax.text(thr, ax.get_ylim()[1], f" {thr:.0f}", color="#d62728", va="top", fontsize=7)
    ax.set_xlabel(pretty_label("t0_ch0_tau_median")); ax.set_ylabel("Density")
    style_legend_text(ax.legend(title="Condition", **LEGEND_KWARGS))
    add_horizontal_grid(ax); sns.despine(ax=ax)
    save_figure(fig, "FIG_threshold_baseline_tau")

    print_step(f"Baseline tau t0: median {tau.median():.0f}, robust SD {robust_sd(tau):.0f} -> "
               f"suggested threshold {thr:.0f} (current: {BASELINE_THRESHOLD})")
    print_step("Median t0 tau per condition (should be similar):")
    print(d.groupby("prefix")["t0_ch0_tau_median"].median().round(0).to_string())
    return {"baseline_tau": thr}

def suggest_acceptor_threshold(df_pre, ref, q=ACC_PERCENTILE):
    """Positive/negative acceptor threshold from the REFERENCE condition only.
    The reference is assumed to be the acceptor-negative population, whatever its name
    (e.g. saline in a control dataset, or the PNA ATTO sample in a labelled one), so
    its raw acceptor intensity is the background distribution. Threshold = q-th
    percentile of it, i.e. a false-positive rate of ~(100-q)% by construction.
    All other conditions are drawn for comparison. Zeros are kept: they are
    legitimate 'no acceptor signal' values."""
    cols = {t: f"raw_{t}_ch1_i_median" for t in ("t1", "t2")}
    if any(c not in df_pre.columns for c in cols.values()):
        print_warning("Acceptor columns missing - acceptor threshold skipped.")
        return {}

    # same cell selection as the analysis: a measurable donor at t0
    d = df_pre[df_pre["t0_ch0_i_median"] >= DONOR_THRESHOLD]
    neg = d[d["prefix"] == ref]
    pos = d[d["prefix"] != ref]
    if neg.empty:
        print_warning(f"Reference '{ref}' has no cells passing the donor threshold - "
                      f"acceptor threshold skipped.")
        return {}
    if len(neg) < ACC_MIN_REF_CELLS:
        print_warning(f"Only {len(neg)} reference cells: the {q}th percentile is poorly "
                      f"determined (want >= {ACC_MIN_REF_CELLS}).")
    print_step(f"Background: {len(neg)} cells from reference '{ref}'; "
               f"other conditions shown for comparison: {len(pos)} cells")

    def ecdf(v):
        v = np.sort(np.clip(v, 1, None))        # zeros drawn at 1 on the log axis
        return v, np.arange(1, len(v) + 1) / len(v)

    def clean(s):
        return s.replace([np.inf, -np.inf], np.nan).dropna().to_numpy(float)

    sug, rows = {}, []
    fig, axes = plt.subplots(1, 2, figsize=(6.5, 2.8), sharey=True)
    for ax, t in zip(axes, ("t1", "t2")):
        c = cols[t]
        nv = clean(neg[c])
        if len(nv) == 0:
            print_warning(f"No reference values at {t} - acceptor threshold skipped.")
            plt.close(fig)
            return {}
        thr = float(np.percentile(nv, q))
        sug[t] = thr

        x, y = ecdf(nv)
        ax.step(x, y, color=DATASET_PALETTE.get(ref, "gray"), lw=LINE_WIDTH * 3,
                label=f"{ref} (background)")
        for p in [p for p in DATASET_ORDER if p in set(pos["prefix"])]:
            pv = clean(pos.loc[pos["prefix"] == p, c])
            if len(pv):
                x, y = ecdf(pv)
                ax.step(x, y, color=DATASET_PALETTE.get(p, "k"), lw=LINE_WIDTH * 2, label=p)
            rows.append(dict(timepoint=t, group=p, n=len(pv),
                             pct_above_suggested=100 * np.mean(pv > thr) if len(pv) else np.nan,
                             pct_above_current=100 * np.mean(pv > ACCEPTOR_DETECTION_THRESHOLD) if len(pv) else np.nan))
        rows.append(dict(timepoint=t, group=f"{ref} (reference, false positives)", n=len(nv),
                         pct_above_suggested=100 * np.mean(nv > thr),
                         pct_above_current=100 * np.mean(nv > ACCEPTOR_DETECTION_THRESHOLD)))
        ax.axvline(thr, color="#d62728", lw=LINE_WIDTH * 1.5)
        ax.axvline(ACCEPTOR_DETECTION_THRESHOLD, color=LINE_COLOR, ls="--", lw=LINE_WIDTH)
        ax.set_xscale("log"); ax.set_title(t)
        ax.set_xlabel("Raw acceptor intensity [a.u.]")
        add_full_grid(ax); sns.despine(ax=ax)
    axes[0].set_ylabel("Cumulative fraction of cells")
    style_legend_text(axes[1].legend(**LEGEND_KWARGS))
    fig.tight_layout()
    save_figure(fig, "FIG_threshold_acceptor")

    res = pd.DataFrame(rows).round(1)
    res.to_csv(os.path.join(output_path, "acceptor_threshold_check.csv"), index=False)
    print(res.to_string(index=False))
    sug["acceptor"] = max(sug["t1"], sug["t2"])
    print_step(f"Suggested acceptor threshold: t1 {sug['t1']:.1f}, t2 {sug['t2']:.1f} -> "
               f"use the larger, {sug['acceptor']:.1f} (current: {ACCEPTOR_DETECTION_THRESHOLD})")
    return sug

print_header("DATA-DRIVEN THRESHOLD ESTIMATES")
print_step(f"Noise reference for the donor threshold: {NORMALIZATION_REFERENCE}")
thr_donor = plot_noise_vs_intensity(df_pre_qc, NORMALIZATION_REFERENCE)
thr_base = suggest_baseline_tau(df_pre_qc)
thr_acc = suggest_acceptor_threshold(df_pre_qc, NORMALIZATION_REFERENCE)

_d = [v for v in (thr_donor or {}).values() if v is not None]
threshold_estimates = {
    "donor_intensity_t0": max(_d) if _d else None,
    "baseline_tau": thr_base.get("baseline_tau"),
    "acceptor_detection": thr_acc.get("acceptor"),
    "reference": NORMALIZATION_REFERENCE,
}
pd.Series(threshold_estimates).to_csv(os.path.join(output_path, "threshold_estimates.csv"), header=["value"])
print_step(f"Estimates: {threshold_estimates}")


#%%
# ============================================================
# MAIN DISTRIBUTION PLOTS
# ============================================================
print_header("DISTRIBUTION PLOTS OVER CONDITION / TIME")

metrics = [
    "E_median",
    "ch0_tau_median",
    "ch1_tau_median",
    "ch0_intensity_median",
    "ch1_intensity_median",
]

for col in metrics:
    plot_channel_over_time(col)                                                        # clean
    plot_channel_over_time(col, stats_ref=NORMALIZATION_REFERENCE, annotate="stars")   # stars
    plot_channel_over_time(col, stats_ref=NORMALIZATION_REFERENCE, annotate="effect")  # n/s/m/l
    plot_effect_forest(col, NORMALIZATION_REFERENCE)    # each condition vs. reference
    plot_effect_forest_within(col)                      # t vs t within each condition

_rows = [{k: v for k, v in r.items() if not k.startswith("_")}
         for rs in EFFECT_CACHE.values() for r in rs]
if _rows:
    pd.DataFrame(_rows).to_csv(
        os.path.join(output_path, "boxplot_significance_tests.csv"), index=False)
    print_success("Saved: boxplot_significance_tests.csv (vs. reference: p, stars, Cliff's delta + CI)")
_wrows = [dict(r) for rs in WITHIN_CACHE.values() for r in rs]
if _wrows:
    pd.DataFrame(_wrows).to_csv(
        os.path.join(output_path, "within_condition_tests.csv"), index=False)
    print_success("Saved: within_condition_tests.csv (paired: p, stars, rank-biserial r + CI)")

# ============================================================
# FLIM MECHANISTIC RELATIONSHIPS
# ============================================================
print_header("FLIM MECHANISTIC RELATIONSHIPS")

long_metrics = [
    ("ch0_tau_median", "E_median"),               # core FLIM relationship
    ("ch0_tau_median", "ch1_intensity_median"),   # donor lifetime vs acceptor intensity
    ("ch1_intensity_median", "E_median"),         # sensitization readout
    ("ch0_intensity_median", "ch0_tau_median"),   # controls / artifacts
]

for x, y in long_metrics:
    plot_scatter(data=df_long, channel_x=x, channel_y=y,
                 facet_time=True, add_regression=True)

# Acceptor (ATTO) vs donor: replaces the old per-timepoint facet
print_header("ACCEPTOR (ATTO) vs DONOR INTENSITY")
plot_acceptor_vs_donor_t0(df_all)
plot_acceptor_vs_donor_t0_by_condition(df_all)

# ============================================================
# TEMPORAL / POPULATION-LEVEL RELATIONSHIPS
# ============================================================
print_header("TEMPORAL / POPULATION-LEVEL RELATIONSHIPS")

population_metrics = [
    ("E1_median", "E2_median"),
    ("dE_median", "t2_ch0_tau_median"),
    ("dE_median", "t2_ch1_i_median"),
    ("E1_median", "dE_median"),
]

for x, y in population_metrics:
    plot_scatter_pop(data=df_all, channel_x=x, channel_y=y)

#%%
# ============================================================
# MORE PLOT FUNCTIONS
# ============================================================
def plot_correlation_matrix(data, features, filename="correlation_matrix"):

    sub = data.copy()
    features = [f for f in features if f in sub.columns]

    if len(features) < 2:
        return

    corr = sub[features].corr(numeric_only=True)
    corr.index = [pretty_label(c) for c in corr.index]
    corr.columns = [pretty_label(c) for c in corr.columns]

    fig, ax = plt.subplots(figsize=(6, 5))

    sns.heatmap(corr, cmap="vlag", center=0, square=True, linewidths=0,
                cbar_kws={"label": "Pearson r"}, vmin=-1, vmax=1, ax=ax)

    save_figure(fig, filename)

def plot_correlation_by_dataset(data, features):
    for prefix, sub in data.groupby("prefix"):
        if len(sub) < 5:
            continue
        plot_correlation_matrix(sub, features, filename=f"corr_{prefix}")

def plot_histogram(data, column, bins=40):

    if column not in data.columns:
        return

    sub = data.dropna(subset=[column])
    if sub.empty:
        return

    fig, ax = plt.subplots(figsize=PLOT_SIZE)
    sns.histplot(data=sub, x=column, bins=bins, kde=True, ax=ax)

    ax.set_xlabel(pretty_label(column))
    ax.set_ylabel("Count")

    add_horizontal_grid(ax)
    sns.despine(ax=ax)

    save_figure(fig, f"hist_{column}")


#%%
# ============================================================
# MORE PLOTS
# ============================================================
print_header("CORRELATION MATRICES")

corr_features = [
    "E1_median", "E2_median",
    "t0_ch0_tau_median", "t1_ch0_tau_median", "t2_ch0_tau_median",
    "t1_ch0_i_median", "t2_ch0_i_median",
    "t1_ch1_i_median", "t2_ch1_i_median",
    "area", "eccentricity", "solidity", "circularity",
]

plot_correlation_matrix(data=df_all, features=corr_features, filename="corr_all_datasets")
plot_correlation_by_dataset(data=df_all, features=corr_features)

print_header("HISTOGRAMS")

for metric in ["area"]:
    plot_histogram(data=df_all, column=metric, bins=30)


#%%
# ============================================================
# ============================================================
# STATISTICS
# ============================================================
# ============================================================
# Notes on the approach
#  - Non-parametric tests (Kruskal-Wallis, Mann-Whitney U, Wilcoxon) are used
#    because per-cell E distributions are rarely normal.
#  - p-values are Holm-corrected (controls family-wise error; never less
#    powerful than Bonferroni).
#  - This function works on CELLS (descriptive; p-values are optimistic because
#    cells within a FOV are not independent). The FOV-level tests further below
#    (run_fov_statistics, run_mixed_models) treat the FOV as the unit.

def run_e_statistics(df, ref):
    """E1 / E2 / dE (median-based): descriptives, omnibus, pairwise, paired."""
    metrics = ["E1_median", "E2_median", "dE_median"]
    present = [p for p in DATASET_ORDER if p in set(df["prefix"])]
    desc_rows, omni_rows, pair_rows = [], [], []

    for col in metrics:
        samples, fovs = {}, {}
        for p in present:
            s_ = (df.loc[df["prefix"] == p, [col, "fov_id"]]
                  .replace([np.inf, -np.inf], np.nan).dropna(subset=[col]))
            if len(s_) > 0:
                samples[p] = s_[col].to_numpy()
                fovs[p] = s_["fov_id"].to_numpy()

        # --- descriptives ---
        for p, v in samples.items():
            n = len(v)
            sd = v.std(ddof=1) if n > 1 else np.nan
            sem = sd / np.sqrt(n) if n > 1 else np.nan
            tcrit = sps.t.ppf(0.975, n - 1) if n > 1 else np.nan
            desc_rows.append(dict(
                metric=col, group=p, n=n, mean=v.mean(), median=np.median(v),
                sd=sd, sem=sem,
                ci95_low=v.mean() - tcrit * sem, ci95_high=v.mean() + tcrit * sem,
                q1=np.percentile(v, 25), q3=np.percentile(v, 75)
            ))

        testable = {p: v for p, v in samples.items() if len(v) >= 3}

        # --- omnibus ---
        if len(testable) >= 2:
            H, pH = sps.kruskal(*testable.values())
            N = sum(len(v) for v in testable.values())
            k = len(testable)
            omni_rows.append(dict(
                metric=col, test="Kruskal-Wallis", n_groups=k, n_cells=N,
                statistic=H, p_value=pH,
                effect_size_eta2_H=(H - k + 1) / (N - k) if N > k else np.nan
            ))

        # --- pairwise (reference always placed in group_b when involved) ---
        start = len(pair_rows)
        for a, b in itertools.combinations(list(testable), 2):
            if a == ref:
                a, b = b, a
            va, vb = testable[a], testable[b]
            U, p = sps.mannwhitneyu(va, vb, alternative="two-sided")
            if (b == ref) or CI_ALL_PAIRS:
                d, d_lo, d_hi = delta_ci(va, vb, fovs.get(a), fovs.get(b))
            else:
                d, d_lo, d_hi = cliffs_delta(va, vb), np.nan, np.nan
            pair_rows.append(dict(
                metric=col, group_a=a, group_b=b, n_a=len(va), n_b=len(vb),
                median_a=np.median(va), median_b=np.median(vb),
                median_diff_a_minus_b=np.median(va) - np.median(vb),
                cliffs_delta=d, cliffs_ci_low=d_lo, cliffs_ci_high=d_hi,
                cliffs_magnitude=cliffs_magnitude(d),
                U=U, p_raw=p, involves_reference=(b == ref)
            ))
        block = pair_rows[start:]
        if block:
            adj_all = holm_adjust([r["p_raw"] for r in block])
            ref_idx = [i for i, r in enumerate(block) if r["involves_reference"]]
            adj_ref = holm_adjust([block[i]["p_raw"] for i in ref_idx])
            for i, r in enumerate(block):
                r["p_holm_all_pairs"] = adj_all[i]
                r["p_holm_vs_reference"] = np.nan
            for j, i in enumerate(ref_idx):
                block[i]["p_holm_vs_reference"] = adj_ref[j]

    # --- within-group E1 -> E2 change (paired, per cell) ---
    paired_rows = []
    for p in present:
        sub = (df.loc[df["prefix"] == p, ["E1_median", "E2_median"]]
               .replace([np.inf, -np.inf], np.nan).dropna())
        if len(sub) < 5:
            continue
        d = sub["E2_median"] - sub["E1_median"]
        try:
            W, pw = sps.wilcoxon(d)
        except ValueError:
            W, pw = np.nan, np.nan
        paired_rows.append(dict(
            group=p, n=len(sub), median_E1=sub["E1_median"].median(),
            median_E2=sub["E2_median"].median(), median_dE=d.median(),
            W=W, p_raw=pw
        ))
    paired = pd.DataFrame(paired_rows)
    if not paired.empty:
        paired["p_holm"] = holm_adjust(paired["p_raw"].to_numpy())

    return dict(
        desc=pd.DataFrame(desc_rows), omnibus=pd.DataFrame(omni_rows),
        pairwise=pd.DataFrame(pair_rows), paired=paired
    )


def run_detection_analysis(df, thr, ref):
    """ATTO detection (acceptor intensity > thr): counts, %, Wilson CI,
    Fisher's exact vs reference."""
    present = [p for p in DATASET_ORDER if p in set(df["prefix"])
               and df.loc[df["prefix"] == p, "raw_t1_ch1_i_median"].notna().any()]
    rows = []
    for p in present:
        sub = df[df["prefix"] == p]
        n = len(sub)
        row = dict(group=p, n_cells=n)
        for t in ("t1", "t2", "any", "both"):
            k = int(sub[f"atto_pos_{t}"].sum())
            lo, hi = wilson_ci(k, n)
            row.update({f"n_pos_{t}": k,
                        f"pct_pos_{t}": 100 * k / n if n else np.nan,
                        f"ci_low_{t}": lo, f"ci_high_{t}": hi})
        for t in ("t1", "t2"):
            row[f"median_raw_acc_i_{t}"] = sub[f"raw_{t}_ch1_i_median"].median()
        rows.append(row)
    summary = pd.DataFrame(rows).set_index("group", drop=False)

    test_rows = []
    if ref in summary.index:
        for t in ("t1", "t2", "any"):
            block = []
            k_ref = int(summary.loc[ref, f"n_pos_{t}"])
            n_ref = int(summary.loc[ref, "n_cells"])
            for p in present:
                if p == ref:
                    continue
                k = int(summary.loc[p, f"n_pos_{t}"])
                n = int(summary.loc[p, "n_cells"])
                odds, pf = sps.fisher_exact([[k, n - k], [k_ref, n_ref - k_ref]])
                block.append(dict(
                    timepoint=t, group=p, reference=ref,
                    pos_group=k, n_group=n, pos_ref=k_ref, n_ref=n_ref,
                    pct_group=100 * k / n if n else np.nan,
                    pct_ref=100 * k_ref / n_ref if n_ref else np.nan,
                    odds_ratio=odds, p_raw=pf
                ))
            adj = holm_adjust([r["p_raw"] for r in block])
            for r, a in zip(block, adj):
                r["p_holm"] = a
            test_rows.extend(block)
    return summary, pd.DataFrame(test_rows)


def analyse_populations(df, feature_sets):
    """Per condition and feature set: fit 1- and 2-component Gaussian mixtures,
    choose by BIC, tag cells (pop_<set>, pop_<set>_p_high) and summarise each
    population. Returns (summary DataFrame, fits for plotting)."""
    rows, fits = [], {}
    groups = [p for p in DATASET_ORDER if p in set(df["prefix"])]
    for fs, feats in feature_sets.items():
        if any(f not in df.columns for f in feats):
            print_warning(f"Population check '{fs}' skipped: missing column(s) {feats}")
            continue
        lab, pcol = f"pop_{fs}", f"pop_{fs}_p_high"
        df[lab] = "single"
        df[pcol] = np.nan
        for g in groups:
            X = df.loc[df["prefix"] == g, feats].replace([np.inf, -np.inf], np.nan).dropna()
            n = len(X)
            if n < GMM_MIN_CELLS:
                rows.append(dict(feature_set=fs, group=g, population="n/a", n=n,
                                 decision=f"skipped (<{GMM_MIN_CELLS} cells)"))
                continue
            Xv = X.to_numpy()
            try:
                m1 = GaussianMixture(1, covariance_type="full", random_state=BOOT_SEED).fit(Xv)
                m2 = GaussianMixture(2, covariance_type="full", n_init=10,
                                     random_state=BOOT_SEED).fit(Xv)
                d_bic = m1.bic(Xv) - m2.bic(Xv)          # > 0 favours 2 populations
                o = np.argsort(m2.means_[:, -1])         # order low -> high on last feature
                w, mu, cov = m2.weights_[o], m2.means_[o], m2.covariances_[o]
                diff = mu[1] - mu[0]
                sep = float(np.sqrt(diff @ np.linalg.solve(cov.mean(axis=0), diff)))
            except Exception as exc:
                rows.append(dict(feature_set=fs, group=g, population="n/a", n=n,
                                 decision=f"fit failed ({type(exc).__name__})"))
                continue
            two = (d_bic > GMM_DELTA_BIC) and (w.min() >= GMM_MIN_FRACTION) \
                  and (sep >= GMM_MIN_SEPARATION)
            if two:
                post = m2.predict_proba(Xv)[:, o]
                df.loc[X.index, lab] = np.where(post[:, 1] >= 0.5, "high", "low")
                df.loc[X.index, pcol] = post[:, 1]
                pops, decision = ["low", "high"], "2 populations"
            else:
                pops = ["single"]
                if d_bic <= GMM_DELTA_BIC:
                    decision = "1 population"
                elif w.min() < GMM_MIN_FRACTION:
                    decision = f"1 population (2nd component <{GMM_MIN_FRACTION:.0%} of cells)"
                else:
                    decision = f"1 population (components overlap: separation <{GMM_MIN_SEPARATION})"
            for pop in pops:
                sel = df.loc[X.index][df.loc[X.index, lab] == pop]
                row = dict(feature_set=fs, group=g, population=pop, n=len(sel),
                           fraction_pct=100 * len(sel) / n, delta_bic=d_bic,
                           separation=sep, decision=decision)
                for c in POP_SUMMARY_COLS:
                    if c in df.columns:
                        row[f"mean_{c}"] = sel[c].mean()
                rows.append(row)
            fits[(fs, g)] = dict(
                X=Xv, feats=feats, two=two, d_bic=d_bic, w=w, mu=mu,
                sd=np.sqrt(np.stack([np.diag(c) for c in cov])),
                m1_mu=m1.means_[0], m1_sd=np.sqrt(np.diag(m1.covariances_[0])))
    return pd.DataFrame(rows), fits

def plot_population_fits(fits, fs_name, j, bins=None):
    """One figure PER CONDITION: histogram of feature `j` of the set (0 = t1, 1 = t2)
    with the fitted mixture's marginal overlaid. Shared x/y ranges are controlled by
    the POP_* settings, so the individual figures remain directly comparable."""
    bins = POP_HIST_BINS if bins is None else bins
    items = [(g, f) for (fs, g), f in fits.items() if fs == fs_name]
    if not items:
        return
    feat = items[0][1]["feats"][j]

    def auto_range(x):
        if POP_XRANGE_PCT is None:
            return float(x.min()), float(x.max())
        lo, hi = np.percentile(x, POP_XRANGE_PCT)
        return float(lo), float(hi)

    fixed = POP_XLIM.get(fs_name)
    pooled = np.concatenate([f["X"][:, j] for _, f in items])
    shared_xlim = tuple(fixed) if fixed else auto_range(pooled)

    # ---- pass 1: x-range, histogram heights, curves ----
    panels = []
    for g, f in items:
        x = f["X"][:, j]
        xlim = shared_xlim if (fixed or POP_SHARE_X) else auto_range(x)
        edges = np.linspace(xlim[0], xlim[1], bins + 1)
        w = np.full(len(x), 1.0 / (len(x) * (edges[1] - edges[0])))
        heights, _ = np.histogram(x, bins=edges, weights=w)
        xs = np.linspace(xlim[0], xlim[1], 300)
        if f["two"]:
            comps = [f["w"][k] * sps.norm.pdf(xs, f["mu"][k, j], f["sd"][k, j]) for k in (0, 1)]
            total = comps[0] + comps[1]
        else:
            comps, total = [], sps.norm.pdf(xs, f["m1_mu"][j], f["m1_sd"][j])
        n_out = int(((x < xlim[0]) | (x > xlim[1])).sum())
        ymax = float(heights.max() if POP_Y_FROM_HIST else max(heights.max(), total.max()))
        panels.append(dict(g=g, f=f, x=x, xlim=xlim, edges=edges, w=w, xs=xs,
                           comps=comps, total=total, n_out=n_out, ymax=ymax))

    shared_ymax = float(np.percentile([p["ymax"] for p in panels], POP_Y_SHARE_PCT)) * POP_Y_HEADROOM

    _yl = POP_YLIM.get(fs_name) if isinstance(POP_YLIM, dict) else POP_YLIM
    ylim_fixed = tuple(_yl) if _yl else None

    # ---- pass 2: one figure per condition ----
    for p in panels:
        g, f = p["g"], p["f"]
        fig, ax = plt.subplots(figsize=PLOT_SIZE)

        ax.hist(p["x"], bins=p["edges"], weights=p["w"],
                color=DATASET_PALETTE.get(g, "gray"), alpha=0.5)
        if f["two"]:
            for c in p["comps"]:
                ax.plot(p["xs"], c, lw=LINE_WIDTH * 1.5, ls="--", color=LINE_COLOR)
            ax.plot(p["xs"], p["total"], lw=LINE_WIDTH * 2, color=LINE_COLOR)
            txt = (f"2 populations ({100 * f['w'][0]:.0f}% / {100 * f['w'][1]:.0f}%)\n"
                   f"\u0394BIC = {f['d_bic']:.0f}")
        else:
            ax.plot(p["xs"], p["total"], lw=LINE_WIDTH * 2, color=LINE_COLOR)
            txt = f"1 population\n\u0394BIC = {f['d_bic']:.0f}"
        if p["n_out"]:
            txt += f"\n{p['n_out']} cells outside range"

        if ylim_fixed:
            top = ylim_fixed[1]
            ax.set_ylim(ylim_fixed)
        elif POP_SHARE_Y:
            top = shared_ymax
            ax.set_ylim(0, top)
        else:
            top = p["ymax"] * POP_Y_HEADROOM
            ax.set_ylim(0, top)
        if p["ymax"] > top:
            txt += "\npeak clipped"

        ax.set_xlim(p["xlim"])
        ax.set_title(g)
        ax.text(0.98, 0.97, txt, transform=ax.transAxes, ha="right", va="top",
                fontsize=6, color=LINE_COLOR)
        ax.set_xlabel(pretty_label(feat))
        ax.set_ylabel("Density")
        add_horizontal_grid(ax)
        sns.despine(ax=ax)
        save_figure(fig, f"FIG_populations_{fs_name}_{feat}_{g}")
def build_fov_summary(df):
    """One row per condition x FOV: cells, donor intensity / lifetime per timepoint,
    E, raw acceptor intensity and % ATTO-positive. Useful for spotting odd FOVs."""
    d = df.dropna(subset=["fov_id"])
    cols = [c for c in ["t0_ch0_i_median", "t1_ch0_i_median", "t2_ch0_i_median",
                        "t0_ch0_tau_median", "t1_ch0_tau_median", "t2_ch0_tau_median",
                        "E1_median", "E2_median", "dE_median",
                        "raw_t1_ch1_i_median", "raw_t2_ch1_i_median"] if c in d.columns]
    aggs = dict(n_cells=("cell_id", "size"), fov=(FOV_COLUMN, "first"))
    aggs.update({f"med_{c}": (c, "median") for c in cols})
    if HAVE_DETECTION:
        aggs["pct_atto_any"] = ("atto_pos_any", lambda s: 100 * s.mean())
    out = d.groupby(["prefix", "fov_id"]).agg(**aggs).reset_index()
    out["prefix"] = pd.Categorical(out["prefix"], categories=DATASET_ORDER, ordered=True)
    return out.sort_values(["prefix", "fov"]).reset_index(drop=True)


def run_fov_statistics(df, ref):
    """E1/E2/dE with the FOV as the unit: per-FOV medians -> descriptives,
    Kruskal-Wallis and each condition vs. reference (Mann-Whitney U, Holm)."""
    metrics_ = ["E1_median", "E2_median", "dE_median"]
    d = df.dropna(subset=["fov_id"])
    fm = d.groupby(["prefix", "fov_id"])[metrics_].median().reset_index()
    present = [p for p in DATASET_ORDER if p in set(fm["prefix"])]
    desc, omni, pairs = [], [], []
    for col in metrics_:
        s = {p: fm.loc[fm["prefix"] == p, col].dropna().to_numpy() for p in present}
        s = {p: v for p, v in s.items() if len(v) >= FOV_MIN_FOVS}
        for p, v in s.items():
            desc.append(dict(metric=col, group=p, n_fov=len(v), median_of_fov_medians=np.median(v),
                             mean_of_fov_medians=v.mean(), sd_between_fovs=v.std(ddof=1),
                             min_fov=v.min(), max_fov=v.max()))
        if len(s) >= 2:
            H, pH = sps.kruskal(*s.values())
            omni.append(dict(metric=col, test="Kruskal-Wallis (FOV medians)", n_groups=len(s),
                             n_fov=sum(len(v) for v in s.values()), statistic=H, p_value=pH))
        if ref in s:
            block = []
            for p, v in s.items():
                if p == ref:
                    continue
                _, pv = sps.mannwhitneyu(v, s[ref], alternative="two-sided")
                block.append(dict(metric=col, group=p, reference=ref, n_fov_group=len(v),
                                  n_fov_ref=len(s[ref]), median_group=np.median(v),
                                  median_ref=np.median(s[ref]),
                                  median_diff=np.median(v) - np.median(s[ref]),
                                  cliffs_delta=cliffs_delta(v, s[ref]), p_raw=pv))
            adj = holm_adjust([r["p_raw"] for r in block])
            for r, pa in zip(block, adj):
                r["p_holm"] = pa
                r["stars"] = p_to_stars(pa)
            pairs.extend(block)
    return dict(desc=pd.DataFrame(desc), omnibus=pd.DataFrame(omni), pairwise=pd.DataFrame(pairs))


def fit_random_intercept(y, X, groups):
    """Linear mixed model  y = X b + u_group + e  with a random intercept per group
    (here: FOV), fitted by REML via the profile likelihood over lambda = var_u / var_e.
    Returns beta, se, var_u, var_e, icc and df (= n_groups - n_fixed, between-within)."""
    from scipy.optimize import minimize_scalar
    y = np.asarray(y, float)
    X = np.asarray(X, float)
    codes, uniq = pd.factorize(groups)
    G, (n, p) = len(uniq), X.shape
    ng = np.bincount(codes).astype(float)

    def vinv(M, lam):                       # V0^-1 M with V0 = I + lam * Z Z'
        M = np.asarray(M, float)
        if M.ndim == 1:
            M = M[:, None]
        sums = np.stack([np.bincount(codes, weights=M[:, k]) for k in range(M.shape[1])], axis=1)
        return M - (lam / (1 + lam * ng))[codes][:, None] * sums[codes]

    def solve(lam):
        XtVX = X.T @ vinv(X, lam)
        beta = np.linalg.solve(XtVX, X.T @ vinv(y, lam)[:, 0])
        r = y - X @ beta
        s2 = float(r @ vinv(r, lam)[:, 0]) / (n - p)
        return beta, XtVX, s2

    def negll(loglam):
        lam = np.exp(loglam)
        _, XtVX, s2 = solve(lam)
        if not s2 > 0:
            return np.inf
        return 0.5 * ((n - p) * np.log(s2) + np.sum(np.log1p(lam * ng)) + np.linalg.slogdet(XtVX)[1])

    res = minimize_scalar(negll, bounds=(-12, 8), method="bounded")
    lam = float(np.exp(res.x))
    if negll(np.log(1e-9)) <= res.fun:      # boundary solution: no between-FOV variance
        lam = 1e-9
    beta, XtVX, s2 = solve(lam)
    cov = s2 * np.linalg.inv(XtVX)
    return dict(beta=beta, se=np.sqrt(np.diag(cov)), cov=cov, var_u=lam * s2, var_e=s2,
                icc=lam / (1 + lam), df=G - p, n_groups=G)


def run_mixed_models(df, ref):
    """E1/E2/dE ~ condition + (1 | FOV): difference of each condition vs. the reference
    (Wald t, between-within df), Holm-adjusted, plus the ICC = share of the variance
    that lies between FOVs."""
    rows = []
    for col in ["E1_median", "E2_median", "dE_median"]:
        d = df[["prefix", "fov_id", col]].replace([np.inf, -np.inf], np.nan).dropna()
        nf = d.groupby("prefix")["fov_id"].nunique()
        keep = [p for p in DATASET_ORDER if p in nf.index and nf[p] >= FOV_MIN_FOVS]
        if ref not in keep or len(keep) < 2:
            continue
        d = d[d["prefix"].isin(keep)]
        others = [p for p in keep if p != ref]
        X = np.column_stack([np.ones(len(d))] + [(d["prefix"] == p).to_numpy(float) for p in others])
        try:
            fit = fit_random_intercept(d[col].to_numpy(), X, d["fov_id"].to_numpy())
        except Exception as exc:
            rows.append(dict(metric=col, group="n/a", note=f"fit failed ({type(exc).__name__})"))
            continue
        block = []
        for k, p in enumerate(others, start=1):
            b, se, df_ = fit["beta"][k], fit["se"][k], fit["df"]
            tcrit = sps.t.ppf(0.975, df_) if df_ > 0 else np.nan
            pv = 2 * sps.t.sf(abs(b / se), df_) if df_ > 0 else np.nan
            block.append(dict(metric=col, group=p, reference=ref, diff_vs_ref=b, se=se,
                              ci_low=b - tcrit * se, ci_high=b + tcrit * se, df=df_, p_raw=pv,
                              n_cells=len(d), n_fov=fit["n_groups"],
                              fov_variance=fit["var_u"], residual_variance=fit["var_e"],
                              icc_fov=fit["icc"]))
        adj = holm_adjust([r["p_raw"] for r in block])
        for r, pa in zip(block, adj):
            r["p_holm"] = pa
            r["stars"] = p_to_stars(pa)
        rows.extend(block)
    return pd.DataFrame(rows)


def run_fov_detection(df, ref):
    """ATTO detection with the FOV as the unit: % positive cells per FOV, then each
    condition vs. reference (Mann-Whitney U on the per-FOV percentages, Holm)."""
    d = df.dropna(subset=["fov_id", "raw_t1_ch1_i_median"])
    per = d.groupby(["prefix", "fov_id"]).agg(
        n_cells=("cell_id", "size"), fov=(FOV_COLUMN, "first"),
        pct_pos_t1=("atto_pos_t1", lambda s: 100 * s.mean()),
        pct_pos_t2=("atto_pos_t2", lambda s: 100 * s.mean()),
        pct_pos_any=("atto_pos_any", lambda s: 100 * s.mean())).reset_index()
    present = [p for p in DATASET_ORDER if p in set(per["prefix"])]
    summ = []
    for p in present:
        s = per[per["prefix"] == p]
        row = dict(group=p, n_fov=len(s))
        for k in ("pct_pos_t1", "pct_pos_t2", "pct_pos_any"):
            row.update({f"{k}_median": s[k].median(), f"{k}_min": s[k].min(), f"{k}_max": s[k].max()})
        summ.append(row)
    tests = []
    for k in ("pct_pos_t1", "pct_pos_t2", "pct_pos_any"):
        ref_v = per.loc[per["prefix"] == ref, k].to_numpy()
        block = []
        for p in present:
            v = per.loc[per["prefix"] == p, k].to_numpy()
            if p == ref or len(v) < FOV_MIN_FOVS or len(ref_v) < FOV_MIN_FOVS:
                continue
            try:
                _, pv = sps.mannwhitneyu(v, ref_v, alternative="two-sided")
            except ValueError:
                pv = np.nan
            block.append(dict(measure=k, group=p, reference=ref, n_fov_group=len(v),
                              n_fov_ref=len(ref_v), median_group=np.median(v),
                              median_ref=np.median(ref_v), p_raw=pv))
        adj = holm_adjust([r["p_raw"] for r in block])
        for r, pa in zip(block, adj):
            r["p_holm"] = pa
            r["stars"] = p_to_stars(pa)
        tests.extend(block)
    return pd.DataFrame(summ), pd.DataFrame(tests), per


def _add_holm_pairs(block):
    """Adds Holm p (all pairs of the block, and vs. reference only) + stars, in place."""
    if not block:
        return
    adj_all = holm_adjust([r["p_raw"] for r in block])
    ref_idx = [i for i, r in enumerate(block) if r["involves_reference"]]
    adj_ref = holm_adjust([block[i]["p_raw"] for i in ref_idx])
    for i, r in enumerate(block):
        r["p_holm_all_pairs"] = adj_all[i]
        r["p_holm_vs_reference"] = np.nan
        r["stars_all_pairs"] = p_to_stars(adj_all[i])
    for j, i in enumerate(ref_idx):
        block[i]["p_holm_vs_reference"] = adj_ref[j]


def fov_pair_tests(per, measures, present, ref):
    """All pairwise comparisons between conditions on per-FOV values (Mann-Whitney U,
    Cliff's delta on FOV values), Holm-corrected within each measure. 'min_p_possible' is the
    smallest p the test can give for those FOV counts: if min_p_possible x n_pairs > 0.05,
    significance after Holm is mathematically impossible."""
    rows = []
    for m in measures:
        s = {p: per.loc[per["prefix"] == p, m].dropna().to_numpy() for p in present}
        s = {p: v for p, v in s.items() if len(v) >= FOV_MIN_FOVS}
        block = []
        for a, b in itertools.combinations(list(s), 2):
            if a == ref:
                a, b = b, a
            try:
                _, pv = sps.mannwhitneyu(s[a], s[b], alternative="two-sided")
            except ValueError:
                pv = np.nan
            d = cliffs_delta(s[a], s[b])
            block.append(dict(measure=m, group_a=a, group_b=b,
                              n_fov_a=len(s[a]), n_fov_b=len(s[b]),
                              median_a=np.median(s[a]), median_b=np.median(s[b]),
                              median_diff_a_minus_b=np.median(s[a]) - np.median(s[b]),
                              cliffs_delta=d, cliffs_magnitude=cliffs_magnitude(d),
                              p_raw=pv,
                              min_p_possible=2 / math.comb(len(s[a]) + len(s[b]), len(s[a])),
                              involves_reference=(b == ref)))
        _add_holm_pairs(block)
        rows.extend(block)
    return pd.DataFrame(rows)


def run_fov_all_pairs(df, ref):
    """E1/E2/dE: every condition vs. every other, MWU on FOV medians."""
    ms = ["E1_median", "E2_median", "dE_median"]
    d = df.dropna(subset=["fov_id"])
    fm = d.groupby(["prefix", "fov_id"])[ms].median().reset_index()
    present = [p for p in DATASET_ORDER if p in set(fm["prefix"])]
    return fov_pair_tests(fm, ms, present, ref)


def run_mixed_all_pairs(df, ref):
    """All pairs, each from its OWN two-group model  E ~ condition + (1 | FOV).
    Fitting pairs separately avoids borrowing variance from other (e.g. heterogeneous)
    groups. Wald t, between-within df, Holm over all pairs per metric."""
    rows = []
    for col in ["E1_median", "E2_median", "dE_median"]:
        d = df[["prefix", "fov_id", col]].replace([np.inf, -np.inf], np.nan).dropna()
        nf = d.groupby("prefix")["fov_id"].nunique()
        keep = [p for p in DATASET_ORDER if p in nf.index and nf[p] >= FOV_MIN_FOVS]
        block = []
        for a, b in itertools.combinations(keep, 2):
            if a == ref:
                a, b = b, a
            s = d[d["prefix"].isin([a, b])]
            X = np.column_stack([np.ones(len(s)), (s["prefix"] == a).to_numpy(float)])
            try:
                fit = fit_random_intercept(s[col].to_numpy(), X, s["fov_id"].to_numpy())
            except Exception as exc:
                print_warning(f"Mixed pair fit failed {col} {a} vs {b} ({type(exc).__name__})")
                continue
            diff, se, df_ = fit["beta"][1], fit["se"][1], fit["df"]
            tcrit = sps.t.ppf(0.975, df_) if df_ > 0 else np.nan
            pv = 2 * sps.t.sf(abs(diff / se), df_) if (df_ > 0 and se > 0) else np.nan
            block.append(dict(measure=col, group_a=a, group_b=b, diff_a_minus_b=diff, se=se,
                              ci_low=diff - tcrit * se, ci_high=diff + tcrit * se, df=df_,
                              p_raw=pv, icc_fov=fit["icc"], involves_reference=(b == ref)))
        _add_holm_pairs(block)
        rows.extend(block)
    return pd.DataFrame(rows)


def run_responder_analysis(df, ref):
    """Fraction of responders (E above the reference-derived threshold), cell level:
    n, %, Wilson CI, and Fisher's exact test for ALL pairs of conditions (Holm within
    each timepoint; also Holm vs. reference only). Optimistic: cells are nested in FOVs."""
    present = [p for p in DATASET_ORDER if p in set(df["prefix"])]
    rows = []
    for p in present:
        sub = df[df["prefix"] == p]
        n = len(sub)
        row = dict(group=p, n_cells=n)
        for t in ("t1", "t2", "any", "both"):
            k = int(sub[f"resp_{t}"].sum())
            lo, hi = wilson_ci(k, n)
            row.update({f"n_pos_{t}": k, f"pct_pos_{t}": 100 * k / n if n else np.nan,
                        f"ci_low_{t}": lo, f"ci_high_{t}": hi})
        rows.append(row)
    summary = pd.DataFrame(rows).set_index("group", drop=False)

    tests = []
    for t in ("t1", "t2", "any"):
        block = []
        for a, b in itertools.combinations(present, 2):
            if a == ref:
                a, b = b, a
            ka, na = int(summary.loc[a, f"n_pos_{t}"]), int(summary.loc[a, "n_cells"])
            kb, nb = int(summary.loc[b, f"n_pos_{t}"]), int(summary.loc[b, "n_cells"])
            odds, pf = sps.fisher_exact([[ka, na - ka], [kb, nb - kb]])
            block.append(dict(timepoint=t, group_a=a, group_b=b, pos_a=ka, n_a=na, pos_b=kb, n_b=nb,
                              pct_a=100 * ka / na, pct_b=100 * kb / nb,
                              odds_ratio=odds, p_raw=pf, involves_reference=(b == ref)))
        _add_holm_pairs(block)
        tests.extend(block)
    return summary, pd.DataFrame(tests)


def run_responder_fov(df, ref):
    """Responders with the FOV as the unit: % responders per FOV, then all pairs of
    conditions (MWU on the per-FOV %, Holm)."""
    d = df.dropna(subset=["fov_id"])
    per = d.groupby(["prefix", "fov_id"]).agg(
        n_cells=("cell_id", "size"), fov=(FOV_COLUMN, "first"),
        pct_resp_t1=("resp_t1", lambda s: 100 * s.mean()),
        pct_resp_t2=("resp_t2", lambda s: 100 * s.mean()),
        pct_resp_any=("resp_any", lambda s: 100 * s.mean())).reset_index()
    present = [p for p in DATASET_ORDER if p in set(per["prefix"])]
    tests = fov_pair_tests(per, ["pct_resp_t1", "pct_resp_t2", "pct_resp_any"], present, ref)
    return per, tests


def run_atto_vs_responder(df):
    """Per condition and timepoint: ATTO-positive cells that do NOT respond (E <= threshold).
    Candidates for 'associated with the cell but not translocated' (an upper bound: weak true
    responses can fall under a conservative threshold). Reports the fraction (Wilson CI), its
    range across FOVs, and Fisher's exact test of ATTO status vs. responder status."""
    rows = []
    for g in [p for p in DATASET_ORDER if p in set(df["prefix"])]:
        for t in ("t1", "t2"):
            s = (df[df["prefix"] == g][[f"atto_pos_{t}", f"resp_{t}", "fov_id"]]
                 .dropna(subset=[f"atto_pos_{t}", f"resp_{t}"]))
            a, r = s[f"atto_pos_{t}"].astype(bool), s[f"resp_{t}"].astype(bool)
            n_a = int(a.sum())
            if n_a == 0:
                continue
            k = int((a & ~r).sum())
            lo, hi = wilson_ci(k, n_a)
            per = (a & ~r)[a].groupby(s.loc[a, "fov_id"]).mean() * 100
            tab = [[int((a & r).sum()), int((a & ~r).sum())],
                   [int((~a & r).sum()), int((~a & ~r).sum())]]
            try:
                _, pf = sps.fisher_exact(tab)
            except ValueError:
                pf = np.nan
            rows.append(dict(group=g, timepoint=t, n_atto_pos=n_a, n_atto_pos_nonresponder=k,
                             pct_nonresponder_of_atto_pos=100 * k / n_a, ci_low=lo, ci_high=hi,
                             fov_pct_min=per.min(), fov_pct_max=per.max(),
                             n_atto_neg=int((~a).sum()), n_atto_neg_responder=int((~a & r).sum()),
                             p_fisher_atto_vs_resp=pf))
    return pd.DataFrame(rows)


def run_atto_e_contrast(df):
    """Within each condition: E of ATTO-positive minus ATTO-negative cells at the same
    timepoint, E ~ atto + (1 | FOV). df = n - n_fov - 1 (atto varies within FOV).
    Holm across conditions x timepoints."""
    rows = []
    for g in [p for p in DATASET_ORDER if p in set(df["prefix"])]:
        for t, col in (("t1", "E1_median"), ("t2", "E2_median")):
            s = (df[df["prefix"] == g][[col, f"atto_pos_{t}", "fov_id"]]
                 .replace([np.inf, -np.inf], np.nan).dropna())
            pos = s[f"atto_pos_{t}"].astype(bool)
            if pos.sum() < 5 or (~pos).sum() < 5:
                rows.append(dict(group=g, timepoint=t, n_pos=int(pos.sum()), n_neg=int((~pos).sum()),
                                 note="too few cells in one class"))
                continue
            X = np.column_stack([np.ones(len(s)), pos.to_numpy(float)])
            try:
                fit = fit_random_intercept(s[col].to_numpy(), X, s["fov_id"].to_numpy())
            except Exception as exc:
                rows.append(dict(group=g, timepoint=t, note=f"fit failed ({type(exc).__name__})"))
                continue
            diff, se = fit["beta"][1], fit["se"][1]
            dfw = len(s) - fit["n_groups"] - 1
            tc = sps.t.ppf(0.975, dfw)
            rows.append(dict(group=g, timepoint=t, n_pos=int(pos.sum()), n_neg=int((~pos).sum()),
                             median_pos=s.loc[pos, col].median(), median_neg=s.loc[~pos, col].median(),
                             diff_pos_minus_neg=diff, ci_low=diff - tc * se, ci_high=diff + tc * se,
                             p_raw=2 * sps.t.sf(abs(diff / se), dfw), icc_fov=fit["icc"]))
    out = pd.DataFrame(rows)
    if "p_raw" in out.columns:
        out["p_holm"] = holm_adjust(out["p_raw"].to_numpy())
        out["stars"] = out["p_holm"].map(p_to_stars)
    return out


def populations_by_fov(df, feature_sets):
    """For conditions called '2 populations': share of the 'high' population in each
    FOV, and how much of the split is explained by the FOV (100% = the two populations
    are simply different FOVs; ~0% = both populations occur in every FOV)."""
    rows, summ = [], []
    for fs in feature_sets:
        lab = f"pop_{fs}"
        if lab not in df.columns:
            continue
        for g in [p for p in DATASET_ORDER if p in set(df["prefix"])]:
            s = df[(df["prefix"] == g) & df["fov_id"].notna() & (df[lab] != "single")]
            if s[lab].nunique() < 2:
                continue
            hi = (s[lab] == "high")
            byf = hi.groupby(s["fov_id"]).agg(["sum", "count"])
            p_all, n = hi.mean(), byf["count"]
            expl = (100 * float((n * (byf["sum"] / n - p_all) ** 2).sum() / (n.sum() * p_all * (1 - p_all)))
                    if 0 < p_all < 1 else np.nan)
            lbl = s.drop_duplicates("fov_id").set_index("fov_id")[FOV_COLUMN]
            for fid, r in byf.iterrows():
                rows.append(dict(feature_set=fs, group=g, fov=lbl[fid], n_cells=int(r["count"]),
                                 n_high=int(r["sum"]), pct_high=100 * r["sum"] / r["count"]))
            pct = 100 * byf["sum"] / byf["count"]
            summ.append(dict(feature_set=fs, group=g, n_fov=len(byf), pct_high_overall=100 * p_all,
                             pct_high_min=pct.min(), pct_high_max=pct.max(), fov_explained_pct=expl,
                             reading=("split follows the FOVs - check for a technical cause"
                                      if expl >= 50 else "both populations occur within FOVs")))
    return pd.DataFrame(rows), pd.DataFrame(summ)


def _fmt(df, **kw):
    return "(none)" if df is None or df.empty else df.to_string(index=False, **kw)


print_header("STATISTICS")

stats_ref = NORMALIZATION_REFERENCE
if stats_ref not in set(df_all["prefix"]):
    print_warning(f"Reference '{stats_ref}' not in data - 'vs reference' tests will be empty.")

E_res = run_e_statistics(df_all, stats_ref)

E_res["desc"].to_csv(os.path.join(output_path, "E_group_summary.csv"), index=False)
E_res["omnibus"].to_csv(os.path.join(output_path, "E_omnibus_tests.csv"), index=False)
E_res["pairwise"].to_csv(os.path.join(output_path, "E_pairwise_tests.csv"), index=False)
E_res["paired"].to_csv(os.path.join(output_path, "E_paired_change_tests.csv"), index=False)
print_success("Saved: E_group_summary / E_omnibus_tests / E_pairwise_tests / E_paired_change_tests (.csv)")

det_summary, det_tests = None, None
E_by_det = None
atto_E = None
if HAVE_DETECTION:
    det_summary, det_tests = run_detection_analysis(df_all, ACCEPTOR_DETECTION_THRESHOLD, stats_ref)
    det_summary.to_csv(os.path.join(output_path, "acceptor_detection_summary.csv"), index=False)
    det_tests.to_csv(os.path.join(output_path, "acceptor_detection_tests.csv"), index=False)

    E_by_det = (
        df_all[df_all["prefix"].isin(det_summary.index)]
       .groupby(["prefix", "atto_pos_any"])[["E1_median", "E2_median", "dE_median"]]
       .agg(["count", "median", "mean"]).round(4)
    )
    E_by_det.to_csv(os.path.join(output_path, "E_by_atto_detection.csv"))
    print_success("Saved: acceptor_detection_summary / acceptor_detection_tests / E_by_atto_detection (.csv)")

    plot_detection_rates(det_summary)
    
    if HAVE_FOV:
        atto_E = run_atto_e_contrast(df_all)
        atto_E.to_csv(os.path.join(output_path, "E_atto_pos_vs_neg.csv"), index=False)
        print_success("Saved: E_atto_pos_vs_neg.csv")

# ------------------------------------------------------------
# Fraction of responders by E
# ------------------------------------------------------------
resp_summary = resp_tests = resp_per_fov = resp_fov_tests = atto_resp = None
if HAVE_RESP:
    resp_summary, resp_tests = run_responder_analysis(df_all, stats_ref)
    resp_summary.to_csv(os.path.join(output_path, "responder_summary.csv"), index=False)
    resp_tests.to_csv(os.path.join(output_path, "responder_tests.csv"), index=False)
    print_success("Saved: responder_summary / responder_tests (.csv)")
    plot_detection_rates(resp_summary, filename="FIG_responder_fraction",
                         ylabel="Responders [%]")
    if HAVE_DETECTION:
        atto_resp = run_atto_vs_responder(df_all)
        atto_resp.to_csv(os.path.join(output_path, "atto_positive_nonresponders.csv"), index=False)
        print_success("Saved: atto_positive_nonresponders.csv")
    if HAVE_FOV:
        resp_per_fov, resp_fov_tests = run_responder_fov(df_all, stats_ref)
        resp_per_fov.to_csv(os.path.join(output_path, "responder_by_fov.csv"), index=False)
        resp_fov_tests.to_csv(os.path.join(output_path, "responder_fov_tests.csv"), index=False)
        print_success("Saved: responder_by_fov / responder_fov_tests (.csv)")
        
# ------------------------------------------------------------
# Population check (1 vs 2 Gaussian components per condition)
# ------------------------------------------------------------
pop_summary = pd.DataFrame()
if HAVE_SKLEARN:
    pop_summary, pop_fits = analyse_populations(df_all, GMM_FEATURE_SETS)
    pop_summary.to_csv(os.path.join(output_path, "population_summary.csv"), index=False)
    for _fs, _feats in GMM_FEATURE_SETS.items():
        for _j in range(len(_feats)):          # one figure per timepoint/feature
            plot_population_fits(pop_fits, _fs, _j)
    # re-save so valid_cells.csv now also carries the pop_* labels
    df_all.to_csv(os.path.join(output_path, "valid_cells.csv"), index=False)
    print_success("Saved: population_summary.csv; valid_cells.csv updated with pop_* labels")
else:
    print_warning("scikit-learn not installed (pip install scikit-learn) - population check skipped.")

# ------------------------------------------------------------
# Field-of-view (FOV) analyses
# ------------------------------------------------------------
fov_summary = fov_E = fov_mixed = fov_det = fov_det_tests = fov_pop = fov_pop_summary = None
fov_pairs = fov_mixed_pairs = fov_t0_pairs = None
if HAVE_FOV:
    print_header("FIELD OF VIEW (FOV) ANALYSIS")
    fov_summary = build_fov_summary(df_all)
    fov_summary.to_csv(os.path.join(output_path, "fov_summary.csv"), index=False)
    fov_E = run_fov_statistics(df_all, stats_ref)
    fov_E["desc"].to_csv(os.path.join(output_path, "E_fov_group_summary.csv"), index=False)
    fov_E["omnibus"].to_csv(os.path.join(output_path, "E_fov_omnibus_tests.csv"), index=False)
    fov_E["pairwise"].to_csv(os.path.join(output_path, "E_fov_tests_vs_reference.csv"), index=False)
    fov_mixed = run_mixed_models(df_all, stats_ref)
    fov_mixed.to_csv(os.path.join(output_path, "E_mixed_model.csv"), index=False)
    fov_pairs = run_fov_all_pairs(df_all, stats_ref)
    fov_pairs.to_csv(os.path.join(output_path, "E_fov_all_pairs_tests.csv"), index=False)
    fov_mixed_pairs = run_mixed_all_pairs(df_all, stats_ref)
    fov_mixed_pairs.to_csv(os.path.join(output_path, "E_mixed_all_pairs.csv"), index=False)
    _t0 = (df_all.dropna(subset=["fov_id"])
           .groupby(["prefix", "fov_id"])["t0_ch0_tau_median"].median().reset_index())
    fov_t0_pairs = fov_pair_tests(_t0, ["t0_ch0_tau_median"],
                                  [p for p in DATASET_ORDER if p in set(_t0["prefix"])], stats_ref)
    fov_t0_pairs.to_csv(os.path.join(output_path, "tau0_fov_all_pairs.csv"), index=False)
    print_success("Saved: E_fov_all_pairs_tests / E_mixed_all_pairs / tau0_fov_all_pairs (.csv)")
    if HAVE_DETECTION:
        fov_det, fov_det_tests, _per = run_fov_detection(df_all, stats_ref)
        _per.to_csv(os.path.join(output_path, "acceptor_detection_by_fov.csv"), index=False)
        fov_det_tests.to_csv(os.path.join(output_path, "acceptor_detection_fov_tests.csv"), index=False)
        print_success("Saved: acceptor_detection_by_fov / acceptor_detection_fov_tests (.csv)")
    if HAVE_SKLEARN and len(pop_summary):
        fov_pop, fov_pop_summary = populations_by_fov(df_all, GMM_FEATURE_SETS)
        fov_pop.to_csv(os.path.join(output_path, "population_by_fov.csv"), index=False)
        print_success("Saved: population_by_fov.csv")
    _small = fov_summary[fov_summary["n_cells"] < FOV_MIN_CELLS]
    if len(_small):
        print_warning(f"{len(_small)} FOV(s) with < {FOV_MIN_CELLS} cells (see fov_summary.csv)")


# ------------------------------------------------------------
# Optional summary figures (SUMMARY_FIGS)
# ------------------------------------------------------------
def plot_E_fov_medians(df, ref, times=("t1", "t2")):
    """Superplot, one panel per timepoint (shared y): all cells (faint), FOV medians
    (larger, outlined), bar = median of FOV medians, band = range of reference FOVs.
    Open symbols from OPEN_FOVS."""
    d = df.dropna(subset=["fov_id"])
    conds = [p for p in DATASET_ORDER if p in set(d["prefix"])]
    open_set = {(c, str(f), m) for c, f, m in OPEN_FOVS}
    tag = f"_{SET_LABEL}" if SET_LABEL else ""
    w = max(MIN_CONDITION_PLOT_WIDTH, WIDTH_PER_CONDITION * len(conds))
    fig, axes = plt.subplots(1, len(times), figsize=(w * len(times), PLOT_SIZE[1]),
                             sharey=True, squeeze=False)
    axes = axes[0]
    jit = np.random.default_rng(0)
    for ax, t in zip(axes, times):
        k = t[-1]                                       # "1" / "2"
        col = f"E{k}_median"
        cells = d[["prefix", "fov_id", FOV_COLUMN, col]].dropna(subset=[col])
        fm = (cells.groupby(["prefix", "fov_id"])
                   .agg(v=(col, "median"), fov=(FOV_COLUMN, "first")).reset_index())
        rv = fm.loc[fm["prefix"] == ref, "v"]
        if len(rv):
            ax.axhspan(rv.min(), rv.max(), color=DATASET_PALETTE.get(ref, "gray"),
                       alpha=0.2, lw=0, zorder=1)
        sns.stripplot(data=cells, x="prefix", y=col, hue="prefix", order=conds,
                      hue_order=conds, palette=DATASET_PALETTE, size=STRIP_SIZE,
                      alpha=STRIP_ALPHA, ax=ax, legend=False, zorder=2)
        for i, c in enumerate(conds):
            s = fm[fm["prefix"] == c]
            if s.empty:
                continue
            x = i + jit.uniform(-0.12, 0.12, len(s))
            y = s["v"].to_numpy()
            op = np.array([(c, str(f), f"E{k}") in open_set for f in s["fov"]])
            clr = DATASET_PALETTE.get(c, "gray")
            ax.scatter(x[~op], y[~op], s=14, color=clr, edgecolor=LINE_COLOR,
                       linewidth=LINE_WIDTH, zorder=6)
            ax.scatter(x[op], y[op], s=14, facecolor="none", edgecolor=clr,
                       linewidth=LINE_WIDTH * 2, zorder=6)
            ax.hlines(np.median(y), i - 0.3, i + 0.3, color=LINE_COLOR,
                      lw=LINE_WIDTH * 2, zorder=7)
        ax.set_xticks(range(len(conds)))
        ax.set_xticklabels(conds)
        wrap_condition_labels(ax)
        ax.set_xlim(-0.6, len(conds) - 0.4)
        ax.set_title(fmt_time(t))
        ax.set_xlabel("Condition")
        ax.set_ylabel("Efficiency ($E$)" if ax is axes[0] else "")
        add_horizontal_grid(ax)
        sns.despine(ax=ax)
    if E_AXIS_LIMITS:
        axes[0].set_ylim(E_AXIS_LIMITS)                 # sharey -> applies to all panels
    save_figure(fig, f"FIG_E_fov{tag}")


def plot_E_by_atto_status(df, times=("t1", "t2"), filename="FIG_E_by_ATTO_status"):
    """E of ATTO-negative vs ATTO-positive cells per condition, classified at the
    SAME timepoint as E; n per box shown above the data. One panel per timepoint."""
    rows = []
    for t in times:
        k = t[-1]
        s = df[["prefix", f"E{k}_median", f"atto_pos_{t}"]].dropna()
        s = s.rename(columns={f"E{k}_median": "E"})
        s["status"] = np.where(s[f"atto_pos_{t}"].astype(bool), "ATTO-positive", "ATTO-negative")
        s["time"] = t
        rows.append(s[["prefix", "E", "status", "time"]])
    long = pd.concat(rows, ignore_index=True)
    conds = [p for p in DATASET_ORDER if p in set(long["prefix"])]
    hue_order = ["ATTO-negative", "ATTO-positive"]
    pal = {"ATTO-negative": "#8c8c8c", "ATTO-positive": "#d62728"}
    w = max(MIN_CONDITION_PLOT_WIDTH, WIDTH_PER_CONDITION * len(conds))
    fig, axes = plt.subplots(1, len(times), figsize=(w * len(times), PLOT_SIZE[1]),
                             sharey=True, squeeze=False)
    axes = axes[0]
    for ax, t in zip(axes, times):
        sub = long[long["time"] == t]
        sns.boxplot(data=sub, x="prefix", y="E", hue="status", order=conds,
                    hue_order=hue_order, palette=pal, dodge=True, width=BOX_WIDTH,
                    linewidth=LINE_WIDTH, showfliers=False, ax=ax)
        for patch in ax.patches:
            patch.set_facecolor(mcolors.to_rgba(patch.get_facecolor(), 0.30))
        sns.stripplot(data=sub, x="prefix", y="E", hue="status", order=conds,
                      hue_order=hue_order, palette=pal, dodge=True, size=STRIP_SIZE,
                      alpha=STRIP_ALPHA, ax=ax, legend=False)
        ax.set_title(fmt_time(t))
        ax.set_xlabel("Condition")
        ax.set_ylabel("Efficiency ($E$)" if ax is axes[0] else "")
        wrap_condition_labels(ax)
        add_horizontal_grid(ax)
        sns.despine(ax=ax)
        if ax is not axes[-1]:
            ax.get_legend().remove()

    # y-range (shared) with headroom, then n= just above each group's data
    lo, hi = E_AXIS_LIMITS if E_AXIS_LIMITS else axes[0].get_ylim()
    r = hi - lo
    axes[0].set_ylim(lo, hi + 0.08 * r)
    for ax, t in zip(axes, times):
        sub = long[long["time"] == t]
        for i, c in enumerate(conds):
            for j, st in enumerate(hue_order):
                g = sub.loc[(sub["prefix"] == c) & (sub["status"] == st), "E"]
                if len(g):
                    y = min(g.max(), hi) + 0.02 * r      # clipped to the axis if cells exceed the limit
                    ax.text(i + (j - 0.5) * BOX_WIDTH / 2, y, f"n={len(g)}",
                            ha="center", va="bottom", fontsize=6, color=LINE_COLOR)

    sns.move_legend(axes[-1], **LEGEND_KWARGS)
    axes[-1].get_legend().set_title("Classification")
    style_legend_text(axes[-1].get_legend())
    save_figure(fig, filename)


if SUMMARY_FIGS:
    print_header("SUMMARY FIGURES")
    if HAVE_FOV:
        plot_E_fov_medians(df_all, stats_ref)
    else:
        print_warning("No FOV column - FOV-median figures skipped.")
    if HAVE_DETECTION:
        plot_E_by_atto_status(df_all)
    else:
        print_warning("No acceptor columns - E-by-ATTO-status figure skipped.")


# ------------------------------------------------------------
# Human-readable report
# ------------------------------------------------------------
L = []
def add(s=""):
    L.append(s)

add("=" * 72)
add("FLIM STATISTICS REPORT")
add("=" * 72)
add(f"Generated          : {datetime.datetime.now():%Y-%m-%d %H:%M}")
add(f"Input folder       : {base_path}")
add(f"Lifetime type      : {TAU_TYPE}")
add(f"Normalization      : {NORMALIZATION_MODE}"
    + (f" (reference: {NORMALIZATION_REFERENCE})" if NORMALIZATION_MODE != "none" else ""))
add(f"Statistics ref.    : {stats_ref}")
add(f"QC                 : donor intensity >= {DONOR_THRESHOLD} at t0 (> 0 at t1/t2); "
    f"baseline tau > {BASELINE_THRESHOLD}; E1,E2 in {VALID_E_RANGE}")
add(f"Renamed samples    : {RENAME_MAP if RENAME_MAP else 'none'}")
add(f"Phasor thr. factor : {sorted(df_all['threshold_factor'].dropna().unique().tolist()) if 'threshold_factor' in df_all.columns else 'not recorded'}; min. lifetime coverage: {MIN_COVERAGE}")
add(f"Cells analysed     : {len(df_all)} (removed by QC: {len(removed)})")
add(f"Field of view      : '{FOV_COLUMN}', {df_all['fov_id'].nunique()} FOVs; stars/brackets use {STAR_BASIS}-level tests"
    if HAVE_FOV else "Field of view      : not available (all tests use cells)")
add()
add("Cells per condition (after QC):")
add(df_all["prefix"].value_counts().reindex(
    [p for p in DATASET_ORDER if p in set(df_all["prefix"])]).to_string())
add()

add("-" * 72)
add("1. E SUMMARY PER CONDITION (median-based E; 95% CI of the mean)")
add("-" * 72)
add(_fmt(E_res["desc"].round(4)))
add()

add("-" * 72)
add("2. OMNIBUS TEST ACROSS CONDITIONS (Kruskal-Wallis)")
add("-" * 72)
add(_fmt(E_res["omnibus"]))
add()

add("-" * 72)
add(f"3. EACH CONDITION vs REFERENCE '{stats_ref}' (Mann-Whitney U, Holm-corrected)")
add("-" * 72)
pw = E_res["pairwise"]
if not pw.empty:
    pr = pw[pw["involves_reference"]].copy()
    pr["sig"] = pr["p_holm_vs_reference"].map(p_to_stars)
    cols = ["metric", "group_a", "group_b", "n_a", "n_b", "median_a", "median_b",
            "median_diff_a_minus_b", "cliffs_delta", "cliffs_ci_low", "cliffs_ci_high",
            "cliffs_magnitude", "p_raw", "p_holm_vs_reference", "sig"]
    add(_fmt(pr[cols].round(4)))
    add()
    add(f"All-pairs comparisons: {len(pw) // max(pw['metric'].nunique(), 1)} per metric; "
        f"significant after Holm (p<{STATS_ALPHA}): "
        + ", ".join(f"{m}: {int((g['p_holm_all_pairs'] < STATS_ALPHA).sum())}"
                    for m, g in pw.groupby("metric", sort=False)))
    add("Full table: E_pairwise_tests.csv")
add("Stars: ns p > 0.05; * p <= 0.05; ** p <= 0.01; *** p <= 0.001; **** p <= 0.0001 (Holm-adjusted).")
add("Cliff's delta: -1..1; |d|<0.147 negligible, <0.33 small, <0.474 medium, else large.")
add("Sign convention: positive = group_a higher than group_b (reference).")
add()

add("-" * 72)
add("4. WITHIN-CONDITION CHANGE E1 -> E2 (paired per cell, Wilcoxon, Holm)")
add("-" * 72)
_pd = E_res["paired"].copy()
if not _pd.empty:
    _pd["sig"] = _pd["p_holm"].map(p_to_stars)
add(_fmt(_pd.round(4)))
add()

add("-" * 72)
add(f"5. ATTO DETECTION (raw acceptor intensity > {ACCEPTOR_DETECTION_THRESHOLD})")
add("-" * 72)
if det_summary is not None:
    show = det_summary[["n_cells", "n_pos_t1", "pct_pos_t1", "n_pos_t2", "pct_pos_t2",
                        "n_pos_any", "pct_pos_any", "n_pos_both", "pct_pos_both",
                        "median_raw_acc_i_t1", "median_raw_acc_i_t2"]].round(1)
    add(show.to_string())
    add()
    add(f"Fisher's exact test vs '{stats_ref}' (Holm-corrected within each timepoint):")
    _dt = det_tests.copy()
    if not _dt.empty:
        _dt["sig"] = _dt["p_holm"].map(p_to_stars)
    add(_fmt(_dt.round(4)))
    add()
    add("E by detection status (atto_pos_any = positive at t1 and/or t2):")
    add(E_by_det.to_string())
else:
    add("Not available (acceptor intensity columns missing).")
add()

add("-" * 72)
add("6. POPULATION CHECK (Gaussian mixture, 1 vs 2 components by BIC)")
add("-" * 72)
add(f"2 populations called if BIC(1) - BIC(2) > {GMM_DELTA_BIC} and the smaller population")
add(f"holds >= {GMM_MIN_FRACTION:.0%} of cells, and the components are >= {GMM_MIN_SEPARATION} apart")
add("('separation' = Mahalanobis distance between the two component means).")
add(_fmt(pop_summary.round(3)) if len(pop_summary) else "Not available (scikit-learn missing).")
add("BIC can also split ONE skewed distribution into two Gaussians: check the")
add("FIG_populations_* histograms before interpreting a split biologically.")
add()

add("-" * 72)
add("7. EACH CONDITION vs REFERENCE, per timepoint (boxplot labels; Cliff's delta)")
add("-" * 72)
_es = pd.DataFrame([{k: v for k, v in r.items() if not k.startswith("_")}
                    for rs in EFFECT_CACHE.values() for r in rs])
if not _es.empty:
    _es["metric"] = pd.Categorical(_es["metric"], categories=metrics, ordered=True)
    _es["group"] = pd.Categorical(_es["group"], categories=DATASET_ORDER, ordered=True)
    _es = _es.sort_values(["metric", "time", "group"])
    add(_fmt(_es[["metric", "time", "group", "n_group", "n_ref", "cliffs_delta",
                  "ci_low", "ci_high", "magnitude", "label", "p_holm", "stars"]].round(4)))
else:
    add("(none)")
add()

add("-" * 72)
add("8. WITHIN CONDITION, same cells across timepoints (brackets; paired)")
add("-" * 72)
add("t1 and t2 vs t0 for metrics measured at t0 (donor lifetime / intensity); otherwise t2 vs t1.")
add(f"{_within[0].upper() + _within[1:]} (Holm-adjusted across conditions); effect = matched-pairs rank-biserial r;")
add("positive = later timepoint higher; median_diff = median of (later - earlier).")
_ws = pd.DataFrame([dict(r) for rs in WITHIN_CACHE.values() for r in rs])
if not _ws.empty:
    _ws["metric"] = pd.Categorical(_ws["metric"], categories=metrics, ordered=True)
    _ws["group"] = pd.Categorical(_ws["group"], categories=DATASET_ORDER, ordered=True)
    _ws = _ws.sort_values(["metric", "comparison", "group"])
    add(_fmt(_ws[["metric", "comparison", "group", "n", "median_diff", "effect",
                  "ci_low", "ci_high", "magnitude", "label", "p_holm", "stars"]].round(4)))
else:
    add("(none)")
add()
add("Suggested captions:")
add("  Star figures      : " + STAR_LEGEND.replace("\n", " "))
add("  Effect figures    : " + EFFECT_LEGEND.replace("\n", " "))
add("  Acceptor vs donor : circles = t1, triangles = t2; large outlined markers = condition "
    f"medians; dashed line = detection threshold ({ACCEPTOR_DETECTION_THRESHOLD} a.u.).")
add("  Population figures: histograms of the individual timepoint; curves = marginals of the "
    "Gaussian mixture fitted jointly to t1 and t2 (dashed = components).")
add()

add("-" * 72)
add("9. FIELD OF VIEW (FOV) ANALYSIS")
add("-" * 72)
if HAVE_FOV:
    add("Cells are nested in FOVs, so cell-level p-values (sections 1-5) are optimistic.")
    add("Here the FOV is the unit. FOVs of one sample are technical replicates: they remove the")
    add("cell-level pseudoreplication but do not replace independent biological replicates.")
    add()
    add("9a. Cells per FOV")
    _cnt = (fov_summary.groupby("prefix", observed=True)["n_cells"]
            .agg(n_fov="size", min="min", median="median", max="max"))
    add(_cnt.reindex([p for p in DATASET_ORDER if p in _cnt.index]).to_string())
    _small = fov_summary[fov_summary["n_cells"] < FOV_MIN_CELLS]
    if len(_small):
        add(f"FOVs with < {FOV_MIN_CELLS} cells (their medians are unreliable):")
        add(_small[["prefix", "fov", "n_cells"]].to_string(index=False))
    add()
    add(f"9b. Reference '{stats_ref}' across FOVs (stability of the normalization anchor)")
    _rc = [c for c in ["fov", "n_cells", "med_t0_ch0_tau_median", "med_t1_ch0_tau_median",
                       "med_t2_ch0_tau_median", "med_E1_median", "med_E2_median"] if c in fov_summary.columns]
    add(_fmt(fov_summary[fov_summary["prefix"] == stats_ref][_rc].round(3)))
    add()
    add("9c. E per FOV: spread of the FOV medians per condition")
    add(_fmt(fov_E["desc"].round(4)))
    add()
    add("    Kruskal-Wallis on FOV medians")
    add(_fmt(fov_E["omnibus"]))
    add()
    add(f"    Each condition vs. reference '{stats_ref}' (Mann-Whitney U on FOV medians, Holm)")
    add(_fmt(fov_E["pairwise"].round(4)))
    add()
    add("9d. Mixed model: E ~ condition + (1 | FOV), difference vs. reference (Wald t, Holm)")
    add("    icc_fov = share of the variance that lies between FOVs (high = cells within a FOV")
    add("    resemble each other, i.e. cell-level p-values overstate the evidence).")
    add(_fmt(fov_mixed.round(4)) if fov_mixed is not None and len(fov_mixed) else "(none)")
    add()
    add("9e. ATTO detection per FOV (% positive cells per FOV)")
    if fov_det is not None:
        add(_fmt(fov_det.round(1)))
        add()
        add(f"    Each condition vs. reference (Mann-Whitney U on per-FOV %, Holm)")
        add(_fmt(fov_det_tests.round(4)))
    else:
        add("(not available)")
    add()
    add("9f. Do the two populations follow the FOVs?")
    if fov_pop_summary is not None and len(fov_pop_summary):
        add(_fmt(fov_pop_summary.round(1)))
        add("    fov_explained_pct near 100: the 'populations' are mostly different FOVs.")
    else:
        add("(no condition was called '2 populations')")
    add()
    add("9g. E per FOV: ALL pairs of conditions (Mann-Whitney U on FOV medians)")
    add("    p_holm_all_pairs = Holm over every pair (use for between-formulation statements);")
    add("    p_holm_vs_reference = Holm over the comparisons with the reference only.")
    add("    min_p_possible = smallest p attainable with that many FOVs; if min_p_possible x number of")
    add("    pairs exceeds 0.05, this test cannot reach significance after Holm (use 9h).")
    add(_fmt(fov_pairs.round(4)) if fov_pairs is not None and len(fov_pairs) else "(none)")
    add()
    add("9h. E: ALL pairs, each from its own two-group mixed model E ~ condition + (1 | FOV)")
    add("    (Wald t, between-within df, Holm over all pairs; CI = 95% CI of the difference).")
    add(_fmt(fov_mixed_pairs.round(4)) if fov_mixed_pairs is not None and len(fov_mixed_pairs) else "(none)")
    add()
    add("9i. Baseline donor lifetime t0, ALL pairs (Mann-Whitney U on FOV medians, Holm)")
    add(_fmt(fov_t0_pairs.round(4)) if fov_t0_pairs is not None and len(fov_t0_pairs) else "(none)")
else:
    add("Not available: no FOV column found.")
add()

add("-" * 72)
add("10. FRACTION OF RESPONDERS BY E, AND ATTO vs. E")
add("-" * 72)
if resp_summary is not None:
    add(f"Responder = E above the threshold from reference '{stats_ref}' ({RESP_BASIS}): "
        f"t1 {RESP_THR['t1']:.3f}, t2 {RESP_THR['t2']:.3f}.")
    add("The reference's own fraction is ~(100 - percentile)% by construction (false-positive rate).")
    add(resp_summary[["n_cells", "n_pos_t1", "pct_pos_t1", "n_pos_t2", "pct_pos_t2",
                      "n_pos_any", "pct_pos_any", "n_pos_both", "pct_pos_both"]].round(1).to_string())
    add()
    add("10a. Fisher's exact, all pairs of conditions (cell level, optimistic; Holm within each timepoint):")
    add(_fmt(resp_tests.round(4)))
    add()
    add("10b. FOV level: % responders per FOV, all pairs (Mann-Whitney U on per-FOV %, Holm):")
    add(_fmt(resp_fov_tests.round(4)) if resp_fov_tests is not None and len(resp_fov_tests)
        else "(not available)")
    add()
    add("10c. ATTO-positive cells that do NOT respond (upper bound for 'associated but not translocated';")
    add("     weak true responses below the threshold are counted as non-responders):")
    add(_fmt(atto_resp.round(3)) if atto_resp is not None and len(atto_resp) else "(none)")
else:
    add("Responders: not available (reference condition missing).")
add()
add("10d. E of ATTO-positive minus ATTO-negative cells within each condition, E ~ atto + (1 | FOV)")
add("     (Holm across conditions x timepoints):")
add(_fmt(atto_E.round(4)) if atto_E is not None and len(atto_E) else "(not available)")
add()

add("-" * 72)
add("NOTES / CAVEATS")
add("-" * 72)
if HAVE_FOV:
    add("* Cell-level tests treat cells as independent and are descriptive only; the FOV-level")
    add(f"  tests (section 9) are the inferential ones. Stars/brackets use {STAR_BASIS}-level tests.")
    add("  FOVs from one sample are technical replicates, not biological replicates.")
else:
    add("* Unit of analysis is the CELL; cells from the same sample are not independent, so")
    add("  p-values are optimistic. Add a FOV column (FOV_COLUMN) for FOV-level analyses.")
if NORMALIZATION_MODE != "none":
    add(f"* E is normalized to '{NORMALIZATION_REFERENCE}', so that group's median E1/E2 is")
    add("  ~0 by construction; comparisons against it test the offset from that anchor.")
    add("  Stars/effect labels vs. the reference therefore partly reflect the normalization")
    add("  itself, not only biology.")
if NORMALIZATION_MODE == "pre":
    add("* 'pre' also divides intensity/ch1-lifetime columns by the donor-lifetime scale factor;")
    add("  those values are not directly comparable with 'none' or 'post' runs.")
add("* Detection uses RAW acceptor intensity (before normalization); the threshold")
add("  should be estimated from the reference condition.")
add(f"* Cliff's delta CIs: percentile bootstrap ({N_BOOT} resamples, {100 * (1 - CI_ALPHA):.0f}%, {_ci_unit}),")
add("  not corrected for multiple comparisons. With ~6 FOVs per condition they are rough.")
add("* Holm correction is applied within each metric/timepoint family, not across metrics or timepoints.")
add("* Between-group comparisons: p_holm_all_pairs corrects over every pair of conditions; "
    "p_holm_vs_reference over the comparisons with the reference only. State which family is quoted.")
add("* Run each experimental set (e.g. labelled and unlabelled) in its own folder; pooling sets "
    "adds cross-set pairs and inflates the Holm family.")
add("* Responder and ATTO-positive fractions depend on their thresholds; check that conclusions "
    "hold for other percentiles / fixed thresholds.")
add("* Median-based E is used throughout; mean-based E is in valid_cells.csv.")

report_text = "\n".join(L)
with open(os.path.join(output_path, "stats_report.txt"), "w", encoding="utf-8") as fh:
    fh.write(report_text)
print_success("Saved: stats_report.txt")
print(report_text)

# ------------------------------------------------------------
# Reproducibility: save the settings actually used
# ------------------------------------------------------------
run_config = dict(
    timestamp=datetime.datetime.now().isoformat(timespec="seconds"),
    input_folder=base_path, csv_files=csv_files,
    plot_mode=PLOT_MODE, dark_mode=DARK_MODE, tau_type=TAU_TYPE,
    normalization_mode=NORMALIZATION_MODE, normalization_reference=NORMALIZATION_REFERENCE,
    scale_factors=scale, baseline_threshold=BASELINE_THRESHOLD,
    donor_threshold=DONOR_THRESHOLD, valid_e_range=list(VALID_E_RANGE),
    acceptor_detection_threshold=ACCEPTOR_DETECTION_THRESHOLD,
    min_coverage=MIN_COVERAGE,
    threshold_factor=(sorted(df_all["threshold_factor"].dropna().unique().tolist())
                      if "threshold_factor" in df_all.columns else None),
    rename_map=RENAME_MAP, n_cells_kept=int(len(df_all)), n_cells_removed=int(len(removed)),
    fov_column=FOV_COLUMN if HAVE_FOV else None, star_basis=STAR_BASIS, cluster_boot=CLUSTER_BOOT,
    responder_thresholds=RESP_THR, responder_percentile=RESPONDER_PERCENTILE,
    responder_fixed_thr=RESPONDER_FIXED_THR,
    versions=dict(python=sys.version.split()[0], numpy=np.__version__,
                  pandas=pd.__version__, seaborn=sns.__version__)
)
with open(os.path.join(output_path, "run_config.json"), "w", encoding="utf-8") as fh:
    json.dump(run_config, fh, indent=2, default=str)
print_success("Saved: run_config.json")

print_header("ANALYSIS COMPLETE")
print_success(f"Cells analyzed   : {len(df_all)}")
print_success(f"Conditions       : {', '.join(sorted(df_all['prefix'].unique()))}")
print_step(f"Lifetime type    : {TAU_TYPE}")
print_step(f"Output directory : {output_path}")
print()