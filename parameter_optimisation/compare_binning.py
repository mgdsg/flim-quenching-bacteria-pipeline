"""
Spatial binning comparison (1x1 vs 2x2) on the reference condition
==================================================================
Question: does 2x2 binning reduce the cell-to-cell spread of E in the
reference condition, where no change in donor lifetime is expected?

Run once per set (reference = PNA for the ATTO set, Saline for
the Controls set). The two runs are complete pipeline outputs (phasor ->
segmentation -> quantification, normalisation "none") at the SAME kappa,
one per binning factor. The comparison was originally run at kappa = 1.

Because segmentation is repeated for each binning, labels differ between the
two runs, so cells cannot be matched by label. Three comparisons are made:
  1) distribution of E1/E2 (median, robust SD, coverage) per binning;
  2) ratio of robust SDs (2x2 / 1x1), CI by bootstrapping whole FOVs;
  3) cells matched by position (mutual nearest centroid, similar area),
     reporting the paired difference in E.

valid_cells.csv AND removed_cells.csv are read and the QC filters below are
applied here, so the result does not depend on the thresholds of the
pipeline runs. Thresholds identical to the final pipeline QC.
"""

import numpy as np
import pandas as pd
from pathlib import Path
from scipy.spatial import cKDTree

# Settings
# one entry per binning factor, for ONE reference (run once per set)
runs = {1: r"\PATH\TO\PNA 1x1 thr1\flim_results_dark_none_ptau",   # PNA
        2: r"\PATH\TO\PNA 2x2 thr1\flim_results_dark_none_ptau"}
# runs = {1: r"\PATH\TO\Saline 1x1 thr1\flim_results_dark_none_ptau",  # Saline
#         2: r"\PATH\TO\Saline 2x2 thr1\flim_results_dark_none_ptau"}

REF_NAME = None                    # e.g. "PNA" if the csv holds several conditions
TAU = "ptau"

DONOR_MIN, BASE_MIN = 85, 750      # ATTO set: 85, 750; Controls set: 160, 2500
E_RANGE = (-0.2, 1.2)
TAU_MIN_VALID = 1                  # ps

N_BOOT = 2000
AREA_RATIO = (0.7, 1.4)            # matched cells must have similar area
rng = np.random.default_rng(1)

OUT_DIR = Path(runs[1]).parent / "binning_comparison"
OUT_DIR.mkdir(exist_ok=True)


# Helpers
def robust_sd(v):
    v = np.asarray(v, float)
    v = v[np.isfinite(v)]
    return 1.4826 * np.median(np.abs(v - np.median(v)))


def first_col(df, names):
    for n in names:
        if n in df.columns:
            return n
    raise KeyError(f"none of {names} found")


def need(df, names, where):
    miss = [c for c in names if c not in df.columns]
    if miss:
        raise KeyError(f"{where}: missing columns {miss}")


def qc(d):
    """Same criteria as the final pipeline QC (no coverage criterion)."""
    ok = ((d["i0"] >= DONOR_MIN) & (d["tau0"] > BASE_MIN)
          & (d["i1"] > 0) & (d["i2"] > 0)
          & (d["tau1"] > TAU_MIN_VALID) & (d["tau2"] > TAU_MIN_VALID)
          & d["E1"].between(*E_RANGE) & d["E2"].between(*E_RANGE))
    return d[ok]


# Loading
frames, n_before = {}, {}
for n, folder in runs.items():
    d = pd.concat([pd.read_csv(Path(folder) / "valid_cells.csv"),
                   pd.read_csv(Path(folder) / "removed_cells.csv")],
                  ignore_index=True)
    need(d, ["position", "E1_median", "E2_median", "t0_ch0_i_median",
             f"t0_ch0_{TAU}_median", "t1_ch0_i_median", "t2_ch0_i_median",
             f"t1_ch0_{TAU}_median", f"t2_ch0_{TAU}_median"], f"binning {n}")
    if REF_NAME is not None:
        d = d[d["prefix"] == REF_NAME]
    cx = first_col(d, ["centroid_x_x", "centroid_x"])   # t0 centroid
    cy = first_col(d, ["centroid_y_x", "centroid_y"])
    ar = first_col(d, ["area_x", "area"])
    out = pd.DataFrame({
        "position": d["position"],
        "x": d[cx] * n, "y": d[cy] * n,                 # -> acquisition pixels
        "area_px": d[ar] * n ** 2,                      # -> acquisition pixels
        "E1": d["E1_median"], "E2": d["E2_median"],
        "i0": d["t0_ch0_i_median"], "tau0": d[f"t0_ch0_{TAU}_median"],
        "i1": d["t1_ch0_i_median"], "i2": d["t2_ch0_i_median"],
        "tau1": d[f"t1_ch0_{TAU}_median"], "tau2": d[f"t2_ch0_{TAU}_median"],
        "cov1": d.get(f"t1_ch0_{TAU}_coverage", np.nan),
        "cov2": d.get(f"t2_ch0_{TAU}_coverage", np.nan),
        "binning": n})
    out = out.replace([np.inf, -np.inf], np.nan).dropna(subset=["E1", "E2"])
    n_before[n] = len(out)
    frames[n] = qc(out).reset_index(drop=True)

print("=" * 70)
print(f"QC: donor t0 >= {DONOR_MIN}, baseline > {BASE_MIN} ps, E in {E_RANGE}, "
      f"tau > {TAU_MIN_VALID} ps at t1/t2")
print("Cells with finite E -> after QC:",
      {n: f"{n_before[n]} -> {len(frames[n])}" for n in frames})
print("=" * 70)

pd.concat(frames.values(), ignore_index=True).to_csv(OUT_DIR / "binning_cells.csv", index=False)

# ---- 1) distribution comparison ----
rows = []
for n, g in frames.items():
    rows.append({"binning": n, "n_cells": len(g), "n_fov": g["position"].nunique(),
                 "E1_median": g["E1"].median(), "E1_rSD": robust_sd(g["E1"]),
                 "E2_median": g["E2"].median(), "E2_rSD": robust_sd(g["E2"]),
                 "cov_t1": g["cov1"].median(), "cov_t2": g["cov2"].median(),
                 "area_px_median": g["area_px"].median()})
print("\n--- 1) distribution per binning ---")
print(pd.DataFrame(rows).round(3).to_string(index=False))


# ---- 2) FOV-bootstrap CI of the rSD ratio (2x2 / 1x1) ----
def boot_ratio(col):
    a, b = frames[2], frames[1]
    ga = [v[col].to_numpy() for _, v in a.groupby("position")]
    gb = [v[col].to_numpy() for _, v in b.groupby("position")]
    r = []
    for _ in range(N_BOOT):
        ia = rng.integers(0, len(ga), len(ga))
        ib = rng.integers(0, len(gb), len(gb))
        r.append(robust_sd(np.concatenate([ga[i] for i in ia]))
                 / robust_sd(np.concatenate([gb[i] for i in ib])))
    est = robust_sd(a[col]) / robust_sd(b[col])
    return est, *np.percentile(r, [2.5, 97.5])


print("\n--- 2) robust SD ratio (2x2 / 1x1), FOVs resampled ---")
ratio_rows = []
for col in ("E1", "E2"):
    est, lo, hi = boot_ratio(col)
    print(f"{col}: {est:.2f}  [95% CI {lo:.2f}, {hi:.2f}]")
    ratio_rows.append({"E": col, "ratio": est, "lo": lo, "hi": hi})
pd.DataFrame(ratio_rows).to_csv(OUT_DIR / "binning_ratio.csv", index=False)

# ---- 3) spatially matched cells ----
a, b = frames[1], frames[2]
pairs = []
for pos in sorted(set(a["position"]) & set(b["position"])):
    A, B = a[a["position"] == pos], b[b["position"] == pos]
    if A.empty or B.empty:
        continue
    tA, tB = cKDTree(A[["x", "y"]]), cKDTree(B[["x", "y"]])
    dAB, iAB = tB.query(A[["x", "y"]])      # nearest 2x2 cell for each 1x1 cell
    dBA, iBA = tA.query(B[["x", "y"]])      # and the reverse
    for ia, (dist, jb) in enumerate(zip(dAB, iAB)):
        ra, rb = A.iloc[ia], B.iloc[jb]
        ratio = ra["area_px"] / rb["area_px"]
        tol = 0.5 * np.sqrt(ra["area_px"])                    # half a cell width
        if iBA[jb] == ia and dist < tol and AREA_RATIO[0] < ratio < AREA_RATIO[1]:
            pairs.append((ra["E1"], rb["E1"], ra["E2"], rb["E2"]))
m = pd.DataFrame(pairs, columns=["E1_1x1", "E1_2x2", "E2_1x1", "E2_2x2"])
print("\n--- 3) matched cells ---")
print(f"Matched: {len(m)} ({100 * len(m) / max(min(len(a), len(b)), 1):.0f} % of the smaller set)")
if len(m):
    print("rSD on matched cells:", {c: round(robust_sd(m[c]), 3) for c in m.columns})
    print("median paired difference (2x2 - 1x1): "
          f"E1 {np.median(m.E1_2x2 - m.E1_1x1):.3f}, "
          f"E2 {np.median(m.E2_2x2 - m.E2_1x1):.3f}")
m.to_csv(OUT_DIR / "binning_matched.csv", index=False)