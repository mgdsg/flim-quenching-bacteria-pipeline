"""
Choice of the intensity-threshold factor (kappa) on the reference condition
===========================================================================
Question: which kappa should be used for the phasor step?

Run once per set, on the REFERENCE condition only (Saline for the
Controls set, PNA for the ATTO set), where no change in donor lifetime is
expected, so the spread of E reflects measurement noise.

Inputs: one complete pipeline output per kappa (phasor -> segmentation ->
quantification, normalisation "none", same segmentation and binning).
Segmentation does not depend on kappa, so the same cells are compared; they
are matched by (condition, position, label).

valid_cells.csv AND removed_cells.csv are read and the QC filters below are
applied here, so the result does not depend on the thresholds of the
pipeline runs. A cell is kept only if it passes in EVERY kappa run.
Keep the filters identical to the final pipeline QC.

Per kappa: number of cells, median and robust SD (1.4826 x MAD) of E1 and E2,
median lifetime coverage, share of cells with coverage < 0.9.

Decision rule:
  acceptable : robust SD of E2 within SD_TOL of that at REF_K (two-sided
               ratio), and the medians of E1 and E2 shifted by less than
               SHIFT_TOL relative to REF_K;
  selected   : the highest acceptable kappa whose median coverage has
               saturated (>= COV_SAT at both t1 and t2).
"""

import numpy as np
import pandas as pd
from pathlib import Path

# Settings
base = r"Base_Path"
runs = {1.0:  rf"{base}\PNA 1x1 thr1\flim_results_dark_none_ptau",          # PNA
        0.5:  rf"{base}\PNA 1x1 thr0.5\flim_results_dark_none_ptau",
        0.25: rf"{base}\PNA 1x1 thr0.25\flim_results_dark_none_ptau",
        0.1:  rf"{base}\PNA 1x1 thr0.1\flim_results_dark_none_ptau",
        0.05: rf"{base}\PNA 1x1 thr0.05\flim_results_dark_none_ptau",
        0.0:  rf"{base}\PNA 1x1 thr0\flim_results_dark_none_ptau"}
# runs = {1.0:  rf"{base}\Saline 1x1 thr1\flim_results_dark_none_ptau",     # Saline
#         0.5:  rf"{base}\Saline 1x1 thr0.5\flim_results_dark_none_ptau",
#         0.25: rf"{base}\Saline 1x1 thr0.25\flim_results_dark_none_ptau",
#         0.1:  rf"{base}\Saline 1x1 thr0.1\flim_results_dark_none_ptau",
#         0.05: rf"{base}\Saline 1x1 thr0.05\flim_results_dark_none_ptau",
#         0.0:  rf"{base}\Saline 1x1 thr0\flim_results_dark_none_ptau"}

LEICA = 100                        # Leica threshold in counts: 100 (ATTO set), 5 (Controls set)
REF_NAME = None                    # e.g. "PNA" if the csv holds several conditions
TAU = "ptau"
COND = "prefix"

DONOR_MIN, BASE_MIN = 85, 750      # 85, 750 for PNA; 160, 2500 for Saline
E_RANGE = (-0.2, 1.2)
TAU_MIN_VALID = 1                  # ps

REF_K = 1.0                        # kappa the others are compared with
SD_TOL = 0.15                      # robust SD of E2 within 15 % of REF_K
SHIFT_TOL = 0.02                   # median E shift limit
COV_SAT = 0.99                     # coverage regarded as saturated

KEY = [COND, "position", "label"]
OUT_DIR = Path(runs[REF_K]).parent / "kappa_benchmark"
OUT_DIR.mkdir(exist_ok=True)

cols = [COND, "position", "label", "area", "E1_median", "E2_median",
        "t0_ch0_i_median", f"t0_ch0_{TAU}_median",
        "t1_ch0_i_median", "t2_ch0_i_median",
        f"t1_ch0_{TAU}_median", f"t2_ch0_{TAU}_median",
        f"t1_ch0_{TAU}_coverage", f"t2_ch0_{TAU}_coverage"]
COV1, COV2 = cols[-2], cols[-1]


# Helpers
def robust_sd(v):
    v = np.asarray(v, float)
    v = v[np.isfinite(v)]
    return 1.4826 * np.median(np.abs(v - np.median(v)))


def qc(d):
    """Same criteria as the final pipeline QC (no coverage criterion)."""
    d = d.dropna(subset=["E1_median", "E2_median"])
    ok = ((d["t0_ch0_i_median"] >= DONOR_MIN)
          & (d[f"t0_ch0_{TAU}_median"] > BASE_MIN)
          & (d["t1_ch0_i_median"] > 0) & (d["t2_ch0_i_median"] > 0)
          & (d[f"t1_ch0_{TAU}_median"] > TAU_MIN_VALID)
          & (d[f"t2_ch0_{TAU}_median"] > TAU_MIN_VALID)
          & d["E1_median"].between(*E_RANGE) & d["E2_median"].between(*E_RANGE))
    return d[ok]


# Loading
frames, n_pass = [], {}
for k, folder in runs.items():
    d = pd.concat([pd.read_csv(Path(folder) / "valid_cells.csv"),
                   pd.read_csv(Path(folder) / "removed_cells.csv")],
                  ignore_index=True)
    miss = [c for c in cols if c not in d.columns]
    if miss:
        raise KeyError(f"kappa={k}: missing columns {miss}")
    if REF_NAME is not None:
        d = d[d[COND] == REF_NAME]
    d = qc(d[cols].replace([np.inf, -np.inf], np.nan)).assign(factor=k)
    if d.duplicated(KEY).any():
        raise ValueError(f"kappa={k}: duplicated cell keys {KEY}")
    n_pass[k] = len(d)
    frames.append(d)
allr = pd.concat(frames, ignore_index=True)

# cells that pass QC in every run
n_f = allr.groupby(KEY)["factor"].nunique()
matched = n_f[n_f == len(runs)].index
allr = allr.set_index(KEY).loc[matched].reset_index()

# same segmentation across runs
assert allr.groupby(KEY)["area"].nunique().max() == 1, "labels differ between runs"
allr.to_csv(OUT_DIR / "kappa_benchmark_cells.csv", index=False)

print("=" * 70)
print(f"QC: donor t0 >= {DONOR_MIN}, baseline > {BASE_MIN} ps, E in {E_RANGE}, "
      f"tau > {TAU_MIN_VALID} ps at t1/t2")
print("Cells passing QC per kappa:", {k: n_pass[k] for k in runs})
print(f"Cells passing in every run (analysed): {len(matched)}")
print("=" * 70)

# Summary
rows = []
for k in runs:
    g = allr[allr.factor == k]
    rows.append({"kappa": k, "cutoff_counts": k * LEICA, "n_cells": len(g),
                 "E1_median": g["E1_median"].median(), "E1_rSD": robust_sd(g["E1_median"]),
                 "E2_median": g["E2_median"].median(), "E2_rSD": robust_sd(g["E2_median"]),
                 "cov_t1": g[COV1].median(), "cov_t2": g[COV2].median(),
                 "frac_cov<0.9_t1": (g[COV1] < 0.9).mean(),
                 "frac_cov<0.9_t2": (g[COV2] < 0.9).mean()})
out = pd.DataFrame(rows).set_index("kappa")
print(out.round(3).to_string())
out.round(4).to_csv(OUT_DIR / "kappa_benchmark.csv")

# Decision
ref = out.loc[REF_K]
res = pd.DataFrame({
    "E1_rSD_ratio": out["E1_rSD"] / ref["E1_rSD"],
    "E2_rSD_ratio": out["E2_rSD"] / ref["E2_rSD"],
    "E1_median_shift": out["E1_median"] - ref["E1_median"],
    "E2_median_shift": out["E2_median"] - ref["E2_median"]})
res["acceptable"] = ((res["E2_rSD_ratio"] - 1).abs() <= SD_TOL) \
    & (res["E1_median_shift"].abs() < SHIFT_TOL) \
    & (res["E2_median_shift"].abs() < SHIFT_TOL)
res["coverage_saturated"] = (out["cov_t1"] >= COV_SAT) & (out["cov_t2"] >= COV_SAT)
print(f"\n--- decision rule (vs kappa = {REF_K}: rSD within {SD_TOL:.0%}, "
      f"median shift < {SHIFT_TOL}, coverage >= {COV_SAT}) ---")
print(res.round(3).to_string())
cand = res.index[res["acceptable"] & res["coverage_saturated"]]
if len(cand):
    sel = max(cand)
    print(f"\nSelected kappa = {sel} (cutoff {sel * LEICA:g} counts)")
else:
    print("\nNo kappa is both acceptable and saturated: revisit the criteria "
          "or the filters.")
res.round(4).to_csv(OUT_DIR / "kappa_decision.csv")
print(f"\nTables saved in {OUT_DIR}")