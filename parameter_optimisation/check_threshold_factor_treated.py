"""
Treated-condition control for the intensity-threshold factor (kappa)
====================================================================
Question: does masking dim pixels at kappa = 0.25 bias E in the treated
conditions, compared with kappa = 0?

Run once per set (ATTO set: 85 / 750).
The runs must be pipeline outputs with normalisation "none".
valid_cells.csv AND removed_cells.csv are read, and the QC
filters below are applied here, so the result does not depend on which
thresholds the pipeline run used. Keep the filters identical to the final
pipeline QC (donor >= , baseline > , tau > 1 ps, E range).

Outputs: console tables + CSVs in OUT_DIR.
"""

import numpy as np
import pandas as pd
from pathlib import Path

# Settings
runs = {0.25: r"C:\PATH\TO\thr0.25\flim_results_dark_none_ptau",
        0.0:  r"C:\PATH\TO\thr0\flim_results_dark_none_ptau"}
REF_K, CTRL_K = 0.25, 0.0          # selected kappa, control kappa

COND = "prefix"                    # condition column
TAU = "ptau"

DONOR_MIN, BASE_MIN = 85, 750      # ATTO set: 85, 750
E_RANGE = (-0.2, 1.2)
TAU_MIN_VALID = 1                  # ps, same as pipeline TAU_MIN_VALID
SHIFT_TOL = 0.02                   # limit used in the kappa benchmark
w
KEY = [COND, "position", "label"]  # a cell is unique only within condition
OUT_DIR = Path(runs[REF_K]).parent / "kappa_treated_check"
OUT_DIR.mkdir(exist_ok=True)

cols = ["position", "label", COND, "E1_median", "E2_median",
        "t0_ch0_i_median", f"t0_ch0_{TAU}_median",
        "t1_ch0_i_median", "t2_ch0_i_median",
        f"t1_ch0_{TAU}_median", f"t2_ch0_{TAU}_median",
        f"t1_ch0_{TAU}_coverage", f"t2_ch0_{TAU}_coverage"]
COV1, COV2 = cols[-2], cols[-1]


# Loading
def load(folder):
    d = pd.concat([pd.read_csv(Path(folder) / "valid_cells.csv"),
                   pd.read_csv(Path(folder) / "removed_cells.csv")],
                  ignore_index=True)
    missing = [c for c in cols if c not in d.columns]
    if missing:
        raise KeyError(f"{folder}: missing columns {missing}")
    return d[cols].replace([np.inf, -np.inf], np.nan)


def qc(d):
    """Same criteria as the final pipeline QC (no coverage criterion)."""
    d = d.dropna(subset=["E1_median", "E2_median"])
    ok = ((d["t0_ch0_i_median"] >= DONOR_MIN)
          & (d[f"t0_ch0_{TAU}_median"] > BASE_MIN)
          & (d["t1_ch0_i_median"] > 0) & (d["t2_ch0_i_median"] > 0)
          & (d[f"t1_ch0_{TAU}_median"] > TAU_MIN_VALID)
          & (d[f"t2_ch0_{TAU}_median"] > TAU_MIN_VALID)
          & d["E1_median"].between(*E_RANGE)
          & d["E2_median"].between(*E_RANGE))
    return d[ok]


frames = []
for k, folder in runs.items():
    d = qc(load(folder)).assign(kappa=k)
    dup = d.duplicated(KEY)
    if dup.any():
        raise ValueError(f"kappa={k}: {int(dup.sum())} duplicated cell keys "
                         f"({KEY}); check that the runs contain one row per cell")
    frames.append(d)
allr = pd.concat(frames, ignore_index=True)

# 0) Cells entering the check
idx = {k: allr[allr.kappa == k].set_index(KEY).index for k in runs}
both = idx[REF_K].intersection(idx[CTRL_K])
print("=" * 70)
print(f"Set filters: donor t0 >= {DONOR_MIN}, baseline > {BASE_MIN} ps, "
      f"E in {E_RANGE}, tau > {TAU_MIN_VALID} ps at t1/t2")
print("=" * 70)
cnt = pd.DataFrame({
    f"pass k={REF_K}": idx[REF_K].to_frame(index=False).groupby(COND).size(),
    f"pass k={CTRL_K}": idx[CTRL_K].to_frame(index=False).groupby(COND).size(),
    "pass both (analysed)": both.to_frame(index=False).groupby(COND).size(),
}).fillna(0).astype(int)
cnt.loc["TOTAL"] = cnt.sum()
print(cnt.to_string())
cnt.to_csv(OUT_DIR / "0_cell_counts.csv")

allr = allr.set_index(KEY).loc[
    allr.set_index(KEY).index.isin(both)].reset_index()

# 1) Coverage, both kappa values
rows = []
for k in runs:
    for cond, g in allr[allr.kappa == k].groupby(COND):
        for t, c in (("t1", COV1), ("t2", COV2)):
            v = g[c]
            rows.append({"kappa": k, COND: cond, "time": t, "n": len(v),
                         "median": v.median(), "p10": v.quantile(0.10),
                         "frac<0.9": (v < 0.9).mean(),
                         "frac<0.5": (v < 0.5).mean()})
cov = pd.DataFrame(rows).round(3)
print("\n--- 1) lifetime coverage per condition ---")
print(cov.to_string(index=False))
cov.to_csv(OUT_DIR / "1_coverage.csv", index=False)

# 2) Paired shift in E per cell
vals = ["E1_median", "E2_median", COV1, COV2]
w = allr.pivot(index=KEY, columns="kappa", values=vals)
wf = w.copy()
wf.columns = [f"{a}_k{b:g}" for a, b in wf.columns]
wf.reset_index().to_csv(OUT_DIR / "paired_cells.csv", index=False)

rows = []
for cond, g in w.groupby(level=COND):
    for E in ("E1_median", "E2_median"):
        d = (g[(E, CTRL_K)] - g[(E, REF_K)]).dropna()
        by_fov = d.groupby(level="position").median()
        a = d.abs()
        rows.append({COND: cond, "E": E[:2], "n": len(d),
                     f"E median (k={REF_K})": g[(E, REF_K)].median(),
                     "median shift": d.median(),
                     "FOV shift min": by_fov.min(),
                     "FOV shift max": by_fov.max(),
                     "p95 |shift|": a.quantile(0.95),
                     "max |shift|": a.max(),
                     f"frac |shift|>{SHIFT_TOL}": (a > SHIFT_TOL).mean()})
shift = pd.DataFrame(rows).round(3)
print(f"\n--- 2) paired shift: E(k={CTRL_K}) - E(k={REF_K}), same cells ---")
print(shift.to_string(index=False))
shift.to_csv(OUT_DIR / "2_paired_shift.csv", index=False)

# 3) Does the shift sit in low-coverage cells?
bins = [0, 0.5, 0.9, 0.99, 1.0]
rows = []
for E, cv in (("E1_median", COV1), ("E2_median", COV2)):
    x = pd.DataFrame({"shift": w[(E, CTRL_K)] - w[(E, REF_K)],
                      "cov": w[(cv, REF_K)]}).dropna()
    x["covbin"] = pd.cut(x["cov"], bins, include_lowest=True)
    for (cond, b), g in x.groupby([x.index.get_level_values(COND), "covbin"],
                                  observed=True):
        rows.append({"E": E[:2], COND: cond, "coverage bin (k=%g)" % REF_K: str(b),
                     "n": len(g), "median shift": g["shift"].median(),
                     f"frac |shift|>{SHIFT_TOL}": (g["shift"].abs() > SHIFT_TOL).mean()})
bycov = pd.DataFrame(rows).round(3)
print("\n--- 3) shift by coverage bin ---")
print(bycov.to_string(index=False))
bycov.to_csv(OUT_DIR / "3_shift_by_coverage.csv", index=False)

# 4) The cells that really move
parts = []
for E, cv in (("E1_median", COV1), ("E2_median", COV2)):
    d = (w[(E, CTRL_K)] - w[(E, REF_K)])
    sel = d[d.abs() > SHIFT_TOL]
    if sel.empty:
        continue
    p = pd.DataFrame({"E": E[:2], "shift": sel,
                      f"E k={REF_K}": w.loc[sel.index, (E, REF_K)],
                      f"E k={CTRL_K}": w.loc[sel.index, (E, CTRL_K)],
                      f"cov k={REF_K}": w.loc[sel.index, (cv, REF_K)],
                      f"cov k={CTRL_K}": w.loc[sel.index, (cv, CTRL_K)]})
    parts.append(p)
big = (pd.concat(parts).sort_values("shift") if parts else pd.DataFrame())
print(f"\n--- 4) cells with |shift| > {SHIFT_TOL}: {len(big)} "
      f"(rows, E1 and E2 counted separately) ---")
if len(big):
    print(big.round(3).to_string())
    big.round(4).to_csv(OUT_DIR / "4_large_shift_cells.csv")
    print("\nOpen the first and last rows in the viewer: is the lifetime panel "
          "a handful of pixels at k=0.25?")

# 5) One-line summary 
print("\n--- 5) Summary ---")
for E in ("E1", "E2"):
    s = shift[shift["E"] == E]
    print(f"{E}: median shift range across conditions "
          f"{s['median shift'].min():.3f} to {s['median shift'].max():.3f}; "
          f"max fraction of cells with |shift|>{SHIFT_TOL}: "
          f"{s[f'frac |shift|>{SHIFT_TOL}'].max()*100:.1f} %")
print(f"\nTables saved in {OUT_DIR}")