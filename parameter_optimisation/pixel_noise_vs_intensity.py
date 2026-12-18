"""
Pixel-level noise of the phase lifetime versus intensity
========================================================
Run on the REFERENCE condition of one set, using the kappa = 0 phasor output
(so that no pixel is removed by the threshold), for T = "t1" and "t2".

For every cell: deviation of each pixel's tau from the cell median
(tau / median - 1), pixels with tau > 10 ps, cells with >= MIN_PIX such pixels.
Pixels are pooled across cells and binned by intensity.

Cells are selected with the same QC filters as the kappa benchmark, applied
here to valid_cells.csv + removed_cells.csv of the kappa = 0 run, so the
result does not depend on the thresholds used in that pipeline run.

Outputs: console tables + CSVs in the parent folder of tif_dir.
"""

import numpy as np
import pandas as pd
import tifffile as tf
from pathlib import Path
from scipy.ndimage import shift as nd_shift

# Settings
tif_dir = Path(r"C:\PATH\TO\PNA 1x1 thr0")                                 # phasor output (kappa = 0)
lab_dir = Path(r"C:\PATH\TO\segmentation output")                          # *_labels.tif
res_dir = Path(r"C:\PATH\TO\PNA 1x1 thr0\flim_results_dark_none_ptau")     # valid/removed csv
REF_NAME = None            # e.g. "PNA" if the csv holds several conditions; None = all
TAU = "ptau"

DONOR_MIN, BASE_MIN = 85, 750        # ATTO set: 85, 750; Saline set: 160, 2500
E_RANGE = (-0.2, 1.2)
TAU_MIN_VALID = 1

TAU_PIX_MIN = 10                     # ps, same >10 rule as the feature extraction
MIN_PIX = 20                         # pixels per cell
N_BINS = 12                          # intensity quantile bins
FIXED_EDGES = [0, 5, 10, 25, 50, 100, 200, 400, np.inf]   # counts; 25 = kappa 0.25 cutoff in ATTO Set
KAPPA_CUTOFFS = {"k=0.1": 10, "k=0.25": 25, "k=0.5": 50, "k=1": 100}   # ATTO Set (100 counts)

# Cell selection
def load_cells():
    d = pd.concat([pd.read_csv(res_dir / "valid_cells.csv"),
                   pd.read_csv(res_dir / "removed_cells.csv")], ignore_index=True)
    d = d.replace([np.inf, -np.inf], np.nan).dropna(subset=["E1_median", "E2_median"])
    if REF_NAME is not None:
        d = d[d["prefix"] == REF_NAME]
    ok = ((d["t0_ch0_i_median"] >= DONOR_MIN)
          & (d[f"t0_ch0_{TAU}_median"] > BASE_MIN)
          & (d["t1_ch0_i_median"] > 0) & (d["t2_ch0_i_median"] > 0)
          & (d[f"t1_ch0_{TAU}_median"] > TAU_MIN_VALID)
          & (d[f"t2_ch0_{TAU}_median"] > TAU_MIN_VALID)
          & d["E1_median"].between(*E_RANGE) & d["E2_median"].between(*E_RANGE))
    return d[ok]


def rsd(v):
    return 1.4826 * np.median(np.abs(v - np.median(v)))


def pooled_pixels(df, T):
    rel, inten = [], []
    n_cells = 0
    for (src, lf, sy, sx), g in df.groupby(
            [f"source_{T}", "labels_file", f"shift_{T}_y", f"shift_{T}_x"]):
        lab = tf.imread(lab_dir / Path(str(lf).replace("\\", "/")).name)
        i = nd_shift(tf.imread(tif_dir / f"{src}_ch0_i.tif").astype(float),
                     (sy, sx), mode="nearest")
        t = nd_shift(tf.imread(tif_dir / f"{src}_ch0_{TAU}.tif").astype(float),
                     (sy, sx), mode="nearest")
        for lbl in g["label"]:
            m = lab == lbl
            tv, iv = t[m], i[m]
            ok = tv > TAU_PIX_MIN
            if ok.sum() < MIN_PIX:
                continue
            rel.append(tv[ok] / np.median(tv[ok]) - 1)   # deviation from the cell's own median
            inten.append(iv[ok])
            n_cells += 1
    return np.concatenate(rel), np.concatenate(inten), n_cells


cells = load_cells()
print(f"Cells passing QC (donor >= {DONOR_MIN}, baseline > {BASE_MIN}, E in {E_RANGE}): {len(cells)}")
print(cells.groupby("prefix").size().to_string())

share_rows = []
for T in ("t1", "t2"):
    rel, inten, n_cells = pooled_pixels(cells, T)
    print("\n" + "=" * 78)
    print(f"{T}: {n_cells} cells, {len(rel)} pixels pooled")
    print("=" * 78)

    # A) intensity-quantile bins (same format as before + median I, rSD*sqrt(I))
    edges = np.unique(np.quantile(inten, np.linspace(0, 1, N_BINS + 1)))
    idx = np.digitize(inten, edges[1:-1])
    rows = []
    for b in range(len(edges) - 1):
        m = idx == b
        r, ii = rel[m], inten[m]
        mi = np.median(ii)
        s = rsd(r)
        rows.append({"I_lo": edges[b], "I_hi": edges[b + 1], "n": int(m.sum()),
                     "median_I": mi, "bias": np.median(r), "rSD": s,
                     "rSD*sqrt(I)": s * np.sqrt(mi)})
    A = pd.DataFrame(rows)
    print("A) quantile bins")
    print(A.round(3).to_string(index=False))
    c = A["rSD*sqrt(I)"]
    print(f"   rSD*sqrt(I): min {c.min():.2f}, median {c.median():.2f}, max {c.max():.2f}")
    A.round(4).to_csv(tif_dir.parent / f"pixel_noise_quantiles_{T}.csv", index=False)

    # B) fixed intensity bins, to read the noise at the kappa cutoffs
    rows = []
    for lo, hi in zip(FIXED_EDGES[:-1], FIXED_EDGES[1:]):
        m = (inten >= lo) & (inten < hi)
        if m.sum() < 50:
            continue
        r, ii = rel[m], inten[m]
        rows.append({"I_lo": lo, "I_hi": hi, "n": int(m.sum()),
                     "frac_of_pixels_%": 100 * m.mean(), "bias": np.median(r),
                     "rSD": rsd(r), "rSD*sqrt(medI)": rsd(r) * np.sqrt(np.median(ii))})
    B = pd.DataFrame(rows)
    print("\nB) fixed intensity bins (counts)")
    print(B.round(3).to_string(index=False))
    B.round(4).to_csv(tif_dir.parent / f"pixel_noise_fixed_{T}.csv", index=False)

    # C) what each kappa would remove (this run is kappa = 0)
    print("\nC) share of pooled pixels below each kappa cutoff")
    for name, cut in KAPPA_CUTOFFS.items():
        pct = 100 * np.mean(inten < cut)
        print(f"   {name:<7} cutoff {cut:>4} counts: {pct:5.1f} % of pixels")
        share_rows.append({"time": T, "kappa": name, "cutoff": cut, "pct_pixels": pct})
        
pd.DataFrame(share_rows).to_csv(tif_dir.parent / "pixel_noise_kappa_share.csv", index=False)