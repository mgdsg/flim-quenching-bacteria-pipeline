# FLIM Quenching Bacteria Pipeline

A Python pipeline for analysing **fluorescence lifetime imaging (FLIM)** data of bacteria acquired on a Leica microscope (`.lif` files). It goes from raw FLIM files to per-cell lifetime-based efficiency, statistics, publication-ready figures and an interactive viewer for inspecting individual cells. Four helper scripts are included for choosing the analysis parameters (intensity-threshold factor and pixel binning) in a documented, data-driven way.

> **Status:** research code, shared as-is. Please check results against your own data before relying on them.

---

## What the pipeline does

```
 raw .lif files
      │
      ▼
 01_extract_phasor_lifetimes.py     →  lifetime + intensity TIFF images
      │
      ▼
 02_segment_cells_cellpose.py       →  cell masks + per-cell feature tables (CSV)
      │
      ▼
 03_analyze_lifetime_efficiency.py  →  QC, efficiency (E), statistics, figures
      │
      ▼
 04_interactive_cell_viewer.py      →  click a cell in a plot to see its images

 parameter_optimisation/            →  optional: choose threshold factor and binning
```

| Step | Script | What it does | Main output |
|------|--------|--------------|-------------|
| 1 | `01_extract_phasor_lifetimes.py` | Reads Leica `.lif` FLIM files, optionally bins pixels, rejects dim pixels with an intensity threshold (Leica threshold × a user-chosen **threshold factor**), calibrates the phasor data, and calculates apparent lifetimes (phase τφ and modulation τm). | `*_ptau.tif`, `*_mtau.tif`, `*_i.tif`, diagnostic plots, `summary_per_file_channel_time.csv` |
| 2 | `02_segment_cells_cellpose.py` | Aligns time points (t0, t1, t2) to t0, segments bacteria with Cellpose-SAM, and measures morphology, intensity, lifetime and **lifetime coverage** per cell. | `*_labels.tif`, overlay images, `*_bacteria_features_all_tiles.csv` |
| 3 | `03_analyze_lifetime_efficiency.py` | Combines the CSV tables from all conditions, applies quality-control filters, optionally normalises to a reference condition, computes lifetime-based efficiency (E1, E2, ΔE; E = 1 − τ/τ₀, where τ₀ is the baseline lifetime), runs statistics (cell level and field-of-view level) and makes figures. | `valid_cells.csv`, `removed_cells.csv`, statistics tables, figures, `run_config.json` |
| 4 | `04_interactive_cell_viewer.py` | Shows an E1 vs E2 scatter plot. Clicking a point opens the intensity, lifetime and efficiency image crops of that cell. Read-only: it does not change any files. | Interactive window only |

### Key concepts

- **Threshold factor (κ, "kappa").** Pixels dimmer than *(Leica intensity threshold × κ)* are removed before lifetimes are calculated. κ = 1 is the instrument default; smaller values keep more dim pixels per cell but add lifetime noise. The same κ must be used for all conditions.
- **Lifetime coverage.** The fraction of a cell's pixels that still have a valid lifetime after thresholding. Low coverage means the cell's median lifetime rests on only a small part of the cell. Script 2 records it; script 3 can use it as an optional QC filter (`MIN_COVERAGE`).
- **Binning factor.** Spatial pixel binning applied in step 1 (1 = none, 2 = 2×2). Steps 1 and 2 must use the same factor.

### A note on terminology

In the scripts and outputs, **"donor"** refers to imaging **channel 0 (ch0)** and **"acceptor"** refers to **channel 1 (ch1)**. These are labels for the two channels, used for naming columns, thresholds and plots. The pipeline itself only measures fluorescence lifetimes and intensities in each channel and computes the lifetime-based efficiency **E = 1 − τ/τ₀**; it makes no assumption about the underlying mechanism.

---

## Installation

You need **Python 3.12** (the version the pipeline was developed and tested with). If you are new to Python, the easiest way to get everything is [Anaconda](https://www.anaconda.com/download), which includes the Spyder editor.

1. Download this repository (green **Code** button → **Download ZIP**, then unzip it), or clone it with Git.
2. Open a terminal (on Windows: *Anaconda Prompt*) in the repository folder and create the environment from the provided file:

```bash
conda env create -f environment.yml
conda activate flimenv
```

3. **PyTorch (needed by Cellpose).** If you have an NVIDIA GPU, install the CUDA build of PyTorch by following the selector at [pytorch.org](https://pytorch.org/get-started/locally/). The tested version was `torch 2.5.1` with CUDA 12.1. Without a GPU, the default CPU version works.
4. Open Spyder from this environment and run the scripts in order (see below).

Notes:

- Step 2 is written to use a **GPU** (`gpu=True` in the script). If your computer has no compatible GPU, open the script and change it to `gpu=False`. It will run, but more slowly.
- `tkinter` (used for the pop-up folder/settings windows) is included with the Python installed by conda.
- **PyQt5** is only needed for step 4 (the interactive viewer).

---

## Tested environment

All scripts were developed and run in the following environment (Windows 11, Anaconda, Spyder 6.1.4):

| Component | Version |
|-----------|---------|
| Python | 3.12.13 |
| PhasorPy | 0.8 |
| liffile | 2026.4.11 |
| imagecodecs | 2026.3.6 |
| tifffile | 2026.4.11 |
| NumPy | 2.4.3 |
| pandas | 3.0.2 |
| SciPy | 1.17.1 |
| scikit-image | 0.26.0 |
| scikit-learn | 1.8.0 |
| Matplotlib | 3.10.8 |
| seaborn | 0.13.2 |
| Pillow | 12.1.1 |
| Cellpose (Cellpose-SAM) | 4.1.1 |
| PyTorch | 2.5.1 + CUDA 12.1 |
| PyQt5 | 5.15.11 |
| Spyder | 6.1.4 |

**Hardware:** NVIDIA GeForce RTX 3070 Laptop GPU (Cellpose ran on the GPU).

Newer or older versions may well work, but if something behaves differently, try matching these versions first.

---

## How to use it

Scripts 1–4 are run **in order**. Each one asks for what it needs through pop-up windows (choose a folder, enter settings), so you do not need to edit paths in the code. The scripts are written in "cells" (`#%%` markers) and are designed to be run in **Spyder**, but they can also be run from a terminal with `python script_name.py`.

### Step 1 – Extract lifetimes

```bash
python 01_extract_phasor_lifetimes.py
```

- Choose the folder with your `.lif` files, a **binning factor**, and the **threshold factor** (κ).
- Time points are read from the file names (e.g. `..._t0`, `..._t1`, `..._t2`).
- Results are saved in a folder named `<sample_name> <binning>x<binning> thr<factor>`, for example `Sample 1x1 thr0.25`.
- Lifetimes in the TIFF files are in **picoseconds**. Pixels that fail the intensity threshold (or have no valid lifetime) are saved as **0**, which means "no data", not a measured lifetime of 0 ps.

### Step 2 – Segment cells

```bash
python 02_segment_cells_cellpose.py
```

- Choose the TIFF folder from step 1.
- Expected file naming: `<prefix>_<timepoint>_<position>_<channel>.tif`, for example `sampleA_t0_p1_ch0_ptau.tif`.
- t0 is required for every position; t1, t2 and channel 1 are optional.
- The binning factor and threshold factor are **pre-filled from the folder name** created in step 1. Check them before accepting.
- The threshold factor is only recorded in the output tables; it does not change the segmentation.

### Step 3 – Analyse and plot

```bash
python 03_analyze_lifetime_efficiency.py
```

- Choose the folder containing the CSV files from step 2 (one CSV per condition/dataset, all in one folder).
- A settings window lets you choose dark/light plots, normalisation mode (none / pre / post), the reference condition and the lifetime type (phase `ptau` or modulation `mtau`).
- The output folder is named automatically from your settings (for example `flim_results_dark_none_ptau`), so different runs never overwrite each other.
- Quality-control thresholds (`DONOR_THRESHOLD`, `BASELINE_THRESHOLD`, `ACCEPTOR_DETECTION_THRESHOLD`, optional `MIN_COVERAGE`) are set near the top of the script and **must be adjusted to your own microscope and samples**. The values in the script are those of one dataset (see below).
- Figures include per-condition population (mixture-model) histograms with shared axis ranges, controlled by the `POP_*` settings near the top.
- Besides the figures, the script writes a human-readable `stats_report.txt` and a set of CSV tables. Statistics are reported at the cell level (descriptive) and at the **field-of-view (FOV) level** (inferential: tests on FOV medians and mixed models with FOV as a random effect), together with the fraction of ATTO-positive cells and of "responders" (cells whose E exceeds a threshold taken from the reference condition). Analyse each experimental set in its own folder, so that sets are not pooled in the same statistical comparisons.

### Step 4 – Explore cells interactively

> ⚠️ **This script needs the Qt graphics backend.** In Spyder, go to *Tools → Preferences → IPython console → Graphics → Backend* and choose **Qt5**, then restart the console. Otherwise the click-to-inspect window will not work.

```bash
python 04_interactive_cell_viewer.py
```

- Select the folder with your TIFF files from step 1, the `valid_cells.csv` from step 3, and the folder with the `*_labels.tif` files from step 2.
- Click any point in the scatter plot to see that cell's images at each time point.
- The lifetime and E rows show only pixels that are **inside the segmentation outline** and that **passed the intensity threshold** (pixels with no valid lifetime are shown in dark grey). The intensity rows are not masked, so signal just outside the outline (a halo around the cell) stays visible. Because lifetime coverage may be below 100 %, not every pixel inside the outline is necessarily available in the lifetime and E rows, so those tiles can show fewer pixels than the intensity tiles.

---

## Choosing the analysis parameters (optional)

The folder `parameter_optimisation/` contains four helper scripts used to choose the threshold factor κ and to check the effect of binning. They all work on the output of the main pipeline (`valid_cells.csv` and `removed_cells.csv` from step 3, run with normalisation **"none"**), and re-apply the same QC filters themselves, so the results do not depend on which thresholds each pipeline run used.

> **Unlike the main pipeline, these scripts have no pop-up windows.** Open each script and edit the `# Settings` block at the top: the folder paths (the `\PATH\TO\...` placeholders), the QC thresholds, and the reference condition.

Because the two datasets used in this work need different QC values, the scripts list both. For the ATTO-labelled dataset, the values were `DONOR_MIN = 85`, `BASE_MIN = 750`; for the Control dataset, they were `160` and `2500`.

| Script | Question it answers | How to run it |
|--------|--------------------|---------------|
| `pixel_noise_vs_intensity.py` | How noisy is a single pixel's lifetime as a function of its intensity? This shows what each κ cutoff removes. | Once per dataset, on the **reference condition**, with the **κ = 0** output (no pixel removed). |
| `select_threshold_factor.py` | Which κ should be used? Compares several κ values on the reference condition, where no change in lifetime is expected, so the spread of E reflects measurement noise. A rule picks the highest κ that keeps the spread and median E stable while lifetime coverage is saturated. | Once per dataset: one full pipeline output per κ value (for example 1, 0.5, 0.25, 0.1, 0.05, 0), same segmentation and binning. |
| `check_threshold_factor_treated.py` | Does the chosen κ (for example 0.25) bias E in the **treated** conditions compared with κ = 0? Reports coverage, the paired shift in E per cell, and the cells that move most. | Once per dataset, with the κ = 0.25 and κ = 0 outputs. |
| `compare_binning.py` | Does 2×2 binning reduce the cell-to-cell spread of E on the reference condition compared with 1×1? Cells are compared by distribution, by bootstrapped ratio of robust SDs, and by position-matched pairs. | Once per dataset, with one 1×1 and one 2×2 output at the same κ. |

A suggested order is: (1) run the main pipeline at several κ values on the reference condition, (2) `pixel_noise_vs_intensity.py` and `select_threshold_factor.py` to choose κ, (3) `check_threshold_factor_treated.py` to confirm the choice does not bias the treated conditions, and (4) `compare_binning.py` if you want to justify the binning factor. Then run the main pipeline on all conditions with the chosen values.

The scripts expect the folder names created by the main pipeline, for example `Sample 1x1 thr0.25\flim_results_dark_none_ptau`.

Outputs are printed to the console and saved as CSV tables next to the results (the folder is named in each script).

---

## Things to adapt for your own data

- **Condition names.** Some condition names (used for plot order and colours) are written directly in script 3 (look for `DATASET_ORDER`, `NORMALIZATION_REFERENCE` and the colour dictionary near the top). Conditions not listed there are added automatically, but you should edit the list to match your own.
- **Thresholds.** The default QC thresholds in script 3 and in the helper scripts are tuned to the original datasets. Step 3 can suggest data-driven values from your reference condition, but only run those suggestions **after** the threshold factor is fixed, because the lifetime-based suggestions depend on it.
- **Acceptor.** The scripts refer to the acceptor dye as "ATTO". The logic works for any acceptor measured in channel 1.

---

## Repository contents

```
.
├── 01_extract_phasor_lifetimes.py
├── 02_segment_cells_cellpose.py
├── 03_analyze_lifetime_efficiency.py
├── 04_interactive_cell_viewer.py
├── parameter_optimisation/
│   ├── pixel_noise_vs_intensity.py
│   ├── select_threshold_factor.py
│   ├── check_threshold_factor_treated.py
│   └── compare_binning.py
├── environment.yml
├── README.md
└── LICENSE
```

Raw microscopy data are **not** included in this repository.

---

## Citing this work

If you use this pipeline, please cite the underlying software it depends on:

- **PhasorPy** – Schneider, Gohlke, et al. (see the [PhasorPy documentation](https://www.phasorpy.org) for the current citation)
- **Cellpose** – Stringer, Wang, Michaelos & Pachitariu (see the [Cellpose repository](https://github.com/MouseLand/cellpose) for the current citation)

If this pipeline was used in a publication, add the reference here:

> *[Your name(s), title, journal, year, DOI]*

---

## Acknowledgements

<!-- Replace the text below with the exact acknowledgement wording and grant reference required by your FCT scholarship contract. -->

This work was supported by [Fundação para a Ciência e a Tecnologia (FCT)] through [doctoral grant reference number].

[Optional: thank your supervisor(s), your research unit/institute, collaborators, the microscopy facility, or anyone who contributed ideas, data or testing.]

---

## License

This project is released under the [MIT License](LICENSE).

## Contact

[Your name] – [your email or institutional page]
