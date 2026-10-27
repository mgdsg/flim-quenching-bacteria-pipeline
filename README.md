# FLIM Bacteria Analysis Pipeline

A four-step Python pipeline for analysing **fluorescence lifetime imaging (FLIM)** data of bacteria acquired on a Leica microscope (`.lif` files). It goes from raw FLIM files to per-cell lifetime-based efficiency (E), statistics, publication-ready figures and an interactive viewer for inspecting individual cells.

> **Status:** research code, shared as-is. Please check results against your own data before relying on them.

---

## What the pipeline does

```
 raw .lif files
      │
      ▼
 01_extract_phasor_lifetimes.py   →  lifetime + intensity TIFF images
      │
      ▼
 02_segment_cells_cellpose.py     →  cell masks + per-cell feature tables (CSV)
      │
      ▼
 03_analyze_lifetime_efficiency.py →  QC, efficiency (E), statistics, figures
      │
      ▼
 04_interactive_cell_viewer.py    →  click a cell in a plot to see its images
```

| Step | Script | What it does | Main output |
|------|--------|--------------|-------------|
| 1 | `01_extract_phasor_lifetimes.py` | Reads Leica `.lif` FLIM files, optionally bins pixels, calibrates the phasor data, and calculates apparent lifetimes (phase τφ and modulation τm). | `*_ptau.tif`, `*_mtau.tif`, `*_i.tif`, diagnostic plots, `summary_per_file_channel_time.csv` |
| 2 | `02_segment_cells_cellpose.py` | Aligns time points (t0, t1, t2) to t0, segments bacteria with Cellpose-SAM, and measures morphology, intensity and lifetime per cell. | `*_labels.tif`, overlay images, `*_bacteria_features_all_tiles.csv` |
| 3 | `03_analyze_lifetime_efficiency.py` | Combines the CSV tables from all conditions, applies quality-control filters, optionally normalises to a reference condition, computes lifetime-based efficiency (E1, E2, ΔE; E = 1 − τ/τ₀, where τ₀ is the baseline lifetime), runs statistics (cell level and field-of-view level) and makes figures. | `valid_cells.csv`, `df_long.csv`, statistics tables, figures, `run_config.json` |
| 4 | `04_interactive_cell_viewer.py` | Shows an E1 vs E2 scatter plot. Clicking a point opens the intensity, lifetime and efficiency image crops of that cell. Read-only: it does not change any files. | Interactive window only |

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

All four scripts were developed and run in the following environment (Windows 11, Anaconda, Spyder 6.1.4):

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

## How to use it

All scripts are run **in order**. Each one asks you for what it needs through pop-up windows (choose a folder, enter settings), so you do not need to edit paths in the code.

The scripts are written in "cells" (`#%%` markers) and are designed to be run in **Spyder**, but they can also be run from a terminal with `python script_name.py`.

### Step 1 – Extract lifetimes

```bash
python 01_extract_phasor_lifetimes.py
```

- Choose the folder with your `.lif` files and a pixel-binning factor.
- Time points are read from the file names (e.g. `..._t0`, `..._t1`, `..._t2`).
- Results are saved in a folder named `<sample_name> <binning>x<binning>`.
- Lifetimes in the TIFF files are in **picoseconds**.

### Step 2 – Segment cells

```bash
python 02_segment_cells_cellpose.py
```

- Choose the folder with the TIFF files from step 1.
- Expected file naming: `<prefix>_<timepoint>_<position>_<channel>.tif`, for example `sampleA_t0_p1_ch0_ptau.tif`.
- t0 is required for every position; t1, t2 and channel 1 are optional.
- Uses the same binning factor as in step 1.

### Step 3 – Analyse and plot

```bash
python 03_analyze_lifetime_efficiency.py
```

- Choose the folder containing the CSV files from step 2 (one CSV per condition/dataset, all in one folder).
- A settings window lets you choose dark/light plots, normalisation mode (none / pre / post), the reference condition and the lifetime type (phase `ptau` or modulation `mtau`).
- The output folder is named automatically from your settings, so different runs never overwrite each other.
- Quality-control thresholds (e.g. `DONOR_THRESHOLD`, `BASELINE_THRESHOLD`, `ACCEPTOR_DETECTION_THRESHOLD`) are set near the top of the script and **should be adjusted to your own microscope and samples**.

### Step 4 – Explore cells interactively

> ⚠️ **This script needs the Qt graphics backend.** In Spyder, go to *Tools → Preferences → IPython console → Graphics → Backend* and choose **Qt5**, then restart the console. Otherwise the click-to-inspect window will not work.

```bash
python 04_interactive_cell_viewer.py
```

- Select the folder with your raw TIFF files, the `valid_cells.csv` from step 3, and the folder with the `*_labels.tif` files from step 2.
- Click any point in the scatter plot to see that cell's images at each time point.

---

## Things to adapt for your own data

- **Condition names.** Some sample names (used for plot order and colours) are written directly in the script for step 3 (look for `DATASET_ORDER` and the colour dictionary near the top). Edit them to match your own conditions.
- **Thresholds.** The default thresholds are tuned to the original dataset. Step 3 can suggest data-driven values from your reference condition.
- **Acceptor.** The scripts refer to the acceptor dye as "ATTO". The logic works for any acceptor measured in channel 1.

---

## Repository contents

```
.
├── 01_extract_phasor_lifetimes.py
├── 02_segment_cells_cellpose.py
├── 03_analyze_lifetime_efficiency.py
├── 04_interactive_cell_viewer.py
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
