"""
Bacterial Segmentation and Feature Extraction Pipeline
=======================================================

Purpose
-------
Batch-process multi-timepoint TIFF files (FLIM intensity and lifetime
channels) to segment bacterial cells using Cellpose-SAM and extract
per-cell morphology, lifetime and intensity features. Timepoints are
registered to t0 inside the script; the registration shifts and the label
images are saved so that downstream tools can reproduce the alignment and
show the segmentation.

Input
-----
- Per-position TIFF files (raw, not pre-aligned) following the naming
  convention:
      <prefix>_<timepoint>_<position>_<channel>.tif
- Multiple imaging positions (e.g. p1 ... p6)
- Timepoints t0 (required) and optionally t1, t2
- Each timepoint may include separate intensity, phase-lifetime, and
  modulation-lifetime channels (e.g. ch0_i, ch0_ptau, ch0_mtau)

Processing
----------
- Interactive selection of the input folder
- Interactive entry of filename prefix, segmentation reference option,
  binning factor, background-subtraction, and Cellpose parameters
- The phasor intensity-threshold factor is entered (default read from the
  input folder name) and only recorded in the feature tables; it does not
  change the segmentation itself.  
- Drift correction of t1/t2 to the t0 reference: whole-pixel shift from
  phase cross-correlation of the ch0 intensity images, applied to every
  channel of the stack (scipy.ndimage.shift, mode="nearest"). The shift
  vector (y, x) is stored per position and timepoint.
- Optional Gaussian smoothing and rolling-ball background subtraction
- Segmentation reference image built from either:
    • the sum of all aligned timepoints ("combined")
    • the t0 image only
- Upscaling of the segmentation reference to reverse prior spatial
  binning, segmentation with Cellpose-SAM, and downscaling of labels
  back to the original image dimensions
- Per-cell morphology and per-channel intensity feature extraction, using
  the same labels for every timepoint (measured on the aligned images)
- Unique cell ID assignment across positions

Outputs
-------
For each position:
- RGB alignment preview (*_alignment_rgb.png)
- Segmentation reference image (*_<combined/t0_only>_image.png)
- Segmentation overlay (*_overlay.png)
- Label image (*_labels.tif): uint16, original image dimensions, t0 frame
- Per-position feature table (*_bacteria_features_full.csv)

Combined:
- All-position feature table (*_bacteria_features_all_tiles.csv)

Extra columns in the feature tables (used by the FLIM viewer)
- shift_t1_y, shift_t1_x, shift_t2_y, shift_t2_x: registration shift
  [pixels] applied to t1/t2 to bring them onto t0 (NaN if that timepoint
  is missing or was skipped because of a shape mismatch)
- labels_file: absolute path of the label image of that position
- label: the cell's integer value in that label image
- threshold_factor: intensity-threshold factor used in the phasor script
- t0/t1/t2_ch0/ch1_ptau/mtau_coverage: fraction of the cell's mask pixels
  with a valid lifetime (pixels removed by the intensity threshold are 0
  in the TIFFs). Low coverage = the cell's median lifetime rests on a small
  part of the cell.

Output directory
----------------
Results are saved to a user-named output folder inside the selected
input folder.

Requirements
------------
- Cellpose
- scikit-image
- scipy
- tifffile
- NumPy
- Pandas
- Matplotlib
- Tkinter

Notes
-----
- t0 is required for every position; positions without it are skipped.
- t1/t2 are optional; missing timepoints are handled gracefully.
- ch1 is optional at every timepoint: if ch1's TIFFs are absent, that
  timepoint still processes using ch0 only. A channel is only used if
  ALL of its files (intensity, phase lifetime, modulation lifetime)
  are present; a partially-present channel is skipped with a warning.
- Feature extraction ignores pixels with value <= 10 when computing
  per-channel mean/median (applies to intensity and lifetime channels).
- Coverage is computed from the same pixels > 10 rule, so it reflects the
  intensity threshold applied in the phasor script.
- Cell IDs are unique across positions ("<prefix>_<position>_<label>").
"""

#%%
# ============================================================
# ENVIRONMENT SETUP
# ============================================================
# Prevent OpenMP duplicate library issues
import os, sys, re
os.environ["KMP_DUPLICATE_LIB_OK"] = "TRUE"

#%%
# ============================================================
# IMPORT LIBRARIES
# ============================================================
# Numerical analysis
import numpy as np
import pandas as pd
# Plotting
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
# Image I/O
from tifffile import imread, imwrite
# Utility tools
from functools import reduce
# GUI
import tkinter as tk
from tkinter import filedialog, simpledialog
# Image processing
from skimage.measure import regionprops
from skimage.registration import phase_cross_correlation
from skimage.filters import gaussian
from skimage.restoration import rolling_ball
from skimage.transform import rescale, resize
from skimage.color import label2rgb
from scipy.ndimage import shift
# Cellpose segmentation
from cellpose import models
model = models.CellposeModel(gpu=True)

#%%
# ============================================================
# HELPER FUNCTIONS
# ============================================================

def pick_folder():
    root = tk.Tk()
    root.withdraw()
    folder = filedialog.askdirectory(title="Select folder with TIFF files")
    return folder

CHANNEL_SUFFIXES = ["i", "ptau", "mtau"]

def get_available_channel_files(t_index, p_index, channels):
    """
    Determine which of the given channels (e.g. ["ch0", "ch1"]) are
    actually present on disk for this timepoint/position, and return the
    flat list of "<channel>_<suffix>" tags to load (e.g. ["ch0_i",
    "ch0_ptau", "ch0_mtau"]).

    A channel is only included if ALL of its expected files (intensity,
    phase lifetime, modulation lifetime) exist. A channel that is
    entirely absent (e.g. ch1 was never acquired for this dataset) is
    skipped silently. A channel with SOME but not all of its files
    present is skipped with a warning, since loading a partial channel
    would corrupt the stack shape.
    """
    available = []
    for ch in channels:
        tags = [f"{ch}_{suf}" for suf in CHANNEL_SUFFIXES]
        paths = [os.path.join(base_path, f"{prefix}_{t_index}_{p_index}_{tag}.tif") for tag in tags]
        exists = [os.path.isfile(p) for p in paths]

        if all(exists):
            available.extend(tags)
        elif any(exists):
            missing = [tag for tag, ok in zip(tags, exists) if not ok]
            print_warning(f"{p_index} {t_index}: {ch} incomplete (missing {missing}) - skipping {ch}")
        # if none of the channel's files exist, it simply wasn't
        # acquired for this dataset - skip it without complaint

    return available

def build_stack(t_index, p_index, channels):
    stack = []
    for ch in channels:
        filepath = os.path.join(base_path, f"{prefix}_{t_index}_{p_index}_{ch}.tif")
        img = imread(filepath)
        stack.append(img)
    return np.stack(stack, axis=0)

def align_stack_to_reference(ref_image, stack):
    shift_vector, _, _ = phase_cross_correlation(ref_image, stack[0])
    aligned = np.zeros_like(stack)
    for i in range(stack.shape[0]):
        aligned[i] = shift(stack[i], shift_vector, mode='nearest')
    return aligned, shift_vector

def segment_with_cellpose_sam(image, diameter):
    if image.ndim != 2:
        raise ValueError("Input image must be 2D grayscale.")

    masks, flows, styles = model.eval(
        image,
        diameter=diameter,
        resample=False,
        augment=False,
        batch_size=1,
    )
    return masks

def show_and_save_rgb_alignment(img_r, img_g, img_b, rgb_filename):
    def norm01(x):
        x = x.astype(np.float32)
        x = x - np.min(x)
        xmax = np.max(x)
        if xmax > 0:
            x = x / xmax
        return x

    r = norm01(img_r)
    g = norm01(img_g)
    b = norm01(img_b)
    rgb = np.stack([r, g, b], axis=-1)

    plt.figure(figsize=(10, 10))
    plt.imshow(rgb)
    plt.axis("off")
    #plt.title(rgb_filename)
    plt.tight_layout()
    plt.savefig(rgb_filename, dpi=300) #, bbox_inches="tight")
    plt.show()

def show_and_save_overlay(label_image, overlay_filename):
    random_cmap = mcolors.ListedColormap(np.random.rand(256, 3))
    label_rgb = label2rgb(
        label_image,
        bg_label=0,
        colors=random_cmap.colors,
        bg_color=(0, 0, 0)
    )

    plt.figure(figsize=(10, 10))
    plt.imshow(label_rgb)
    plt.axis('off')
    #plt.title(overlay_filename)
    plt.tight_layout()
    plt.savefig(overlay_filename, dpi=300)
    plt.show()

def show_and_save_combined(combi_image, combi_filename):
    plt.figure(figsize=(10, 10))
    plt.imshow(combi_image, cmap='gray')
    plt.axis('off')
    #plt.title(combi_filename)
    plt.tight_layout()
    plt.savefig(combi_filename, dpi=300)
    plt.show()

def extract_features(label_img, stack, stack_name, ch_names):
    features = []

    for region in regionprops(label_img):
        data = {
            "label": region.label,
            "area": region.area,
            "perimeter": region.perimeter,
            "eccentricity": region.eccentricity,
            "solidity": region.solidity,
            "orientation": region.orientation,
            "circularity": 4 * np.pi * region.area / (region.perimeter ** 2 + 1e-6),
            "centroid_y": region.centroid[0],
            "centroid_x": region.centroid[1],
        }

        mask = label_img == region.label

        for i, ch_name in enumerate(ch_names):
            pixels = stack[i][mask]
            valid_pixels = pixels[pixels > 10]
            mean_intensity = np.mean(valid_pixels) if valid_pixels.size > 0 else 0
            median_intensity = np.median(valid_pixels) if valid_pixels.size > 0 else 0
            data[f"{stack_name}_{ch_name}_mean"] = mean_intensity
            data[f"{stack_name}_{ch_name}_median"] = median_intensity

            if ch_name.endswith(("ptau", "mtau")):
                data[f"{stack_name}_{ch_name}_coverage"] = (
                    float((pixels > 10).mean()) if pixels.size else 0.0
                )
        
        features.append(data)

    return pd.DataFrame(features)

def background_subtract(image, sigma, radius):
    if sigma > 0:
        image = gaussian(image, sigma=sigma)

    if radius > 0:
        background = rolling_ball(image, radius=radius)
        image = image - background
        image = np.maximum(image, 0)

    return image

def normalize_percentile(image, pmin=1, pmax=99):
    lo, hi = np.percentile(image, (pmin, pmax))
    image = (image - lo) / (hi - lo + 1e-6)
    return np.clip(image, 0, 1)

def print_header(title):
    """Print a consistent section header."""
    print("\n" + "=" * 60)
    print(title)
    print("=" * 60)

def print_step(message):
    """Print a normal processing step."""
    print(f"  {message}")

def print_success(message):
    """Print a successful processing message."""
    print(f"  ✓ {message}")

def print_warning(message):
    """Print a warning."""
    print(f"  ⚠ {message}")

def print_error(message):
    """Print an error."""
    print(f"  ✗ {message}")

#%%
# ============================================================
# USER INPUTS AND WORKING DIRECTORY
# ============================================================

# === STEP 1: SELECT INPUT FOLDER ===
base_path = pick_folder()
if not base_path:
    print("No folder selected. Exiting.")
    sys.exit()

os.chdir(base_path)

# === STEP 2: DEFINE FILE NAMING CONVENTIONS ===
root = tk.Tk()
root.withdraw()
prefix = simpledialog.askstring(
    "Input",
    "Enter the filename prefix (e.g., '8APNA Control'):",
    initialvalue="8APNA Control"
)
if not prefix:
    print("No prefix entered. Exiting.")
    sys.exit()

# === STEP 3: SEGMENTATION AND PROCESSING OPTIONS ===
root = tk.Tk()
root.withdraw()
seg_choice = simpledialog.askstring(
    "Segmentation reference",
    "Using a combined image across all timepoints (1) or t0 only (2)?\nEnter 1 or 2:",
    initialvalue="1"
)
if seg_choice not in ("1", "2"):
    print_warning("Invalid segmentation choice. Defaulting to combined image (1).")
    seg_choice = "1"

root = tk.Tk()
root.withdraw()

_folder = os.path.basename(base_path)

_mb = re.search(r"(\d+)x\1", _folder)                 # e.g. "Saline 2x2 thr0.5" -> 2
_mt = re.search(r"thr([0-9]*\.?[0-9]+)", _folder)     # e.g. "thr0.5" -> 0.5

default_binning = float(_mb.group(1)) if _mb else 1
default_thr = float(_mt.group(1)) if _mt else 1.0

binning_factor = simpledialog.askfloat(
    "Binning factor",
    "Previously used binning factor:",
    initialvalue=default_binning,
    minvalue=1
)

sigma = simpledialog.askfloat(
    "Background subtraction",
    "Gaussian sigma for background subtraction:",
    initialvalue=0,
    minvalue=0
)

radius = simpledialog.askinteger(
    "Background subtraction",
    "Rolling ball radius:",
    initialvalue=0,
    minvalue=0
)

diameter = simpledialog.askinteger(
    "Cellpose segmentation",
    "Estimated bacterial diameter (pixels).\nEnter 0 for automatic:",
    initialvalue=10,   # 10 for Controls set, 12 for ATTO set 
    minvalue=0
)

threshold_factor = simpledialog.askfloat(
    "Intensity threshold factor",
    "Threshold factor used in the phasor script (recorded in the csv):",
    initialvalue=default_thr,
    minvalue=0.0
)

if binning_factor is None or sigma is None or radius is None \
        or diameter is None or threshold_factor is None:
    print("Parameters not provided. Exiting.")
    sys.exit()

# === STEP 4: OUTPUT FOLDER ===
root = tk.Tk()
root.withdraw()

seg_label = "combined" if seg_choice == "1" else "t0"
diameter_label = "auto" if diameter == 0 else str(diameter)
default_output_name = (f"output - {seg_label} - cellpose - s={sigma} r={radius} "
                       f"d={diameter_label} thr={threshold_factor:g}")

output_name = simpledialog.askstring(
    "Output folder",
    "Enter name for output folder:",
    initialvalue=default_output_name
)
if not output_name:
    print("No output folder name entered. Exiting.")
    sys.exit()

output_path = os.path.join(base_path, output_name)
os.makedirs(output_path, exist_ok=True)

# === RUN CONFIGURATION SUMMARY ===
print_header("BACTERIAL SEGMENTATION AND FEATURE EXTRACTION")
print_step(f"Input folder   : {base_path}")
print_step(f"Prefix         : {prefix}")
print_step(f"Segmentation   : {'combined (all timepoints)' if seg_choice == '1' else 't0 only'}")
print_step(f"Binning factor : {binning_factor}x{binning_factor}")
print_step(f"Gaussian sigma : {sigma}")
print_step(f"Rolling ball r : {radius}")
print_step(f"Cell diameter  : {'auto' if diameter == 0 else diameter}")
print_step(f"Thr. factor    : {threshold_factor:g}")
print_step(f"Output folder  : {output_path}")

#%%
# ============================================================
# DATASET AND PROCESSING
# ============================================================
# Define positions
positions = ["p1", "p2", "p3", "p4", "p5", "p6"]

# Define timepoints and the channels that may be present at each one.
# ch1 is optional throughout: if its files are missing, the pipeline
# falls back to ch0 only for that timepoint instead of skipping it.
expected_channels = {
    "t0": ["ch0"],
    "t1": ["ch0", "ch1"],
    "t2": ["ch0", "ch1"],
}

print_step(f"Positions to process: {len(positions)} ({', '.join(positions)})")

# ============================================================
# MAIN PROCESSING LOOP
# ============================================================
# For each tile position:
# - Load stacks
# - Align images
# - Build segmentation reference image
# - Segment bacteria
# - Generate QC plots
# - Extract features
# - Export per-position CSV tables

all_results = []
n_positions = len(positions)

for pos_index, p_index in enumerate(positions, start=1):

    print_header(f"[{pos_index}/{n_positions}] Position: {p_index}")

    # === STEP 1: LOAD AND ALIGN IMAGE STACKS ===
    # Work out which channels are actually available at each timepoint
    # for THIS position, rather than assuming ch0+ch1 are always both
    # present. A timepoint is only dropped if none of its channels have
    # a complete set of files (e.g. ch0 itself is missing for t0).
    timepoint_channels = {
        t: get_available_channel_files(t, p_index, chs)
        for t, chs in expected_channels.items()
    }
    timepoint_channels = {t: chs for t, chs in timepoint_channels.items() if chs}

    if "t0" not in timepoint_channels:
        print_warning(f"Skipping {p_index}: t0 is required but missing.")
        continue

    available_timepoints = list(timepoint_channels.keys())

    for t in available_timepoints:
        chs_found = sorted({tag.split("_")[0] for tag in timepoint_channels[t]})
        print_step(f"Available: {t} -> channels {', '.join(chs_found)}")

    stacks = {t: build_stack(t, p_index, timepoint_channels[t]) for t in available_timepoints}

    ref = stacks["t0"][0]
    aligned = {"t0": stacks["t0"]}
    shifts = {"t0": (0.0, 0.0)} 

    for t in available_timepoints:
        if t == "t0":
            continue
        if stacks[t][0].shape != ref.shape:
            print_warning(f"Shape mismatch for {p_index} {t}")
            continue
        aligned[t], shifts[t] = align_stack_to_reference(ref, stacks[t]) 

    img_t0 = aligned["t0"][0]
    img_t1 = aligned["t1"][0] if "t1" in aligned else np.zeros_like(img_t0)
    img_t2 = aligned["t2"][0] if "t2" in aligned else np.zeros_like(img_t0)

    # === STEP 2: GENERATE RGB ALIGNMENT PREVIEW ===
    rgb_filename = os.path.join(output_path, f"{prefix}_{p_index}_alignment_rgb.png")
    show_and_save_rgb_alignment(img_t0, img_t1, img_t2, rgb_filename)
    print_success(f"Saved alignment preview: {os.path.basename(rgb_filename)}")

    # === STEP 3: BUILD SEGMENTATION REFERENCE IMAGE ===
    # Option 1: Combined image across all aligned timepoints
    # Option 2: t0-only reference image
    if seg_choice == "1":
        seg_image = np.zeros_like(ref)
        for t in aligned:
            seg_image += aligned[t][0]
        seg_label_desc = "combined"
    else:
        seg_image = aligned["t0"][0]
        seg_label_desc = "t0_only"

    # === STEP 4: BACKGROUND SUBTRACTION ===
    seg_image = background_subtract(seg_image, sigma, radius)

    # === STEP 5: UPSCALE IMAGE FOR CELLPOSE SEGMENTATION ===
    # Correct for previous spatial binning, segment on upscaled image, resize labels back to original dimensions
    original_shape = seg_image.shape

    seg_image_for_cellpose = rescale(
        seg_image,
        scale=binning_factor,
        preserve_range=True,
        anti_aliasing=False
    ).astype(np.float32)

    # === STEP 6: RUN CELLPOSE SEGMENTATION ===
    labels_scaled = segment_with_cellpose_sam(
        seg_image_for_cellpose,
        None if diameter == 0 else diameter
    )

    labels = resize(
        labels_scaled,
        original_shape,
        order=0,
        preserve_range=True,
        anti_aliasing=False
    ).astype(labels_scaled.dtype)

    print_step(f"Labels shape: {labels.shape}")
    for t in aligned:
        print_step(f"{t} stack shape: {aligned[t].shape}")
        for i, ch in enumerate(timepoint_channels[t]):
            print_step(f"  {t} {ch}: {aligned[t][i].shape}")

    print_step(f"Detected cell labels (max): {labels.max()}")

    if labels.max() == 0:
        print_warning(f"No cells detected at position {p_index}. Skipping feature extraction.")
        continue

    # === STEP 7: SEGMENTATION QC AND OVERLAY EXPORTS ===
    # Save: Segmentation reference image, label overlay, RGB alignment preview
    seg_image_filename = os.path.join(output_path, f"{prefix}_{p_index}_{seg_label_desc}_image.png")
    show_and_save_combined(seg_image, seg_image_filename)
    print_success(f"Saved segmentation reference image: {os.path.basename(seg_image_filename)}")

    overlay_filename = os.path.join(output_path, f"{prefix}_{p_index}_overlay.png")
    show_and_save_overlay(labels, overlay_filename)
    print_success(f"Saved segmentation overlay: {os.path.basename(overlay_filename)}")
    labels_file = os.path.join(output_path, f"{prefix}_{p_index}_labels.tif")
    imwrite(labels_file, labels.astype(np.uint16))
    print_success(f"Saved labels: {os.path.basename(labels_file)}")

    # === STEP 8: FEATURE EXTRACTION ===
    # Extract: morphology metrics, intensity statistics, per-channel measurements
    dfs = [
        extract_features(labels, aligned[t], t, timepoint_channels[t])
        for t in aligned
    ]

    dfs = [d for d in dfs if "label" in d.columns and len(d) > 0]

    if len(dfs) == 0:
        print_warning(f"No valid feature tables for {p_index}. Skipping.")
        continue

    df = reduce(lambda l, r: l.merge(r, on="label"), dfs)

    # === STEP 9: INCLUDE METADATA AND UNIQUE CELL IDS ===
    # metadata
    df["prefix"] = prefix
    df["position"] = p_index
    df["cell_id"] = df["prefix"] + "_" + df["position"] + "_" + df["label"].astype(str)

    df["source_t0"] = f"{prefix}_t0_{p_index}"
    df["source_t1"] = f"{prefix}_t1_{p_index}" if "t1" in aligned else ""
    df["source_t2"] = f"{prefix}_t2_{p_index}" if "t2" in aligned else ""

    df["overlay_file"] = overlay_filename
    df["segmentation_image_file"] = seg_image_filename
    df["segmentation_reference"] = seg_label_desc
    df["alignment_rgb_file"] = rgb_filename

    for t in ("t1", "t2"):
        sv = shifts.get(t)
        df[f"shift_{t}_y"] = float(sv[0]) if sv is not None else np.nan
        df[f"shift_{t}_x"] = float(sv[1]) if sv is not None else np.nan
    df["labels_file"] = labels_file
    df["threshold_factor"] = threshold_factor
    
    meta_cols = [
        "cell_id", "prefix", "position", "label",
        "source_t0", "source_t1", "source_t2",
        "overlay_file", "segmentation_image_file", "alignment_rgb_file",
        "segmentation_reference", "labels_file"
    ]
    other_cols = [c for c in df.columns if c not in meta_cols]
    df = df[meta_cols + other_cols]

    # === STEP 10: EXPORT PER-POSITION FEATURE TABLE ===
    output_csv = os.path.join(output_path, f"{prefix}_{p_index}_bacteria_features_full.csv")
    df.to_csv(output_csv, index=False)

    print_success(f"Finished {p_index}: {len(df)} cells | feature table saved as {os.path.basename(output_csv)}")
    all_results.append(df)

#%%
# ============================================================
# PROCESSING COMPLETE
# ============================================================
print_header("SEGMENTATION AND FEATURE EXTRACTION COMPLETE")
print_success(f"Positions processed : {len(all_results)}/{n_positions}")

if all_results:
    final_df = pd.concat(all_results, ignore_index=True)
    combined_output_csv = os.path.join(output_path, f"{prefix}_bacteria_features_all_tiles.csv")
    final_df.to_csv(combined_output_csv, index=False)
    print_success(f"Total cells extracted : {len(final_df)}")
    print_success(f"Combined feature table : {combined_output_csv}")
else:
    print_warning("No valid data extracted from any position.")

print_step(f"Output directory : {output_path}")
print()
