"""

Batch FLIM Phasor Analysis Pipeline
===================================

Purpose
-------
Batch-process Leica .lif FLIM datasets using PhasorPy to generate
calibrated phasor data, apparent lifetime maps, intensity images, and
diagnostic visualizations.

Input
-----
- Leica .lif FLIM files
- Multiple FLIM channels and time points supported
- Time-point labels encoded in filenames (e.g. t0, t1, t2)

Processing
----------
- Interactive selection of the input folder
- Interactive selection of spatial pixel binning factor
- Interactive selection of the intensity-threshold factor
- Extraction of FLIM phasor data and acquisition metadata
- Optional spatial pixel binning by averaging
- Automatic phasor calibration using instrument reference metadata
- Intensity thresholding for low-SNR pixel rejection: the Leica
  IntensityThreshold multiplied by a user-chosen factor (1 = instrument
  default)
- Calculation of apparent phase (τφ) and modulation (τm) lifetimes
- Intensity-weighted phasor image visualization
- Phasor scatter plot visualization
- Phase and modulation lifetime histogram visualization
- Export of lifetime maps as 16-bit TIFF images
- Export of intensity images

Outputs
-------
For each input .lif file, time point, and FLIM channel:
- Apparent phase lifetime TIFF image (*_ptau.tif), in picoseconds
- Apparent modulation lifetime TIFF image (*_mtau.tif), in picoseconds
- Binned intensity TIFF image (*_i.tif) in the original intensity scale

Diagnostic plots:
- Phasor image
- Calibrated phasor scatter plot
- Phase/modulation lifetime histogram

CSV:
- summary_per_file_channel_time.csv

Output directory
----------------
Results are automatically saved to:

    <sample_name> <binning_factor>x<binning_factor> thr<factor>/

Requirements
------------
- PhasorPy
- NumPy
- Matplotlib
- Pillow
- Tkinter

Notes
-----
- Binning is applied before calibration and thresholding.
- Calibration parameters are read from FLIM channel metadata.
- Intensity threshold (Leica value x threshold factor) is applied after
  spatial binning. A lower factor keeps more dim pixels per cell but
  increases lifetime noise; choose the factor based on the untreated
  reference condition and apply it identically to all conditions.
- Lifetime calculations use calibrated phasor coordinates.
- A channel/time point is always exported, even if every pixel fails
  the intensity threshold. Pixels that fail the threshold, or that
  produce a non-finite lifetime, are simply exported as zero rather
  than causing the whole channel to be skipped.
- Lifetime TIFF values are exported in picoseconds.
"""

#%%
# ============================================================
# IMPORT LIBRARIES
# ============================================================

import matplotlib.pyplot as plt                   # For visualizing phasor plots and histograms
import math                                       # For angle conversions
import os, sys                                    # For file and directory operations
from pathlib import Path                          # Cleaner OS-independent path handling
import numpy as np  
import pandas as pd                              # Array and numerical tools
import tkinter as tk
from tkinter import filedialog, simpledialog      # For GUI folder selection
from PIL import Image                             # To save output TIFF images
import re                                         # For extracting time labels from filenames

# Phasor analysis functions
from phasorpy.phasor import (
    phasor_threshold,
    phasor_transform,
)

from phasorpy.lifetime import phasor_to_apparent_lifetime

# Plotting utilities from phasorpy
from phasorpy.plot import (
    plot_histograms,
    plot_phasor,
    plot_phasor_image,
)

# I/O utilities from phasorpy
from phasorpy.io import (
    phasor_from_lif,
)

#%%
# ============================================================
# HELPER FUNCTIONS
# ============================================================

def bin_image(arr, factor=2):
    """
    Perform square pixel binning by averaging.
    Works for any 2D numpy array.
    """
    if factor == 1:
        return arr

    h, w = arr.shape
    h_trim = h - (h % factor)
    w_trim = w - (w % factor)

    arr_cropped = arr[:h_trim, :w_trim]

    return arr_cropped.reshape(
        h_trim // factor, factor,
        w_trim // factor, factor
    ).mean(axis=(1, 3))

def unwrap_channel_metadata(ch):
    """
    Handle different possible metadata structures returned by PhasorPy.
    """

    if isinstance(ch, dict):
        return ch
    if isinstance(ch, list):
        if len(ch) == 0:
            raise ValueError("Empty channel metadata list")
        if isinstance(ch[0], dict):
            return ch[0]
    raise TypeError(f"Unsupported channel metadata format: {type(ch)}")

def extract_sample_name(filename):
    """
    Extract the sample name from the filename.
    The sample name is the text before the first underscore.
    """
    return Path(filename).stem.split("_", 1)[0]

def extract_filename_timepoints(filename):
    """
    Extract time-point labels from the filename.
    """
    name = Path(filename).stem.lower()
    matches = re.findall(r"t\d+", name)
    timepoints = list(dict.fromkeys(matches)) # Remove duplicates while preserving order
    return timepoints

def extract_position(filename):
    """
    Extract the position label (e.g. 'p1') from the filename.

    Only whole underscore-delimited tokens matching 'p<digits>' are
    considered, so substrings like the 'p2' inside '0p2laser' are not
    mistaken for a position label.
    """
    stem = Path(filename).stem
    for token in stem.split("_"):
        if re.fullmatch(r"[pP]\d+", token):
            return token.lower()
    return None

def get_time_labels(filename, n_time):
    """
    Determine time-point labels for a dataset.
    """
    detected = extract_filename_timepoints(filename)

    if len(detected) == n_time:
        return detected

def sort_timepoints(labels):
    """
    Sort time-point labels naturally: t0, t1, t2, ..., t10
    rather than lexicographically: t0, t1, t10, t2, ...
    """
    def key(label):
        match = re.match(r"t(\d+)$", label)
        if match:
            return (0, int(match.group(1)))
        return (1, label)
    return sorted(labels, key=key)

def extract_2d_slice(array, axis, t, c):
    """
    Extract a 2D spatial image from an array using the T and C axes.
    The function assumes the remaining dimensions are the spatial
    dimensions Y and X.
    """

    index = [slice(None)] * array.ndim

    if "T" in axis:
        index[axis["T"]] = t

    if "C" in axis:
        index[axis["C"]] = c

    result = array[tuple(index)]
    result = np.squeeze(result)     # Remove singleton dimensions

    if result.ndim != 2:
        raise ValueError(f"Expected a 2D spatial image after T/C extraction, but got shape {result.shape}")

    return result

def safe_correlation(x, y):
    """
    Calculate Pearson correlation safely while ignoring
    pairs containing NaN or infinite values.
    """
    x = np.asarray(x)
    y = np.asarray(y)

    finite = np.isfinite(x) & np.isfinite(y)

    x = x[finite]
    y = y[finite]

    if x.size < 3:
        return np.nan

    if np.std(x) == 0 or np.std(y) == 0:
        return np.nan

    return np.corrcoef(x, y)[0, 1]

def safe_stat(func, arr):
    """
    Apply a nan-aware statistic (e.g. np.nanmean) to an array,
    returning NaN instead of raising/warning when the array is
    empty or entirely NaN.
    """
    arr = np.asarray(arr)
    if arr.size == 0 or not np.any(np.isfinite(arr)):
        return np.nan
    return func(arr)

def save_lifetime_tiff(lifetime_ns, valid_mask, output_path):
    """
    Export lifetime map as uint16 in picoseconds.
    Pixels outside valid_mask or with invalid lifetime values
    are exported as zero. The image is always written, even if
    every pixel ends up zero.
    """

    lifetime_ps = np.where(
        valid_mask & np.isfinite(lifetime_ns),
        lifetime_ns * 1000,
        0,
    )
    lifetime_ps = np.clip(lifetime_ps, 0, 65535)
    Image.fromarray(lifetime_ps.astype(np.uint16)).save(str(output_path))

def save_intensity_tiff(intensity, output_path):
    """
    Export the binned intensity image.
    The input is the binned intensity image before thresholding.
    Values are preserved in the original numerical scale.
    """

    intensity_export = np.asarray(intensity)
    intensity_export = np.nan_to_num(intensity_export, nan=0.0, posinf=0.0, neginf=0.0)
    image = Image.fromarray(intensity_export)
    image.save(str(output_path))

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
# FILE DISCOVERY & OUTPUT SETUP
# ============================================================
# === STEP 1: DEFINE ORIGINAL FOLDER ===
# Create hidden Tkinter root
root = tk.Tk()
root.withdraw()

# Ask user to select folder
dir_name = filedialog.askdirectory(
    title="Select folder containing .lif files"
)

# Exit if user cancels folder selection
if not dir_name:
    print("No folder selected. Exiting.")
    sys.exit()  # Immediately stop the script

# Ask user for binning factor
binning_factor = simpledialog.askinteger(
    "Binning factor",
    "Enter binning factor (1 = no binning):",
    initialvalue=1,
    minvalue=1
)

# Exit if dialog cancelled
if binning_factor is None:
    print("No binning factor selected. Exiting.")
    sys.exit() # Immediately stop the script

# Ask user for intensity-threshold factor
threshold_factor = simpledialog.askfloat(
    "Intensity threshold factor",
    "Multiplier applied to the Leica intensity threshold\n"
    "(1 = instrument default, 0.5 = half of it):",
    initialvalue=0.25,
    minvalue=0.0
)

# Exit if dialog cancelled
if threshold_factor is None:
    print("No threshold factor selected. Exiting.")
    sys.exit()

# Change current working directory to the selected path
print_header("BATCH FLIM PHASOR ANALYSIS")
print_step(f"Input folder : {dir_name}")
print_step(
    f"Binning      : "
    f"{binning_factor}x{binning_factor}"
)
print_step(f"Thr. factor  : {threshold_factor:g} x Leica threshold")


# === STEP 2: GET LIST OF .lif FILES TO PROCESS ===
lif_files = sorted([f for f in os.listdir(dir_name) if f.lower().endswith(".lif")])

if not lif_files:
    print_warning("No .lif files found in the selected folder.")
    sys.exit()

sample_name = extract_sample_name(lif_files[0])

print_step(f"Files found  : {len(lif_files)}")
print_step(f"Sample name  : {sample_name}")


# === STEP 3: PREPARE OUTPUT DIRECTORY ===
# Create a subfolder named "output" to store results with the sample name

# Create output folder name
output_dir = Path(dir_name) / f"{sample_name} {binning_factor}x{binning_factor} thr{threshold_factor:g}"

# Create directory
output_dir.mkdir(exist_ok=True) 

print_step(f"Output       : {output_dir}")

#%%
# ============================================================
# MAIN BATCH PROCESSING LOOP
# ============================================================

summary_rows = [] # Summary storage

for file_index, file in enumerate(lif_files, start=1):

    filename = os.path.join(dir_name,file)
    print_header(f"[{file_index}/{len(lif_files)}] {file}")

    # ------------------------------------------------------------
    # LOAD PHASOR DATA
    # ------------------------------------------------------------
    # Read FLIM phasor data and metadata from the LIF file
    try:
        # Attempt to load phasor data from the LIF file
        meanall, realall, imagall, attrs = phasor_from_lif(filename)
        
    except Exception as e:
        print_error(f"Could not load '{file}': {e}")
        continue

    # ------------------------------------------------------------
    # DIMENSIONS
    # ------------------------------------------------------------
    # Map dimension names to axis numbers
    try:
        dims = attrs["dims"]
        axis = {name: i for i, name in enumerate(dims)}   

        # Determine the number of time points and channels in each file
        n_time = meanall.shape[axis['T']] if 'T' in axis else 1
        n_channel = meanall.shape[axis['C']] if 'C' in axis else 1
        
    except Exception as e:
        print_error(f"Could not interpret dimensions: {e}")
        continue  # Move on to the next file in your loop 
        
    print_step(f"Dimensions : {''.join(dims)}")
    print_step(f"Timepoints : {n_time} | Channels : {n_channel}")
     
    # ========================================================
    # TIME LABELS
    # ========================================================
    try:
        time_labels = get_time_labels(file, n_time)

    except Exception as e:
        print_error(f"Time-label detection failed: {e}")
        continue

    print_step(f"Time labels: {', '.join(time_labels)}")

    # ========================================================
    # SAMPLE NAME & POSITION LABEL (for this file)
    # ========================================================
    # Output filenames are built from the sample name and position
    # encoded in this file's name.

    file_sample_name = extract_sample_name(file)
    position_label = extract_position(file)

    if position_label is None:
        print_warning(f"No position label (e.g. 'p1') found in '{file}'; omitting it from output names.")

    # ========================================================
    # CHANNEL METADATA
    # ========================================================

    try:
        channel_all = attrs["flim_phasor_channels"]

    except Exception as e:
        print_error(f"FLIM channel metadata unavailable: {e}")
        continue

    if len(channel_all) < n_channel:
        print_error(f"Channel metadata contains {len(channel_all)} channels, but data contains {n_channel}."
        )
        print_warning("Skipping file because channel metadata cannot be matched safely.")
        continue

    # ========================================================
    # ACQUISITION METADATA
    # ========================================================
    try:
        frequency = attrs["frequency"]
        samples = attrs["samples"]

    except Exception as e:
        print_error(f"Acquisition metadata unavailable: {e}")
        continue

    # ========================================================
    # LOOP OVER TIME
    # ========================================================

    for t in range(n_time):
        current_time = time_labels[t]

        # ====================================================
        # LOOP OVER CHANNEL
        # ====================================================

        for k in range(n_channel):
            print_step(f"Processing T={current_time} | Channel={k}")

            # =================================================
            # EXTRACT 2D DATA
            # =================================================
            
            try:
                mean = extract_2d_slice(meanall, axis, t, k)
                real = extract_2d_slice(realall, axis, t, k)
                imag = extract_2d_slice(imagall, axis, t, k)

            except Exception as e:
                print_error(f"T={current_time} | Ch={k} | Extraction failed: {e}")
                continue
        
            # =================================================
            # BINNING
            # =================================================

            h_before, w_before = mean.shape
            
            try:
                mean = bin_image(mean, binning_factor)
                real = bin_image(real, binning_factor)
                imag = bin_image(imag, binning_factor)                

            except Exception as e:
                print_error(
                    f"T={current_time} | Ch={k} | Binning failed: {e}")
                continue

            h_after, w_after = mean.shape

            print_step(f"Binning: {h_before}x{w_before} → {h_after}x{w_after}")

            # =================================================
            # SAVE ORIGINAL BINNED INTENSITY
            # =================================================
            #
            # This is deliberately saved before thresholding: the intensity 
            # image reflects true (binned) photon counts regardless of what
            # the threshold below decides.
            #

            try:
                intensity_export = (mean * samples)

            except Exception as e:
                print_error(f"T={current_time} | Ch={k} | Intensity conversion failed: {e}")
                continue

            # ------------------------------------------------
            # CHANNEL METADATA
            # ------------------------------------------------
            
            try:
                channel_meta = unwrap_channel_metadata(channel_all[k])
                reference_phase = channel_meta["AutomaticReferencePhase"]
                reference_modulation = channel_meta["AutomaticReferenceAmplitude"]
                leica_threshold = channel_meta["IntensityThreshold"]
                intensity_min = (leica_threshold / samples) * threshold_factor
            
            except Exception as e:
                print_error(f"T={current_time} | Ch={k} | Metadata failed: {e}")
                continue

            print_step(f"Frequency             : {frequency}")
            print_step(f"Reference phase       : {reference_phase}")
            print_step(f"Reference modulation  : {reference_modulation}")
            print_step(f"Intensity threshold   : {intensity_min}")
            print_step(f"Samples               : {samples}")
            print_step(f"Leica threshold       : {leica_threshold}")


            # ------------------------------------------------------------
            # PHASOR IMAGE VISUALIZATION
            # ------------------------------------------------------------
            # This is the RAW / UNCALIBRATED phasor image,
            # keeping a diagnostic purpose only.

            try:
                plot_phasor_image(
                    mean,
                    real,
                    imag,
                    title=(f"{file} | {current_time} | Ch={k}"),
                )

            except Exception as e:
                print_warning(f"Raw phasor image failed: {e}")
            
            # =================================================
            # PHASOR CALIBRATION
            # =================================================
            
            try:
                real_cal, imag_cal = (
                    phasor_transform(
                        real,
                        imag,
                        -math.radians(reference_phase),
                        1 / reference_modulation,
                    )
                )

            except Exception as e:
                print_error(f"T={current_time} | Ch={k} | Calibration failed: {e}")
                continue

        
            # =================================================
            # INTENSITY THRESHOLD
            # =================================================
            # Thresholding is applied but its result does NOT gate 
            # export. Pixels that fail the threshold become NaN here 
            # and are simply exported as zero later on. If every 
            # pixel fails the threshold, the channel still gets
            # a (fully zeroed) TIFF instead of being skipped.

            try:
                mean_thr, real_thr, imag_thr = (
                    phasor_threshold(
                        mean,
                        real_cal,
                        imag_cal,
                        mean_min=intensity_min,
                    )
                )

            except Exception as e:
                print_error(f"T={current_time} | Ch={k} | Thresholding failed: {e}")
                continue
    
            # ------------------------------------------------------------
            # CALIBRATED PHASOR PLOT VISUALIZATION
            # ------------------------------------------------------------
            # Plot phasor scatter plot
            try:
                plot_phasor(
                    real_thr,
                    imag_thr,
                    frequency=frequency,
                    title=f"{file} | {current_time} | ch={k} | Calibrated",
                    cmin=70, #cmin=70 for PNA
                )
            
            except Exception as e:
                print_warning(f"Calibrated phasor plot failed: {e}")

    
            # ------------------------------------------------------------
            # LIFETIME CALCULATION
            # ------------------------------------------------------------
            # Convert phasor coordinates to lifetimes
            try:
                tau_phi, tau_m = (
                    phasor_to_apparent_lifetime(
                        real_thr,
                        imag_thr,
                        frequency,
                    )
                )

            except Exception as e:
                print_error(f"T={current_time} | Ch={k} | Lifetime calculation failed: {e}")
                continue

            # =================================================
            # VALID PIXEL MASK
            # =================================================

            valid = np.isfinite(mean_thr)
            
            n_valid = int(np.count_nonzero(valid))
            n_total = int(valid.size)

            valid_fraction = (
                n_valid / n_total
                if n_total > 0
                else np.nan
            )

            if n_valid == 0:
                print_warning(
                    f"T={current_time} | Ch={k} | No pixels passed the intensity "
                    f"threshold — exporting a zeroed TIFF (channel not skipped)."
                )

            # =================================================
            # EXTRACT VALID PIXELS FOR STATISTICS
            # (empty arrays are handled safely below)
            # =================================================

            rr = real_thr[valid].ravel()
            ii = imag_thr[valid].ravel()
            tp = tau_phi[valid].ravel()
            tm = tau_m[valid].ravel()
            mm = mean_thr[valid].ravel()

            # =================================================
            # LIFETIME DIFFERENCE
            # =================================================

            tau_difference = np.abs(tp - tm)

            # =================================================
            # LIFETIME HISTOGRAMS
            # =================================================
            # Show lifetime histogram (both phase and modulation)
            try:
                plot_histograms(
                    tp,
                    tm,
                    range=(0, 10),
                    bins=200,
                    alpha=0.66,
                    title=(
                        f"{file} | {current_time} | Ch {k} | Lifetime histogram"
                    ),
                    xlabel="Lifetime (ns)",
                    ylabel="Count",
                    labels=[
                        "Phase lifetime",
                        "Modulation lifetime",
                    ],
                )

            except Exception as e:
                print_warning(f"Lifetime histogram failed: {e}")

            # =================================================
            # OUTPUT FILE BASE NAME
            # =================================================
            # Built from the sample name and position parsed out of
            # this file's name, plus the current time point and
            # channel. This avoids duplicating the time label (which
            # is already part of the source filename) and drops
            # unrelated acquisition-parameter text from the name.
            #
            # e.g. "8APNA Control_+syto_1p25_0p2laser_t0_p1.lif"
            #      -> "8APNA Control_t0_p1_ch0"

            name_parts = [file_sample_name, current_time]
            if position_label:
                name_parts.append(position_label)
            name_parts.append(f"ch{k}")

            output_base = output_dir / "_".join(name_parts)

            # =================================================
            # EXPORT PHASE LIFETIME TIFF
            # (always written, even if fully zeroed)
            # =================================================

            phase_tiff = (str(output_base) + "_ptau.tif")
            try:
                save_lifetime_tiff(tau_phi, valid, phase_tiff)
                print_success(f"Saved: {Path(phase_tiff).name}")

            except Exception as e:
                print_error(f"Phase lifetime TIFF export failed: {e}")

            # =================================================
            # EXPORT MODULATION LIFETIME TIFF
            # (always written, even if fully zeroed)
            # =================================================

            modulation_tiff = (str(output_base)+ "_mtau.tif")

            try:
                save_lifetime_tiff(tau_m, valid, modulation_tiff)
                print_success(f"Saved: {Path(modulation_tiff).name}")

            except Exception as e:
                print_error(f"Modulation lifetime TIFF export failed: {e}")

            # =================================================
            # EXPORT INTENSITY TIFF
            # (never gated by the threshold)
            # =================================================

            intensity_tiff = (str(output_base)+ "_i.tif")

            try:
                save_intensity_tiff(intensity_export, intensity_tiff)
                print_success(f"Saved: {Path(intensity_tiff).name}")

            except Exception as e:
                print_error(f"Intensity TIFF export failed: {e}")

            # =================================================
            # SUMMARY STATISTICS
            # (row is always appended, even when n_valid == 0;
            # stats safely become NaN rather than crashing/warning)
            # =================================================

            summary_rows.append({
                "file": file,
                "time": current_time,
                "channel": k,
                "n_total_pixels": n_total,
                "n_valid_pixels": n_valid,
                "valid_fraction": valid_fraction,
                "image_height": h_after,
                "image_width": w_after,
                "binning_factor": binning_factor,
                "frequency": frequency,
                "reference_phase": reference_phase,
                "reference_modulation": reference_modulation,
                "threshold_factor": threshold_factor,
                "intensity_threshold": intensity_min,
                "tau_phi_mean_ns": safe_stat(np.nanmean, tp),
                "tau_phi_median_ns": safe_stat(np.nanmedian, tp),
                "tau_phi_std_ns": safe_stat(np.nanstd, tp),
                "tau_m_mean_ns": safe_stat(np.nanmean, tm),
                "tau_m_median_ns": safe_stat(np.nanmedian, tm),
                "tau_m_std_ns": safe_stat(np.nanstd, tm),
                "abs_tau_diff_mean_ns": safe_stat(np.nanmean, tau_difference),
                "abs_tau_diff_median_ns": safe_stat(np.nanmedian, tau_difference),
                "corr_tauphi_taum": safe_correlation(tp, tm),
                "phasor_g_mean": safe_stat(np.nanmean, rr),
                "phasor_g_median": safe_stat(np.nanmedian, rr),
                "phasor_s_mean": safe_stat(np.nanmean, ii),
                "phasor_s_median": safe_stat(np.nanmedian, ii),
                "intensity_mean": safe_stat(np.nanmean, mm),
                "intensity_median": safe_stat(np.nanmedian, mm),
            })


            # =================================================
            # PRINT PROCESSING SUMMARY
            # =================================================

            print_success(
                f"T={current_time} | Ch={k} | valid={n_valid:,}/{n_total:,} ({valid_fraction:.1%})"
            )
            print_success(
                f"τφ = {safe_stat(np.nanmedian, tp):.3f} ns | "
                f"τm = {safe_stat(np.nanmedian, tm):.3f} ns | "
                f"Δτ = {safe_stat(np.nanmedian, tau_difference):.3f} ns | "
                f"median values"
            )
            
            # =================================================
            # DISPLAY ALL PLOTS FOR THIS DATASET
            # =================================================

            plt.show()

# ============================================================
# SAVE SUMMARY CSV
# ============================================================

summary_file = (output_dir / "summary_per_file_channel_time.csv")
summary_df = pd.DataFrame(summary_rows)

if not summary_df.empty:

    summary_df = summary_df.sort_values(
        by=["channel", "time", "file"],
        key=lambda col: (
            col.map(
                lambda x:
                int(re.match(r"t(\d+)$", str(x)).group(1) )
                if re.match(r"t(\d+)$",str(x))
                else 999999
            )
            if col.name == "time"
            else col
        ),
    )

summary_df.to_csv(summary_file, index=False)

# ============================================================
# FINAL SUMMARY
# ============================================================

print_header("BATCH ANALYSIS COMPLETE")
print_success(f"Processed files : {len(lif_files)}")
print_success(f"Successful entries : {len(summary_rows)}")
print_success(f"Summary CSV : {summary_file}")
print_success(f"Output directory : {output_dir}")
print()