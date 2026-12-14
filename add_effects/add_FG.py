# Imports
import os, sys
import time, psutil, resource, shutil
import numpy as np
import healpy as hp
import matplotlib.pyplot as plt
from pathlib import Path
import pysm3
import pysm3.units as u
os.environ["XDG_CACHE_HOME"] = "/home/vitoria.ab/.cache"

# Function to save a figure
def save_figure(path):
    plt.tight_layout()
    plt.savefig(path, dpi=160, bbox_inches="tight")
    plt.close()
    print(f"Saved {path}")

# Function to print current state
START_TIME = time.time()
def print_state(label):
    current_mem = psutil.Process().memory_info().rss / 1e9
    max_mem = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6
    t = time.time() - START_TIME
    h, m, s = int(t // 3600), int((t % 3600) // 60), t % 60
    print(f"[MEM] [{h:02d}h{m:02d}m{s:05.2f}s] {label}: " +
          f"current RSS = {current_mem:.2f}; peak RSS so far = {max_mem:.2f} GB", flush=True)

# Get input parameters
zmin = float(sys.argv[2])
zmax = float(sys.argv[3])
dir = f"{sys.argv[1]}_{zmin}-{zmax}"
new_dir = f"{sys.argv[1]}_wFG_{zmin}-{zmax}"

# Define directories
input_dir = os.path.abspath("/projects/F202315069PEXF1/vitoria/results/" + dir)
output_dir = os.path.join("/projects/F202315069PEXF1/vitoria/results/" + new_dir)
os.makedirs(output_dir, exist_ok=True)
plot_dir = os.path.join(output_dir, "plots")
os.makedirs(plot_dir, exist_ok=True)

# Copy files into the new directory
print(f"Input directory: {input_dir}", flush=True)
print(f"Output directory (new): {output_dir}", flush=True)
for fname in ["nuTable","nuTable_total","bias","tz"]:
    shutil.copy(os.path.join(input_dir, fname+".txt"), output_dir)

# Get individual HI maps
files = sorted(Path(input_dir).glob("colore_imap_s1_nu*.fits"))
nu_indexes = [int(os.path.basename(f).split("_nu")[-1].replace(".fits", "")) for f in files]
nbins = len(files)

# Getting redshift slices
nu_data = np.loadtxt(os.path.join(input_dir, "nuTable.txt"))
z_intervals = [(1420.405/nu_high - 1, 1420.405/nu_low - 1)
               for nu_low, nu_high in nu_data]
z_means = np.mean(z_intervals, axis=1)

# Get foreground template from PySM
print("Initialising PySM...", flush=True)
first_map = hp.read_map(files[0], field=0, dtype=np.float64)
nside = hp.get_nside(first_map)
npix = hp.nside2npix(nside)
pixel_indices = np.linspace(0, npix-1, 5, dtype=int)
fg_components = ["f1", "s1", "d1", "a1", "c1"]
fg_skies = {c: pysm3.Sky(nside=nside, preset_strings=[c]) 
            for c in fg_components}

# Store diagnostics
freqs,hi_pixel_spectra,fg_pixel_spectra = [],[],[]
rms_hi,rms_fg_total,rms_final = [],[],[]
rms_fg = {c: [] for c in fg_components}
plot_idx = nbins // 2

# Loop over existing maps and create new maps (with FG)
print("Adding foregrounds...", flush=True)
for i, path in enumerate(files):

    # Get HI map
    nu_mean = np.mean(nu_data[i])
    hi_map = hp.read_map(path, field=0, dtype=np.float64)

    # Generate individual foreground maps
    fg_maps = {}
    FGs = np.zeros_like(hi_map)
    for c in fg_components:
        fg_map = fg_skies[c].get_emission(nu_mean*u.MHz).value[0] / 1e3
        fg_maps[c] = fg_map
        FGs += fg_map
        rms_fg[c].append(np.std(fg_map))
    final_map = hi_map + FGs

    # Store diagnostics
    freqs.append(nu_mean)
    hi_pixel_spectra.append((hi_map - np.mean(hi_map))[pixel_indices])
    fg_pixel_spectra.append((FGs - np.mean(FGs))[pixel_indices])
    rms_hi.append(np.std(hi_map))
    rms_fg_total.append(np.std(FGs))
    rms_final.append(np.std(final_map))

    # Print diagnostics
    print(f"\nBin {nu_indexes[i]:03d} (z={z_means[i]:.4f}):", flush=True)
    print(f"  HI RMS = {rms_hi[-1]:.4e} mK")
    for c in fg_components:
        print(f"  {c} RMS = {rms_fg[c][-1]:.4e} mK")
    print(f"  Total FG RMS = {rms_fg_total[-1]:.4e} mK")
    print(f"  Final RMS = {rms_final[-1]:.4e} mK")

    # Save final map
    output_path = os.path.join(output_dir, os.path.basename(path))
    hp.write_map(output_path, final_map, overwrite=True, dtype=np.float64)

    # Plot representative bin
    if i == plot_idx:
        plt.figure(figsize=(18, 9))
        hp.mollview(hi_map, title="Original HI", unit="mK", sub=(2,4,1))
        for j,c in enumerate(fg_components):
            hp.mollview(fg_maps[c], title=c, unit="mK", sub=(2,4,j+2))
        hp.mollview(FGs, title="Total foregrounds", unit="mK", sub=(2,4,7))
        hp.mollview(final_map, title="HI + foregrounds", unit="mK", sub=(2,4,8))
        save_figure(os.path.join(plot_dir, f"FG_nu{nu_indexes[i]:03d}.png"))
print_state("FGs done")

# Plot RMS comparison across redshift
plt.figure(figsize=(9, 6))
for c in fg_components:
    plt.plot(z_means, rms_fg[c]/np.mean(rms_fg[c]), marker=".", label=c)
plt.plot(z_means, rms_fg_total/np.mean(rms_fg_total), marker=".", label="Total FG", linewidth=2)
plt.plot(z_means, rms_final/np.mean(rms_final), marker=".", label="HI + FGs", linewidth=2)
plt.plot(z_means, rms_hi/np.mean(rms_hi), marker=".", label="HI", linestyle="--")
plt.xlabel("Redshift")
plt.ylabel("RMS/<RMS> (adim.)")
plt.legend()
save_figure(os.path.join(plot_dir, "FG_rms_comparison.png"))
print_state("Done")

# Subplot 1 - RMS evolution
fig, axes = plt.subplots(1, 3, figsize=(18, 5))
for c in fg_components:
    axes[0].plot(freqs, rms_fg[c]/np.mean(rms_fg[c]), marker=".", label=c)
axes[0].plot(freqs, rms_fg_total/np.mean(rms_fg_total), marker=".", linewidth=2, label="Total FG")
axes[0].plot(freqs, rms_hi/np.mean(rms_hi), marker=".", linestyle="--", label="HI")
axes[0].set_yscale("log")
axes[0].set_xlabel("Frequency (MHz)")
axes[0].set_ylabel("RMS/<RMS> (adim.)")
axes[0].set_title("RMS evolution")
axes[0].legend()

# Subplot 2 - Foreground spectra at fixed pixels
for j, pixel in enumerate(pixel_indices):
    arr = np.array(fg_pixel_spectra)[:,j]
    axes[1].plot(freqs, arr/np.mean(arr), marker=".", label=f"Pixel {pixel}")
axes[1].set_xlabel("Frequency (MHz)")
axes[1].set_ylabel("Foreground fluctuations normalized (adim.)")
axes[1].set_title("Foreground frequency spectra (norm.)")
axes[1].legend()

# Subplot 3 - HI spectra at the same pixels
for j, pixel in enumerate(pixel_indices):
    arr = np.array(hi_pixel_spectra)[:,j]
    axes[2].plot(freqs, arr/np.mean(arr), marker=".", label=f"Pixel {pixel}")
axes[2].set_xlabel("Frequency (MHz)")
axes[2].set_ylabel("HI fluctuations normalized (adim.)")
axes[2].set_title("HI frequency spectra (norm.)")
axes[2].legend()
save_figure(os.path.join(plot_dir, "FG_frequency_evolution.png"))