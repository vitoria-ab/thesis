# Imports
import os, sys
import time, psutil, resource, shutil
import numpy as np
import healpy as hp
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from pathlib import Path
import pysm3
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

# Getting redshift slices and nside
nu_data = np.loadtxt(os.path.join(input_dir, "nuTable.txt"))
z_intervals = [(1420.405/nu_high - 1, 1420.405/nu_low - 1)
               for nu_low, nu_high in nu_data]
z_means = np.mean(z_intervals, axis=1)

# Get foreground template from PySM
print("Initialising PySM...", flush=True)
first_map = hp.read_map(files[0], field=0, dtype=np.float64)
nside = hp.get_nside(first_map)
sky = pysm3.Sky(nside=nside, preset_strings=["f1", "s1", "d1", "a1", "c1"])

# Store diagnostics
rms_hi,rms_fg,rms_final = [],[],[]
plot_idx = nbins // 2

# Loop over existing maps and create new maps (with FG)
print("Adding foregrounds...", flush=True)
for i, path in enumerate(files):

    # Add HI map and foregrounds
    nu_mean = np.mean(nu_data[i])
    hi_map = hp.read_map(path, field=0, dtype=np.float64)
    FGs = sky.get_emission(nu_mean * pysm3.units.MHz).value[0] / 1e3
    final_map = hi_map + FGs

    # Diagnostics
    rms_hi.append(np.std(hi_map))
    rms_fg.append(np.std(FGs))
    rms_final.append(np.std(final_map))
    print(f"\nBin {nu_indexes[i]:03d} (z={z_means[i]:.4f}):",flush=True)
    print(f"  HI RMS = {rms_hi[-1]:.4e} mK")
    print(f"  FG RMS = {rms_fg[-1]:.4e} mK")
    print(f"  Final RMS = {rms_final[-1]:.4e} mK")

    # Save final map
    output_path = os.path.join(output_dir, os.path.basename(path))
    hp.write_map(output_path, final_map, overwrite=True, dtype=np.float64)

    # Plot representative bin
    if i == plot_idx:
        hp.mollview(hi_map, title="Original HI map", unit="mK", sub=(1,3,1), norm=LogNorm())
        hp.mollview(FGs, title="PySM foreground map", unit="mK", sub=(1,3,2), norm=LogNorm())
        hp.mollview(final_map, title="HI + foregrounds", unit="mK", sub=(1,3,3), norm=LogNorm())
        save_figure(os.path.join(plot_dir, f"FG_nu{nu_indexes[i]:03d}.png"))
print_state("FGs done")

# Plot RMS comparison across redshift
plt.figure()
plt.plot(z_means, rms_fg, marker=".", label="FGs")
plt.plot(z_means, rms_final, marker=".", label="HI + FGs")
plt.xlabel("Redshift")
plt.ylabel("RMS (mK)")
plt.legend()
save_figure(os.path.join(plot_dir, "FG_rms_comparison.png"))
print_state("Done")
