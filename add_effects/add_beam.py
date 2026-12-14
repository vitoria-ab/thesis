# Imports
import os, sys
import time, psutil, resource, shutil
import numpy as np
import healpy as hp
import matplotlib.pyplot as plt
from pathlib import Path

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
new_dir = f"{sys.argv[1]}_wbeam_{zmin}-{zmax}"

# Define directories
input_dir = os.path.abspath("/projects/F202315069PEXF1/vitoria/results/" + dir)
output_dir = os.path.join("/projects/F202315069PEXF1/vitoria/results/" + new_dir)
os.makedirs(output_dir, exist_ok=True)
plot_dir = os.path.join(output_dir, "plots")
os.makedirs(plot_dir, exist_ok=True)

print(f"Input directory: {input_dir}", flush=True)
print(f"Output directory: {output_dir}", flush=True)

# Copy auxiliary files
for fname in ["nuTable", "nuTable_total", "bias", "tz"]:
    source = input_dir / f"{fname}.txt"
    if source.exists():
        shutil.copy2(source, output_dir)

# Get individual HI maps
files = sorted(Path(input_dir).glob("colore_imap_s1_nu*.fits"))
nu_indexes = [int(os.path.basename(f).split("_nu")[-1].replace(".fits", "")) for f in files]
nbins = len(files)

# Get frequency and redshift information
nu_data = np.loadtxt(os.path.join(input_dir, "nuTable.txt"))
nu_means = np.mean(nu_data, axis=1)
z_intervals = [(1420.405 / nu_high - 1, 1420.405 / nu_low - 1)
               for nu_low, nu_high in nu_data]
z_means = np.mean(z_intervals, axis=1)

# Define frequency-dependent Gaussian beam
c = 3e8   # speed of light, m/s
D = 13.5   # MeerKAT dish diameter, m
fwhm_rad = 1.16 * c / (nu_means*1e6 * D)
sigma_rad = fwhm_rad / (2 * np.sqrt(2 * np.log(2)))

# Diagnostics
rms_hi,rms_beam = [],[]
plot_idx = nbins // 2

# Apply Gaussian beam to each map
print("Applying frequency-dependent Gaussian beam...", flush=True)
for i, path in enumerate(files):

    # Apply Gaussian smoothing
    hi_map = hp.read_map(path, field=0, dtype=np.float64)
    idx = nu_indexes[i]
    sigma_rad = fwhm_rad[idx] / (2 * np.sqrt(2 * np.log(2)))
    beam_map = hp.smoothing(hi_map, sigma=sigma_rad, pol=False, verbose=False)

    # Diagnostics
    rms_hi.append(np.std(hi_map))
    rms_beam.append(np.std(beam_map))
    print(f"\nBin {idx:03d} (z={z_means[idx]:.4f}):", flush=True)
    print(f"  Frequency = {nu_means[idx]:.2f} MHz")
    print(f"  FWHM = {np.degrees(fwhm_rad[idx])*60:.2f} arcmin")
    print(f"  HI RMS = {rms_hi[-1]:.4e} mK")
    print(f"  Beamed RMS = {rms_beam[-1]:.4e} mK")

    # Save smoothed map
    output_path = os.path.join(output_dir,path.name)
    hp.write_map(output_path, beam_map, overwrite=True, dtype=np.float64)

    # Plot representative bin
    if i == plot_idx:
        plt.figure(figsize=(12, 4))
        hp.mollview(hi_map, title="Original HI map", unit="mK", sub=(1, 2, 1))
        hp.mollview(beam_map, title="Gaussian-beamed HI map", unit="mK", sub=(1, 2, 2))
        save_figure(os.path.join(plot_dir,f"beam_nu{idx:03d}.png"))
print_state("Beam convolution done")

# Plot RMS comparison
plt.figure()
plt.plot(z_means[nu_indexes], rms_hi, marker=".", label="Original HI")
plt.plot(z_means[nu_indexes], rms_beam, marker=".", label="Beam-smoothed HI")
plt.xlabel("Redshift")
plt.ylabel("RMS (mK)")
plt.legend()
save_figure(os.path.join(plot_dir,"beam_rms_comparison.png"))
print_state("Done")