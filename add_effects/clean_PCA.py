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
    print(f"[MEM] [{h:02d}h{m:02d}m{s:05.2f}s] {label}: current RSS = {current_mem:.2f}; peak RSS so far = {max_mem:.2f} GB", flush=True)

# Get input parameters
zmin = float(sys.argv[2])
zmax = float(sys.argv[3])
Nfg = int(sys.argv[4])
dir = f"{sys.argv[1]}_{zmin}-{zmax}"
new_dir = f"{sys.argv[1]}_wPCA{Nfg}_{zmin}-{zmax}"

# Define directories
input_dir = os.path.abspath("/projects/F202315069PEXF1/vitoria/results/" + dir)
output_dir = os.path.join("/projects/F202315069PEXF1/vitoria/results/" + new_dir)
os.makedirs(output_dir, exist_ok=True)
plot_dir = os.path.join(output_dir, "plots")
os.makedirs(plot_dir, exist_ok=True)
print(f"Input directory: {input_dir}", flush=True)
print(f"Output directory (new): {output_dir}", flush=True)

# Copy auxiliary files
for fname in ["nuTable","nuTable_total","bias","tz"]:
    shutil.copy(os.path.join(input_dir, fname + ".txt"), output_dir)
nu_data = np.loadtxt(os.path.join(input_dir, "nuTable.txt"))
z_intervals = [(1420.405/nu_high - 1, 1420.405/nu_low - 1) for nu_low, nu_high in nu_data]
z_means = np.mean(z_intervals, axis=1)

# Get individual frequency maps
files = sorted(Path(input_dir).glob("colore_imap_s1_nu*.fits"))
nu_indexes = [int(os.path.basename(f).split("_nu")[-1].replace(".fits", "")) for f in files]
print(f"{Nfg} out of {len(files)} dimensions will be removed", flush=True)

# Load all maps into a single array
print("Loading maps...", flush=True)
hi_maps = np.array([hp.read_map(path, field=0, dtype=np.float64) for path in files])
print(f"hi_maps shape: {hi_maps.shape}", flush=True)
print_state("Maps loaded")

# Remove monopole independently from each frequency map
hi_maps -= np.mean(hi_maps, axis=1, keepdims=True)
rms_befores = np.std(hi_maps, axis=1)

# Calculate frequency-frequency covariance matrix
print("Calculating covariance matrix...", flush=True)
cov = np.cov(hi_maps, rowvar=True)
print(f"Covariance matrix shape: {cov.shape}", flush=True)

# Calculate and sort eigenvalues/eigenvectors
print("Calculating eigenvalues and eigenvectors...", flush=True)
eigenval, V = np.linalg.eigh(cov)
idx = np.argsort(eigenval)[::-1]
eigenval=eigenval[idx];  V=V[:,idx]

# Eigenvalue statistics
total_var = np.sum(eigenval)
fg_var = np.sum(eigenval[:Nfg])
print(f"First {Nfg} PCs explain {100 * fg_var / total_var:.2f}% of the variance", flush=True)

# Project out the first Nfg principal components
print(f"Removing the first {Nfg} principal components...", flush=True)
V_fg = V[:,:Nfg]
removed_maps = V_fg @ (V_fg.T @ hi_maps)
hi_maps -= removed_maps
print_state("PCA cleaning done")

# Calculate RMS and variance removed
rms_afters = np.std(hi_maps, axis=1)

# Print statistics and save cleaned individual maps
for i, path in enumerate(files):
    print(f"\nBin {nu_indexes[i]} (z={z_means[i]:.4f}):", flush=True)
    print(f"  RMS before = {rms_befores[i]:.4e} mK")
    print(f"  RMS after  = {rms_afters[i]:.4e} mK")
    output_path = os.path.join(output_dir, os.path.basename(path))
    hp.write_map(output_path, hi_maps[i], overwrite=True, dtype=np.float64)
print_state("Cleaned maps saved")

# Plot RMS before and after cleaning versus redshift
plt.figure()
plt.plot(z_means, rms_befores, label="Before PCA")
plt.plot(z_means, rms_afters, label="After PCA")
plt.xlabel("Redshift")
plt.ylabel("RMS (mK)")
plt.yscale("log")
plt.legend()
save_figure(os.path.join(plot_dir, "PCA_rms.png"))

# Plot eigenvalues
plt.figure()
plt.semilogy(np.arange(1, len(files) + 1), eigenval, marker=".")
plt.axvline(Nfg, color="red", linestyle="--", label=f"Nfg={Nfg}")
plt.xlabel("Principal component")
plt.ylabel("Eigenvalue")
plt.title("Frequency-frequency covariance eigenvalues")
plt.legend()
save_figure(os.path.join(plot_dir, "PCA_eigenvalues.png"))
print_state("All done")
