# Imports
import os, sys, glob
import time, psutil, resource
import numpy as np
import healpy as hp
import matplotlib.pyplot as plt
from astropy.io import fits
import pymaster as nmt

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
    print(f"[MEM] [{h:02d}h{m:02d}m{s:05.2f}s] {label}:" +
          f" current RSS = {current_mem:.2f}; peak RSS so far = {max_mem:.2f} GB", flush=True)

# Get input parameters
zmin = float(sys.argv[2])
zmax = float(sys.argv[3])
dir = f"{sys.argv[1]}_{zmin}-{zmax}"

# Define directories
input_dir = os.path.abspath("/projects/F202315069PEXF1/vitoria/results/" + dir)
plot_dir = os.path.join(input_dir, "plots")
os.makedirs(plot_dir, exist_ok=True)
print(f"Input directory: {input_dir}")
print(f"Plots directory: {plot_dir}")

# Define initial parameters
files = glob.glob(os.path.join(input_dir, "colore_imap_s1_nu*.fits"))
nbins = len(files)
cls = []

# Get nside
first_map = hp.read_map(files[0], field=0, dtype=np.float64)
nside = hp.get_nside(first_map)
lmax = 2 * nside
bands = nmt.NmtBin.from_lmax_linear(lmax, nlb=1)
ells = bands.get_effective_ells()
del first_map

# Get visibility map
print("Creating full-sky visibility map...") 
vmap = np.ones(hp.nside2npix(nside), dtype=np.float64) 
vmap_path = os.path.join(input_dir, f"visibility_map.fits") 
hp.write_map(vmap_path, vmap, overwrite=True, dtype=np.float64) 
print(f"Saved visibility map to {vmap_path}") 
print_state("Vismap created") 

# Loop over the HI maps
for i,file in enumerate(sorted(files)):

    # Open HI intensity map
    print(f"Calculating HI Cls for HI map {i:03d}...")
    hi_map = hp.read_map(file, field=0, dtype=np.float64)
    print_state(f"HI map {i:03d} read")

    # Convert brightness temperature into fractional HI fluctuations
    hi_map = hi_map / np.mean(hi_map) - 1.0
    print(f"Map Nside: {nside}")
    print(f"Mean brightness temperature: {np.mean(hi_map):.6e}")
    print(f"Minimum delta_HI: {np.min(hi_map):.6e}")
    print(f"Maximum delta_HI: {np.max(hi_map):.6e}")
    print_state(f"HI map {i:03d} normalized")

    # Define NaMaster field, calculate pseudo Cls and decouple them
    f_hi = nmt.NmtField(vmap, [hi_map], lmax=lmax)
    print_state(f"NaMaster field {i:03d} created")
    mm_matrix = nmt.NmtWorkspace.from_fields(f_hi, f_hi, bands)
    pseudo_cl = nmt.compute_coupled_cell(f_hi, f_hi)
    cls.append(mm_matrix.decouple_cell(pseudo_cl)[0])

    # Print general properties
    print(f"Number of multipoles: {len(ells)}")
    print(f"lmax: {lmax}")
    print(f"Minimum C_l: {np.min(cls[-1]):.4e}")
    print(f"Maximum C_l: {np.max(cls[-1]):.4e}")
    print_state(f"HI Cls {i:03d} done")

    # Release memory
    del hi_map, f_hi, mm_matrix, pseudo_cl

# Save all five spectra in a single file
cls = np.array(cls)
fname = os.path.join(input_dir, f"cls_namaster_{zmin}-{zmax}.txt")
header = "ell " + " ".join(f"Cl_nu{i:03d}" for i in range(cls.shape[0]))
np.savetxt(fname, np.column_stack((ells, cls.T)), header=header)
print(f"\nSaved all {nbins} spectra to {fname}.")

# Plot all five HI angular power spectra
plt.figure(figsize=(8, 5))
for i in range(nbins):
    plt.plot(ells, cls[i], linewidth=1)
plt.xlabel(r"Multipole $\ell$")
plt.ylabel(r"$C_\ell$")
plt.title("HI angular power spectra (NaMaster)")
plt.yscale("log")
plt.grid(True, alpha=0.25)
save_figure(os.path.join(plot_dir, f"cls_namaster_{zmin}-{zmax}.png"))
print_state("Finished")
