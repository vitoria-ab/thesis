# Imports
import os, sys
from pathlib import Path
import time, psutil, resource
import numpy as np
import healpy as hp
import matplotlib.pyplot as plt
from astropy.io import fits
import pymaster as nmt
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
    print(f"[MEM] [{h:02d}h{m:02d}m{s:05.2f}s] {label}:" +
          f" current RSS = {current_mem:.2f}; peak RSS so far = {max_mem:.2f} GB", flush=True)

# Get input parameters
zmin = float(sys.argv[2])
zmax = float(sys.argv[3])
dir = f"{sys.argv[1]}_{zmin}-{zmax}"

# Define directories
input_dir = os.path.join("/projects/F202315069PEXF1/vitoria/results/",dir)
plot_dir = os.path.join(input_dir,"plots")
os.makedirs(plot_dir, exist_ok=True)
print(f"Input directory: {input_dir}")
print(f"Plots directory: {plot_dir}")

# Get list of HI maps
files = sorted(Path(input_dir).glob("colore_imap_s1_nu*.fits"))
nu_indexes = [int(os.path.basename(f).split("_nu")[-1].replace(".fits", "")) for f in files]
nbins = len(files)
files.append(os.path.join(input_dir,"colore_imap_s1_merged.fits"))
nu_indexes.append("MERGED")
cls = []

# Get nside
first_map = hp.read_map(files[0], field=0, dtype=np.float64)
nside = hp.get_nside(first_map)
lmax = int(sys.argv[4])
bands = nmt.NmtBin.from_lmax_linear(lmax, nlb=1)
ells = bands.get_effective_ells()
del first_map

# Get visibility map
print("Creating full-sky visibility map...") 
vmap = np.ones(hp.nside2npix(nside), dtype=np.float64) 
vmap_path = os.path.join(input_dir,f"visibility_map.fits")
hp.write_map(vmap_path, vmap, overwrite=True, dtype=np.float64) 
print(f"Saved visibility map to {vmap_path}") 
print_state("Vismap created") 

# Read temperature and wavelengths
nu_data = np.loadtxt(os.path.join(input_dir,"nuTable.txt"))
tz_data = np.loadtxt(os.path.join(input_dir,"tz.txt"))
nus = 1420.405751 / (1 + tz_data[:,0])
idx = np.argsort(nus)
nus,tz = nus[idx], tz_data[:,1][idx]

# Calculate mean brightness temperature for each frequency channel
Tbar_channels = []
for i in range(nbins):
    nu_min,nu_max = nu_data[i,0], nu_data[i,1]
    nu_int = np.linspace(nu_min, nu_max, 200)
    T_int = np.interp(nu_int, nus, tz)
    Tbar_channels.append(np.trapezoid(T_int,nu_int) / (nu_max-nu_min))
Tbar_channels = np.array(Tbar_channels)

# Calculate bandwidth-weighted mean temperature of the merged map
weights = nu_data[:nbins,1] - nu_data[:nbins,0]
Tbar_merged = np.sum(weights * Tbar_channels) / np.sum(weights)
print(f"Mean temperature of merged map: {Tbar_merged:.6e} mK")

# Loop over the HI maps
for i,path in enumerate(files):

    # Open HI intensity map
    print(f"Calculating HI Cls for HI map {nu_indexes[i]}...") 
    filename = os.path.basename(path)
    hi_map = hp.read_map(path, field=0, dtype=np.float64) 
    print_state(f"HI map {nu_indexes[i]} read") 

    # Convert brightness temperature into fractional HI fluctuations
    print(f"Initial mean brightness temperature: {np.mean(hi_map):.6e}")
    hi_map -= np.mean(hi_map)
    print(f"Map Nside: {nside}") 
    print(f"Mean brightness temperature: {np.mean(hi_map):.6e}") 
    print(f"Minimum delta_HI: {np.min(hi_map):.6e}") 
    print(f"Maximum delta_HI: {np.max(hi_map):.6e}") 
    print_state(f"HI map {nu_indexes[i]} normalized") 

    # Define NaMaster field, calculate pseudo Cls and decouple them
    f_hi = nmt.NmtField(vmap, [hi_map], lmax=lmax)
    print_state(f"NaMaster field {nu_indexes[i]} created")
    mm_matrix = nmt.NmtWorkspace.from_fields(f_hi, f_hi, bands)
    pseudo_cl = nmt.compute_coupled_cell(f_hi, f_hi)
    cls.append(mm_matrix.decouple_cell(pseudo_cl)[0])

    # Print general properties
    print(f"Number of multipoles: {len(ells)}")
    print(f"lmax: {lmax}")
    print(f"Minimum C_l: {np.min(cls[-1]):.4e}")
    print(f"Maximum C_l: {np.max(cls[-1]):.4e}")
    print_state(f"HI Cls {nu_indexes[i]} done")

    # Release memory
    del hi_map, f_hi, mm_matrix, pseudo_cl

# Convert temperature spectra into dimensionless spectra
print(Tbar_channels**2)
cls = np.array(cls)
for i in range(nbins):  cls[i] /= Tbar_channels[i]**2
cls[-1] /= Tbar_merged**2

# Correct cls of pixel window effect
pixwin = hp.pixwin(nside, lmax=lmax, pol=False)
cls_old = np.copy(cls)
cls = cls / pixwin[2:]**2

# Save all spectra in a single file
fname = os.path.join(input_dir,f"cls_namaster_{zmin}-{zmax}.txt")
header = "ell " + " ".join(f"Cl_nu{nu_indexes[i]:03d}" for i in range(nbins)) + " Cl_merged"
np.savetxt(fname, np.column_stack((ells, cls.T)), header=header)
print(f"\nSaved all {nbins+1} spectra to {fname}.")

# Plot all HI angular power spectra
plt.figure(figsize=(8, 5))
plt.fill_between(ells, np.min(cls[:-1],axis=0), np.max(cls[:-1],axis=0), 
                 alpha=0.25, label="Range - w/o pixwin")
plt.plot(ells, np.mean(cls[:-1],axis=0), linewidth=0.5)
plt.fill_between(ells, np.min(cls_old[:-1],axis=0), np.max(cls_old[:-1],axis=0), 
                 alpha=0.25, label="Range - original")
plt.plot(ells, np.mean(cls_old[:-1],axis=0), linewidth=0.5)
plt.plot(ells, cls[-1], label="Merged - w/o pixwin")
plt.plot(ells, cls_old[-1], label="Merged - original")
plt.xlabel(r"Multipole $\ell$")
plt.ylabel(r"$C_\ell$")
plt.title("HI angular power spectra (NaMaster)")
plt.yscale("log")
plt.grid(True, alpha=0.25)
plt.legend()
save_figure(os.path.join(plot_dir,f"cls_namaster_{zmin}-{zmax}.png"))
print_state("Finished")
