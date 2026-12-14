# Imports
import os, sys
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
zmin = float(sys.argv[3])
zmax = float(sys.argv[4])
gal_dir = f"{sys.argv[1]}_{zmin}-{zmax}"
hi_dir = f"{sys.argv[2]}_{zmin}-{zmax}"
final_dir = sys.argv[6]

# Define directories
results_dir = "/projects/F202315069PEXF1/vitoria/results"
output_dir = os.path.join(results_dir, final_dir)
plot_dir = os.path.join(output_dir, "plots")
os.makedirs(output_dir, exist_ok=True)
os.makedirs(plot_dir, exist_ok=True)

# Get file names
catalog_path = os.path.join(f"{results_dir}/{gal_dir}", "colore_srcs_merged.fits")
hi_path = os.path.join(f"{results_dir}/{hi_dir}", "colore_imap_s1_merged.fits")

# Open galaxy catalog and select redshift bin
print("Reading galaxy catalogue...", flush=True)
with fits.open(catalog_path, memmap=True) as hdul:
    cat = hdul[1].data
    zs = cat["Z_COSMO"] + cat["DZ_RSD"]
    selection = (zs >= zmin) & (zs <= zmax)
    positions = np.array([cat["RA"][selection], cat["DEC"][selection]])
Ngal = len(positions[0])
weights = np.ones(Ngal)
print(f"Number of galaxies: {Ngal}")
print_state("Catalog read")

# Read merged HI map
print("Reading merged HI map...", flush=True)
hi_map = hp.read_map(hi_path, field=0, dtype=np.float64)
nside = hp.get_nside(hi_map)
print(f"Map Nside: {nside}")
print_state("HI map read")

# Define NaMaster parameters
lmax = int(sys.argv[5])
bands = nmt.NmtBin.from_lmax_linear(lmax, nlb=1)
ells = bands.get_effective_ells()

# Create full-sky visibility map
print("Creating full-sky visibility map...", flush=True)
vmap = np.ones(hp.nside2npix(nside), dtype=np.float64)
vmap_path = os.path.join(output_dir, "visibility_map.fits")
hp.write_map(vmap_path, vmap, overwrite=True, dtype=np.float64)
print(f"Saved visibility map to {vmap_path}")
print_state("Vismap created")

# Convert brightness temperature into fractional HI fluctuations
mean_hi = np.mean(hi_map)
hi_map = hi_map / mean_hi - 1.0
print(f"Mean brightness temperature: {mean_hi:.6e}")
print(f"Minimum delta_HI: {np.min(hi_map):.6e}")
print(f"Maximum delta_HI: {np.max(hi_map):.6e}")
print_state("HI map normalized")

# Define NaMaster fields
print("Creating NaMaster fields...", flush=True)
f_cat = nmt.NmtFieldCatalogClustering(positions, weights, None, None,
                                      mask=vmap, lmax=lmax, lonlat=True)
f_hi = nmt.NmtField(vmap, [hi_map], lmax=lmax)
print_state("NaMaster fields created")

# Calculate cross-spectrum
print("Calculating galaxy-HI cross-spectrum...", flush=True)
mm_matrix = nmt.NmtWorkspace.from_fields(f_cat, f_hi, bands)
pseudo_cl = nmt.compute_coupled_cell(f_cat, f_hi)
cls = mm_matrix.decouple_cell(pseudo_cl)[0]
print_state("Cross-spectrum calculated")

# Correct cls of pixel window effect (only HI has pixelization effect)
pixwin = hp.pixwin(nside, lmax=lmax, pol=False)
cls_old = np.copy(cls)
cls = cls / pixwin[2:]
print_state("Pixel window correction applied")

# Save cross-spectrum
fname = os.path.join(output_dir, f"cls_namaster_cross_{zmin}-{zmax}.txt")
np.savetxt(fname, np.column_stack((ells, cls)), header="ell Cl")
print(f"Saved cross-spectrum to {fname}")

# Print general properties
print(f"Number of multipoles: {len(ells)}")
print(f"lmax: {lmax}")
print(f"Minimum C_l: {np.min(cls):.4e}")
print(f"Maximum C_l: {np.max(cls):.4e}")

# Plot angular cross-power spectrum
plt.figure(figsize=(8, 5))
plt.plot(ells, cls, label="Galaxy x HI")
plt.axhline(0, linestyle="--", color="black", linewidth=0.8)
plt.xlabel(r"Multipole $\ell$")
plt.ylabel(r"$C_\ell^{g\times HI}$")
plt.title("Galaxy-HI cross angular power spectrum (NaMaster)")
plt.grid(True, alpha=0.25)
plt.legend()
save_figure(os.path.join(plot_dir, f"cls_namaster_cross_{zmin}-{zmax}.png"))
print_state("Finished")
