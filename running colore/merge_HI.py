# Imports
import sys,os
from pathlib import Path
import warnings
import numpy as np
from astropy.units import UnitsWarning
import healpy as hp
warnings.filterwarnings("ignore", category=UnitsWarning)

# Get input parameters
zmin = float(sys.argv[2])
zmax = float(sys.argv[3])
dir = f"{sys.argv[1]}_{zmin}-{zmax}"

# Define directories
input_dir = Path("/projects/F202315069PEXF1/vitoria/results/") / dir
print(f"Input directory: {input_dir}")
output_file = input_dir/"colore_imap_s1_merged.fits"

# Create a copy of nuTable
if os.path.exists(input_dir/"nuTable_total.txt"):
    print("Deleting previous try...", flush=True)
    os.remove(input_dir/"nuTable.txt")
    os.rename(input_dir/"nuTable_total.txt", input_dir/"nuTable.txt")
nu_data = np.loadtxt(input_dir/"nuTable.txt")
np.savetxt(input_dir/"nuTable_total.txt", nu_data, fmt="%.18e")

# Find all source catalogs
files = sorted(input_dir.glob("colore_imap_s1_nu*.fits"))
files = [f for f in files if f != output_file]
print(f"Found {len(files)} maps.", flush=True)

# Necessary quantities
nu21 = 1420.405
selected_files = []
selected_indices = []

# Select maps whose redshift intervals overlap [zmin, zmax]
for i, path in enumerate(files):
    z_low = nu21/nu_data[i,1] - 1
    z_high = nu21/nu_data[i,0] - 1
    if z_low <= zmax and z_high >= zmin:
        selected_files.append(path)
        selected_indices.append(i)
    else:
        print(f"Excluded: {i} | z = [{z_high:.6f}, {z_low:.6f}]", flush=True)
        os.remove(path)

# Check if everything worked correctly
N = len(selected_files)
print(f"Selected {N} maps out of {len(files)}.", flush=True)
if not selected_files:  raise ValueError(f"No HI maps overlap the interval [{zmin}, {zmax}]!")

# Read and calculate the weighted sum of the selected maps
master_map = None;  total_weight = 0
for i,path in zip(selected_indices,selected_files):
    weight = nu_data[i,1] - nu_data[i,0]
    sky_map = hp.read_map(path)
    if master_map is None:  master_map = np.zeros_like(sky_map, dtype=np.float64)
    master_map += weight*sky_map
    total_weight += weight
master_map /= total_weight

# Save the master HI map
hp.write_map(output_file, master_map, overwrite=True, dtype=np.float32)
print(f"Saved master HI map: {output_file}", flush=True)

# Save nuTable.txt containing only the selected rows
selected_nu_data = nu_data[selected_indices]
np.savetxt(input_dir / "nuTable.txt", selected_nu_data, fmt="%.18e")
print(f"Saved nuTable.txt with {len(selected_nu_data)} entries.", flush=True)
print(f"Original table backed up as nuTable_total.txt.", flush=True)
