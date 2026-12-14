# Imports
import sys
from pathlib import Path

# Get input parameters
zmin = float(sys.argv[2])
zmax = float(sys.argv[3])
dir = f"{sys.argv[1]}_{zmin}-{zmax}"

# Define directories
input_dir = Path("/projects/F202315069PEXF1/vitoria/results/") / dir
print(f"Input directory: {input_dir}")

for path in sorted(input_dir.glob("desi_uhf_imap_s1_nu*.fits")):
    new_name = path.name.replace("desi_uhf", "colore")
    new_path = path.with_name(new_name)
    path.rename(new_path)
    print(f"{path.name} -> {new_path.name}")