# Imports
import os,sys
import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path

# Function to save a figure
def save_figure(path):
    plt.tight_layout()
    plt.savefig(path, dpi=160, bbox_inches="tight")
    plt.close()
    print(f"Saved {path}")

# Get input parameters
print("Defining folders", flush=True)
zmin = float(sys.argv[1])
zmax = float(sys.argv[2])

# Define directories to choose
dir = "final_HI_DESIxHI"
input_dirs = ["HI_DESIxHI", "HI_DESIxHI", "HI_DESIxHI_wFG_wPCA5"]
packages = ["namaster", "camb", "namaster"]

# Create final directory
results_dir = Path("/projects/F202315069PEXF1/vitoria/results")
output_dir = results_dir / dir
output_dir.mkdir(parents=True, exist_ok=True)

# Read all package results
print(f"Reading spectra", flush=True)
spectra = []
for i,dir_name in enumerate(input_dirs):

    # Check specific file
    input_dir = results_dir / f"{dir_name}_{zmin}-{zmax}"
    fname = input_dir / f"cls_{packages[i]}_{zmin}-{zmax}.txt"
    if not fname.exists():
        print(f"WARNING: File not found: {fname}")
        continue

    # Read spectra and header
    data = np.loadtxt(fname)
    ells = data[:,0];  cls = data[:,1:].T
    with open(fname, "r") as f:
        header = f.readline().strip("# \n").split()
    labels = header[1:]
    if len(labels) != len(cls):  labels = [f"Cl_{i}" for i in range(len(cls))]
    spectra.append({"dir":dir_name, "package":packages[i], "ells": ells, "cls": cls})
    print(f"Read {fname}: {cls.shape[0]} spectra, {len(ells)} multipoles")

# Check if there were any files found, if not return an error
if not spectra:
    raise RuntimeError(f"No files were found!")

# Plot spectra from all directories
print("Plotting spectra", flush=True)
plt.figure(figsize=(8, 5))
for dic in spectra:
    ells = dic["ells"]
    cls = dic["cls"]
    if len(cls) == 1:
        plt.plot(ells, cls[0], label=f'{dic["dir"]}+{dic["package"]}')
    else:
        plt.fill_between(ells, np.min(cls[:-1], axis=0), np.max(cls[:-1], axis=0), 
                         alpha=0.25, label=f'{dic["dir"]}+{dic["package"]} (range)')
        plt.plot(ells, np.mean(cls[:-1], axis=0), linewidth=0.8)
        plt.plot(ells, cls[-1], linewidth=1.5, label=f'{dic["dir"]}+{dic["package"]} (merged)')

# Create figure
plt.xlabel(r"Multipole $\ell$")
plt.ylabel(r"$C_\ell$")
plt.title("Angular power spectra")
plt.yscale("log")
plt.grid(True, alpha=0.25)
plt.legend()
save_figure(output_dir / f"cls_total_{zmin}-{zmax}.png")
