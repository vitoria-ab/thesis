# Imports
print("Importing", flush=True)
import os, sys
import time, psutil, resource
import numpy as np
import camb
import matplotlib.pyplot as plt
from scipy.interpolate import interp1d
from scipy.special import erf
import healpy as hp
from pathlib import Path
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
print("Defining folders", flush=True)
zmin = float(sys.argv[2])
zmax = float(sys.argv[3])
dir = f"{sys.argv[1]}_{zmin}-{zmax}"

# Define directories (bias is not necessary, can be just a number)
input_dir = os.path.join("/projects/F202315069PEXF1/vitoria/results", dir)
plot_dir = os.path.join(input_dir, "plots")
files = sorted(Path(input_dir).glob("colore_imap_s1_nu*.fits"))
nu_indexes = [int(os.path.basename(f).split("_nu")[-1].replace(".fits", "")) for f in files]
nbins = len(files)
print(f"Input directory: {input_dir}")

# Reading bias and cutting desired interval
print("Getting bias", flush=True)
bias_data = np.loadtxt(os.path.join(input_dir, "bias.txt"))
zs_old,bias_old = bias_data[:,0], bias_data[:,1]
bound = 0.02
mask = (zs_old>=zmin - bound) & (zs_old<=zmax + bound)
zs_old,bias_old = zs_old[mask], bias_old[mask] 

# Getting redshift slices
nu_data = np.loadtxt(os.path.join(input_dir, "nuTable.txt"))
z_intervals = [(1420.405/nu_high - 1, 1420.405/nu_low - 1)
               for nu_low, nu_high in nu_data]

# Interpolating bias for more points
dz = np.min([z_high-z_low for z_low,z_high in z_intervals])
zs = np.arange(zs_old.min(), zs_old.max(), dz*0.001)
interp = interp1d(zs_old, bias_old, kind='linear')
bias = interp(zs)

# Getting temperature
print("Getting temperature", flush=True)
tz_data = np.loadtxt(os.path.join(input_dir, "tz.txt"))
interp = interp1d(tz_data[:,0], tz_data[:,1], kind='linear')
tz = interp(zs)
print_state("bias + tz read")

# Define cosmology to use and grid of ks to generate
csm = {
    'omega_M': 0.31,       # Total matter density parameter today, Ω_m
    'omega_B': 0.05,       # Baryon density parameter today, Ω_b
    'omega_L': 0.69,       # Dark energy density parameter, Ω_Λ (we're considering a flat Universe)
    'h': 0.6774,           # Reduced Hubble constant: h = H0 / (100 km s^-1 Mpc^-1)
    'w': -1.0,             # Dark energy equation-of-state parameter, w = p / (ρ c²); -1 for ΛCDM
    'ns': 0.967,           # Scalar spectral index of primordial perturbations
    'sigma_8': np.nan,     # RMS matter density fluctuation in spheres of radius 8 h^-1 Mpc
    'As': 2.142e-9         # Amplitude of primordial scalar perturbations at the pivot scale
}

# Set cosmology in CAMB
print("Setting cosmology",flush=True)
pars = camb.CAMBparams()
pars.set_cosmology(H0=100*csm["h"], ombh2=csm["omega_B"]*csm["h"]**2, 
                   omch2=(csm["omega_M"]-csm["omega_B"])*csm["h"]**2,
                   omk=0.0, mnu=0.0)
pars.InitPower.set_params(As=csm["As"], ns=csm["ns"],r=0.)

# Define source terms
# includes RSD; excludes lensing + nonlinear perturbations
pars.WantCls = True 
pars.Want_CMB, pars.Want_CMB_lensing, pars.DoLensing                                                    = False, False, False
pars.SourceTerms.counts_velocity, pars.SourceTerms.counts_radial, pars.SourceTerms.counts_timedelay     = False, False, False
pars.SourceTerms.counts_ISW, pars.SourceTerms.counts_potential, pars.SourceTerms.counts_evolve          = False, False, False
pars.SourceTerms.line_phot_dipole, pars.SourceTerms.line_phot_quadrupole, pars.SourceTerms.line_basic   = False, False, False
pars.SourceTerms.line_distortions, pars.SourceTerms.line_extra, pars.SourceTerms.line_reionization      = False, False, False
pars.SourceTerms.use_21cm_mK                                                                            = False      
pars.SourceTerms.counts_density, pars.SourceTerms.counts_redshift, pars.SourceTerms.counts_lensing      = True, True, False

# Define individual HI source windows
print("Defining HI source windows", flush=True)
HI_windows = []
slope = 0.002
def f(zlim):  return erf((zs-zlim) / (np.sqrt(2)*slope)) 

# Loop over individual HI maps and begin plot
fig, ax1 = plt.subplots(figsize=(7, 5))
for i, (z_low,z_high) in enumerate(z_intervals):
    W = tz * 0.5 * (f(z_low) - f(z_high))
    HI_windows.append( 
        camb.sources.SplinedSourceWindow( 
            bias_z=bias, dlog10Ndm=0.0, z=zs, 
            W=W, source_type="counts")) 
    ax1.plot(zs, W, alpha=0.5) 

# Define merged HI source window
print("Defining merged HI source window", flush=True) 
slope = 0.005
def f(zlim):  return erf((zs-zlim) / (np.sqrt(2)*slope)) 
W = tz * 0.5 * (f(z_intervals[-1][0]) - f(z_intervals[0][1])) 
HI_windows.append( 
    camb.sources.SplinedSourceWindow( 
        bias_z=bias, dlog10Ndm=0.0, z=zs, 
        W=W, source_type="counts"))
pars.SourceWindows = HI_windows
print_state("Windows done")

# Finish plot
ax1.plot(zs, W, label="Merged")
ax1.set_xlabel("Redshift z")
ax1.set_ylabel("Window function W(z)")
ax1.set_xlim(zmin-0.05, zmax+0.05)
ax1.grid(True, alpha=0.25)
ax2 = ax1.twinx()
ax2.plot(zs, bias, "k--", label="Bias b(z)")
ax2.set_ylabel("Bias b(z)")
lines1, labels1 = ax1.get_legend_handles_labels()
lines2, labels2 = ax2.get_legend_handles_labels()
ax1.legend(lines1 + lines2, labels1 + labels2, loc="best")
ax1.set_title("Interpolated W and bias")
save_figure(os.path.join(plot_dir, "W_bias_interpolated.png"))

# Get nside
first_map = hp.read_map(files[0], field=0, dtype=np.float64)
nside = hp.get_nside(first_map)
lmax = int(sys.argv[4])

# Calculate Cls
print("Calculating Cls", flush=True)
pars.set_for_lmax(lmax, lens_potential_accuracy=0)
pars.NonLinear = camb.model.NonLinear_none
results = camb.get_results(pars)
cls_dict = results.get_source_cls_dict(raw_cl=True, lmax=lmax)

# Selecting Cls
ells_camb = np.arange(2, lmax+1)
cls_camb = []
for i in range(nbins):
    key = f"W{i+1}xW{i+1}"
    cls_camb.append(cls_dict[key][2:lmax+1])
key = f"W{nbins+1}xW{nbins+1}"
cls_camb.append(cls_dict[key][2:lmax+1])
print_state("CAMB Cls done")

# Save all spectra in a single file
cls_camb = np.array(cls_camb)
ells_camb = np.arange(2, lmax+1)
fname = os.path.join(input_dir, f"cls_camb_{zmin}-{zmax}.txt")
header = "ell " + " ".join(f"Cl_nu{nu_indexes[i]:03d}" for i in range(nbins)) + " Cl_merged"
np.savetxt(fname, np.column_stack((ells_camb, cls_camb.T)), header=header)
print(f"\nSaved all {nbins+1} spectra to {fname}.")

# Check power suppression due to CoLoRe smoothing
R = 5.0;  fraction = 0.2
chi = results.comoving_radial_distance((zmin+zmax) / 2)  # Mpc/h
lmax_R = chi/R * np.sqrt(-np.log(1 - fraction)) - 0.5
print(f"CoLoRe smoothing suppresses the power by " 
      + f"{fraction*100:.0f}% at ell~{lmax_R:.0f}")

# Print general properties
print(f"Number of multipoles: {len(ells_camb)}")
print(f"lmax: {lmax}")
print(f"C_0 (monopole): <not calculated>")
print(f"C_1 (dipole): <not calculated>")
print(f"Minimum C_l: {np.min(cls_camb):.4e}")
print(f"Maximum C_l: {np.max(cls_camb):.4e}", flush=True)

# DIAGNOSTICS
print("cls_camb shape:", cls_camb.shape, flush=True)
print("ells_camb shape:", ells_camb.shape, flush=True)

# Plot all HI angular power spectra
min_camb = np.min(cls_camb[:-1], axis=0)
max_camb = np.max(cls_camb[:-1], axis=0)
mean_camb = np.mean(cls_camb[:-1], axis=0)
plt.figure(figsize=(8, 5))
plt.fill_between(ells_camb, min_camb, max_camb, alpha=0.25, label=r"Range")
plt.plot(ells_camb, mean_camb, linewidth=0.5)
plt.plot(ells_camb, cls_camb[-1], "k-", label=f"Merged")
plt.xlabel(r"Multipole $\ell$")
plt.ylabel(r"$C_\ell$")
plt.title("HI angular power spectra (theory)")
plt.yscale("log")
plt.grid(True, alpha=0.25)
plt.legend()
save_figure(os.path.join(plot_dir, f"cls_camb_{zmin}-{zmax}.png"))

# Get previous NaMaster results
data = np.loadtxt(os.path.join(input_dir, f"cls_namaster_{zmin}-{zmax}.txt"))
ells, cls = data[:,0],data[:,1:].T
min_namaster = np.min(cls[:-1], axis=0)
max_namaster = np.max(cls[:-1], axis=0)
mean_namaster = np.mean(cls[:-1], axis=0)

# Plot theory vs. calculated results
plt.figure(figsize=(8, 5))
plt.fill_between(ells, min_namaster, max_namaster, alpha=0.25, label=r"NaMaster w/o pixwin")
plt.plot(ells, mean_namaster, linewidth=0.5)
plt.fill_between(ells_camb, min_camb, max_camb, alpha=0.25, label=r"CAMB")
plt.plot(ells_camb, mean_camb, linewidth=0.5)
line, = plt.plot(ells, cls[-1], label=f"NaMaster merged w/o pixwin")
plt.plot(ells_camb, cls_camb[-1], linestyle="--", label=f"CAMB merged")
plt.axvline(lmax_R, ymin=0.02, ymax=0.98, linestyle="--", color="r", 
            label=f"{fraction*100:.0f}% suppression (R={R:.0f})", alpha=0.8)
plt.xlabel(r"Multipole $\ell$") 
plt.ylabel(r"$C_\ell$")
plt.title("HI angular power spectrum (theory vs. actual)")
plt.yscale("log")
plt.legend()
plt.grid(True, alpha=0.25)
save_figure(os.path.join(plot_dir, f"cls_{zmin}-{zmax}.png"))
