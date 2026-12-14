# Imports
print("Importing", flush=True)
import os, sys
import time, psutil, resource
import numpy as np
import camb
import matplotlib.pyplot as plt
from scipy.interpolate import interp1d
from scipy.special import erf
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
    print(f"[MEM] [{h:02d}h{m:02d}m{s:05.2f}s] {label}: "
          + f"current RSS = {current_mem:.2f}; peak RSS so far = {max_mem:.2f} GB", flush=True)

# Get input parameters
zmin = float(sys.argv[3])
zmax = float(sys.argv[4])
gal_dir = f"{sys.argv[1]}_{zmin}-{zmax}"
hi_dir = f"{sys.argv[2]}_{zmin}-{zmax}"
final_dir = sys.argv[6]

# Define directories
results_dir = "/projects/F202315069PEXF1/vitoria/results"
gal_dir = os.path.join(results_dir, gal_dir)
hi_dir = os.path.join(results_dir, hi_dir)
output_dir = os.path.join(results_dir, final_dir)
plot_dir = os.path.join(output_dir, "plots")

# Read galaxy bias
print("Getting galaxy bias", flush=True)
bias_data = np.loadtxt(os.path.join(gal_dir, "bias.txt"))
zs_bias_gal, bias_gal_old = bias_data[:, 0], bias_data[:, 1]

# Read galaxy dndz
print("Getting galaxy dndz", flush=True)
dndz_data = np.loadtxt(os.path.join(gal_dir, "dndz.txt"))
zs_dndz, dndz_old = dndz_data[:, 0], dndz_data[:, 1]

# Read HI bias
print("Getting HI bias", flush=True)
bias_data = np.loadtxt(os.path.join(hi_dir, "bias.txt"))
zs_bias_hi, bias_hi_old = bias_data[:, 0], bias_data[:, 1]

# Read HI mean brightness temperature
print("Getting HI brightness temperature", flush=True)
tz_data = np.loadtxt(os.path.join(hi_dir, "tz.txt"))
zs_tz, tz_old = tz_data[:, 0], tz_data[:, 1]

# Read frequency bins and convert to redshift intervals
print("Getting HI redshift intervals", flush=True)
nu_data = np.loadtxt(os.path.join(hi_dir, "nuTable.txt"))
z_intervals = [(1420.405/nu_high - 1, 1420.405/nu_low - 1)
               for nu_low, nu_high in nu_data]
nbins = len(z_intervals)
print(f"Number of HI frequency bins: {nbins}")

# Interpolate on a common grid
print("Interpolating bias (gal+HI), dndz and tz", flush=True)
slope_HI = 0.003
slope_gal = 0.003
zs_min = max(zs_bias_gal.min(), zs_bias_hi.min(), zs_dndz.min(), zs_tz.min())
zs_max = min(zs_bias_gal.max(), zs_bias_hi.max(), zs_dndz.max(), zs_tz.max())
zs = np.arange(zs_min, zs_max, min(slope_HI,slope_gal)/100)

# Interpolate all quantities
bias_interp = interp1d(zs_bias_gal, bias_gal_old, kind="linear")
bias_gal = bias_interp(zs)
bias_interp = interp1d(zs_bias_hi, bias_hi_old, kind="linear")
bias_hi = bias_interp(zs)
dndz_interp = interp1d(zs_dndz, dndz_old, kind="linear")
dndz = dndz_interp(zs)
tz_interp = interp1d(zs_tz, tz_old, kind="linear")
tz = tz_interp(zs)

# Diagnostics
assert len(zs) == len(bias_gal) == len(bias_hi) == len(dndz) == len(tz)
assert len(zs) >= 5
assert np.all(np.isfinite(zs))
assert np.all(np.isfinite(bias_gal))
assert np.all(np.isfinite(dndz))
assert np.all(np.isfinite(tz))
assert np.all(np.diff(zs) > 0)
print(f"Redshift grid points: {len(zs)}")
print(f"Grid spacing: {min(slope_HI,slope_gal)/100:.3e}")
print_state("Interpolation done")

# Define HI source windows
print("Defining merged HI source window", flush=True)
def f(zlim, slope):  return erf((zs-zlim) / (np.sqrt(2)*slope))
W_hi = tz * 0.5 * (f(zmin, slope_HI) - f(zmax, slope_HI))
HI_window = camb.sources.SplinedSourceWindow(
    bias_z=bias_hi, dlog10Ndm=0.0, z=zs, W=W_hi, source_type="counts")

# Define galaxy source window
print("Defining galaxy source window", flush=True)
W_gal = dndz * 0.5 * (f(zmin, slope_gal) - f(zmax, slope_gal))
gal_window = camb.sources.SplinedSourceWindow(
    bias_z=bias_gal, dlog10Ndm=0.0, z=zs, W=W_gal, source_type="counts")
print_state("Source windows defined")

# Plotting source windows
print("Plotting source windows", flush=True)
fig, ax1 = plt.subplots(figsize=(7, 5))
ax1.plot(zs, W_hi / np.mean(W_hi), label="HI selection")
ax1.plot(zs, W_gal / np.mean(W_gal), label="Galaxy selection")
ax1.set_xlabel("Redshift z")
ax1.set_ylabel("Selection function normalized")
ax1.set_xlim(zmin-0.05, zmax+0.05)
ax1.grid(True, alpha=0.25)
ax2 = ax1.twinx()
ax2.plot(zs, tz, "r--", label="Mean HI temperature")
ax2.set_ylabel("Mean HI brightness temperature [mK]")
lines1, labels1 = ax1.get_legend_handles_labels()
lines2, labels2 = ax2.get_legend_handles_labels()
ax1.legend(lines1 + lines2, labels1 + labels2, loc="best")
ax1.set_title("Merged HI and galaxy selection functions")
save_figure(os.path.join(plot_dir, "cross_windows.png"))

# Define cosmology
csm = {
    'omega_M': 0.31,
    'omega_B': 0.05,
    'omega_L': 0.69,
    'h': 0.6774,
    'w': -1.0,
    'ns': 0.967,
    'sigma_8': np.nan,
    'As': 2.142e-9
}

# Set cosmology in CAMB
print("Setting cosmology", flush=True)
pars = camb.CAMBparams()
pars.set_cosmology(H0=100*csm["h"], ombh2=csm["omega_B"]*csm["h"]**2,
                   omch2=(csm["omega_M"]-csm["omega_B"])*csm["h"]**2,
                   omk=0.0, mnu=0.0)
pars.InitPower.set_params(As=csm["As"], ns=csm["ns"], r=0.)

# Define source terms
pars.WantCls = True 
pars.Want_CMB, pars.Want_CMB_lensing, pars.DoLensing                                                    = False, False, False
pars.SourceTerms.counts_velocity, pars.SourceTerms.counts_radial, pars.SourceTerms.counts_timedelay     = False, False, False
pars.SourceTerms.counts_ISW, pars.SourceTerms.counts_potential, pars.SourceTerms.counts_evolve          = False, False, False
pars.SourceTerms.line_phot_dipole, pars.SourceTerms.line_phot_quadrupole, pars.SourceTerms.line_basic   = False, False, False
pars.SourceTerms.line_distortions, pars.SourceTerms.line_extra, pars.SourceTerms.line_reionization      = False, False, False
pars.SourceTerms.use_21cm_mK                                                                            = False      
pars.SourceTerms.counts_density, pars.SourceTerms.counts_redshift, pars.SourceTerms.counts_lensing      = True, True, False

# Combine source functions
print("Combining source windows", flush=True)
pars.SourceWindows = [HI_window, gal_window]
print("Number of source windows:", len(pars.SourceWindows))

# Calculate Cls
print("Calculating merged HI x galaxy cross Cls", flush=True)
lmax = int(sys.argv[5])
pars.set_for_lmax(lmax, lens_potential_accuracy=0)
pars.NonLinear = camb.model.NonLinear_none
results = camb.get_results(pars)
cls_dict = results.get_source_cls_dict(raw_cl=True, lmax=lmax)

# Extract merged HI x galaxy cross-spectrum
cls_cross = cls_dict["W1xW2"][2:lmax+1]
ells_camb = np.arange(2, lmax+1)
print_state("CAMB cross Cls calculated")
fname = os.path.join(final_dir, f"cls_cross_camb_{zmin}-{zmax}.txt")
np.savetxt(fname, np.column_stack((ells_camb, cls_cross)), header="ell Cl")
print(f"Saved theoretical cross Cls to {fname}")

# Print general properties
print(f"Number of multipoles: {len(ells_camb)}")
print(f"lmax: {lmax}")
print(f"Minimum Cl: {np.min(cls_cross):.4e}")
print(f"Maximum Cl: {np.max(cls_cross):.4e}")
print(f"HI window integral: {np.trapezoid(W_hi, zs):.6e}")
print(f"Galaxy window integral: {np.trapezoid(W_gal, zs):.6e}")

# Plot cross-power spectrum
print("Plotting cross power spectrum", flush=True)
plt.figure(figsize=(8, 5))
plt.plot(ells_camb, cls_cross, label="CAMB: merged HI x galaxies")
plt.axhline(0, color="grey", linestyle="--", alpha=0.5)
plt.xlabel(r"Multipole $\ell$")
plt.ylabel(r"$C_\ell^{\mathrm{HI}\times g}$")
plt.title("Merged HI-galaxy angular cross-power spectrum (theory)")
plt.grid(True, alpha=0.25)
plt.legend()
save_figure(os.path.join(plot_dir, f"cls_cross_camb_{zmin}-{zmax}.png"))
print_state("Finished")
