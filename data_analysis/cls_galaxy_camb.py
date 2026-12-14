# Imports
print("Importing", flush=True)
import os, sys
import numpy as np
import camb
import matplotlib.pyplot as plt
from astropy.io import fits
from scipy.interpolate import interp1d
from scipy.ndimage import gaussian_filter1d
from scipy.special import erf
os.environ["XDG_CACHE_HOME"] = "/home/vitoria.ab/.cache"

# Function to save a figure
def save_figure(path):
    plt.tight_layout()
    plt.savefig(path, dpi=160, bbox_inches="tight")
    plt.close()
    print(f"Saved {path}")

# Get input parameters
print("Defining folders", flush=True)
zmin = float(sys.argv[2])
zmax = float(sys.argv[3])
dir = f"{sys.argv[1]}_{zmin}-{zmax}"

# Define directories (bias is not necessary, can be just a number)
input_dir = os.path.join("/projects/F202315069PEXF1/vitoria/results", dir)
plot_dir = os.path.join(input_dir, "plots")
print(f"Input directory: {input_dir}")

# Reading bias and cutting desired interval
print("Getting bias", flush=True)
bias_data = np.loadtxt(os.path.join(input_dir, "bias.txt"))
zs_old,bias_old = bias_data[:,0], bias_data[:,1]
bound = 0.02
mask = (zs_old>=zmin - bound) & (zs_old<=zmax + bound)
zs_old,bias_old = zs_old[mask], bias_old[mask] 

# Interpolating bias for more points
slope = 0.003
zs = np.arange(zs_old.min(), zs_old.max(), slope/10)
interp = interp1d(zs_old, bias_old, kind='linear')
bias = interp(zs)

# Reading dndz and cutting desired interval
print("Getting dndz", flush=True)
dndz_data = np.loadtxt(os.path.join(input_dir, "dndz.txt"))
zs_old,dndz_old = dndz_data[:,0], dndz_data[:,1]
bound = 0.02
mask = (zs_old>=zmin - bound) & (zs_old<=zmax + bound)
zs_old,dndz_old = zs_old[mask], dndz_old[mask] 

# Interpolating dndz for more points
slope = 0.003
zs = np.arange(zs_old.min(), zs_old.max(), slope/100)
interp = interp1d(zs_old, dndz_old, kind='linear')
dndz = interp(zs)
def f(zlim):  return erf((zs-zlim) / (np.sqrt(2)*slope)) 
window = 0.5 * (f(zmin) - f(zmax))   
dndz = dndz*window

# Reading bias and interpolating in the same zs as dndz
bias_data = np.loadtxt(os.path.join(input_dir, "bias.txt"))
bias_interp = interp1d(bias_data[:,0], bias_data[:,1], kind='linear')
bias = bias_interp(zs)

# Plot interpolated dndz and bias
fig, ax1 = plt.subplots(figsize=(7, 5))
ax1.plot(zs, dndz, label=r"$dN/(dz\,d\Omega) (interp.)$")
ax1.plot(zs_old, dndz_old, "k.", label=r"$dN/(dz\,d\Omega)$ (original)")
ax1.set_xlabel("Redshift z")
ax1.set_ylabel(r"$dN/(dz\,d\Omega)\ [\mathrm{deg}^{-2}]$")
ax1.set_xlim(zmin-0.05, zmax+0.05)
ax1.grid(True, alpha=0.25)
ax2 = ax1.twinx()
ax2.plot(zs, bias, "k--", label="Bias b(z)")
ax2.set_ylabel("Bias b(z)")
lines1, labels1 = ax1.get_legend_handles_labels()
lines2, labels2 = ax2.get_legend_handles_labels()
ax1.legend(lines1 + lines2, labels1 + labels2, loc="best")
ax1.set_title("Interpolated dndz and bias")
save_figure(os.path.join(plot_dir, "dndz_bias_interpolated.png"))

# ----------------------DIAGNOSTICS------------------------
assert len(zs) == len(dndz)
assert len(zs) >= 5
assert np.all(np.isfinite(zs))
assert np.all(np.isfinite(dndz))
assert np.all(np.diff(zs) > 0)
# ----------------------OVER------------------------

# Calculate expected number of galaxies and shot noise
print("Calculating expected shot noise", flush=True)
norm = np.trapezoid(dndz,zs)
Ngal_expected = norm * 4*np.pi * (180/np.pi)**2
cl_shot = 1 / (norm * (180/np.pi)**2)
print(f"Integrated dndz: {norm:.4f} galaxies/deg2")
print(f"Expected full-sky number of galaxies: {Ngal_expected:.0f}")
print(f"Expected shot noise: {cl_shot:.4e}")

print("Opening catalog", flush=True)
catalog_path = os.path.join(input_dir, "colore_srcs_merged.fits")
with fits.open(catalog_path, memmap=True) as hdul:
    zs_data = hdul[1].data["Z_COSMO"] + hdul[1].data["DZ_RSD"]
    Ngal = len(hdul[1].data)
    plt.plot(hdul[1].data["Z_COSMO"], hdul[1].data["DZ_RSD"], "k.", markersize=0.5, alpha=0.5)
    plt.xlabel("Z_COSMO")
    plt.ylabel("DZ_RSD")
    plt.title("RSD vs. Z_COSMO for all galaxies")
    save_figure(os.path.join(plot_dir, "RSD_effect.png"))
print(f"Actual number of galaxies: {Ngal}")
print(f"Catalogue shot noise: {4*np.pi/Ngal:.4e}")

# Define NaMaster parameters
nside = 512
lmax = int(sys.argv[4])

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

# Define galaxy source window
print("Define source window",flush=True) 
pars.SourceWindows = [camb.sources.SplinedSourceWindow( 
    bias_z=bias, dlog10Ndm=0.0, z=zs, W=dndz, source_type="counts")] 

print("Calculating Cls", flush=True)
pars.set_for_lmax(lmax, lens_potential_accuracy=0)  # <-- ADICIONAR nonlinear=True
pars.NonLinear = camb.model.NonLinear_none  #camb.model.NonLinear_none   #(other option)
results = camb.get_results(pars)
cls_dict = results.get_source_cls_dict(raw_cl=True, lmax=lmax)

# Selecting Cls
cls_camb = cls_dict["W1xW1"][2:lmax+1]
ells_camb = np.arange(2, lmax+1)
print("CAMB calculation finished!",flush=True)
camb_file = os.path.join(input_dir, f"cls_camb_{zmin}-{zmax}.txt")
np.savetxt(camb_file, np.column_stack((ells_camb, cls_camb)), header="ell Cl")
print(f"Saved theoretical Cls to {camb_file}")

# Check power suppression due to CoLoRe smoothing
R = 5.0;  fraction = 0.2
z_mean = (zmin + zmax) / 2
chi = results.comoving_radial_distance(z_mean)  # Mpc/h
lmax_R = chi/R * np.sqrt(-np.log(1 - fraction)) - 0.5
print(f"CoLoRe smoothing suppresses the power by " 
      + f"{fraction*100:.0f}% at ell~{lmax_R:.0f}")

# Print general properties
print(f"Number of multipoles: {len(ells_camb)}")
print(f"lmax: {lmax}")
print(f"C_0 (monopole): <not calculated>")
print(f"C_1 (dipole): <not calculated>")
print(f"Minimum C_l: {np.min(cls_camb):.4e}")
print(f"Maximum C_l: {np.max(cls_camb):.4e}")

# Plot angular power spectrum
plt.figure(figsize=(8, 5))
plt.plot(ells_camb, cls_camb)
plt.xlabel(r"Multipole $\ell$")
plt.ylabel(r"$C_\ell$")
plt.title("Galaxy angular power spectrum (theory)")
plt.yscale("log")
plt.grid(True, alpha=0.25)
save_figure(os.path.join(plot_dir, f"cls_camb_{zmin}-{zmax}.png"))

# Get previous namaster results and pixel-window effect
data = np.loadtxt(os.path.join(input_dir, f"cls_namaster_{zmin}-{zmax}.txt"))
ells, cls = data[:,0],data[:,1]
data = np.loadtxt(os.path.join(input_dir, f"cls_anafast_{zmin}-{zmax}.txt"))
ells_an, cls_an = data[:,0],data[:,1]

# Plot theory vs. calculated results
plt.figure(figsize=(8, 5))
plt.plot(ells, cls + 4*np.pi/Ngal, label="NaMaster (w/ shot)")
plt.plot(ells_an[2:], cls_an[2:] + 4*np.pi/Ngal, label="Anafast (w/o pixwin, w/ shot)")
plt.plot(ells_camb, cls_camb, label="CAMB")
plt.axhline(4*np.pi/Ngal, xmin=0.02, xmax=0.98, linestyle="--", color="k", 
            label="shot noise", alpha=0.5)
plt.axvline(lmax_R, ymin=0.02, ymax=0.98, linestyle="--", color="r", 
            label=f"{fraction*100:.0f}% suppression due to R={R:.0f}", alpha=0.5)
plt.xlabel(r"Multipole $\ell$") 
plt.ylabel(r"$C_\ell$")
plt.title("Galaxy angular power spectrum (theory vs. actual)")
plt.yscale("log")
plt.legend()
plt.grid(True, alpha=0.25)
save_figure(os.path.join(plot_dir, f"cls_{zmin}-{zmax}.png"))
