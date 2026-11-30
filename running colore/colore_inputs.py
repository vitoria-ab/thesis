# Initial imports
import os
import sys
import numpy as np
import camb
import time,psutil,resource
from scipy.special import erf
import libconf

# Define function to print current state
START_TIME = time.time()
def print_state(label):
    ''' Print the current and peak memory usage along with the elapsed time. '''

    current_mem = psutil.Process().memory_info().rss / 1e9
    max_mem = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6
    t = time.time() - START_TIME
    h,m,s = int(t // 3600), int((t%3600) // 60), t % 60
    print(f'[MEM] [{h:02d}h{m:02d}m{s:05.2f}s] {label}: current RSS = {current_mem:.2f}; peak RSS so far = {max_mem:.2f} GB', flush=True)
    return
print_state("Start")

# Get input parameters
zmin = float(sys.argv[2])
zmax = float(sys.argv[3])
dir = f"{sys.argv[1]}_{zmin}-{zmax}"

# Define directories
input_dir = os.path.abspath("/projects/F202315069PEXF1/vitoria/results/" + dir)
os.makedirs(input_dir, exist_ok=True)
print(f"Input directory: {input_dir}")

# Define cosmology to use and grid of ks to generate
csm = {
    'omega_M': 0.31,       # Total matter density parameter today, Ω_m
    'omega_B': 0.05,       # Baryon density parameter today, Ω_b
    'omega_L': 0.69,       # Dark energy density parameter, Ω_Λ (we're considering a flat Universe)
    'h': 0.6774,           # Reduced Hubble constant: h = H0 / (100 km s^-1 Mpc^-1)
    'w': -1.0,             # Dark energy equation-of-state parameter, w = p / (ρ c²); -1 for ΛCDM
    'ns': 0.967,           # Scalar spectral index of primordial perturbations
    'sigma_8': np.nan,     # RMS matter density fluctuation in spheres of radius 8 h^-1 Mpc; calculated by CAMB
    'As': 2.142e-9         # Amplitude of primordial scalar perturbations at the pivot scale
}
Npoints = 500;  kmin = 1e-4;  kmax = 2.

# Set cosmology in CAMB
pars = camb.CAMBparams()
pars.set_cosmology(H0=100*csm["h"], ombh2=csm["omega_B"]*csm["h"]**2, 
                   omch2=(csm["omega_M"]-csm["omega_B"])*csm["h"]**2, 
                   omk=0.0, mnu=0.0)
pars.set_dark_energy(w=csm["w"])
pars.InitPower.set_params(As=csm["As"], ns=csm["ns"], r=0)
pars.set_matter_power(redshifts=[0.], kmax=100, nonlinear=False)
pars.NonLinear = camb.model.NonLinear_none

# Calculate pk + sigma_8 and save results
results = camb.get_results(pars)
k,_,pk = results.get_matter_power_spectrum(minkh=kmin, maxkh=kmax, npoints=Npoints)
pk = pk[0]
np.savetxt(f"{input_dir}/pk.txt", np.column_stack((k, pk)))
print_state("Pk done")

# Alter cosmology to use sigma_8
csm["sigma_8"] = float(results.get_sigma8()[0])


# ---------- Generate dndz, bias, Tz and nuTable files ----------
# bias
zmin = 0;  zmax = 3;  step = 0.01
z = np.arange(zmin, zmax + step, step)
bias = np.ones_like(z)
np.savetxt(f"{input_dir}/bias.txt", np.column_stack((z, bias)))

# dndz (in units of deg^-2)
A = 40.35 * 3600;  alpha = 1.044;  z0 = 0.568;  beta = 1.742
dndz = A * z**alpha * np.exp(-(z/z0)**beta)
np.savetxt(f"{input_dir}/dndz.txt", np.column_stack((z, dndz))) 
print_state("CoLoRe files done") 


# ---------- Generate CoLoRe config file ----------
zmin=0.0001;  zmax=1.5;  n_grid=2048;  n_side=256;  seed=1000
config = {}
config['global'] = {'prefix_out': f'{input_dir}/colore',
                    'output_format': 'FITS',
                    'output_density': False,
                    'pk_filename': f'{input_dir}/pk.txt',
                    'z_min': zmin,
                    'z_max': zmax,
                    'seed': seed,
                    'write_pred': False,
                    'just_write_pred': True}
config['field_par'] = {'r_smooth': 5.0,  
                       'smooth_potential': True,
                       'n_grid': n_grid,
                       'dens_type': 1,  
                       'lpt_buffer_fraction': 0.6,
                       'lpt_interp_type': 1,
                       'lpt_vels': 1, 
                       'output_lpt': 0}
config['cosmo_par'] = csm
config['srcs1'] = {'nz_filename': f'{input_dir}/dndz.txt',
                   'bias_filename': f'{input_dir}/bias.txt',
                   'include_lensing': False,
                   'store_skewers': False}
with open(f'{input_dir}/params.cfg', 'w') as configfile:
    libconf.dump(config, configfile)
