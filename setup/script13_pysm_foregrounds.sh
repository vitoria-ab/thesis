#!/bin/bash
#SBATCH --account=f202315069pexf1a
#SBATCH --job-name=script13_pysm_foregrounds
#SBATCH --time=00:20:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --partition=dev-arm
#SBATCH --output=script13_pysm_foregrounds_%j.out

module load Anaconda3
module load GSL
module load FFTW

eval "$(conda shell.bash hook)"
conda activate /projects/F202315069PEXF1/vitoria/envs/env_thesis

# Set persistent Astropy cache directory
export XDG_CACHE_HOME="$HOME/.cache"
mkdir -p "${XDG_CACHE_HOME}/astropy"

# Download PySM foreground maps
echo "=== Downloading PySM files ==="
python script13_pysm_foregrounds.py
echo "=== Finished! ==="

