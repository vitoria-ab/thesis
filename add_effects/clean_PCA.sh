#!/bin/bash
#SBATCH --account=f202315069pexf1a
#SBATCH --job-name=clean_PCA
#SBATCH --time=00:02:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=5G
#SBATCH --partition=normal-arm
#SBATCH --output=clean_PCA_%j.out

# Load modules and activate conda environment
module load Anaconda3
module load GSL
module load FFTW
eval "$(conda shell.bash hook)"
conda activate /projects/F202315069PEXF1/vitoria/envs/env_thesis

# Set Nfg (default = 4)
Nfg=${4:-4}

# Run file
echo "Cleaning with PCA ($2-$3) from $1..."
python clean_PCA.py $1 $2 $3 $Nfg
echo "Finished!"
