#!/bin/bash
#SBATCH --account=f202315069pexf1a
#SBATCH --job-name=add_beam
#SBATCH --time=00:05:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --partition=normal-arm
#SBATCH --output=add_beam_%j.out

# Load modules and activate conda environment
module load Anaconda3
module load GSL
module load FFTW
eval "$(conda shell.bash hook)"
conda activate /projects/F202315069PEXF1/vitoria/envs/env_thesis

# Run file
echo "Adding telescope beam to HI maps ($2-$3) from $1..."
python add_beam.py $1 $2 $3
echo "Finished!"
