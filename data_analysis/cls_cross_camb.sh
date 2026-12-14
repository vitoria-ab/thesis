#!/bin/bash
#SBATCH --account=f202315069pexf1a
#SBATCH --job-name=cls_cross_camb
#SBATCH --time=00:05:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=24G
#SBATCH --partition=normal-arm
#SBATCH --output=cls_cross_camb_%j.out

# Load modules and activate conda environment
module load Anaconda3
eval "$(conda shell.bash hook)"
conda activate /projects/F202315069PEXF1/vitoria/envs/env_thesis

# Set lmax (default is 300)
lmax=${5:-300}

# Run file
echo "Computing Cls with theoretical model ($2-$3) from $1 (lmax=$lmax)..."
python cls_cross_camb.py $1 $2 $3 $4 $lmax $6
echo "Finished!"