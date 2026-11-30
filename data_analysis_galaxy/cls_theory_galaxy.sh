#!/bin/bash
#SBATCH --account=f202315069pexf1a
#SBATCH --job-name=cls_theory_galaxy
#SBATCH --time=00:05:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --partition=normal-arm
#SBATCH --output=cls_theory_galaxy_%j.out

# Load modules and activate conda environment
module load Anaconda3
eval "$(conda shell.bash hook)"
conda activate /projects/F202315069PEXF1/vitoria/envs/env_thesis

# Run file
echo "Computing Cls with theoretical model ($2-$3) from $1..."
python cls_theory_galaxy.py $1 $2 $3
echo "Finished!"