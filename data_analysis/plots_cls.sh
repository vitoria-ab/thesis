#!/bin/bash
#SBATCH --account=f202315069pexf1a
#SBATCH --job-name=plots_cls
#SBATCH --time=00:05:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --partition=normal-arm
#SBATCH --output=plots_cls_%j.out

# Load modules and activate conda environment
module load Anaconda3
eval "$(conda shell.bash hook)"
conda activate /projects/F202315069PEXF1/vitoria/envs/env_thesis

# Run file
echo "Plotting results ($1-$2) from ${@:3}..."
python plots_cls.py "$@"
echo "Finished!"