#!/bin/bash
#SBATCH --account=f202315069pexf1a
#SBATCH --job-name=rename
#SBATCH --time=00:05:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --partition=normal-arm
#SBATCH --output=rename_%j.out

# Load modules and activate conda environment
module load Anaconda3
eval "$(conda shell.bash hook)"
conda activate /projects/F202315069PEXF1/vitoria/envs/env_thesis

# Run file
echo "Renaming files from $1 _$2-$3..."
python rename.py $1 $2 $3
echo "Finished!"
