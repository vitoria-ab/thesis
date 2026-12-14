#!/bin/bash
#SBATCH --account=f202315069pexf1a
#SBATCH --job-name=cls_galaxy_namaster
#SBATCH --time=00:20:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=24G
#SBATCH --partition=normal-arm
#SBATCH --output=cls_galaxy_namaster%j.out

# Load modules and activate conda environment
module purge
module load Anaconda3
module load GCC
module load GSL
module load FFTW
eval "$(conda shell.bash hook)"
conda activate /projects/F202315069PEXF1/vitoria/envs/env_thesis

# Make sure the threads are correct
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK

# Set lmax (default is 300)
lmax=${4:-300}

# Run file
echo "Computing Cls with NaMaster ($2-$3) from $1 (lmax=$lmax)..."
python cls_galaxy_namaster.py $1 $2 $3 $lmax
echo "Finished!"