#!/bin/bash
#SBATCH --job-name=run_colore
#SBATCH --account=f202315069pexf1a
#SBATCH --partition=normal-arm
#SBATCH --nodes=18
#SBATCH --ntasks=18
#SBATCH --cpus-per-task=1
#SBATCH --mem=24G
#SBATCH --time=00:30:00
#SBATCH --output=run_colore_%j.out

# Set slurm definitions correctly
set -e
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK

# Load modules
module purge
module load GCC
module load OpenMPI
module load GSL
module load FFTW
module load FFTW.MPI
module load CFITSIO
module load libconfig

# Start project
cd /projects/F202315069PEXF1/vitoria/running_colore
echo "Job started: $(date)"
start_time=$(date +%s)

folder="/projects/F202315069PEXF1/vitoria/results/${1}_${2}-${3}"
srun --cpu-bind=none /home/vitoria.ab/packages/CoLoRe/CoLoRe \
    "$folder/params.cfg" > "$folder/log.txt" 2>&1
exit_code=$?
cat "$folder/log.txt"
