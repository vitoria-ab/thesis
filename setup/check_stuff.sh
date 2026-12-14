#!/bin/bash
#SBATCH --account=f202315069pexf1a
#SBATCH --job-name=check_colore
#SBATCH --time=00:05:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --mem=2G
#SBATCH --partition=normal-arm
#SBATCH --output=check_stuff_%j.out

module load GCC
module load OpenMPI
module load GSL
module load FFTW
module load FFTW.MPI
module load CFITSIO
module load libconfig

cd /home/vitoria.ab/packages/CoLoRe

echo "=== Architecture ==="
uname -m

echo "=== Executable ==="
file ./CoLoRe

echo "=== Makefile ==="
grep -nE 'GSL|gsl|CC|CFLAGS|LDFLAGS|LIBS|HEALPIX' Makefile

echo "=== Linked libraries ==="
ldd ./CoLoRe

echo "=== Git status ==="
git status