#!/bin/bash
#SBATCH --job-name=globdb       # Job name
#SBATCH --time=106:00:00         # Time limit hrs:min:sec
#SBATCH --ntasks=1              # Number of tasks (usually 1 unless using MPI)                                                          
#SBATCH --cpus-per-task=20      # Number of CPU cores per task
##SBATCH --partition=bradley-gpu
#SBATCH --partition=mib
#SBATCH --mem=1000000

#bash mgnify_to_self.sh 
Rscript thresholds.R
