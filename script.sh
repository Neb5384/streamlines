#!/bin/bash
#SBATCH --job-name=streamlines # Job name
#SBATCH --output=out/output.txt # Standard output file
#SBATCH --error=out/error.txt # Standard error file
#SBATCH --ntasks=8 # Number of total tasks
#SBATCH --nodes=1 # Number of nodes
#SBATCH --time=0-10:00 # Maximum runtime (D-HH:MM)
#SBATCH --nodelist=gpu[9] # Specific nodes [Optional]
#SBATCH --mem-per-cpu=1G # Memory per task
srun -n 8 ./streamlines