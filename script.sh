#!/bin/bash
#SBATCH --job-name=streamlines # Job name
#SBATCH --output=out/output.txt # Standard output file
#SBATCH --error=out/error.txt # Standard error file
#SBATCH --ntasks=56 # Number of total tasks
#SBATCH --nodes=1 # Number of nodes
#SBATCH --time=0-10:00 # Maximum runtime (D-HH:MM)
#SBATCH --nodelist=gpu[9] # Specific nodes [Optional]
#SBATCH --mem-per-cpu=700M # Memory per task

STREAMLINES_PER_TASK=50

cd build
for tasks in 1 2 4 8 16 32 56; do
    for re in Re20 Re100 Re5000; do
        for run in  {0..9}; do
            srun -n $tasks ./streamlines $re cartesian 250 $run 0 0
            srun -n $tasks ./streamlines $re cartesian $((STREAMLINES_PER_TASK * tasks)) $run 0 0
        done
    done
done
