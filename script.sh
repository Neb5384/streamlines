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

srun -n 1 ./streamlines Re5000 cartesian 1000 -1 1 0 #needed to initialise csv headers

for tasks in  {1..56}; do
    for re in Re5000; do
        for run in  {0..9}; do
            for decomp in cartesian zorder cyclic; do
                srun -n $tasks ./streamlines $re $decomp 1000 $run 0 0
                #srun -n $tasks ./streamlines $re cartesian $((STREAMLINES_PER_TASK * tasks)) $run 0 0 #for weak scaling
            done
        done
    done
done

