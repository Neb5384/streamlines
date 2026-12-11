## make makefile :

cd build
cmake ..

## run :

cd build
make streamlines 
mpirun -np 8 ./streamlines Re20 cartesian 1000 0 1 0

## test :

cd build
make tester
mpirun -np 1 ./tester

