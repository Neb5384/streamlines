## make makefile :

cd build
cmake ..

## run :

cd build
make streamlines 
mpirun -np 8 ./streamlines

## test :

cd build
make tester
mpirun -np 1 ./tester

