all: para
	mpirun -np 8 ./run

para:
	mpic++ ../code/main.cpp -o run

test:
	mpic++ ../code/test.cpp -o test_c
	mpirun -np 1 ./test_c

clean:
	rm run
	rm test_c