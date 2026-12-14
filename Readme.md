# Parallel streamline computation with MPI

## General info

This project implements a parallel 2D streamline computation with MPI using domain decomposition. Multiple 
block assignment strategies are compared on real simulation data with strong scaling

[full description](project_info/09-desmons-parallel-streamline-computation-mpi.pdf)


## code overview

a few [common structs](code/structs.h) are defined once

the main loop runs in [main](code/main.cpp)

The domain is [decomposed](code/decompose.cpp) with the chosen decomposition

[Seeds are distributed](code/seed.cpp) randomly within the decomposition

the [data is loaded](code/dataloader.cpp) independently on each process

inside a loop:

each particle gets an [interpolated](code/interpolate.cpp) velocity for its position, and is [integrated](code/integrate.cpp)

the streamsections can move outside of the border or into another process/ subdomain, which is [checked](code/locate_check.cpp)

at the end, the streamsections are [collected](code/flatten.cpp) and [reconstructed](code/reconstruct.cpp) into streamlines

the resulting streamlines and multiple metrics for analysis are [saved](code/save.cpp)

an [analysis](code/performance.py) on the collected metrics is done in python.

another python code helps to [visualise the streamlines in visit](code/visit.py)



## how to run

### make makefile :

vtk needs to be installed, and maybe pointed at during cmake depending on the system.

```
cd build
cmake ..
```

### run :

```
cd build
make streamlines 
mpirun -np <num_processors> ./streamlines <Re_number> <decomposition> <streamlines> <run> <overwrite> <save>
```

`<num_processors>`: the number of processors this will run on.

`<Re_number>`:  reynold's number. must correspond to the directory name containing the simulation. current possibilities are Re20, Re100, Re5000

`<decomposition>`: decomposition strategy. current decomposition strategies are cartesian (cartesian blocks), zorder (z-order curve), cyclic (blocks-cyclic), xstrips (strips on x) or ystrips (strips on y)

`<streamlines>`: desired number of streamlines. the simulation will match this number exactly.

`<run>`: tracker for which run we are on. only used to save metrics and modify random seeding seed. any int.

`<overwrite>`: should the current metrics be overwritten or not. the first run should always use overwrite to create the csv headers. 1 = yes, 0 = no

`<save>`: should the streamlines be saved. 1 = yes, 0 = no.

### run with slurm:

```
sbtach script.sh
```

### test :

```
cd build
make tester
mpirun -np 1 ./tester
```

### see the streamlines :
download the VisIt app
in the VisIt app, open the streamlines.curv file.
open the command and run the code in [visit.py](code/visit.py)

### calculate metrics :

pandas, matplotlib, ast and numpy need to be installed in the environment.

```
python code/performance.py
```


## figs / results

### streamlines

#### Re20
![re 20](figs/Re20.png)

### Re100
![re 100](figs/Re100.png)

### Re5000
![re 5000](figs/Re5000.png)

### performance

#### scaling
![strong scaling](figs/strong_scaling.png)

#### load balancing
![load balancing](figs/load_balancing.png)

### number of transfers
![number of transfers](figs/transfers.png)
