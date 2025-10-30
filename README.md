# parallel_programming


## OpenMP

Compiling:

```
xlc++ -O2 -std=c++14 -fopenmp main_omp.cpp -o omp
```

Launching on Polus:

```
mpisubmit.pl -t 1 -w 00:10 --stdout omp_L-1_threads-1_N-128.out omp -- 1 127 20 1 1 1
mpisubmit.pl -t 2 -w 00:10 --stdout omp_L-1_threads-2_N-128.out omp -- 2 127 20 1 1 1
mpisubmit.pl -t 4 -w 00:10 --stdout omp_L-1_threads-4_N-128.out omp -- 4 127 20 1 1 1
mpisubmit.pl -t 8 -w 00:10 --stdout omp_L-1_threads-8_N-128.out omp -- 8 127 20 1 1 1

mpisubmit.pl -t 2 -w 00:10 --stdout omp_L-1_threads-2_N-256.out omp -- 2 255 20 1 1 1
mpisubmit.pl -t 4 -w 00:10 --stdout omp_L-1_threads-4_N-256.out omp -- 4 255 20 1 1 1
mpisubmit.pl -t 8 -w 00:10 --stdout omp_L-1_threads-8_N-256.out omp -- 8 255 20 1 1 1
```

Scripts for `num_threads` > 8:

```
omp_L-1_threads-16_N-128.lsf
M = [16/8] + 1 = 3
#BSUB -n 3
#BSUB -W 00:15
#BSUB -o omp_L-1_threads-16_N-128.out
#BSUB -e omp_L-1_threads-16_N-128.err
#BSUB -R "span[hosts=1]"
OMP_NUM_THREADS=16 ./omp 16 127 20 1 1 1


omp_L-1_threads-16_N-256.lsf
M = [16/8] + 1 = 3
#BSUB -n 3
#BSUB -W 00:15
#BSUB -o omp_L-1_threads-16_N-256.out
#BSUB -e omp_L-1_threads-16_N-256.err
#BSUB -R "span[hosts=1]"
OMP_NUM_THREADS=16 ./omp 16 255 20 1 1 1


omp_L-1_threads-32_N-256.lsf
M = [32/8] + 1 = 5
#BSUB -n 5
#BSUB -W 00:15
#BSUB -o omp_L-1_threads-32_N-256.out
#BSUB -e omp_L-1_threads-32_N-256.err
#BSUB -R "span[hosts=1]"
OMP_NUM_THREADS=32 ./omp 32 255 20 1 1 1


omp_L-pi_threads-16_N-128.lsf
M = [16/8] + 1 = 3
#BSUB -n 3
#BSUB -W 00:15
#BSUB -o omp_L-pi_threads-16_N-128.out
#BSUB -e omp_L-pi_threads-16_N-128.err
#BSUB -R "span[hosts=1]"
OMP_NUM_THREADS=16 ./omp 16 127 20 3.1415926535 3.1415926535 3.1415926535

omp_L-pi_threads-16_N-256.lsf
M = [16/8] + 1 = 3
#BSUB -n 3
#BSUB -W 00:15
#BSUB -o omp_L-pi_threads-16_N-256.out
#BSUB -e omp_L-pi_threads-16_N-256.err
#BSUB -R "span[hosts=1]"
OMP_NUM_THREADS=16 ./omp 16 255 20 3.1415926535 3.1415926535 3.1415926535

omp_L-pi_threads-32_N-256.lsf
M = [32/8] + 1 = 5
#BSUB -n 5
#BSUB -W 00:15
#BSUB -o omp_L-pi_threads-32_N-256.out
#BSUB -e omp_L-pi_threads-32_N-256.err
#BSUB -R "span[hosts=1]"
OMP_NUM_THREADS=32 ./omp 32 255 20 3.1415926535 3.1415926535 3.1415926535
```

