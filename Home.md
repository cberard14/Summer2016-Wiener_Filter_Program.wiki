# Wiener Filter Through Direct Matrix Inversion

## To do list
- Update code with 2D program + demonstration of block Toeplitz function
- Update code with improved 1D program for single and multiple realizations
- Update documentation to reflect new functions and elimination of old ones
- Update documentation with how to download and use the programs on Scinet
- Update code with lensing reconstruction functions, demonstration
- Update code with Fisher Matrix formation program for 1, 2D cases
- Update documentation with maximum matrix size tables (for given # nodes)
- Update documentation with weak scaling tests (fixed number of matrix elements per node)

## Introduction
This purpose of this project is to write a 1-, 2-, and possibly 3-dimensional Wiener Filtering program that will essentially function as a black box. What differentiates this program from other projects with similar intent is that the goal here is to tackle the most expensive step -- the inversion of what can be a very large matrix -- through brute force rather than a fourier transform. This approach has the advantage of being accurate for a wider variety of problems, such as problems where the noise is not isotropic (in other words, it might depend on its position), or the process being studied is not stationary.

To do this, we rely on the tools provided in the massively parallel, open source linear algebra library [Elemental](http://libelemental.org/documentation/), as well as the computing power available at [Scinet](https://wiki.scinet.utoronto.ca/wiki/index.php/SciNet_User_Support_Library).

## 1D Main Program
This program takes a signal, transformation, and noise vector and forms the transformed product (what would be the noiseless "observable") by convolving the signal and transformation vectors. This is done through matrix multiplication, where the transformation vector is used as the basis (in this case the first column) of a circulant matrix which is then multiplied with the signal vector (what is then considered to be the "raw" signal). The noise vector is then added to produce the observable vector. 

The goal of the program is then to extract the raw signal by forming the Wiener Filter, which is a function of the transformation vector's circulant matrix, and the autocovariance matrices of the raw signal and noise. In our case, these matrices can all be calculated explicitly -- in practice, often models will be required to produce these matrices. 

### How to Run
This program currently works on Scinet's BGQ. After loading the appropriate modules and file paths (which can be found by doing a module show on elemental version 0.85), this folder as it is should compile. 

The command to run it (in a debugjob) is:

runjob --np 1 --ranks-per-node=1 --cwd=$PWD : $PWD/WF1D --raw ./Readfiles/rawsignal.txt --noise       ./Readfiles/noise.txt --transformation ./Readfiles/transformation.txt --print_intermediate true 

### Scaling
** PLEASE NOTE: This scaling is incorrect as of August 23rd! Found a bug which interfered with scaling and memory usage during inversion. New scaling plots to appear likely Tuesday September 6th**

The most intensive step in Wiener Filtering is the matrix inversion, which scales as O(n^3). The HPDInverse() function (labelled "HPD") is only relevant for our project, as the only matrices we will be inverting will be Hermitian positive-definite (that is, HPD). Scaling was tested for the inversion of a 50,000x50,000 matrix on GPC and BGQ on Scinet. "Max procs" means the maximum number of MPI processes per node were invoked; "max threads" means the maximum number of threads per core were invoked.
![scaling](https://s32.postimg.org/geu0j8lc5/updatedscaling.png)
To be added: scaling on GPC for maximum number of threads. Also to note is that when choosing the maximum number of threads, this involves oversubscribing them (there are two threads per core but you can subscribe double that amount in some cases) -- might be worth it to check the scaling without oversubscription. 

### Updates
#### July 19, 2016
##### Towards a Wiener Filter Program for finding a lensing function
For this task I'm looking to replicate the results Daniel is getting. The first part of this task is to come up with a lensing operator to produce the same simulated dynamic spectrum that he gets, so that when I'm able to come up with an estimate of the lense it should match the results he gets, as well as (of course) the actual lense he used. Ignoring the addition of noise for the moment, the plot below is of y=H*x in my program, where H is the lensing operator (100x10,000) and x is an array of length 10,000, y of 100. It is matched up with the same result Daniel gets.

![](https://s31.postimg.org/ie1kt45q3/dots_matrixmultiplication_vs_danielsfunction.png)

As can be seen, the points line up very closely. Recovering the original signal with the Wiener Filter leads to good approximation of the original array, x:

![](https://s32.postimg.org/jf4soqgad/recovered_unlensed.png)

zoomed:

![](https://s31.postimg.org/6239td797/recoveredarray_zoomed.png)

When noise is multiplied by 100, the recovered x through Wiener Filtering has a larger RMSE value but is still a very close approximation to the original values:

![](https://s32.postimg.org/pw0hjzwk5/extracted.png)

Now that we have established that the lensing operator is correct, and that the Wiener Filter program can adequately work with this type of signal extraction (where the original dynamic spectrum, x, was lensed, instead of convolved with another array), the task is to approximate the lense. This will be done following Hirata & Seljak 2002. The only thing missing is the covariance of the lensing function.

