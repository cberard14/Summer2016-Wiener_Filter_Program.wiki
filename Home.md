# Wiener Filter Through Direct Matrix Inversion

## Introduction
This purpose of this project is to write a 1-, 2-, and possibly 3-dimensional Wiener Filtering program that will essentially function as a black box. What differentiates this program from other projects with similar intent is that the goal here is to tackle the most expensive step -- the inversion of what can be a very large matrix -- through brute force rather than a fourier transform or through iterative algorithms. To do this, we rely on the tools provided in the massively parallel, open source linear algebra library [Elemental](http://libelemental.org/documentation/), as well as the computing power available at [Scinet](https://wiki.scinet.utoronto.ca/wiki/index.php/SciNet_User_Support_Library).

For a summary of the science behind this program and a more in-depth discussion of its goals, please see the project's initial write up [http://squirrel.cita.utoronto.ca/%7Epen/wiki/images/c/c3/AST1500Proposal.pdf](here).

## 1D Main Program
This program takes a signal, transformation, and noise vector and forms the transformed product (what would be the noiseless "observable") by convolving the signal and transformation vectors. This is done through matrix multiplication, where the transformation vector is used as the basis (in this case the first column) of a circulant matrix which is then multiplied with the signal vector (what is then considered to be the "raw" signal). The noise vector is then added to produce the observable vector. 

The goal of the program is then to extract the raw signal by forming the Wiener Filter, which is a function of the transformation vector's circulant matrix, and the autocovariance matrices of the raw signal and noise. In our case, these matrices can all be calculated explicitly -- in practice, often models will be required to produce these matrices. 

### How to Run
This program currently works on Scinet's BGQ. After loading the appropriate modules and file paths (which can be found by doing a module show on elemental version 0.85), this folder as it is should compile. 

The command to run it (in a debugjob) is:

runjob --np 1 --ranks-per-node=1 --cwd=$PWD : $PWD/WF1D --raw ./Readfiles/rawsignal.txt --noise       ./Readfiles/noise.txt --transformation ./Readfiles/transformation.txt --print_intermediate true 

### Updates
#### June 28, 2016 (& Coverage of past work)
Wiki entry and Git repository created. Test files can be found in the "Readfiles" directory, source code in the "src" directory, headers in the "include" directory. 

The Readfiles directory contains a matrix "rawsignal.txt" which serves as the raw data. Each row in this matrix is a realization (or measurement) of some simulated process. For brevity, the main program works with the first row only. Similarly, there is a noise matrix "noise.txt" whose rows are measurements, and so we only work with the first row to keep the example simple. The vector "transformation.txt" is the vector we wish to convolve with one row of the rawsignal.txt data. 

After grabbing the first row of the raw signal data, and noise data, the observable vector is formed by convolving the raw signal with the transformation vector, and then adding the noise, as shown in the following five plots:

![Raw signal](https://s32.postimg.org/prlicbqmd/raw.png)
![transformation vector](https://s31.postimg.org/7v5ktjfwr/transformationvector.png)
![noise](https://s32.postimg.org/en227hiph/noise.png)
![convolution with raw](https://s32.postimg.org/fqbbl2pjp/transconvolvedwithraw.png)
![observable](https://s32.postimg.org/4m5y600sl/convolvedsigplusnoise.png)

Then, the autocovariance matrices for the raw signal and the noise vectors are created, and used to form the Wiener Filter. The result of this filtering is shown below:

![recovered vs raw](https://s32.postimg.org/8pnbsanrp/recoveredvsraw.png)

## Known Issues
Autocovariance matrices are not positive definite!