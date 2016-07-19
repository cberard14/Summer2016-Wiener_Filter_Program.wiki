# Wiener Filter Through Direct Matrix Inversion

## Introduction
This purpose of this project is to write a 1-, 2-, and possibly 3-dimensional Wiener Filtering program that will essentially function as a black box. What differentiates this program from other projects with similar intent is that the goal here is to tackle the most expensive step -- the inversion of what can be a very large matrix -- through brute force rather than a fourier transform or through iterative algorithms. To do this, we rely on the tools provided in the massively parallel, open source linear algebra library [Elemental](http://libelemental.org/documentation/), as well as the computing power available at [Scinet](https://wiki.scinet.utoronto.ca/wiki/index.php/SciNet_User_Support_Library).

For a summary of the science behind this program and a more in-depth discussion of its goals, please see the project's initial write up [here](http://squirrel.cita.utoronto.ca/%7Epen/wiki/images/c/c3/AST1500Proposal.pdf).

## 1D Main Program
This program takes a signal, transformation, and noise vector and forms the transformed product (what would be the noiseless "observable") by convolving the signal and transformation vectors. This is done through matrix multiplication, where the transformation vector is used as the basis (in this case the first column) of a circulant matrix which is then multiplied with the signal vector (what is then considered to be the "raw" signal). The noise vector is then added to produce the observable vector. 

The goal of the program is then to extract the raw signal by forming the Wiener Filter, which is a function of the transformation vector's circulant matrix, and the autocovariance matrices of the raw signal and noise. In our case, these matrices can all be calculated explicitly -- in practice, often models will be required to produce these matrices. 

### How to Run
This program currently works on Scinet's BGQ. After loading the appropriate modules and file paths (which can be found by doing a module show on elemental version 0.85), this folder as it is should compile. 

The command to run it (in a debugjob) is:

runjob --np 1 --ranks-per-node=1 --cwd=$PWD : $PWD/WF1D --raw ./Readfiles/rawsignal.txt --noise       ./Readfiles/noise.txt --transformation ./Readfiles/transformation.txt --print_intermediate true 

### Scaling
The most intensive step in Wiener Filtering is the matrix inversion. The HPDInverse() function (labelled "HPD") and SymmetricInverse() functions ("symm") scale as follows:
![scaling](https://s31.postimg.org/ilvbi2i0b/scalingtest.png)
Although covariance matrices are Hermitian positive definite by definition, numerical noise can lead to small non-zero, sometimes negative (ex. -1.0e-15) eigenvalues. In this case the HPDInverse() function throws an exception, and so the alternative is the SymmetricInverse() function which features slightly worse scaling but allows the matrix to be inverted without changing its eigenvalues.  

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


#### June 28, 2016 (& Coverage of past work)
Wiki entry and Git repository created. Test files can be found in the "Readfiles" directory, source code in the "src" directory, headers in the "include" directory. 

The Readfiles directory contains a matrix "rawsignal.txt" which serves as the raw data. Each row in this matrix is a realization (or measurement) of some simulated process. For brevity, the main program works with the first row only. Similarly, there is a noise matrix "noise.txt" whose rows are measurements, and so we only work with the first row to keep the example simple. The vector "transformation.txt" is the vector we wish to convolve with one row of the rawsignal.txt data. 

After grabbing the first row of the raw signal data, and noise data, the observable vector is formed by convolving the raw signal with the transformation vector, and then adding the noise, as shown in the following six plots. The first plot is the raw signal, and the second plot is its autocovariance. The "transformation" vector is the array the original signal was convolved with, the noise added is depicted in the following plot, and then afterwards its covariance. The convolution of the raw signal and the transformation vector is shown, then with noise added to produce the "observable" -- that is, the simulated data.

![Raw signal](https://s32.postimg.org/prlicbqmd/raw.png)
![Autocovariance function](https://s32.postimg.org/6lmgnq3yt/signalcovariance.png)
![transformation vector](https://s31.postimg.org/7v5ktjfwr/transformationvector.png)
![noise](https://s32.postimg.org/en227hiph/noise.png)
![Noise Autocovariance function](https://s32.postimg.org/9jq3mdln9/noisecovariance.png)
![convolution with raw](https://s32.postimg.org/fqbbl2pjp/transconvolvedwithraw.png)
![observable](https://s32.postimg.org/4m5y600sl/convolvedsigplusnoise.png)

The result of filtering one realization of data is shown below. One realization simply means there is only one "raw" signal, one noise estimate -- that is, only one "measurement" for each.

![recovered vs raw](https://s32.postimg.org/8pnbsanrp/recoveredvsraw.png)

When multiple realizations of the original array, and noise respectively, are used to calculate the autocovariance, the result is better filtering:
![](https://s31.postimg.org/4eetkyp8r/singlevsmulti.png)
The blue line has a root mean square error of 0.69, the red line of 0.069.

## Documentation
###Vector Functions

**void GetAutocovarianceVector(vector<double>& v, vector<double>&v_out)**
* accepts vector v of length n, returns vector v_out of length 2*n-1 arranged such that a symmetric circulant matrix is produced with the Toeplitz() function

**void Autocovariance1DReal(vector<double>& v,vector<double>& autocovariance)**
* accepts vector v of length n, returns the autocovariance of vector v of length n.
* equation used: 

![](https://s32.postimg.org/8z5zm18p1/autocovarianceeqn.gif)

**void GetRow(DistMatrix<double>& A,int row,vector<double>& v)**
* accepts matrix A and a row number specified by “row”, returns that row in the form of a vector, v.

**void GetCirculantGeneratingVector(vector<double>& v_original, vector<double>& v_out)**
* accepts vector v_original of length n, returns a vector v_out of length 2n-1 such that a circulant matrix is produced by the Toeplitz() function.

**void VectorToDistMatrix(vector<double>& v, DistMatrix<double>& M)**
* accepts vector v, returns equivalent column matrix.

**void DistMatrixToVector(DistMatrix<double>& A, vector<double>& v_out)**
* accepts column matrix A, returns equivalent vector v_out


###Matrix Functions
**void SetSubMatrix(DistMatrix<double>& A,DistMatrix<double>& Asub,int istart,int jstart)**
*  accepts matrix A, returns matrix Asub where Asub is a square portion of A beginning 	at top left corner designated by (istart, jstart)

**void GetAutocovarianceMatrix(DistMatrix<double>& v_data, DistMatrix<double>&  CovarMatrix)**
* Accepts data vector v_data of length n
* calls DistMatrixToVector to convert v_data to a column matrix
* calls Autocovariance1DReal to get the autocovariance of v_data
* calls GetAutocovarianceVector to convert this autocovariance vector to a symmetric circulant matrix generating vector
* calls Toeplitz to produce this matrix
* returns matrix CovarMatrix


!!!!!! swap X and A to adhere to in first, out last convention! !!!!!!

**void FillBlockToeplitz(DistMatrix<double>& A,DistMatrix<double>& X)**
* accepts matrix of row vectors X
* For each row in X, call GetRow to convert that row to a vector object
* call GetCirculantGeneratingVector to convert that vector into a 2*n-1 copy that will 	produce a circulant matrix
* call Toeplitz to generate that circulant matrix
* call SetSubMatrix to set a block of A to the produced circulant matrix
* return matrix A that is block circulant (circulant submatrices arranged in a circulant 		arrangement themselves)

###Wiener Filter 1D Functions
**void WienerFilter1D(DistMatrix<double>& unlensed, DistMatrix<double>& lense, 
			DistMatrix<double>& lensed, DistMatrix<double>& noise, 						DistMatrix<double>& recovered)**


## Known Issues
### Instability Due To Small Eigenvalues
#### Fixed as of July 14: issue was caused by subtracting off the mean when creating autocovariance matrices! Formula updated in Wiener Filter function... new git commit to follow soon!!

This program uses double precisions for all decimals, but this accuracy seems to lead to instability when creating an inverse matrix from the covariance matrices. In this example I chose an array of 5 random numbers ("raw"), convolved this array with another array of 5 random numbers, and added a small amount of noise. Then, I ran the Wiener Filter program to extract out the raw signal. The covariance matrices which make up the Wiener Filter are generated by a vector, which is the solution to the equation given by:

![](https://s32.postimg.org/8z5zm18p1/autocovarianceeqn.gif)

When the mean is set to be an integer, the filter matrix and its inverse are:
![](https://s31.postimg.org/x4p39uqsr/matrixinversion1.png)

with the eigenvalues of the filter matrix:
![](https://s31.postimg.org/6ppqrlquj/suminteigvals.png)

And this leads to a good approximation of the original array of numbers, "raw".
![](https://s31.postimg.org/9974wtqnv/wienerfilter1.png)

However, when mean is set to be a double, the inverse matrix blows up:
![](https://s31.postimg.org/50q96iu97/matrixinversion3.png)

with one very small eigenvalue.
![](https://s32.postimg.org/gyfx89k4l/sumdoubleeigvals2.png)

This leads to a poor approximation of the original array:
![](https://s32.postimg.org/hxl3crjud/figure_1.png)

The effect is even more pronounced with the example given in the introduction:
![](https://s32.postimg.org/478twwaad/extyract.png)