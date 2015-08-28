#Sequential Kernel Association test and Score test for a window of SNP markers or for a window of Genotype by Environment interaction. 


## Functions implemented in the package
- `testWindow` returns the p-value and other model fitting results for SKAT and Score test
    - `y` is a vector for the phenotype (currently only works for quantitative traits) 
    - `X` is the incidence matrix for fixed effect 
    - `eigenG` is the Eigenvalue decomposition of of the Genomic relationship matrix. `eigenG` can be obtained by the function `getEigenZd`.The default of eigenG is NULL (No genetic background is involved).
    - `Zt` the incidence matrix for the random effects to be tested.
    - `W` is a list of incidence matrices for all the other random effects in the NULL model. For example, if aside from `G`, we still have to fit `W1` and `W2` into the NULL model, `W=list(W1,W2)`. The default is W=NULL.
   - `removeZtFromG` whether to remove the incidence matrix of the test random effect form the Genomic matrix.The default is False.
 
## Examples

### Example 1: testing a window of markers by SKAT or Score Test
```R
library(SKAT2)
data(mouse)
n=500
p=20 #work with a window of 20 markers
pheno=mouse.pheno[1:n,]
Z1=mouse.X[1:n,1:p]
X=cbind(model.matrix(~pheno$GENDER)[,-1],pheno$CageDensity)
X1=cbind(1,model.matrix(~pheno$GENDER)[,-1],pheno$CageDensity)
y=pheno$Obesity.BMI
##test the window of SNPs (Z1)
out=testWindow(y,X=X1,Zt=Z1)
out$p.SKAT$p.value
[1] 0.6564919
##test Z1, but account for genetic background
G=tcrossprod(scale(mouse.X[1:n,],T,F))
eigenG=getEigenG(G)
out=testWindow(y,X=X1,Zt=Z1,eigenG=eigenG)
out$p.SKAT$p.value
[1] 0.9073509
out$p.Score
[1] 0.7959557


##test Z1, but remove Z1 from the genetic background
out=testWindow(y,X=X1,Zt=Z1,eigenG=eigenG,removeZtFromG=T)
out$p.SKAT$p.value
[1] 0.9084086
out$p.Score
[1] 0.7949267

### Example 2: test single SNPs by P3D method (population structure previously determined)
```R
##
eigenG=getEigenG(G)
Var=P3D.NULL(y,X0=X1,eigenG=eigenG)
## only test a single SNP
GWAS.P3D(y,X0=X1,Xt=Z1[,1],Var,eigenG)

##p-vlaue for single SNP test while correction for multiple test by effective number of independent tests
GWAS.P3D(y,X0=X1,Xt=Z1,Var,eigenG,multipleCorrection=T)
effetive number of test is  3.9999 
$Me
[1] 3.9999

$p.value
 [1] 3.291389 3.291389 2.360439 3.291389 1.829182 3.291389 3.278285 2.804308 3.537566 3.439972 3.237233
[12] 3.664625 3.278372 3.278372 3.425481 1.928127 3.823315 2.168132 2.147743 3.922255


##p-vlaue for single SNP test without correcting for multiple test.
GWAS.P3D(y,X0=X1,Xt=Z1,Var,eigenG,multipleCorrection=F)
 $Me
[1] 1

$p.value
 [1] 0.8228677 0.8228677 0.5901245 0.8228677 0.4573068 0.8228677 0.8195918 0.7010945 0.8844135 0.8600145
[11] 0.8093284 0.9161791 0.8196136 0.8196136 0.8563917 0.4820437 0.9558526 0.5420465 0.5369492 0.9805883
 


## Installation

SKAT2 is not available on [CRAN](http://cran.r-project.org/) yet. However, it can be installed directly from GitHub using the [devtools](https://github.com/hadley/devtools) package.

1. Install `devtools` package: `install.packages('devtools')`
2. Load `devtools` package: `library(devtools)`
3. Install `BGData` package from GitHub: `install_github('lian0090/SKAT2')`
4. Load `SKAT2` package: `library(SKAT2)`