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

### data preparation
```R
library(SKAT2)
data(mouse)
n=500
p=20 #work with a window of 20 markers
pheno=mouse.pheno[1:n,]
Z1=mouse.X[1:n,1:20]
Z2=mouse.X[1:n,21:60]
X1=cbind(model.matrix(~pheno$GENDER)[,-1],pheno$CageDensity)
y=pheno$Obesity.BMI
G=tcrossprod(scale(mouse.X[1:n,],T,F))
eigenG=getEigenG(G)
```

### Example 1: testing a window of markers by SKAT or Score Test

##test the window of SNPs (Z1)
```R
fit0=fitNULL(y~X1)
out=testZ(fit0,Zt=Z1,method="SKAT")
out$p.value$SKAT
[1] 0.6564919
##test Z1, but account for genetic background
fit0=fitNULL(y~X1+.eigenG(eigenG))
out=testZ(fit0,Zt=Z1,method=c("SKAT","Score"))
> out
$Score
[1] -412683.1

$sdScore
[1] 498854.1

$p.value
$p.value$Score
[1] 0.7959557

$p.value$SKAT
[1] 0.9073509


$Q
[1] 57748.11

> fit0$Var
        VarE         VarG 
2.809773e-03 9.745259e-08  

fit0=fitNULL(y~X1+.eigenG(eigenG)+(1|Z1))
> testZ(fit0,Z2,methods=c("Score","SKAT"))
$Score
[1] -80410.6

$sdScore
[1] 163542.7

$p.value
$p.value$Score
[1] 0.6885271

$p.value$SKAT
[1] 0.6145898


$Q
[1] 113228.7
```


## Test markers as fixed effects with P3D method (population structure previously determined)



### Step 1,  fit the NULL model to get the population parameters
```R
fit0=fitNULL(y~X1+.eigenG(eigenG))
testX(fit0,Xt=Z1[,1])
```
Output
```R
$p.value
[1] 0.8228676

> fit0=fitNULL(y~X1+.eigenG(eigenG)+(1|Z1))
> testX(fit0,Z2[,1])
$LR
 SSNP.P3D.LR 
7.527054e-05 

$p.value
SSNP.P3D.LR 
  0.9930778 

$logML0
SSNP.P3D.LR 
     628.26 

$logML1
SSNP.P3D.LR 
     628.26 

$Var0
$Var0$SSNP.P3D.LR
        VarE         VarG        VarW1 
2.273050e-03 7.077773e-07 2.251884e+02 


$Var1
$Var1$SSNP.P3D.LR
        VarE         VarG        VarW1 
2.273050e-03 7.077773e-07 2.251884e+02 
```

#### GWAS for many SNPs 
GWAS.P3D will automatically correct for multiple test by effective number of independent tests (Li and Ji 2005)
```R
GWAS.P3D(y=y,X0=X1,Xt=Z1,G=eigenG)
```
Output
```R
effetive number of test is  3.9999 
$Me
[1] 3.9999

$p.value
 [1] 3.291389 3.291389 2.360439 3.291389 1.829182 3.291389 3.278285 2.804308 3.537566 3.439972 3.237233
[12] 3.664625 3.278372 3.278372 3.425481 1.928127 3.823315 2.168132 2.147743 3.922255
```
#### GWAS for many SNPs, Turn off the multiple test correction.
```R
GWAS.P3D(y=y,X0=X1,Xt=Z1,G=eigenG,multipleCorrection=F)
```
output
```R
$Me
[1] 1

$p.value
    rs3683945_G     rs3707673_G     rs6269442_G     rs6336442_G    rs13475700_A 
      0.8228676       0.8228676       0.5901245       0.8228676       0.4573069 
    rs3658242_T    rs13475701_C     rs6198069_G     rs3659303_G     rs3674785_G 
      0.8228676       0.8195919       0.7010945       0.8844134       0.8600144 
    rs3677817_G    rs13475705_A    rs13475706_G     rs3710263_G     rs6333200_A 
      0.8093285       0.9161792       0.8196135       0.8196135       0.8563917 
   rs13475709_G     rs6298633_G    rs13475710_G gnf01.004.225_A    rs13475712_C 
      0.4820438       0.9558527       0.5420466       0.5369493       0.9805883 
```
## Installation

SKAT2 is not available on [CRAN](http://cran.r-project.org/) yet. However, it can be installed directly from GitHub using the [devtools](https://github.com/hadley/devtools) package.

1. Install `devtools` package: `install.packages('devtools')`
2. Load `devtools` package: `library(devtools)`
3. Install `BGData` package from GitHub: `install_github('lian0090/SKAT2')`
4. Load `SKAT2` package: `library(SKAT2)`

## Possible Problems during installation
### OS X Mavericks
error ld: library not found for -lgfortran 
Solutions:
open terminal and type:
```
curl -O http://r.research.att.com/libs/gfortran-4.8.2-darwin13.tar.bz2
sudo tar fvxz gfortran-4.8.2-darwin13.tar.bz2 -C /
```
Explanations can be found here 
http://thecoatlessprofessor.com/programming/rcpp-rcpparmadillo-and-os-x-mavericks-lgfortran-and-lquadmath-error/