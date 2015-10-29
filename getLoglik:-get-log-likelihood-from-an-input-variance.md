```R
library(SKAT2)
data(mouse)
n=500
p=20 #work with a window of 20 markers
pheno=mouse.pheno[1:n,]
G=tcrossprod(scale(mouse.X[1:n,],T,F))
X=cbind(1,model.matrix(~pheno$GENDER)[,-1],pheno$CageDensity)
y=pheno$Obesity.BMI
eigenG=getEigenG(G)
getLoglik(Var=c(0.002809773,9.745259e-08),y=y,X=X,eigenG=eigenG)
[1] 1176.649
```