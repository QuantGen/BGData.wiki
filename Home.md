# Esto es una porqueria que usara juan para escribir codigo de python.

```P
  for i in range(1:100):
      print(i)
```

# Memory Mapped Matrices and Data-Structures for Genomic Data for the R-Environment

## Description
Genetic data can be very large and often holding data in RAM is not feasible. In a [Memory Mapped File](http://en.wikipedia.org/wiki/Memory-mapped_file) the actual data is stored on the HD. The [ff package for R](http://cran.r-project.org/web/packages/ff/index.html) implements memory mapped arrays and provides a very fast implementation of indexing operations, which allows accessing cells of the array almost at the same speed as accessing those cells in a regular matrix object (held in RAM).

However, with `ff` the array size is limited by the largest integer supported by the system; with genomic data we often exceed this. Therefore we are developing new classes (`rDMatrix` and `cDMatrix`) which are essentially collections of `ff` objects. In these classes we distribute a matrix either by rows (`rDMatrix`) or columns (`cDMatrix`) into multiple `ff` objects. We have developed indexing and many other methods that allow the user to deal with these objects as if they were regular matrices. In addition we have developed methods that can take `rDMatrix` or `cDMatrix` as input to compute genomic relationship matrices, etc.

The classes `cDMatrix` and `rDMatrix` were designed to hold genotype data. The class `genData` contains three slots `@geno`, `@pheno` and `@map`, and can be used to hold GWAS data.

![Conceptual Diagram](https://docs.google.com/drawings/d/1-JdpeGIxLbbyt5DDtBhJmWtSRCJEsk08sXXS-I89jbs/pub?w=739&h=559)

## Developers
- Gustavo de los Campos (gdeloscampos@gmail.com)
- Alexander Grüneberg (alexander.grueneberg@googlemail.com)
- Paulino Perez (perpdgo@gmail.com)

## Classes & Methods
- `rDMatrix`: row-distributed matrix (collection of `ff` objects)
- `cDMatrix`: column-distributed matrix (collection of `ff` objects)
- `dMatrix` : distributed matrix (a class-union of `rDMatrix`  and `cDMatrix`)
- `genData`: a structure to hold genotype and phenotype data. Objects of this class contain three slots: `@geno` (`rDMatrix`, `cDMatrix`, `ff_matrix` or `matrix`), `@pheno` (data.frame), and `@map` (data.frame).

### Methods Implemented for `rDMatrix` and `cDMatrix`
- `<-x[,]` and `x[,]<-` for subsetting and replacement, respectively
- `dim(x)`, `nrow(x)`, `ncol(x) `  
- `rownames(x)`, `colnames(x)`, `dimnames(x)`
- `colSums(x)`, `colMeans(x)`, `rowSums(x)`, `rowMeans(x)`
- `summary(x)`
- `apply(x)` with the same parameters and similar behavior than the generic function apply()
- `chunks(x)` returns information about how the `rDMatrix` or `cDMatrix` is split into chunks (each chunk is an `ff` object)
- `colindexes(x, columns)` returns the global (in the `cDMatrix` object) and local (in each of the `ff` objects that constitute the chunks of the `cDMatrix`) indexes for a set of columns
- `rowindexes(x, columns)` returns the global (in the `rDMatrix` object) and local (in each of the `ff` objects that constitute the chunks of the `rDMatrix`) indexes for a set of rows
- `getG(x, ...)` computes a genomic relationship matrix (XX') with options for centering and scaling

### Methods Implemented for `genData`
- `setGenData()` can be used to create a `genData` (including the `rDMatrix` or `cDMatrix`) from a plaintext file containing the phenotypes and genotypes (individuals in rows, phenotypes in the first few columns, markers in the remaining columns, e.g. the raw format in [plink](http://pngu.mgh.harvard.edu/~purcell/plink/dataman.shtml))
- `GWAS` uses a `genData` object to conduct single marker association tests using regression methods such as `lm()`, `glm()` or `lmer()`


## Introduction

### Prerequisites
dMatrix is not available on [CRAN](http://cran.r-project.org/) yet. However, it can be installed directly from GitHub using the [devtools](https://github.com/hadley/devtools) package.

1. Install `devtools` package: `install.packages('devtools')`
2. Load `devtools` package: `library(devtools)`
3. Install `dMatrix` package from GitHub: `install_github('gdlc/dMatrix')`
4. Load `dMatrix` package: `library(dMatrix)`
5. Download example data: https://github.com/gdlc/dMatrix/raw/master/data/mice.ped.gz

The example data used in this introduction was generated from the `mice` dataset of the `BGLR` package and serves as an example on how to create a `genData` object from a plaintext file. We have uploaded it for convenience, but you can also generate it in the following way:

```R
library(BGLR)
data(mice)
write.table(cbind(mice.pheno, mice.X), 'mice.ped', quote=FALSE,
            row.names=FALSE)
```

### Converting a plaintext file (e.g. in PED format) to `genData`
The `mice` dataset is not a [PED file](http://pngu.mgh.harvard.edu/~purcell/plink/data.shtml#ped) per se: there are more than six initial columns and the order of the columns is not according to the specification, but the dMatrix package is flexible enough to read it thanks to the `nColSkip` and `idCol` parameters.

```R
genData <- setGenData(fileIn='data/mice.ped.gz', header=TRUE,
                      dataType='integer', nColSkip=17, idCol=1)
head(genData@pheno)
dim(genData@geno)
dim(genData@map)
```

### Reloading `genData` from the filesystem
```R
rm(genData)
# Note: The working directory must be the one where the binary files 
#       (geno_*.bin) are saved.
setwd('genData_mice.ped/')
load('genData.RData')
head(genData@pheno)
dim(genData@geno)
dim(genData@map)
```

### Exploring operators
```R
# Subsetting
genData@geno[1,]
genData@geno[,1]
genData@geno[1:10,]
genData@geno[,1:10]
genData@geno[1,1]

# Other generic
dim(genData@geno)
nrow(genData@geno)
ncol(genData@geno)
rownames(genData@geno)
colnames(genData@geno)
dimnames(genData@geno)

# Summaries
rowSums(genData@geno)
colSums(genData@geno)
rowMeans(genData@geno)
colMeans(genData@geno)

# apply
countNAs <- apply(X=genData@geno, MARGIN=2, FUN=function(x) sum(is.na(x)))

```


### Running GWASes with different regression methods
```R
# lm (set plot=TRUE to get a Manhattan plot of the p values)
fmLM <- GWAS(formula=Obesity.BMI~GENDER+Litter, data=genData, method='lm')

# glm (set plot=TRUE to get a Manhattan plot of the p values)
genData@pheno$GENDER01 <- ifelse(genData@pheno[,'GENDER'] == 'M', 1, 0)
fmGLM <- GWAS(formula=GENDER01~Obesity.BMI, data=genData, method='glm',
              family='binomial')

# lmer
library(lme4)
fmLMER <- GWAS(formula=Obesity.BMI~GENDER+Litter+(1|cage), 
               data=genData, method='lmer', plot=TRUE)
```

### Adding columns to phenotype data
```R
newPheno <- data.frame(SUBJECT.NAME=genData@pheno$SUBJECT.NAME,
                       NEWCOLUMN=1:nrow(genData@pheno))
genData@pheno <- merge(genData@pheno, newPheno, by='SUBJECT.NAME', sort=FALSE)
```

### Generating the G Matrix
```R
G <- getG(genData@geno)
```

### genData can be used with genotypes in RAM (e.g., using matrix)
```R
n <- 50
p <- 100
X <- matrix(nrow=n, ncol=p, sample(0:2, size=n*p, replace=TRUE))
colnames(X) <- paste0('mrk_', 1:p)
rownames(X) <- paste0('id_', 1:n)
Y <- data.frame(id=rownames(X), age=rnorm(n), y=rnorm(n))
MAP <- data.frame(mrk_id=colnames(X))
# Creating a genData object from objects in RAM
genData <- new('genData', geno=X, pheno=Y, map=data.frame(mrk=colnames(X)))

# Computing a genomic relationship matrix
G <- getG(genData@geno)

# Single-marker regression
SMR <- GWAS(y~age, data=genData, method='lm', plot=TRUE)
```

### Reading the `ff` objects in [Julia](http://julialang.org/) using `mmap_array`
```julia
fileIn = open("geno_1.bin", "r")
X = mmap_array(Int8, (5, 10), fileIn)
```