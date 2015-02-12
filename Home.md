## Memory Mapped Matrices and Data-Structures for Genomic Data for the R-Environment

### Description
Genetic data can be very large and often holding data in RAM is not feasible. In a [Memory Mapped File](http://en.wikipedia.org/wiki/Memory-mapped_file) the actual data is stored on the HD. The [ff R package](http://cran.r-project.org/web/packages/ff/index.html) implements memory mapped arrays and provides a very fast implementation of indexing operations, this allows accessing cells of the array almost at the same speed as accessing those cells in a regular matrix object (held in RAM).

However, with `ff` the array size is limited by the largest integer supported by the system; with genomic data we often exceed this. Therefore we are developing new classes (`rDMatrix` and `cDMatrix`) which are essentially collections of `ff` objects. In these classes we distribute a matrix either by rows (`rDMatrix`) or columns (`cDMatrix`) into multiple `ff` objects. We have developed indexing and many other methods that allows the user to deal with these objects as if they were regular matrices. In addition we have developed methods that can take `rDMatrix` or `cDMatrix` as input to compute genomic relationship matrices, etc.

The classes `cDMatrix` and `rDMatrix` were designed to hold genotype data (integer coding), the class `genData` contains three slots `@geno`, `@map` and `@pheno` and can be used to hold GWAS data.

### Developers
- Gustavo de los Campos (gdeloscampos@gmail.com)
- Alexander Grüneberg (alexander.grueneberg@googlemail.com)
- Paulino Perez (perpdgo@gmail.com)

### Classes & Methods
- `rDMatrix`: row-distributed matrix (collection of `ff` objects)
- `cDMatrix`: column-distributed matrix (collection of `ff` objects)
- `genData`: a structure to hold genotype and phenotype data. Objects from this class contain three slots: `@geno` (`rDMatrix` or `cDMatrix`) `@map` (data.frame) and `@pheno` (data.frame).

#### Methods Implemented for `rDMatrix` and `cDMatrix`
- `x[,]`  Indexing
- `dim(x)` `nrow(x)` `ncol(x) `  
- `rownames(x)`, `colnames(x)` only used to extract row or column names.
- `chunks(x)` returns information about how the `rDMatrix` or `cDMatrix` is split into chunks (each chunk is an `ff` object).
- `colindexes(x,columns)` returns the global (in the `cDMatrix` object) and local (in each of the `ff` objects that constitute the chunks of the `cDMatrix`) indexes for a set of columns.
- `rowindexes(x,columns)` returns the global (in the `rDMatrix` object) and local (in each of the `ff` objects that constitute the chunks of the `rDMatrix`) indexes for a set of rows.
- `getG(x,...)` computes a genomic relationship matrix (xx') with options for centering and scaling.

#### Methods Implemented for `genData`
- `setGenData()` can be used to create a `genData` (including the `rDMatrix` or `cDMatrix`) from an ASCII file containing the genotypes (individuals in rows, markers in columns, e.g., see raw format in [plink](http://pngu.mgh.harvard.edu/~purcell/plink/dataman.shtml)).
- `GWAS.lm()` uses a `genData` object to conduct single marker association tests using the `lm()` function of R.


### Examples

#### Prerequisites

1. Download the code: https://raw.githubusercontent.com/gdlc/dMatrix/master/source/dMatrix.r
2. Download example data: https://github.com/gdlc/dMatrix/raw/master/data/mice.ped.gz
3. Source the code from the same directory: `source('dMatrix.r')`

#### Example 1: creating a genData object from a ped file
```R
  # simulating an small genotype file (in plink's 'raw' format)
  n=5
  p=10
  simPED('smallPed.txt', n=n, p=p, propNA=.1)

  # creating the object
  DATA=setGenData(fileIn="smallPed.txt", n=n, 
                  header=FALSE, dataType='integer',
                  idCol=2, nColSkip=6, returnData=TRUE)
  DATA@geno
  DATA@map
  DATA@pheno
```

#### Example 2: basic methods
```R
  # some are already implemented
  dim(DATA@geno)
  nrow(DATA@geno)
  ncol(DATA@geno)
  rownames(DATA@geno)
  colnames(DATA@geno)
  rowSums.DMatrix(DATA@geno)
  colSums.DMatrix(DATA@geno)
  rowMeans.DMatrix(DATA@geno)
  colMeans.DMatrix(DATA@geno)
  summary.DMatrix(DATA@geno)
  summary.DMatrix(DATA@geno, MARGIN=1)
```

#### Example 3: G-Matrix
```R
  G=getG(DATA@geno)
```

#### Example 4: GWAS using rDMatrix and GWAS.lm()
```R
  rm(list=ls())
  library(ff)

  load('genData.RData')
  n=nrow(genData@geno)
  p=ncol(genData@geno)

  nQTL=100
  QTL=sample(1:p, size=nQTL)
  h2=0.5
  Z=genData@geno[,QTL] # extracts QTL genotypes
  # imputing missing values (needed for the simulation, not for the GWAS)
  for(i in 1:ncol(Z)) {
    Z[,i]=ifelse(is.na(Z[,i]), mean(Z[,i], na.rm=TRUE), Z[,i])
  }
  K=sum(apply(FUN=var, MARGIN=2, X=Z))
  b=rnorm(n=length(QTL), sd=sqrt(h2/K))
  signal=Z%*%b 
  error=rnorm(n=n, sd=sqrt(1-h2))
  sex=rbinom(size=1, prob=.5, n=n)
  y=signal+sex+error

  pheno=data.frame(id=rownames(genData@geno), sex=sex, y=y, stringsAsFactors=FALSE)

  # Single marker regression using GWAS.lm
  GWAS=GWAS.lm(baseline.model=as.formula('y~sex'), id.col=1, phen.data=pheno,
               gen.data=genData@geno, verbose=TRUE, manhattan.plot=FALSE)
```

#### Example 5: Adding columns to phenotype data
```R
  newPheno <- data.frame(SUBJECT.NAME=genData@pheno$SUBJECT.NAME, NEWCOLUMN=1:nrow(genData@pheno))
  genData@pheno <- merge(genData@pheno,newPheno,by='SUBJECT.NAME',sort=FALSE)
```

#### Example 6: Reading the ff object in Julia using mmap_array	
```julia
  fileIn=open("genos.bin","r")
  X=mmap_array(Int8,(5,10),fileIn)
```