# **Memory Mapped Matrices and Data-Structures for Genomic Data for the R-Environment**

**Description**. Genetic data can be very large and often holding data in RAM is not feasible. In a [Memory Mapped File](http://en.wikipedia.org/wiki/Memory-mapped_file) the actual data is stored in the HD. The [ff R package](http://cran.r-project.org/web/packages/ff/index.html) implements memory mapped arrays and provides a very fast implementation of indexing operations, this allows accessing cells of the array almost at the same speed as accessing those cells in a regular matrix object (hold on RAM).

However, with `ff` the array size is limited by the largest integer supported by the system; with genomic data we often exceed this. Therefore we are developing new classes (`rDMatrix` and `cDMatrix`) which are essentially collections of `ff` objects. In these classes we distribute a matrix either by rows (`rDMatrix`) or columns (cDMatrix) into multiple ff objects. We have developed indexing and many other methods that allows the user to deal with these objects as if they were regular matrices. In addition we have developed methods that can take `rDMatrix` or `cDMatrix` as input to compute genomic relationship matrices, etc.<br>

**Developers:** <br>
 
  - G. de los Campos (gdeloscampos@gmail.com) <br>
  - Paulino Perez (perpdgo@gmail.com) <br>

**Classes & Methods:**
  - `rDMatrix`:  row-distributed matrix (collection of `ff` objects) <br>
  - `cDMatrix:`  column-distributed matrix (collection of `ff` objects) <br>
  - `genData`:   a structure to hold genotype and phenotype data. Objects from this class contain two slots: `@geno` (`rDMatrix` or `cDMatrix`) and `@pheno` (data.frame).  <br>

**Methods Implemented for** `rDMatrix` **and** `cDMatrix` <br>
- `x[,]`  Indexing
- `dim(x)` `nrow(x)` `ncol(x) `  
- `rownames(x)`, `colnames(x)` only used to extract row or column names.
- `chunks(x)` returns information about how the `rDMatrix` or `cDMatrix` is split into chunks (each chunk is an `ff` object).
- `colindexes(x,columns)` returns the global (in the `cDMatrix` object) and local (in each of the `ff` objects that constitute the chunks of the `cDMatrix`) indexes for a set of columns.
- `rowindexes(x,columns)` returns the global (in the `rDMatrix` object) and local (in each of the `ff` objects that constitute the chunks of the `rDMatrix`) indexes for a set of rows.

**Utils** <br>

**Examples**

