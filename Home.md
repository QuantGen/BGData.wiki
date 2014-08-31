# **Memory Mapped Matrices and Data-Structures for Genomic Data for the R-Environment**

**Description**<br>
Genetic data can be very large; in many applications holding genetic data in RAM is not feasible. A memory mapped array is an array (e.g., a matrix) whose data is stored, usually in binary form, in the HD. The R-package ff implements memory mapped arrays that behave, form many important methods, as regular matrices. Importantly the package offers a very efficient indexing methods, this allows accessing cells of the arrays almost at the same speed as accessing those sells in a regular matrix object (hold on RAM).

However, with ff, the large of the array is limited because the number of cells (e.g., nrow(X)*ncol(X) ) cannot exceed the largest integer supported by the system. To overcome this limitation we have developed new classes (rDMatrix and cDMatrix) which are essentially collections of ff objects. In these classes we distribute the array, either by rows (rDMatrix) or columns (cDMatrix) into multiple ff objects. We have developed indexing and many other methods that allows the user to deal with these objects as if they were regular matrices. In addition we have developed methods that can take rDMatrix or cDMatrix as input to compute genomic relationship matrices (see ), conduct association analysis (see ) etc.


**Developers:** <br>
  - G. de los Campos (gdeloscampos@gmail.com) <br>
  - Paulino Perez (perpdgo@gmail.com) <br>

**Classes & Methods:**
  - rDMatrix: row-distributed matrix (collection of ff objects) <br>
  - cDMatrix:  column-distributed matrix (collection of ff objects) <br>
  - genData:   @geno contains genotypes (rDMatrix or cDMatrix) @pheno (data.frame) contains phenotypes.  <br>

**Utils**

**Examples**

