**1. Function Signature**
```
estimateSizeFactors <- function(object, type = c("ratio", "poscounts", "iterate"),
                                 locfunc = stats::median, geoMeans, controlGenes, 
                                 normMatrix, quiet = FALSE)
```
**Parameters**
* `object`: A DESeqDataSet object containing count data and experimental metadata.
* `type`: Specifies the method for size factor estimation.
    * Options:
       * "ratio": Median ratio method (default).
       * "poscounts": Handles zeros using positive counts.
       * "iterate": An iterative normalization method.
* `locfunc`: A location function used to compute the size factor for each sample. Default: `stats::median`, which calculates the median of the ratios.
* `geoMeans`: Optional precomputed geometric means for each gene.
* `controlGenes`: An optional subset of genes to calculate size factors.
* `normMatrix`:An optional matrix for additional normalization factors.
* `quiet`: Suppresses messages if set to TRUE.

**2. Input Validation**
```
if (!quiet) message("using method '", match.arg(type), "' for size factor estimation")
```
* This prints a message showing the chosen normalization method, unless `quiet = TRUE`.
* Purpose: To confirm the user’s choice of normalization type (`ratio`, `poscounts`, or `iterate`).

**3. Handling geoMeans and normMatrix**
```
if (!missing(geoMeans) & !missing(normMatrix)) {
  stop("both geoMeans and normMatrix cannot be used simultaneously")
}
```
* Ensures that the function does not receive conflicting parameters.
* `geoMeans` provides precomputed geometric means for all genes.
* `normMatrix` provides gene-specific normalization factors.
* **Key Restriction**: Only one of these can be used in a single function call.

**4. Setting Initial Normalization Factors**
```
if (missing(normMatrix)) {
  normFactors <- sizeFactors(object)
} else {
  normFactors <- colSums(normMatrix)
}
```
Without `normMatrix`:
* Retrieves existing size factors stored in the object if available.

With `normMatrix`:
* **Sums** the matrix column-wise to compute initial normalization factors.

**5. Geometric Mean Calculation**
```
if (missing(geoMeans)) {
  geoMeans <- exp(rowMeans(log(counts(object) + 1), na.rm = TRUE))
}
```
Computes the **geometric mean** for each gene across all samples:
$`\text{geoMean}_i = \exp\left(\frac{1}{n} \sum_{j=1}^n \log(\text{counts}_{ij} + 1)\right)`$

Purpose:
* Provides a baseline for comparing gene expression levels across samples.
* Adds 1 to the counts to avoid issues with zeros in logarithmic calculations.

**6. Constructing the Ratios Matrix**
```
if (missing(controlGenes)) {
  ratios <- t(t(counts(object)) / geoMeans)
} else {
  ratios <- t(t(counts(object)[controlGenes, , drop = FALSE]) / geoMeans[controlGenes])
}
```
Without `controlGenes`:
* Computes the ratio of each gene's count to its **geometric mean**:
$`\text{ratio}_{ij} = \frac{\text{counts}_{ij}}{\text{geoMean}_i}`$

With `controlGenes`:
* Limits the calculation to the **subset** of specified genes.

**7. Size Factor Calculation Based on `type`**
(a) Median Ratio Method (`type = "ratio"`)
```
sizeFactors(object) <- apply(ratios, 2, locfunc, na.rm = TRUE)
```
Steps:
* For each sample, compute the median of the ratios.
* Assign this median as the sample’s size factor:
$`\text{sizeFactor}_j = \text{median}(\text{ratio}_{ij})`$

(b) Positive Counts Method (`type = "poscounts"`)
```
sizeFactors(object) <- estimateSizeFactorsForMatrix(counts(object), locfunc = locfunc)
```
* Calls the `estimateSizeFactorsForMatrix` function.
* Designed to handle zeros in count data by using **non-zero positive counts**.

(c) Iterative Method (`type = "iterate"`)
```
sizeFactors(object) <- estimateSizeFactorsIterate(object)
```
* Calls the `estimateSizeFactorsIterate` function.
* Uses an iterative approach to refine size factors.

8. Returning the Object
```
return(object)
```
* Updates the DESeqDataSet with the computed size factors.
* Purpose: Ensures that size factors are stored for downstream normalization




***

The work flow could be like this:

```
                           Start
                            |
           +---------------------------------+
           |                                 |
  Is `geoMeans` provided?             Is `type` 'ratio' or 'poscounts'?
           |                                 |
       Yes |                                 |
           +-----------------+               +-------------------+
           |                 |               |                   |
 Use provided        Compute log-      Compute log-        Handle log-transform
 `geoMeans`          geometric means   geometric means     for positive counts
                     with `rowMeans`   with `rowMeans`     
                     (log(counts))     (adjusted)              
                          |                               
           +---------------------------------+
           |                                 |
  Are all `loggeomeans` finite?             Subset genes for
           |                                 size factor calculation
       Yes |                                 |
           +-----------------+               +-------------------+
           |                 |               |                   |
 Calculate size      Stop: Cannot       Use all genes        Stabilize size
 factors using       compute geo-       for size factor      factors to have
 median of log-      metric means       calculation          geometric mean = 1
 ratios (default)                         

```



### Note: 

You may find that `estimateSizeFactors` can call two functions `estimateSizeFactorsForMatrix` and `estimateSizeFactorsIterate`, here is the explaination of them.

**Relationship**
  * Hierarchical Relationship:

     * `estimateSizeFactors` is the core high-level function responsible for normalizing `DESeqDataSet` objects.
     * `estimateSizeFactorsForMatrix` is a fundamental function specifically designed to handle count matrices and calculate size factors.
     * `estimateSizeFactorsIterate` is an optional normalization method within `estimateSizeFactors` (`type = "iterate"`) used for iterative optimization of size factors.
  * Calling Relationships

     * `estimateSizeFactors` can directly call `estimateSizeFactorsForMatrix` and `estimateSizeFactorsIterate` depending on the chosen type parameter, enabling different normalization strategies.

| Feature                  | `estimateSizeFactorsForMatrix`              | `estimateSizeFactors`                    | `estimateSizeFactorsIterate`             |
|--------------------------|---------------------------------------------|------------------------------------------|------------------------------------------|
| **Input**                | Raw count matrix                           | `DESeqDataSet` object                   | `DESeqDataSet` object                   |
| **Function**             | Computes size factors for samples          | High-level function supporting multiple normalization methods | Computes size factors using iterative optimization |
| **Use Case**             | Used for simple normalization of count matrices | Used for complete RNA-Seq data analysis pipeline | Handles highly non-uniform data with optimized size factors |
| **Default Method**       | Median Ratio Method                        | Median Ratio Method (default)            | Iterative optimization                   |
| **Flexibility**          | Standalone, doesn’t require `DESeqDataSet` object | Relies on `DESeqDataSet` object          | Serves as an extension of `estimateSizeFactors` |
| **Complexity**           | Simple, directly processes count matrices  | Comprehensive, supports multiple normalization strategies | Complex, suitable for challenging datasets |
| **Support for Zero Values** | Yes, supports positive count methods for handling zeros | Yes, depends on the chosen method        | Yes, handles zeros through iterative optimization |
