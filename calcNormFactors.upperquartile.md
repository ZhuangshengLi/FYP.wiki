
**1. Function Signature**
```
.calcFactorQuantile <- function(counts, p) {
  lib.size <- colSums(counts)
  quantiles <- apply(counts, 2, function(x) quantile(x, probs = p))
  factors <- quantiles / mean(quantiles)
  return(factors)
}
```

When the method is set to "upperquartile", calcNormFactors calls .calcFactorQuantile with `p = 0.75`.

**1. Data Preparation**
```
lib.size <- colSums(counts)
```
* `lib.size`: Calculates the total count of reads for each sample. This represents the sequencing depth of the sample.

**2. Compute the 75th Percentile (Upper Quartile)**
```
quantiles <- apply(counts, 2, function(x) quantile(x, probs = p))
```
* 75th Percentile: For each sample, compute the value below which 75% of the counts lie.
* This is done column-wise (sample-wise) on the count matrix.
* The upper quartile reflects the distribution of gene expression while avoiding outliers and low-expression genes.

**3. Calculate Normalization Factors**
```
factors <- quantiles / mean(quantiles)
```
* Normalization Factor (`norm.factor`):
Normalize the 75th percentile of each sample relative to the mean 75th percentile across all samples.
* This scales the library size of each sample to ensure that the upper quartiles are aligned.

**4. Return Normalization Factors**
```
return(factors)
```
* The computed factors are stored in the `DGEList` object and used for downstream normalization.

**Mathematical Representation**

Let:
* $`Q_{75}^i`$ : The 75th percentile of counts in sample $i$.
* $`mean(Q_{75})`$ : The mean of the 75th percentiles across all samples.

The normalization factor for sample $i$ is:

$`\text{norm.factor}_i = \frac{Q_{75}^i}{\text{mean}(Q_{75})}`$

The effective library size for sample $i$ becomes:

$`\text{effective.lib.size}_i = \text{lib.size}_i \times \text{norm.factor}_i`$