The `calcNormFactors.TMM` function is an internal function in the edgeR package, used to perform **TMM (Trimmed Mean of M-values)** normalization. In the source code of edgeR, the calcNormFactors function computes normalization factors by invoking the corresponding internal function based on the selected method. When the method is set to `method = "TMM"`, the calcNormFactors function calls the internal `.calcFactorTMM` function to perform TMM normalization.

Below is the definition of the `.calcFactorTMM` function:

**1. Function Signature**

`.calcFactorTMM <- function(obs, ref, libsize.obs=NULL, libsize.ref=NULL, logratioTrim=.3, sumTrim=0.05, doWeighting=TRU`

**Parameters:**  

* `obs`: Observed counts for the current sample.
* `ref`: Reference counts for the chosen sample.
* `Library sizes`: For the observed and reference samples. If not provided, the sum of counts is used.
* `logratioTrim`: Proportion of extreme log-ratio values to trim (default is 30%).
* `sumTrim`: Proportion of extreme absolute expression levels to trim (default is 5%).
* `doWeighting`: Whether to apply weighting based on log-ratio variance.
* `Acutoff`: A cutoff for filtering low-expressed genes based on absolute expression levels.

**2. Data Preparation**
```
obs <- as.numeric(obs)
ref <- as.numeric(ref)
  
if (is.null(libsize.obs)) nO <- sum(obs) else nO <- libsize.obs
if (is.null(libsize.ref)) nR <- sum(ref) else nR <- libsize.ref
```

* Convert obs and ref to numeric values.
* Compute library sizes (nO for obs, nR for ref) as the sum of counts if not provided.

**3. Compute Log-Ratio and Absolute Expression**
```
logR <- log2((obs/nO)/(ref/nR))
absE <- (log2(obs/nO) + log2(ref/nR))/2
v <- (nO-obs)/nO/obs + (nR-ref)/nR/ref
```

* Log-Ratio (logR): This measures the relative difference between obs and ref for each gene $i$:

$$\text{logR}_i = \log_2\left(\frac{\text{obs}_i / nO}{\text{ref}_i / nR}\right)$$

* Absolute Expression (absE): Represents the average expression level between obs and ref:

$$\text{absE}_i = \frac{\log_2(\text{obs}_i / nO) + \log_2(\text{ref}_i / nR)}{2}$$

* Variance Weighting (v): Used to weight log-ratio values:

$$v_i = \frac{nO - \text{obs}_i}{nO \cdot \text{obs}_i} + \frac{nR - \text{ref}_i}{nR \cdot \text{ref}_i}$$

**3. Filter Genes**
```
fin <- is.finite(logR) & is.finite(absE) & (absE > Acutoff)
logR <- logR[fin]
absE <- absE[fin]
v <- v[fin]
```
Exclude genes with:
* Non-finite log-ratio or absolute expression values (Inf or NaN).
* Absolute expression below the cutoff $\text{Acutoff}$.

**4. Trim Extreme Values**
```
n <- length(logR)
loL <- floor(n * logratioTrim) + 1
hiL <- n + 1 - loL
loS <- floor(n * sumTrim) + 1
hiS <- n + 1 - loS
  
keep <- (rank(logR) >= loL & rank(logR) <= hiL) & (rank(absE) >= loS & rank(absE) <= hiS)
```
Trim extreme values based on:
* `logratioTrim`: Removes extreme log-ratio values.
* `sumTrim`: Removes extreme absolute expression values.

**5. Compute Weighted Mean**
```
  f <- sum(logR[keep]/v[keep], na.rm=TRUE) / sum(1/v[keep], na.rm=TRUE)
else
  f <- mean(logR[keep], na.rm=TRUE)
```

Weighted Mean (if doWeighting = TRUE): Accounts for variability in the data:

$$f = \frac{\sum \left(\frac{\text{logR}_i}{v_i}\right)}{\sum \left(\frac{1}{v_i}\right)}$$

Unweighted Mean: If weighting is disabled, calculate a simple mean:

$$f = \text{mean}(\text{logR}_{\text{keep}})$$

**6. Return Normalization Factor**
```
if (is.na(f)) f <- 0
2^f
```
If the computed mean ($f$) is NA, set it to 0.
Return the normalization factor:

$$\text{Normalization Factor} = 2^f$$

