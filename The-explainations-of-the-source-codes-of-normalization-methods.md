**This page is to explain how the functions in these bio R packs works (Especially in getCountMatric.R)**


***
# egdeR::cpm()
[Source Code](https://rdrr.io/bioc/edgeR/src/R/cpm.R)

## 1. General cpm Function Entry
```
cpm <- function(y, ...)
UseMethod("cpm")
```

The UseMethod("cpm") directive dispatches specific methods based on the type of the input object y.        
For example, if y is a **DGEList** object, it calls `cpm.DGEList`; if y is a matrix, it calls `cpm.default`.

## 2. Data Processing and Operations in `cpm.DGEList`
```
cpm.DGEList <- function(y, normalized.lib.sizes=TRUE, log=FALSE, prior.count=2, ...)
{
    lib.size <- y$samples$lib.size
    if(!is.null(y$offset)){
        if( min(y$offset) > max(log(lib.size)) || min(log(lib.size)) > max(y$offset) ) 
            warning("Offset may not reflect library sizes. Scaling offset may be required.")
        lib.size <- NULL
    } else {
        if(normalized.lib.sizes) lib.size <- lib.size * y$samples$norm.factors
    }

    cpm.default(y$counts, lib.size=lib.size, offset=y$offset, log=log, prior.count=prior.count)
}
```

Library Size Extraction:   
* `y$samples$lib.size` provides the total count for each library (unnormalized).    
Offset Handling:      
* If an offset is provided, it takes precedence over `lib.size`, and `lib.size` is set to **NULL**.     
* A warning is issued if the offset does not align with the logged library sizes.    
      
Normalization:          
* If `normalized.lib.sizes = TRUE`, the library sizes are scaled by normalization factors (`norm.factors`).  
      
Delegation to cpm.default:      
* After preparing the data, the function calls `cpm.default` with adjusted `lib.size` and offset for further computation.

## 3. Data Processing and Operations in `cpm.SummarizedExperiment`
```
cpm.SummarizedExperiment <- function(y, normalized.lib.sizes=TRUE, log=FALSE, prior.count=2, ...)
{
    y <- SE2DGEList(y)
    cpm.DGEList(y, normalized.lib.sizes=normalized.lib.sizes, log=log, prior.count=prior.count, ...)
}
```
Object Conversion:       
* Converts the `SummarizedExperiment` object into a `DGEList` using the `SE2DGEList` function.   

Delegation to `cpm.DGEList`:   
* The converted object is passed to `cpm.DGEList`.   

## 4. Data Processing and Operations in `cpm.DGELRT` and `cpm.DGEGLM`
```
cpm.DGELRT <- cpm.DGEGLM <- function(y, log=FALSE, shrunk=TRUE, ...)
{
    if(shrunk) {
        eta <- y$coefficients %*% t(y$design)
    } else {
        eta <- y$unshrunk.coefficients %*% t(y$design)
    }
    (eta + log(1e6)) / log(2)
}
```    
Linear Predictor (eta) Calculation:   
* The design matrix (`y$design`) and coefficients are used to calculate the linear predictor.
* If `shrunk = TRUE`, it uses the `shrunk` coefficients; otherwise, it uses unshrunk coefficients.

CPM Transformation:
* Adds a scaling factor (log(1e6)) to the predictor and applies a base-2 logarithm to convert it to CPM.

## 5. Data Processing and Operations in `cpm.default`     
```
cpm.default <- function(y, lib.size=NULL, offset=NULL, log=FALSE, prior.count=2, ...)
{
    y <- as.matrix(y)
    if (any(dim(y) == 0L)) return(y)

    if(!is.null(offset)) {
        if(is.matrix(offset)) {
            if(any(dim(offset) != dim(y))) stop("dimensions are not consistent between counts and offset")
        } else {
            if(length(offset) != ncol(y)) stop("Length of offset differs from number of libraries")
        }
        if(!is.null(lib.size)) warning("lib.size is ignored in the presence of offset")
        lib.size <- exp(offset)
    } else {
        if(is.null(lib.size)) lib.size <- colSums(y)
    }

    if(!is.double(lib.size)) {
        if(!is.numeric(lib.size)) stop("lib.size must be numeric")
        storage.mode(lib.size) <- "double"
    }

    lib.size <- makeCompressedMatrix(lib.size, dim(y), byrow=TRUE)

    check.range <- suppressWarnings(range(lib.size))
    if (any(is.na(check.range)) || check.range[1] <= 0) {
        stop("library sizes should be finite and non-negative")
    }

    if(log) {
        prior.count <- .compressPrior(y, prior.count)
        out <- .Call(.cxx_calculate_cpm_log, y, lib.size, prior.count)
    } else {
        out <- .Call(.cxx_calculate_cpm_raw, y, lib.size)
    }

    dimnames(out) <- dimnames(y)
    out
}
```   
Input Validation:
* Converts the input y to a matrix.
* If y has zero dimensions, the function immediately returns y without further processing.

Offset and Library Size Handling:
* If offset is provided, it calculates `lib.size = exp(offset)` and overrides any existing library size.
* If no offset is provided, it computes `lib.size` as the column sums of y.
* Validates that `lib.size` is numeric, finite, and non-negative.

Compressed Matrix Conversion:
* Converts `lib.size` into a compressed format for efficient computation in subsequent steps.

CPM Computation:
* Uses optimized C++ functions:
   * `.cxx_calculate_cpm_log` computes log-transformed CPM if `log = TRUE`.
   * `.cxx_calculate_cpm_raw` computes raw CPM otherwise.
* Output Preparation:
   * Assigns the same dimension names as the input matrix to the output.
   * Returns the computed CPM matrix.

### Calculations in cpp
_**UNCONFIRMED RESOURCES !!!!!!!!!**_

The official documents do not provide any .cpp files which contain most of calculation processes.   
The only source code can be found provided is [here](https://github.com/ZhuangshengLi/FYP/blob/main/test/R/getCountsMatric.R)

**1. `R_calculate_cpm_log`: Log-Transformed CPM Calculation**

**Inputs**
- **`y`**: Input count matrix (rows = genes, columns = samples).
- **`libsize`**: Library size vector for normalization (total reads per sample).
- **`prior`**: Prior count added to stabilize logarithmic transformations and avoid issues with zero values.

#### **Initialization**:
```
count_holder counts(y);
const int num_tags = counts.get_ntags();
const int num_libs = counts.get_nlibs();
double* count_ptr = (double*)R_alloc(num_libs, sizeof(double));
```
`count_holder`:
* Manages the input matrix y (gene-by-sample counts).
* Prepares efficient access to the count data.

`num_tags and num_libs`:
* Extracts the number of genes (rows) and libraries/samples (columns).

`count_ptr`:
* Temporarily stores count values for the current row during processing.

#### **Adding Prior Counts**:
```
add_prior AP(num_tags, num_libs, prior, libsize, false, true);
const double* const out_prior = AP.get_priors();
const double* const out_off = AP.get_offsets();
const bool priors_are_the_same = AP.same_across_rows();
```
add_prior:
* Adjusts count values using the prior for stability.
Computes:
* `out_prior`: The added prior counts normalized for each library.
* `out_off`: The log-transformed library sizes for scaling.
* `priors_are_the_same`: A boolean flag indicating if all rows have the same prior values, optimizing computations when true.

#### **Row-by-Row Processing**:
```
for (int tag = 0; tag < num_tags; ++tag) {
    counts.fill_and_next(count_ptr);
    if (!priors_are_the_same) {
        AP.fill_and_next();
    }

    for (lib = 0; lib < num_libs; ++lib) {
        double& curval = outptr[lib * num_tags];
        curval = count_ptr[lib] + out_prior[lib];
        curval = std::log(curval) - out_off[lib] + LNmillion;
        curval /= LNtwo;
    }
    ++outptr;
}
```
Gene-Level Processing:
* Reads count data for the current gene into `count_ptr`.
* Updates prior values if they differ across rows.

Library-Level Processing:     
For each library:
* Adds the normalized prior to the count value.
* Applies logarithmic transformation: subtracts the library size's log value (`out_off`), adds a scaling factor for log-transformed CPM (`LNmillion`), and converts to log2 by dividing by `LNtwo`.

**2. `R_calculate_cpm_raw`: Raw CPM Calculation**
**Inputs**

* **y**: Input count matrix (rows = genes, columns = samples).
* **libsize**: Library size vector for normalization.


**Initialization**:
```
count_holder counts(y);
const int num_tags = counts.get_ntags();
const int num_libs = counts.get_nlibs();
double* count_ptr = (double*)R_alloc(num_libs, sizeof(double));
matvec_check allL(libsize, num_tags, num_libs);
const double* const lptr2 = allL.access();
```
`count_holder`:
* Manages the input count matrix for row-wise access.

`matvec_check`:
* Ensures that the library size vector matches the count matrix dimensions.

`lptr2`:
* Pointer to the normalized library sizes for efficient access.

**Row-by-Row Processing**:
```
for (int tag = 0; tag < num_tags; ++tag) {
    counts.fill_and_next(count_ptr);

    for (lib = 0; lib < num_libs; ++lib) {
        const double& curlib = lptr2[lib];
        outptr[lib * num_tags] = (curlib == 0 ? R_NaN : count_ptr[lib] / (curlib / one_million));
    }
    ++outptr;
    allL.advance();
}
```
Gene-Level Processing:
* Reads count data for the current gene into `count_ptr`.

Library-Level Processing:
For each library:
* Divides the count by the library size scaled to one million reads (curlib / one_million).
* Assigns NaN if the library size is zero to avoid division errors.


**The formula for calculating Counts Per Million (CPM) is given as**:

## CPM = (count / libsize) * 10^6

Where:
- **count**: The read count for a specific gene.
- **libsize**: The total number of reads for the corresponding sample.
