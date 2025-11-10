
# ABqPCR

<!-- badges: start -->
<!-- badges: end -->

This R package facilitates processing of comparative CT qPCR data specifically generated on Applied Biosystems machines.

## Installation


Installation is done in R using the following (or similar installation functions):

``` r
devtools::install_github("paulsama05/ABqPCR")
```


## Contents


This package contains 3 functions and 4 example data frame objects, which can be viewed using:
``` r
library(ABqPCR)
ls("package:ABqPCR")
```
The functions can be more specifically viewed with:
``` r
library(ABqPCR)
lsf.str("package:ABqPCR")
```
For more details, please see the help documentation for each object.
 
The data frame objects are derived from four raw .csv files, which can be retrieved using:
``` r
system.file("extdata","data_frame_name.csv",package = "ABqPCR")
```
...which is useful if you want to test them in the `ABcompCTguided` function


## Requirements

Unless using the data frame objects or raw .csv files included in the package, the user must have their own raw .csv files available in the current working directory.

If user does not know how to import their data from a .csv into a data frame object OR are unclear about how to fill the paramters in `ABcompCT`, they can use `ABcompCTguided` instead. 


## Examples


The `ABcompCT` function minimally requires a user to define parameters for the data frame, control target gene, and control sample.

Four data frame objects already exist in this package and can be directly applied to `ABcompCT`. For example:
``` r
library(ABqPCR)
head(single_replicate)
ABcompCT(single_replicate, "ACTB","Untreated")
```
This specifically assigns "ACTB" as the control target gene (target_control) and "Untreated" as the control sample (sample_control). This call returns a new data frame object AND outputs new summary data (a .csv file) and a graph (a .pdf file)

For data frames with multiple replicates, the `sep` parameter will need to be assigned (and `paired = TRUE` if a paired t-test is required). For example:

``` r
library(ABqPCR)
head(multi_samp_rep)
ABcompCT(multi_samp_rep, "ACTB","Untreated", sep = "-")
```

The `ABcompCTguided` and `ABcombine` do not use user-defined parameters upfront; the functions automatically prompt the user for specific inputs. They are simply called like:
``` r
library(ABqPCR)
ABcompCTguided()
```

For both functions, raw/unprocessed .csv files must be available in the current working directory.

In the case of `ABcompCTguided`, these are unprocessed files like those used to generate the package's included data frame objects. 

In the case of `ABcombine`, the inputs are .csv files that were created by the`ABcompCT` or `ABcompCTguided` functions. Try running `ABcompCT(single_replicate)` and `ABcompCT(multi_samp_rep)` and then combining the resulting summary .csv files using `ABcombine`!
