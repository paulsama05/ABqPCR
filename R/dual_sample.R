#' Data Frame with Two Unique Samples, Three Biological Replicates
#'
#' Because this data set has three replicates per sample 1) the 'sep' parameter must be assigned by the user and 2) statistical analysis is run. However, because it only has two sample types a t-test is used. User can define 'paired' as FALSE (default) or TRUE.
#' @description
#' Test data frame for ABcompCT function. Contains two unique sample types, but multiple biological replicates per sample
#' @source Access original file using system.file("extdata","dual_sample.csv",package = "ABqPCR"). This file can be directly fed into ABcompCTguided(), which will automatically process the file.
#' @docType data
#' @keywords datasets
#' @name dual_sample
#' @usage ABcompCT(dual_sample)
NULL
