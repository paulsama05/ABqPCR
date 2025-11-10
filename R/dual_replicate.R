#' Data Frame with Two Biological Replicates, Three Unique Samples
#'
#' Because this data set has two replicates 1) the 'sep' parameter must be assigned by the user but 2) no statistical analysis is run. If user sets 'paired' parameter to TRUE a warning is issued.
#' @description
#' Test data frame for ABcompCT function. Contains three unique sample types, each with only two biological replicates
#' @source Access original file using system.file("extdata","dual_replicate.csv",package = "ABqPCR"). This file can be directly fed into ABcompCTguided(), which will automatically process the file.
#' @docType data
#' @keywords datasets
#' @name dual_replicate
#' @usage ABcompCT(dual_replicate)
NULL
