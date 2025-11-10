#' Data Frame with Three Unique Samples, Three Biological Replicates
#'
#' Because this data set has three replicates per sample 1) the 'sep' parameter must be assigned by the user and 2) statistical analysis is run. Because it has three sample types a 1-way ANOVA is used. If user sets 'paired' parameter to TRUE a warning is issued.
#' @description
#' Test data frame for ABcompCT function. Contains three unique sample types, three biological replicates.
#' @source Access original file using system.file("extdata","multi_samp_and_rep.csv",package = "ABqPCR"). This file can be directly fed into ABcompCTguided(), which will automatically process the file.
#' @docType data
#' @keywords datasets
#' @name multi_samp_and_rep
#' @usage ABcompCT(multi_samp_and_rep)
NULL
