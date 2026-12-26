#' @importFrom RRF RRF
#' @importFrom data.table setDT
#' @importFrom glmnet cv.glmnet
#' @importFrom mgcv bam
#' @importFrom parallel detectCores
#' @importFrom stats aggregate as.formula coef cor glm model.matrix
#' @importFrom stringi stri_sub
NULL

# Intentional data.table symbols in the grouped GLM coefficient selection.
utils::globalVariables(c(".SD", "covariate"))
