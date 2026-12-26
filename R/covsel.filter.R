#' Collinearity filtering across covariate groups (Step A)
#'
#' Apply collinearity filtering to a candidate set of covariates,
#' optionally at the variable and/or category levels before overall
#' filtering.
#'
#' @param covdata A data frame containing continuous covariate values
#'   extracted at presence-absence or presence-background locations.
#' @param pa A numeric vector indicating species presences (1) and
#'   absences or background observations (0), aligned with the rows of
#'   \code{covdata}.
#' @param weights An optional numeric vector of observation weights, of
#'   the same length as \code{pa}, used in the univariate GLMs.
#'   Correlations are calculated without these weights.
#' @param force An optional character vector specifying the names of
#'   covariates to retain during collinearity filtering, including
#'   covariates with fewer than ten distinct values. Use existing,
#'   distinct covariate names.
#' @param corcut The absolute Pearson correlation threshold used at the
#'   category and overall levels. Defaults to 0.7.
#' @param variables An optional character vector of length
#'   \code{ncol(covdata)} specifying the variable group of each
#'   covariate (e.g. forest cover at different spatial scales),
#'   aligned with the columns of \code{covdata}.
#' @param categories An optional character vector of length
#'   \code{ncol(covdata)} specifying the category of each covariate
#'   (e.g. climatic, edaphic or topographic), aligned with the
#'   columns of \code{covdata}.
#'
#' @return A data frame containing the retained covariates, with their original names,
#' values, row order and row names.
#'
#' @details
#' The function applies \code{\link{covsel.filteralgo}} at up to
#' three levels: within variable groups, within categories, and
#' across all remaining covariates. The first two levels are
#' optional and depend on whether \code{variables} and/or
#' \code{categories} are supplied. Overall filtering is always
#' performed.
#'
#' At the variable level, a fixed correlation threshold of zero
#' is used to favour the selection of a single representative
#' per variable group. Multiple covariates may nevertheless
#' be retained if their pairwise correlations are exactly zero
#' or if multiple covariates are forced.
#'
#' At the category and overall levels, the user-defined threshold
#' \code{corcut} is applied. Absolute correlations equal to the
#' threshold are allowed. Forced covariates may remain correlated
#' with one another.
#'
#' When both \code{variables} and \code{categories} are supplied,
#' covariates belonging to the same variable group should share
#' the same category. The function assigns the category of the
#' first member of each variable group to all covariates retained
#' within that group.
#'
#' Original covariate names, including names containing dots,
#' are preserved throughout the filtering procedure.
#'
#' @seealso \code{\link{covsel.filteralgo}}, \code{\link{covsel.embed}}
#'
#' @author Antoine Adde (antoine.adde@eawag.ch)
#' @examples
#' library(covsel)
#' covdata<-data_covsel$env_vars
#' dim(covdata)
#' covdata_filter<-covsel.filter(covdata,
#'                               pa=data_covsel$pa,
#'                               variables=data_covsel$catvar$variable,
#'                               categories=data_covsel$catvar$category)
#' dim(covdata_filter)
#' @export

covsel.filter <- function(covdata, pa, weights=NULL, force=NULL, corcut=0.7, variables=NULL, categories=NULL){
# i-variable level (if available, filtering per variable)
if(length(variables)>0){
covdata.candidates <- split.default(covdata, variables)
covdata.variable.filter<-lapply(covdata.candidates, covsel.filteralgo, pa=pa, weights=weights, force=force, corcut=0) # At corcut=0, pairs with exactly zero correlation remain eligible.
covdata<-do.call("cbind", unname(covdata.variable.filter))
if(length(categories)>0) {
  # Keep the historical first category per variable group, once per survivor.
  group.categories<-categories[match(names(covdata.variable.filter), variables)]
  categories<-rep(group.categories, lengths(covdata.variable.filter))
}
}

# ii-category level (if available, filtering per category)
if(length(categories)>0){
covdata.candidates <- split.default(covdata, categories)
covdata.category.filter<-lapply(covdata.candidates, covsel.filteralgo, pa=pa, weights=weights, force=force, corcut=corcut)
covdata<-do.call("cbind", unname(covdata.category.filter))
}

# iii-all remainders
covdata.filter<-covsel.filteralgo(covdata, pa, weights=weights, force=force, corcut=corcut)

# return results
return(covdata.filter)
}


