#' Collinearity filtering (Step A)
#'
#' Reduce the dimensionality of a candidate covariate set by removing
#' less informative covariates among collinear pairs.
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
#'   covariates to retain during collinearity filtering. Use existing,
#'   distinct covariate names.
#' @param corcut The absolute Pearson correlation threshold used to
#'   identify collinear covariate pairs. Defaults to 0.7.
#'
#' @return A data frame containing the retained covariates, with their original names,
#' values, row order and row names.
#'
#' @details
#' A single input covariate is returned unchanged. When multiple candidate
#' covariates are supplied, non-forced covariates with fewer than ten distinct
#' values are removed before collinearity filtering. Forced covariates are
#' exempt from this screening.
#'
#' Non-forced covariates whose absolute Pearson correlation with a forced
#' covariate exceeds \code{corcut} are removed. Forced covariates may remain
#' correlated with one another.
#'
#' When ranking is needed, the remaining non-forced covariates
#' are ranked in ascending order of the smaller of the two
#' polynomial-term p-values from a univariate binomial GLM
#' with a second-degree polynomial.
#'
#' Covariates are then retained iteratively in ranking order,
#' removing candidates whose absolute Pearson correlation with
#' a retained covariate exceeds \code{corcut}. Correlations equal
#' to the threshold remain eligible. If only valid forced
#' covariates remain, they are returned as a data frame.
#'
#' @seealso \code{\link{covsel.filter}}, \code{\link{covsel.embed}}
#'
#' @author Antoine Adde (antoine.adde@eawag.ch)
#' @examples
#' library(covsel)
#' covdata<-data_covsel$env_vars
#' dim(covdata)
#' covdata_filter<-covsel.filteralgo(covdata, pa=data_covsel$pa)
#' dim(covdata_filter)
#' @export

covsel.filteralgo <- function(covdata, pa, weights=NULL, force=NULL, corcut=0.7){

# If only one covariate in the candidate set, don't do anything
  if(ncol(covdata)==1){
  covdata.filter<-covdata
  return(covdata.filter)}
  
# Remove covariates with less than 10 unique points (required for embedding part), but keep forced ones
pointless10<-which(apply(covdata, 2, function(x) length(unique(x)))<10)
if(length(pointless10)>0){
pointless<-pointless10[!names(pointless10)%in% force]
if(length(pointless)>0){
print(paste0("Covariate '", names(covdata)[pointless], "' has less than 10 unique points and will be discarded"))
covdata<-covdata[,-pointless,drop=FALSE]
}
pointless_f<-pointless10[names(pointless10)%in% force]
if(length(pointless_f)>0){
print(paste0("Warning: forced covariate '", names(pointless_f), "' has less than 10 unique points"))
}
}

# If only one remaining covariate in the candidate set, stop
  if(ncol(covdata)==1) return(covdata)

# If covariate(s) to force, eliminate collinear ones
force_dat<-data.frame()
if(is.character(force)){
if("TRUE" %in% (force %in% names(covdata))){
force_dat<-covdata[, force, drop=FALSE]
names(force_dat)<-force
if(length(force)>1)  ix<-unique(rownames(which(abs(cor(covdata)[,force])>corcut, arr.ind=TRUE)))
if(length(force)==1) ix<-names(which(abs(cor(covdata)[,force])>corcut))
covdata<-covdata[, !(colnames(covdata) %in% c(ix, force)), drop=FALSE]
if(ncol(covdata)==0) return(force_dat)
if(ncol(covdata)==1) return(cbind(covdata, force_dat))
}
}

# Bind covariates and PA data
covdata<-cbind(covdata, pa=as.factor(pa))

# Rank candidate covariates using selected method
res <- sort(apply(subset(covdata, select=-c(pa)), 2, function(x){
min(summary(suppressWarnings(glm(covdata$pa ~ poly(x, degree=2), family="binomial", weights=weights)))$coefficients[2:3,4])
}))
covranked<-data.frame(pval=res, row.names=names(res))

# Reorder covdata accordingly and compute initial correlation matrix
covdata.ranked <- covdata[, row.names(covranked), drop=FALSE]
cor.mat<-abs(cor(covdata.ranked,use="pairwise.complete.obs"))

# Thin candidate covariate set until no correlation > corcut
    sanctuaire<-NULL
    if (all(cor.mat[upper.tri(cor.mat)] <= corcut)) {
    sanctuaire <-c(sanctuaire,row.names(cor.mat))
    } else {
    while(length(cor.mat) > 1) {
    ix<-which(cor.mat[-1,1]<=corcut)+1L
    var.name<-row.names(cor.mat)[1]
    sanctuaire<-c(sanctuaire,var.name)
    cor.mat<-cor.mat[ix,ix,drop=FALSE]
    if (all(cor.mat[upper.tri(cor.mat)] <= corcut)) {
    sanctuaire <-c(sanctuaire, row.names(cor.mat))
    break
    }
    }
    }

# Return dataframe of selected covariates
covdata.filter<-covdata[,sanctuaire,drop=FALSE]

# If covariates to force, add it
if(ncol(force_dat)>0) covdata.filter<-cbind(covdata.filter, force_dat)

return(covdata.filter)
}
