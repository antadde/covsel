#' Model-specific embedded covariate selection (Step B)
#'
#' Select and rank candidate covariates using model-specific embedded
#' selection techniques.
#'
#' @param covdata A data frame containing continuous covariate values
#'   extracted at presence-absence or presence-background locations.
#'   Typically, these covariates have already undergone collinearity
#'   filtering.
#' @param pa A numeric vector indicating species presences (1) and
#'   absences or background observations (0), aligned with the rows of
#'   \code{covdata}.
#' @param weights An optional numeric vector of weights, of the same
#'   length as \code{pa}. See Details for algorithm-specific handling.
#' @param force An optional character vector specifying covariates to
#'   include in the final selection. Use existing, distinct names and do
#'   not request more forced covariates than the available selection
#'   size.
#' @param algorithms A character vector specifying the embedded selection
#'   algorithms: \code{"glm"}, \code{"gam"} and \code{"rf"}. By default,
#'   all three are used.
#' @param ncov The target number of covariates to retain. Defaults to the
#'   ceiling of the base-2 logarithm of the number of presences.
#' @param maxncov The maximum number of covariates to retain. Defaults to
#'   12.
#' @param nthreads The requested number of threads passed to the
#'   GAM fitting control settings. Defaults to half the number
#'   of detected CPU cores. GLM parallelisation is handled
#'   independently through the registered \code{foreach} backend.
#'   This argument does not affect RF fitting.
#' @param seed An integer specifying the random seed used internally.
#'   Defaults to 12345.
#'
#' @return A list with three components:
#' \describe{
#'   \item{\code{covdata}}{A data frame containing the selected covariates in final ranking order, preserving their original names, values, row order and row names.}
#'   \item{\code{ranks_1}}{A data frame containing the covariates retained by each contributing algorithm, their algorithm-specific ranks and the algorithm identifiers.}
#'   \item{\code{ranks_2}}{A data frame containing the final ranking of selected covariates. Covariates added during the final forced-selection step are marked as \code{"forced"}.}
#' }
#' If no algorithm retains any covariate, the function returns \code{NULL}, before the final forced-selection step.
#'
#' @details
#' Three embedded selection techniques are available:
#' \itemize{
#'   \item Generalized linear models with elastic-net regularization (GLM-EN).
#'   \item Generalized additive models with null-space penalization (GAM-NP).
#'   \item Guided regularized random forests (RF-GR).
#' }
#'
#' Covariates retained by each algorithm are ranked by model-specific
#' importance: the largest absolute regularized regression coefficient among
#' the retained polynomial terms for GLM, the chi-square statistic for GAM, and
#' the Mean Decrease Gini index for RF.
#'
#' GAM retains covariates with smooth-term p-values below 0.9,
#' whereas RF retains covariates with a positive Mean Decrease
#' Gini importance.
#'
#' The final ranking is based on sums of algorithm-specific ranks, with
#' priority given to covariates retained by all algorithms that contribute to
#' the ranking, followed by the remaining covariates. The target selection size
#' is limited by \code{maxncov} and the number of available ranked covariates.
#' In a successful selection, forced covariates not already selected replace
#' covariates at the end of the truncated ranking.
#'
#' GLM and GAM use observation-level weights. The regularized RF uses class
#' weights, assigning the minimum supplied weight to class 0 and the maximum
#' supplied weight to class 1. The initial unregularized RF is fitted without
#' these observation weights. When weights are not supplied, unit weights are
#' used.
#'
#' The \code{seed} argument sets the seed for internal random number
#' generation. Upon exit, including in the event of an error,
#' the function restores the caller's RNG settings
#' (\code{RNGkind()}) and previous random state
#' (\code{.Random.seed}), including its initial absence.
#' With R's Box-Muller normal generator, a cached normal
#' variate may nevertheless be lost.
#'
#' @seealso \code{\link{covsel.filter}}, \code{\link{covsel.filteralgo}}
#'
#' @author Antoine Adde (antoine.adde@eawag.ch)
#' @examples
#' library(covsel)
#' covdata<-data_covfilter
#' dim(covdata)
#' covdata_embed<-covsel.embed(covdata, pa=data_covsel$pa, algorithms=c('glm','gam','rf'), seed=12345)
#' dim(covdata_embed$covdata)
#' @export

covsel.embed <- function(covdata, pa, weights=NULL, force=NULL, algorithms=c('glm','gam','rf'), ncov=ceiling(log2(length(which(pa==1)))), maxncov=12, nthreads=detectCores()/2, seed=12345){

# Restore the caller's RNG configuration and seed on every exit.
caller.kind <- RNGkind()
caller.has.seed <- exists(".Random.seed", envir=.GlobalEnv, inherits=FALSE)
if(caller.has.seed) caller.seed <- get(".Random.seed", envir=.GlobalEnv, inherits=FALSE)
on.exit({
  # Reapply only kinds that changed. Reapplying an unchanged legacy
  # sampler can emit a warning and interrupt seed restoration.
  kinds.to.restore <- as.list(caller.kind)
  kinds.to.restore[caller.kind == RNGkind()] <- list(NULL)
  do.call(RNGkind, kinds.to.restore)
  if(caller.has.seed) {
    assign(".Random.seed", caller.seed, envir=.GlobalEnv)
  } else if(exists(".Random.seed", envir=.GlobalEnv, inherits=FALSE)) {
    rm(".Random.seed", envir=.GlobalEnv)
  }
}, add=TRUE)
RNGkind("L'Ecuyer-CMRG")
set.seed(seed)
  
# pre-settings
ranks_1<-data.frame()
if(!is.numeric(weights)) weights<-rep(1, length(pa))

###
###
# Embedding
###
###
if('glm' %in% algorithms){
###
# GLM (elastic-net)
###
# embedded covariate selection
form<-as.formula(paste0("as.factor(pa) ~ " ,paste(paste0("poly(",names(covdata),",2)"),collapse=" + "),"-1"))
x <- model.matrix(form, covdata)
mdl.glm <- suppressWarnings(cv.glmnet(x, as.factor(pa), alpha=0.5, weights=weights, family = "binomial", type.measure = "deviance", parallel = TRUE))
# Extract results
glm.beta<-as.data.frame(as.matrix(coef(mdl.glm, s=mdl.glm$lambda.1se)))
glm.beta<-data.frame(covariate = row.names(glm.beta), coef=as.numeric(abs(glm.beta[,1])))[which(glm.beta != 0),][-1,]
if(nrow(glm.beta)<1){
glm.beta<-as.data.frame(as.matrix(coef(mdl.glm, s=mdl.glm$lambda.min)))
glm.beta<-data.frame(covariate = row.names(glm.beta), coef=as.numeric(abs(glm.beta[,1])))[which(glm.beta != 0),][-1,]
}
if(nrow(glm.beta)<1){
print("No covariate selected after elastic-net regularization, skipping to next algorithm")
} else {
glm.beta<-data.frame(glm.beta[order(glm.beta$coef, decreasing = TRUE),], model="glm")
glm.beta$covariate<-stri_sub(glm.beta$covariate,6,-6)
glm.beta<-data.frame(setDT(glm.beta)[, .SD[which.max(coef)], by=covariate])
glm.beta$rank<-1:nrow(glm.beta)
ranks_1<-rbind(ranks_1, glm.beta[,c("covariate","rank","model")])
}
}

if('gam' %in% algorithms){
###
# GAM (null-space penalization)
###
# put aside forced covariates with < 10 unique points (required for default mgcv settings)
if(is.character(force)){
pointless10<-integer(1); names(pointless10)<-"pointless10"
df_force<-data.frame(covdata[,force]); names(df_force)<-force
pointless10<-which(apply(df_force, 2, function(x) length(unique(x)))<10)
# embedded covariate selection
if(length(pointless10)>0){
form<-as.formula(paste0("pa ~ " ,paste(paste0("s(",names(covdata)[names(covdata) != names(pointless10)],",bs='cr')"),collapse=" + ")))
} else {
form<-as.formula(paste0("pa ~ " ,paste(paste0("s(",names(covdata),",bs='cr')"),collapse=" + ")))
}
} else {
form<-as.formula(paste0("pa ~ " ,paste(paste0("s(",names(covdata),",bs='cr')"),collapse=" + ")))
}
mdl.gam <- suppressWarnings(bam(form, data=cbind(covdata, as.factor(pa)), weights=weights, family="binomial", method="fREML", select=TRUE, discrete=TRUE, control=list(nthreads=nthreads)))
t<-try(summary(mdl.gam), TRUE)
if(class(t)=="try-error"){
if(is.character(force)){
if(length(pointless10)>0){
form<-as.formula(paste0("pa ~ " ,paste(paste0("s(",names(covdata)[names(covdata) != names(pointless10)],",bs='ts')"),collapse=" + ")))
} else {
form<-as.formula(paste0("pa ~ " ,paste(paste0("s(",names(covdata),",bs='ts')"),collapse=" + ")))
}
}
mdl.gam <- suppressWarnings(bam(form, data=cbind(covdata, as.factor(pa)), weights=weights, family="binomial", method="fREML", select=TRUE, discrete=TRUE, control=list(nthreads=nthreads)))
}
# Extract results
gam.beta<-data.frame(covariate=names(mdl.gam$model)[! names(mdl.gam$model) %in% c('(weights)', 'pa')], summary(mdl.gam)$s.table, row.names = NULL)
gam.beta<-gam.beta[gam.beta$p.value<0.9,]
if(nrow(gam.beta)<1){print("No covariate selected after GAM (null-space penalization), skipping to next algorithm")
} else {
gam.beta<-data.frame(gam.beta[order(abs(gam.beta$Chi.sq), decreasing = TRUE),], rank = 1:nrow(gam.beta), model="gam")
ranks_1<-rbind(ranks_1, gam.beta[,c("covariate","rank","model")])
}
}

if('rf' %in% algorithms){
###
# RF (guided regularized random forest)
###
# embedded covariate selection
rf <- RRF(covdata,as.factor(pa), flagReg = 0)
impRF <- rf$importance[,"MeanDecreaseGini"]
imp <- impRF/(max(impRF))
gamma <- 0.5
coefReg <- (1-gamma)+gamma*imp
mdl.rf <- RRF(covdata, as.factor(pa), classwt=c("0"=min(weights), "1"=max(weights)), coefReg=coefReg, flagReg=1)
# Extract results
rf.beta<-data.frame(covariate = row.names(mdl.rf$importance), mdl.rf$importance,  row.names=NULL)
rf.beta<-rf.beta[which(rf.beta$MeanDecreaseGini > 0),]
if(nrow(rf.beta)<1){print("No covariate selected after RF (guided regularized random forest)")
} else {
rf.beta<-data.frame(rf.beta[order(rf.beta$MeanDecreaseGini, decreasing = TRUE),], rank = 1:nrow(rf.beta), model="rf")
ranks_1<-rbind(ranks_1, rf.beta[,c("covariate","rank","model")])
}
}

###
###
# Ranking
###
###
if(nrow(ranks_1)<1){print("No covariate selected after the embedding procedure ...")
return(NULL)
} else {
# Rank covariates selected commonly by the algorithms (intersect)
intersect.tmp<-ranks_1[ranks_1$covariate %in% names(which(table(ranks_1$covariate) == length(unique(ranks_1$model)))),]
intersect.tmp<-aggregate(intersect.tmp[,c("rank")], list(intersect.tmp$covariate), sum); colnames(intersect.tmp)<-c("covariate","rank")
intersect.sel<-data.frame(intersect.tmp[order(intersect.tmp$rank, decreasing = FALSE),], rank.f = 1:nrow(intersect.tmp))
# Rank and add other covariates (union), if needed
union.tmp<-ranks_1[ranks_1$covariate%in%names(which(table(ranks_1$covariate) < length(unique(ranks_1$model)))),]
if(nrow(union.tmp)>0){
union.tmp<-aggregate(union.tmp[,c("rank")], list(union.tmp$covariate), sum); colnames(union.tmp)<-c("covariate","rank")
union.sel.tmp<-data.frame(union.tmp[order(union.tmp$rank, decreasing = FALSE),], rank.f = (max(intersect.sel$rank.f+1)):(max(intersect.sel$rank.f)+nrow(union.tmp)))
ranks_2<-rbind(intersect.sel,union.sel.tmp)
} else {
ranks_2<-intersect.sel
}

###
###
# Sub-setting
###
###
# subset ranking
if(ncov>maxncov) ncov<-maxncov
if(ncov>nrow(ranks_2)) ncov<-nrow(ranks_2)
ranks_2<-ranks_2[1:ncov,]
# forced covariate(s)
if(is.character(force)){
tf<-force[which(!(force%in%ranks_2$covariate))]
if(length(tf>1)){
toforce<-data.frame(covariate=tf, rank="forced", rank.f="forced")
ranks_2[c(nrow(ranks_2)-nrow(toforce)+1):c(nrow(ranks_2)),]<-toforce
}
}
ranks_2<-ranks_2[,c("covariate", "rank.f")]
# subset covariate set
covdata<-covdata[ranks_2$covariate]

# Return results
return(list(covdata=covdata, ranks_1=ranks_1, ranks_2=ranks_2))
}
}
