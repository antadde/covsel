# The local closure exercises the public implementation with deterministic
# forest importance. It does not modify package bindings.
identity_embed <- function() {
  embed <- covsel.embed
  environment(embed) <- new.env(parent=environment(covsel.embed))
  environment(embed)$RRF <- function(x,y,...) {
    scores <- seq.int(ncol(x),1)
    list(importance=matrix(scores,ncol=1,dimnames=list(names(x),"MeanDecreaseGini")))
  }
  embed
}

test_that("rank keys retrieve exact dotted predictors and forced originals", {
  i <- seq_len(24)
  input <- data.frame(west.suffix=sin(i),east.suffix=cos(i),global=i,
                      SDM.global=sin(i/3),row.names=paste0("point-",i))
  pa <- rep(c(0,1),12)
  embed <- identity_embed()
  both <- embed(input,pa,algorithms="rf",ncov=2,nthreads=1)
  expect_identical(both$ranks_1$covariate,names(input))
  expect_identical(both$ranks_2$covariate,names(input)[1:2])
  expect_identical(both$covdata,input[1:2])
  forced <- embed(input,pa,algorithms="rf",force="SDM.global",ncov=1,nthreads=1)
  expect_identical(forced$ranks_2$covariate,"SDM.global")
  expect_identical(forced$covdata,input["SDM.global"])
})

test_that("public RNG state is restored on return, NULL and error", {
  snapshot <- function() list(kind=RNGkind(),
    state=get0(".Random.seed",envir=.GlobalEnv,inherits=FALSE))
  set_state <- function(state) {
    if(is.null(state)) {
      if(exists(".Random.seed",envir=.GlobalEnv,inherits=FALSE))
        rm(".Random.seed",envir=.GlobalEnv)
    } else assign(".Random.seed",state,envir=.GlobalEnv)
  }
  original <- snapshot()
  on.exit({
    kinds <- as.list(original$kind)
    kinds[original$kind==RNGkind()] <- list(NULL)
    do.call(RNGkind,kinds)
    set_state(original$state)
  },add=TRUE)
  RNGkind("Mersenne-Twister","Inversion","Rejection")
  input <- data.frame(a=1:24,b=sin(1:24), row.names=paste0("point-",1:24))
  pa <- rep(c(0,1),12)
  embed <- identity_embed()
  for(has_seed in c(FALSE,TRUE)) {
    set.seed(917)
    if(!has_seed) set_state(NULL)
    before <- snapshot()
    success <- embed(input,pa,algorithms="rf",ncov=2,nthreads=1)
    expect_identical(success$covdata,input)
    expect_identical(snapshot(),before)
    invisible(capture.output(empty <- embed(input,pa,algorithms=character(),nthreads=1)))
    expect_null(empty)
    expect_identical(snapshot(),before)
    bad <- input
    bad$a <- 1
    expect_error(embed(bad,pa,algorithms="glm",nthreads=1))
    expect_identical(snapshot(),before)
    if(has_seed) {
      next_draw <- runif(4)
      set_state(before$state)
      expect_identical(runif(4),next_draw)
    }
  }
})

test_that("a filter result can be embedded with its original dotted keys", {
  i <- seq_len(160)
  input <- data.frame(west.suffix=sin(i/7),east.suffix=cos(i/11),
                      SDM.global=sin(i/3),ordinary=cos(i/4),
                      row.names=paste0("point-",i))
  pa <- as.integer(1.7*input[[1]]+1.3*input[[2]]+1.1*input[[3]]+
                      .8*input[[4]]+sin(i*1.7)>0)
  filtered <- covsel.filter(input,pa,force="SDM.global",variables=letters[1:4],
                            categories=c("a","a","b","b"))
  expect_setequal(names(filtered),names(input))
  expect_identical(filtered,input[names(filtered)])
  out <- identity_embed()(filtered,pa,force="SDM.global",algorithms="rf",
                          ncov=2,nthreads=1)
  expect_true("SDM.global" %in% out$ranks_2$covariate)
  expect_identical(out$covdata,input[out$ranks_2$covariate])
})

test_that("embedding restores an alternative caller RNG configuration", {
  original_kind <- RNGkind()
  original_seed <- get0(".Random.seed",envir=.GlobalEnv,inherits=FALSE)
  on.exit({
    kinds <- as.list(original_kind)
    kinds[original_kind==RNGkind()] <- list(NULL)
    do.call(RNGkind,kinds)
    if(!is.null(original_seed)) {
      assign(".Random.seed",original_seed,envir=.GlobalEnv)
    } else if(exists(".Random.seed",envir=.GlobalEnv,inherits=FALSE)) {
      rm(".Random.seed",envir=.GlobalEnv)
    }
  },add=TRUE)
  RNGkind("Super-Duper","Ahrens-Dieter","Rejection")
  set.seed(917)
  before_kind <- RNGkind()
  before_seed <- .Random.seed
  control <- c(rnorm(3),runif(3),sample.int(11,3))
  assign(".Random.seed",before_seed,envir=.GlobalEnv)
  input <- data.frame(a=1:24,b=sin(1:24))
  out <- identity_embed()(input,rep(c(0,1),12),algorithms="rf",ncov=2,nthreads=1)
  expect_identical(out$covdata,input)
  expect_identical(RNGkind(),before_kind)
  expect_identical(.Random.seed,before_seed)
  expect_identical(c(rnorm(3),runif(3),sample.int(11,3)),control)
})

test_that("a real forest retrieves original dotted predictor columns", {
  i <- seq_len(96)
  input <- data.frame(west.suffix=i/96,east.suffix=cos(i),SDM.global=sin(i/3),
                      row.names=paste0("point-",i))
  pa <- as.integer(xor(i>48,i%%7==0))
  out <- covsel.embed(input,pa,algorithms="rf",force="SDM.global",
                      ncov=2,nthreads=1,seed=12345)
  expect_true(all(out$ranks_1$covariate %in% names(input)))
  expect_true("SDM.global" %in% out$ranks_2$covariate)
  expect_identical(out$covdata,input[out$ranks_2$covariate])
})
