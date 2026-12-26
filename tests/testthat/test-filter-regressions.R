test_that("a ranked pivot does not lose an independent terminal predictor", {
  x <- -10:10
  input <- data.frame(a=x, b=x+(x^2-mean(x^2))/30, c=x^2,
                      row.names=paste0("point-", seq_along(x)))
  pa <- as.integer(xor(x>0,seq_along(x)%%5==0))
  correlation <- cor(input)
  expect_gt(correlation["a","b"], .7)
  expect_true(all(abs(correlation[c("a","b"),"c"]) < .7))
  out <- covsel.filteralgo(input,pa)
  expect_length(names(out),2)
  expect_true("c" %in% names(out))
  expect_length(intersect(names(out),c("a","b")),1)
  expect_identical(out,input[names(out)])
})

test_that("perfect correlations and exact cutoff equality use strict exclusion", {
  x <- -10:10
  y <- x^2
  pa <- as.integer(xor(x>0,seq_along(x)%%5==0))
  for(sign in c(1,-1)) {
    input <- data.frame(a=x,b=sign*x,c=y)
    out <- covsel.filteralgo(input,pa)
    expect_true("c" %in% names(out))
    expect_length(intersect(names(out),c("a","b")),1)
    expect_identical(out,input[names(out)])
  }
  input <- data.frame(a=x,b=x+(y-mean(y))/30)
  cutoff <- abs(cor(input,use="pairwise.complete.obs")[1,2])
  for(delta in c(0,1e-8)) {
    out <- covsel.filteralgo(input,pa,corcut=cutoff+delta)
    expect_setequal(names(out),names(input))
    expect_identical(out,input[names(out)])
  }
  out <- covsel.filteralgo(input,pa,corcut=cutoff-1e-8)
  expect_equal(ncol(out),1)
  expect_identical(out,input[names(out)])
})

test_that("forced-only and one ordinary survivor retain names and rows", {
  x <- -10:10
  pa <- as.integer(xor(x>0,seq_along(x)%%5==0))
  input <- data.frame(a=x, SDM.global=x,
                      row.names=paste0("point-", seq_along(x)))
  expect_identical(covsel.filteralgo(input,pa,force="SDM.global"),input["SDM.global"])
  input$SDM.global <- x^2
  expect_identical(covsel.filteralgo(input,pa,force="SDM.global"),input)
  input <- data.frame(constant=rep(1,length(x)),SDM.global=2,row.names=rownames(input))
  invisible(capture.output(out <- covsel.filteralgo(input,pa,force="SDM.global")))
  expect_identical(out,input["SDM.global"])
})

test_that("hierarchical filtering preserves both dotted identities and their groups", {
  grid <- expand.grid(a=-6:6,c=-6:6,g=c(-1,1))
  input <- data.frame(west.suffix=grid$a+grid$g/32,east.suffix=grid$c,
                      SDM.global=grid$g*grid$c,
                      row.names=paste0("point-",seq_len(nrow(grid))))
  pa <- as.integer(xor(grid$a>0,seq_len(nrow(grid))%%7==0))
  expect_identical(unname(cor(input[1:2],use="pairwise.complete.obs")[1,2]),0)
  out <- covsel.filter(input,pa,force="SDM.global",variables=c("one","one","two"),
                       categories=c("K","K","L"))
  expect_setequal(names(out),names(input))
  expect_identical(out,input[names(out)])
})

test_that("independent forced predictors retain exact values with no ordinary survivors", {
  i <- seq_len(56)
  input <- data.frame(a=i, SDM.global=i, independent=sin(i),
                      row.names=paste0("point-",i))
  pa <- as.integer(xor(i>28,i%%5==0))
  force <- c("SDM.global","independent")
  expect_identical(covsel.filteralgo(input,pa,force=force),input[force])
})

test_that("heterogeneous observation weights change the preferred predictor", {
  x <- -10:10
  input <- data.frame(a=x,b=x+(x^2-mean(x^2))/30,c=x^2,
                      row.names=paste0("point-",seq_along(x)))
  pa <- as.integer(xor(x>0,seq_along(x)%%5==0))
  unit <- rep(1,length(x))
  weighted <- unit
  weighted[5] <- 5
  preferred <- function(weights) {
    scores <- vapply(input[1:2],function(v) {
      fit <- glm(pa ~ poly(v,2),family=binomial(),weights=weights)
      min(coef(summary(fit))[2:3,4])
    },0.0)
    names(which.min(scores))
  }
  expect_gt(cor(input$a,input$b),0.7)
  expect_true(all(abs(cor(input)[1:2,3]) < 0.7))
  expect_identical(preferred(unit),"b")
  expect_identical(preferred(weighted),"a")
  expect_identical(covsel.filteralgo(input,pa,weights=unit),input[c("b","c")])
  expect_identical(covsel.filteralgo(input,pa,weights=weighted),input[c("a","c")])
})
