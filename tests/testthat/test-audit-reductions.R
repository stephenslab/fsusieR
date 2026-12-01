.audit_functional_data <- function() {
  set.seed(221)
  X <- matrix(rnorm(40*6),40,6); X[,2] <- .9*X[,1]+.4*X[,2]
  Y <- tcrossprod(X[,1],sin(seq(0,2*pi,length.out=8))) + matrix(rnorm(320),40,8)
  list(X=X,Y=Y)
}
.audit_functional_fit <- function(d, ...) susiF(d$Y,d$X,L=2,L_start=2,
  greedy=FALSE,backfit=FALSE,filter_cs=FALSE,post_processing="none",
  prior_variance_grid=c(0,.1,1),mixture_weights=c(.6,.3,.1),
  max_step_EM=0,nullweight=1,e=0,verbose=FALSE,...)

test_that("fixed-mixture SER agrees with direct normal-density calculations", {
  b <- matrix(c(-.2,1.1,.7,-.8),2,2); se <- matrix(c(.2,.4,.2,.4),2,2)
  g <- ashr::normalmix(c(.6,.3,.1),c(0,0,0),c(0,sqrt(.1),1))
  prior <- structure(list(list(fitted_g=g)),class="mixture_normal")
  expected_mean <- expected_second <- b*0; expected_lbf <- numeric(2)
  for(j in 1:2) for(t in 1:2) {
    dens <- g$pi*dnorm(b[j,t],0,sqrt(se[j,t]^2+g$sd^2))
    r <- dens/sum(dens); a <- g$sd^2/(se[j,t]^2+g$sd^2)
    expected_mean[j,t] <- sum(r*a*b[j,t])
    expected_second[j,t] <- sum(r*(a*se[j,t]^2+(a*b[j,t])^2))
    expected_lbf[j] <- expected_lbf[j]+log(sum(dens)/dnorm(b[j,t],0,se[j,t]))
  }
  pm <- post_mat_mean(prior,b,se,lowc_wc=NULL,indx_lst=list(1:2),e=0)
  ps <- post_mat_sd(prior,b,se,lowc_wc=NULL,indx_lst=list(1:2),e=0)
  expect_equal(unname(pm),unname(expected_mean),tolerance=1e-12)
  expect_equal(unname(pm^2+ps^2),unname(expected_second),tolerance=1e-12)
  expect_equal(log_BF(prior,b,se,lowc_wc=NULL,indx_lst=list(1:2)),expected_lbf,tolerance=1e-12)
})

test_that("raw individual predictions average over uncertain SNP identity", {
  d <- .audit_functional_data()
  f <- .audit_functional_fit(d,maxit=8,tol=0,standardize_Y=FALSE,residual_variance=1)
  b <- get_post_F(f); wc <- scale(d$X) %*% b
  template <- wavethresh::wd(rep(0,8),filter.number=10,family="DaubLeAsymm")
  expected <- matrix(0,40,8)
  for(i in 1:40) {
    template$D <- wc[i,1:7]; template$C[length(template$C)] <- wc[i,8]
    expected[i,] <- colMeans(d$Y)+wavethresh::wr(template)
  }
  expect_equal(unname(f$ind_fitted_func),unname(expected),tolerance=1e-10)
  expect_true(any(f$alpha[[2]] > .05 & f$alpha[[2]] < .95))
})

test_that("prior initialization preserves the caller's RNG state", {
  d <- .audit_functional_data(); set.seed(999); before <- .Random.seed
  temp <- init_prior(d$Y,scale(d$X),prior="mixture_normal",v1=rep(1,40),
    indx_lst=gen_wavelet_indx(3),lowc_wc=NULL,
    control_mixsqp=list(verbose=FALSE),nullweight=1)
  expect_identical(.Random.seed,before)
})

test_that("masked columns cannot change ERSS or estimated variance", {
  d <- .audit_functional_data()
  f <- .audit_functional_fit(d,maxit=4,tol=0,standardize_Y=FALSE,residual_variance=1)
  f$lowc_wc <- c(2L,4L); x <- scale(d$X); y <- d$Y
  reference <- get_ER2(f,y,x); y[,f$lowc_wc] <- 1e6
  expect_equal(get_ER2(f,y,x),reference)
  expect_equal(estimate_residual_variance(f,y,x),reference/(40*6))
  expect_equal(Eloglik(f,y,x),-40*6/2*log(2*pi)-reference/2)
})

test_that("objective monitoring cannot override parameter convergence", {
  d <- .audit_functional_data()
  f <- .audit_functional_fit(d,maxit=100,tol=1e-7,cal_obj=TRUE)
  expect_true(f$converged); expect_lte(f$check,1e-7)
  expect_true(all(diff(f$ELBO)>-1e-8))
  expect_error(.audit_functional_fit(d,maxit=2,cal_obj=TRUE,cor_small=TRUE),"Gaussian")
})
