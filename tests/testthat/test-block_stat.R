test_that("block_stat produces the correct format", {
  X <- genField(c(50, 50))
  
  y1 <- block_stat(X, 0.6, "gmd")
  y2 <- block_stat(X, 0.6, "var")
  y3 <- block_stat(X, 0.6, "jb")
  y4 <- block_stat(X, 0.6, "ks")
  y5 <- block_stat(X, 0.6, "grubbs")
  y6 <- block_stat(X, 0.6, "ANOVA")
  
  expect_equal(length(y1), 1)
  expect_equal(length(y2), 1)
  expect_equal(length(y3), 1)
  expect_equal(length(y4), 1)
  expect_equal(length(y5), 1)
  expect_equal(length(y6), 1)
  
  expect_equal(attributes(y5), list(n = 25, blocksize = c(10, 10)))
  expect_equal(attributes(y6), list(k = 25, N = 50^2, blocksize = c(10, 10)))
  
  ## errors
  expect_error(block_stat(X, s = -1))
  expect_error(block_stat(X, s = 1.1))
  expect_error(block_stat(X, s = build_blocks(dim(X), s = 0.6), fun = "gmd"))
  expect_error(block_stat(X, s = c(0.5, 0.6, 0.5), fun = "var"))
  expect_error(block_stat(X, s = matrix(1, ncol = 49, nrow = 49), fun = "var"))
})

test_that("block_stat and block_pValue fit together", {
  tn <- replicate(1000, 
  {
    X <- genField(c(50, 50))
    block_stat(X, 0.6, "gmd")
  })
  expect_lt(mean(block_pValue(tn, "gmd") < 0.05), 0.1)
  
  tn <- replicate(1000, 
  {
    X <- genField(c(50, 50))
    block_stat(X, 0.6, "var")
  })
  expect_lt(mean(block_pValue(tn, "var") < 0.05), 0.1)
  
  tn <- replicate(1000, 
  {
    X <- genField(c(50, 50))
    block_stat(X, 0.6, "varWithoutCentering")
  })
  expect_lt(mean(block_pValue(tn, "varWithoutCentering") < 0.05), 0.1)
  
  tn <- replicate(1000, 
  {
    X <- genField(c(50, 50))
    block_stat(X, 0.6, "jb")
  })
  expect_lt(mean(block_pValue(tn, "jb") < 0.05), 0.1)
  
  p <- replicate(1000, 
  {
    X <- genField(c(50, 50))
    tn <- block_stat(X, 0.6, "grubbs")
    block_pValue(tn, "grubbs")
  })
  expect_lt(mean(p < 0.05), 0.1)
  
  p <- replicate(1000, 
  {
    X <- genField(c(50, 50))
    tn <- block_stat(X, 0.6, "ANOVA")
    block_pValue(tn, "ANOVA")
  })
  expect_lt(mean(p < 0.05), 0.1)
  
  tn <- replicate(1000, 
  {
    X <- genField(c(50, 50))
    block_stat(X, 0.6, "ad")
  })
  expect_lt(mean(block_pValue(tn, "ad") < 0.05), 0.1)
  
  p <- replicate(1000, 
  {
    X <- genField(c(50, 50))
    tn <- block_stat(X, 0.6, "sw")
    block_pValue(tn, "sw")
  })
  expect_lt(mean(p < 0.05), 0.1)
  
  X <- genField(c(50, 50))
  tn <- block_stat(X, 0.6, "var")
  expect_error(block_pValue(tn, "xy"))
})


test_that("block_stat produces the correct output", {
  X <- genField(c(20, 20))
  s1 <- sOpt(c(20, 20))
  
  S1 <- block_stat(X, s = s1, fun = "var")
  S2 <- block_stat(X, fun = "var")
  
  expect_equal(S1, S2)
  
  s2 <- build_blocks(c(20, 20), s = s1)
  
  S2 <- block_stat(X, s = s2, fun = "var")
  
  expect_equal(S1[1], S2[1])
  
  varEstim <- var(as.vector(X))
  S2 <- block_stat(X, s = s1, fun = "var", varEstim = varEstim)
  
  expect_equal(S1, S2)
  
  S1 <- block_stat(X, s = s1, fun = "varWithoutCentering")
  S2 <- block_stat(X, fun = "varWithoutCentering")
  
  expect_equal(S1, S2)
})