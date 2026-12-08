test_that("autocov has the correct format", {
  X <- genField(c(20, 30))
  Sigma <- autocov(X, b = c(4, 4))
  Sigma1 <- autocov(X, b = 4, direction = 1)
  Sigma2 <- autocov(X, b = 4, direction = 2)
  
  expect_equal(dim(Sigma), c(600, 600))
  expect_equal(dim(Sigma1), c(30, 30))
  expect_equal(dim(Sigma2), c(20, 20))
  
  expect_equal(Sigma[1, 6], 0)
  expect_equal(Sigma[20, 1], 0)
  expect_true(Sigma[21, 1] != 0)
  
  ## errors: 
  expect_error(autocov(X, c(20, 30)))
  expect_error(autocov(X, c(-2, -2)))
  expect_error(autocov(X, c(1, 1), M = c(-1, -1)))
})

test_that("autocov returns the correct estimated autocovariance matrix", {
  
  gammaNorm <- function(X, h1, h2)
  {
    n <- nrow(X)
    m <- ncol(X)
    
    res <- 0
    
    for(i in max(1, -h1 + 1):min(n - h1, n))
    {
      for(j in max(1, -h2 + 1):min(m - h2, m))
      {
        res <- res + (X[i, j] * X[i + h1, j + h2])
      }
    }
    return(res / ((n - abs(h1)) * (m - abs(h2))))
  }
  
  gammaDiff <- function(X, h1, h2)
  {
    n <- nrow(X)
    m <- ncol(X)
    
    res <- 0
    
    for(i in max(1, -h1 + 1):min(n - h1, n))
    {
      for(j in max(1, -h2 + 1):min(m - h2, m))
      {
        res <- res + (X[i, j] - X[i + h1, j + h2])^2
      }
    }
    return(res / (2 * (n - abs(h1)) * (m - abs(h2))))
  }
  
  autocovTest <- function(X, lags)
  {
    n <- nrow(X)
    m <- ncol(X)
    N <- n * m
    
    res <- diag(rep(mean((X - mean(X))^2), N))
    
    if(lags[1] > 0)
    {
      sapply(1:lags[1], function(i)
      {
        temp <- rep(c(rep(0, i), rep(gammaNorm(X, i, 0), n - i)), m)
        temp <- temp[-(1:i)]
        diag(res[, -(1:i)]) <<- temp
        diag(res[-(1:i), ]) <<- temp
      })
    }

    if(lags[2] > 0)
    {
      sapply(1:lags[2], function(j)
      {
        temp <- rep(gammaNorm(X, 0, j), n * (m - j))
        diag(res[, -(1:(j * n))]) <<- temp
        diag(res[-(1:(j * n)), ]) <<- temp
      })
    }
    
    if(all(lags > 0))
    {
      sapply(1:lags[1], function(i)
      {
        sapply(1:lags[2], function(j)
        {
          temp <- rep(c(rep(0, i), rep(gammaNorm(X, i, j), n - i)), m - abs(j))
          temp <- temp[-(1:i)]
          if(i == n - 1 & j == m - 1)
          {
            res[1, N] <<- temp
            res[N, 1] <<- temp
          } else
          {
            diag(res[, -(1:(j * n + i))]) <<- temp
            diag(res[-(1:(j * n + i)), ]) <<- temp
          }
        })
     })
      
      sapply(1:lags[1], function(h1)
      {
        sapply(-lags[2]:-1, function(h2)
        {
          temp <- gamma(X, h1, h2)
          sapply(1:(n - h1), function(i)
          {
            sapply(-h2:(m - 1), function(j)
            {
              res[(j * n + i), (j + h2) * n + i + h1] <<- temp
              res[(j + h2) * n + i + h1, (j * n + i)] <<- temp
            })
          })
        })
      })
    }
    return(res)
  }
  
  autocovDiffTest <- function(X, lags, M = c(1, 1))
  {
    n <- nrow(X)
    m <- ncol(X)
    N <- n * m
    
    Var <- (gammaDiff(X, 0, M[2]) + gammaDiff(X, M[1], 0)) / 2
    res <- diag(rep(Var, N))
    
    if(lags[1] > 0)
    {
      sapply(1:lags[1], function(i)
      {
        temp <- rep(c(rep(0, i), rep(Var - gammaDiff(X, i, 0), n - i)), m)
        temp <- temp[-(1:i)]
        diag(res[, -(1:i)]) <<- temp
        diag(res[-(1:i), ]) <<- temp
      })
    }
    
    if(lags[2] > 0)
    {
      sapply(1:lags[2], function(j)
      {
        temp <- rep(Var - gammaDiff(X, 0, j), n * (m - j))
        diag(res[, -(1:(j * n))]) <<- temp
        diag(res[-(1:(j * n)), ]) <<- temp
      })
    }
    
    if(all(lags > 0))
    {
      sapply(1:lags[1], function(i)
      {
        sapply(1:lags[2], function(j)
        {
          temp <- rep(c(rep(0, i), rep(Var - gammaDiff(X, i, j), n - i)), m - abs(j))
          temp <- temp[-(1:i)]
          if(i == n - 1 & j == m - 1)
          {
            res[1, N] <<- temp
            res[N, 1] <<- temp
          } else
          {
            diag(res[, -(1:(j * n + i))]) <<- temp
            diag(res[-(1:(j * n + i)), ]) <<- temp
          }
        })
      })
      
      sapply(1:lags[1], function(h1)
      {
        sapply(-lags[2]:-1, function(h2)
        {
          temp <- Var - gammaDiff(X, h1, h2)
          sapply(1:(n - h1), function(i)
          {
            sapply(-h2:(m - 1), function(j)
            {
              res[(j * n + i), (j + h2) * n + i + h1] <<- temp
              res[(j + h2) * n + i + h1, (j * n + i)] <<- temp
            })
          })
        })
      })
    }
    return(res)
  }
  
  X <- genField(c(5, 5))
  X <- X - mean(X)
  
  expect_equal(autocovTest(X, c(0, 0)), autocov(X, c(0, 0)))
  expect_equal(autocovTest(X, c(1, 1)), autocov(X, c(1, 1)))
  expect_equal(autocovTest(X, c(1, 2)), autocov(X, c(1, 2)))
  expect_equal(autocovTest(X, c(2, 1)), autocov(X, c(2, 1)))
  expect_equal(autocovTest(X, c(2, 2)), autocov(X, c(2, 2)))
  
  
  X <- genField(c(3, 5))
  X <- X - mean(X)
  
  expect_equal(autocovTest(X, c(0, 0)), autocov(X, c(0, 0)))
  expect_equal(autocovTest(X, c(1, 1)), autocov(X, c(1, 1)))
  expect_equal(autocovTest(X, c(1, 2)), autocov(X, c(1, 2)))
  expect_equal(autocovTest(X, c(2, 1)), autocov(X, c(2, 1)))
  expect_equal(autocovTest(X, c(2, 4)), autocov(X, c(2, 4)))
  
  
  ## Diff
  X <- genField(c(5, 5))
  X <- X - mean(X)
  
  expect_equal(autocovDiffTest(X, c(0, 0)), autocov(X, c(0, 0), type = 1))
  expect_equal(autocovDiffTest(X, c(1, 1)), autocov(X, c(1, 1), type = 1))
  expect_equal(autocovDiffTest(X, c(1, 2)), autocov(X, c(1, 2), type = 1))
  expect_equal(autocovDiffTest(X, c(2, 1)), autocov(X, c(2, 1), type = 1))
  expect_equal(autocovDiffTest(X, c(2, 2)), autocov(X, c(2, 2), type = 1))
  
  
  X <- genField(c(3, 5))
  X <- X - mean(X)
  
  expect_equal(autocovDiffTest(X, c(0, 0)), autocov(X, c(0, 0), type = 1))
  expect_equal(autocovDiffTest(X, c(1, 1)), autocov(X, c(1, 1), type = 1))
  expect_equal(autocovDiffTest(X, c(1, 2)), autocov(X, c(1, 2), type = 1))
  expect_equal(autocovDiffTest(X, c(2, 1)), autocov(X, c(2, 1), type = 1))
  expect_equal(autocovDiffTest(X, c(2, 4)), autocov(X, c(2, 4), type = 1))
})
