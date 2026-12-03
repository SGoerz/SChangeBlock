#include <Rcpp.h>
using namespace Rcpp;

// //' @export
// // [[Rcpp::export]]
// NumericMatrix mtrx(RObject X)
// {
//   NumericMatrix x;
//   if(is<NumericVector>(X))
//   {
//     if(Rf_isMatrix(X))
//     {
//       x = (as<NumericMatrix>(X));
//     } else
//     {
//       NumericVector x2 = (as<NumericVector>(X));
//       int n = x2.size();
//       x2.attr("dim") = Dimension(n, 1);
//       x = as<NumericMatrix>(x2);
//     }      
//   } else
//   {
//     stop("Neither numeric vector nor numeric matrix!");
//   }
//   
//   
//   return x; 
// }

//' Mu
//' 
//' This function returns a vector of the block means for a given random field x.
//' 
//' @param x Numeric vector or matrix.
//' @param group strictly positive integer vector or matrix indicating the group (or block) of the corresponding observation in X.
//'        Overwrites `l` if specified.
//' @param l block length. Integer vector of length 1 or 2, depending on the number of dimensions of X, with strictly positive entries.
//' @param includeEdge logical. If the number of observations divided by the number of blocks is not an integer, should the remaining observations form new blocks or not? 
//' 
//' @return A numeric vector of length \code{floor(n[1] / l[1]) * floor(n[2] / l[2])}, \code{n = dim(x)}.
//' 
//' @examples 
//' X <- genField(c(50, 100), H = 100, type = 2)
//' M <- Mu(X, l = c(10, 20))
//' 
//' plot(X)
//' image(matrix(M, ncol = 5))
//' 
//' @export
// [[Rcpp::export]]
NumericVector Mu(RObject x, Rcpp::Nullable<Rcpp::RObject> group = R_NilValue, 
                 Rcpp::Nullable<Rcpp::IntegerVector> l = R_NilValue, 
                 LogicalVector includeEdge = false)
{
  NumericMatrix X;
  IntegerMatrix Group;
  NumericVector MuVec;
  int l_n, l_m;
  
  int n, m;
  
  if(l.isNotNull())
  {
    IntegerVector L(l);
    
    l_n = L[0];
    if(L.length() == 1)
    {
      l_m = l_n;
    } else
    {
      l_m = L[1];
    }
    
    if(l_n <= 0 || l_m <= 0) stop("Only positive values allowed for l");
  }
  
  if(is<NumericVector>(x) || is<IntegerVector>(x))
  {
    if(Rf_isMatrix(x))
    {
      // x is matrix
      X = (as<NumericMatrix>(x));
      n = X.nrow();
      m = X.ncol();
      
      if(group.isNotNull()) Group = (as<IntegerMatrix>(group)); 
    } else
    {
      // x is vector
      RObject y = clone(x);
      NumericVector x2 = (as<NumericVector>(y));
      n = x2.size();
      m = 1;
      x2.attr("dim") = Dimension(n, 1);
      X = as<NumericMatrix>(x2);
      
      if(group.isNotNull())
      {
        Rcpp::Nullable<Rcpp::RObject> g = clone(group);
        IntegerVector g2 = (as<IntegerVector>(g));
        g2.attr("dim") = Dimension(n, 1);
        Group = as<IntegerMatrix>(g2);
      } else if(l.isNotNull())
      {
        l_m = 1;
      } 
    }
  } else
  {
    stop("x is in the wrong format");
  }
  
  // start with taking the means
  // first: by specified group
  if(group.isNotNull())
  {
    if (Group.nrow() != n || Group.ncol() != m)
      stop("'group' does not have the same dimensions as `x`.");
    
    // ---------------------------------------------------------------
    //   Build a hash table that maps each *distinct* group value
    //   to a compact index 0, ...,  K‑1
    // ---------------------------------------------------------------
    std::unordered_map<int, int> id_to_idx;   // group value to result index
    std::vector<int>            idx_to_id;    // result index to group value (for vector names)
    std::vector<double>        sum;           // sum per group
    std::vector<int>           count;         // count per group
    
    //  discover groups and allocate sums / counts
    for (int i = 0; i < n; i++) 
    {
      for (int j = 0; j < m; j++) 
      {
        int g = Group(i, j);                  
        // If you want to ignore NA groups you can add:
        // if (Rcpp::IntegerVector::is_na(g)) continue;
        auto it = id_to_idx.find(g);
        if (it == id_to_idx.end()) 
        {        
          // new group encountered
          int new_idx = static_cast<int>(sum.size());
          id_to_idx[g] = new_idx;
          idx_to_id.push_back(g);
          sum.push_back(0.0);
          count.push_back(0);
        }
      }
    }
    
    // sum up values per group; count number of values
    for (int i = 0; i < n; i++) 
    {
      for (int j = 0; j < m; j++) 
      {
        int g = Group(i, j);
        // if (Rcpp::IntegerVector::is_na(g)) continue;   // optional NA‑skip
        int ix = id_to_idx[g];
        sum[ix] += X(i, j);
        count[ix]++;
      }
    }
    
    std::sort(idx_to_id.begin(), idx_to_id.end());
    int K = sum.size();

    MuVec = NumericVector(K);
    CharacterVector names(K);
    
    int idx; 
    // divide by count and assign names
    for (int k = 0; k < K; k++)
    {
      idx = id_to_idx[idx_to_id[k]];
      MuVec[k] = sum[idx] / count[idx]; 
      names[k] = std::to_string(idx_to_id[k]); 
    }

    MuVec.attr("names") = names;

    // if(n != Group.nrow() || m != Group.ncol()) stop("'group' does not have the same dimensions as X.");
    // 
    // int i, j;  
    // 
    // int ngroups = max(Group);
    // 
    // MuVec = NumericVector(ngroups);
    // IntegerVector ln(ngroups);
    // 
    // for(i = 0; i < ngroups; i++)
    // {
    //   MuVec[i] = 0;
    //   ln[i] = 0;
    // }
    // 
    // for(i = 0; i < n; i++)
    // {
    //   for(j = 0; j < m; j++)
    //   {
    //     MuVec[Group(i, j) - 1] += X(i, j);
    //     ln[Group(i, j) - 1]++;
    //   }
    // }
    // 
    // for(i = 0; i < ngroups; i++)
    // {
    //   MuVec[i] /= ln[i];
    // }
  // then: by specifying the block length(s) for same-sized blocks
  } else if(l.isNotNull())
  {
    int b_n = floor(X.nrow() / l_n);
    int b_m = floor(X.ncol() / l_m);
    
    int ex_n = l_n;
    int ex_m = l_m;
    
    if(includeEdge[0]) 
    {
      if(l_n * b_n != X.nrow())
      {
        ex_n = X.nrow() - b_n * l_n;
        b_n++;
      }
      if(l_m * b_m != X.ncol())
      {
        ex_m = X.ncol() - b_m * l_m;
        b_m++;
      } 
    }
    MuVec = NumericVector(b_n * b_m);
    
    int i, j, i2, j2, blocklength, blocklength2;
    
    blocklength = l_n * l_m;

    for(i = 0; i < b_n - 1; i++)
    {
      for(j = 0; j < b_m - 1; j++)
      {
        MuVec(j * b_n + i) = 0;
        
        for(i2 = i * l_n; i2 < (i + 1) * l_n; i2++)
        {
          for(j2 = j * l_m; j2 < (j + 1) * l_m; j2++)
          {
            MuVec(j * b_n + i) += X(i2, j2);
          }
        }
        
        MuVec(j * b_n + i) /= blocklength;
      }
      
      MuVec((b_m - 1) * b_n + i) = 0;
      blocklength2 = 0;
        
      for(i2 = i * l_n; i2 < (i + 1) * l_n; i2++)
      {
        for(j2 = (b_m - 1) * l_m; j2 < (b_m - 1) * l_m + ex_m; j2++)
        {
          MuVec((b_m - 1) * b_n + i) += X(i2, j2);
          blocklength2++;
        }
      }
      MuVec((b_m - 1) * b_n + i) /= blocklength2;
    }
    
    for(j = 0; j < b_m - 1; j++)
    {
      MuVec((j + 1) * b_n - 1) = 0;
      blocklength2 = 0;

      for(i2 = (b_n - 1) * l_n; i2 < (b_n - 1) * l_n + ex_n; i2++)
      {
        for(j2 = j * l_m; j2 < (j + 1) * l_m; j2++)
        {
          MuVec((j + 1) * b_n - 1) += X(i2, j2);
          blocklength2++;
        }
      }
      MuVec((j + 1) * b_n - 1) /= blocklength2;
    }

    MuVec(b_n * b_m - 1) = 0;
    blocklength2 = 0;
    
    for(i2 = (b_n - 1) * l_n; i2 < (b_n - 1) * l_n + ex_n; i2++)
    {
      for(j2 = (b_m - 1) * l_m; j2 < (b_m - 1) * l_m + ex_m; j2++)
      {
        MuVec(b_n * b_m - 1) += X(i2, j2);
        blocklength2++;
      }
    }
    MuVec(b_n * b_m - 1) /= blocklength2;
    
  } else
  {
    stop("Either 'group' or 'l' needs to be specified");
  }
  
  return MuVec;
}
