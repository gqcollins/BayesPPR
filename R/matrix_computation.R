# Cholesky factor of BtB, least-squares estimate and quadratic form Bty' BtB^-1 Bty.
# NULL if BtB is singular or badly conditioned. An empty basis is the zero model.
#
# A basis is rejected when its columns are nearly collinear: when the condition
# number of B with unit columns, estimated by 1 / rcond of R diag(1 / sqrt(diag(BtB))),
# exceeds max_cond. The test is scale-invariant, so columns of very different size
# (the intercept against a ReLU ridge) are not mistaken for collinear ones, and a
# nearly collinear set cannot pass on its pivots alone, as it could under the old
# ratio of Cholesky diagonal entries. Beyond max_cond = 1e6 (1e12 for BtB) the
# normal equations lose most of their digits, and qf can exceed y'y. 'intercept'
# is kept for the callers' signature; the scaling makes the intercept need no
# special treatment.
get_qf_info <- function(BtB, Bty, intercept = TRUE, max_cond = 1e6){
  if(length(Bty) == 0){
    return(list(chol = matrix(0, 0, 0), ls_est = numeric(0), qf = 0))
  }
  chol_BtB <- tryCatch(chol(BtB), error = function(e) matrix(FALSE))
  if(chol_BtB[1, 1]  &&  !any(is.na(chol_BtB))){
    if(ncol(chol_BtB) > 1){
      rc <- rcond(sweep(chol_BtB, 2, sqrt(diag(BtB)), "/"))
      if(!(rc > 1 / max_cond)){
        return(NULL)
      }
    }
    bhat <- backsolve(chol_BtB, forwardsolve(chol_BtB, Bty,
                                             transpose = TRUE,
                                             upper.tri = TRUE))
    qf <- t(Bty) %*% bhat
    return(list(chol = chol_BtB, ls_est = bhat, qf = qf))
  }else{
    return(NULL)
  }
}

# Same as get_qf_info() for a new Bty, reusing the Cholesky factor (and its
# inverse, if present), which depend only on the basis
update_qf_info <- function(qf_info, Bty){
  if(length(Bty) == 0){
    qf_info$ls_est <- numeric(0)
    qf_info$qf <- 0
    return(qf_info)
  }
  qf_info$ls_est <- backsolve(qf_info$chol, forwardsolve(qf_info$chol, Bty,
                                                         transpose = TRUE,
                                                         upper.tri = TRUE))
  qf_info$qf <- t(Bty) %*% qf_info$ls_est
  return(qf_info)
}

append_qf_inv_chol <- function(qf_info, dim){
  qf_info$inv_chol <- if(dim == 0) matrix(0, 0, 0) else backsolve(qf_info$chol, diag(dim))
  return(qf_info)
}

check_idx_use <- function(idx_use, n_keep){ # Validate an index into the kept MCMC draws
  if(!is.numeric(idx_use)  ||  length(idx_use) == 0  ||  anyNA(idx_use)){
    stop("'idx_use' must be a non-empty numeric vector without missing values")
  }
  if(any(idx_use != round(idx_use))){
    stop("'idx_use' must contain whole numbers")
  }
  idx_use <- as.integer(round(idx_use))
  if(any(idx_use < 1)  ||  any(idx_use > n_keep)){
    stop(paste0("'idx_use' must be between 1 and ", n_keep))
  }
  return(idx_use)
}



# Residual sum of squares under the Zellner-Siow prior, ssy - c qf. Because qf <= ssy
# (a projection) and 0 <= c <= 1, sse = (1 - c) ssy + c (ssy - qf) >= (1 - c) ssy.
# The subtraction loses all its digits when the fit is nearly exact and c is nearly
# 1, and can then come out negative (NaN s2, a frozen chain); the bound, computed
# without cancellation, is used instead. In exact arithmetic the bound never binds,
# so draws are otherwise unchanged.
get_sse <- function(ssy, c_var_coefs, qf){
  max(c(ssy - c_var_coefs * qf), (1 - c_var_coefs) * ssy)
}
