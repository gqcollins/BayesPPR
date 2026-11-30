########################################################################
## Persistent, updatable BayesPPR sampler
########################################################################

#' @title Updatable BayesPPR Sampler
#'
#' @description Sets up the state of a BayesPPR Markov chain so that it can be
#'   advanced a few iterations at a time, with a response that may change
#'   between calls. This is what \link{bppr} runs internally; use it directly
#'   when BayesPPR is one block of a larger Gibbs sampler whose response is
#'   itself a latent variable that is redrawn every outer iteration.
#'
#' @inheritParams bppr
#' @param intercept logical; if \code{TRUE} (default) the model has an
#'   intercept. If \code{FALSE} there is no intercept and the basis functions of
#'   every ridge function are centred at their means over the training inputs,
#'   so every draw of \eqn{f} averages exactly zero over the training inputs.
#' @param s2_shape,s2_rate shape and rate of the inverse-gamma prior on the
#'   residual variance. The default \code{0, 0} is the improper prior
#'   \eqn{1/\sigma^2} used by \link{bppr}.
#' @param s2_fixed if not \code{NULL}, the residual variance is fixed at this
#'   value and not sampled.
#' @param s2_init residual variance before the first draw.
#' @param p_local probability that a change move is local: the direction is kept
#'   and the first knot moves by a uniform step of at most \code{local_width}
#'   times the width of its prior range, rejecting steps that leave the range.
#'   The default 0 redraws the knot in every change move.
#' @param local_width half-width of a local knot move, as a fraction of the
#'   knot's prior range.
#' @param p_feat probability that an iteration is a reversible-jump move that
#'   adds one input to a ridge function or drops one, keeping the ridge (see
#'   Details). The default 0 makes no such moves.
#' @param feat_sd standard deviation of the new input's direction component in
#'   an add-input move.
#'
#' @details The chain state (the ridge functions, the basis matrix and its
#'   cross-products, and the current coefficients and variances) is kept in an
#'   environment. Only \eqn{B'y}, \eqn{y'y} and the quantities derived from them
#'   depend on the response, so \code{$set_y()} costs \eqn{O(nK)} for \eqn{K}
#'   basis functions and does not rebuild the basis.
#'
#'   With \code{p_feat > 0} an iteration may add one input to a continuous ridge
#'   function or drop one. An add takes a ridge with \eqn{m} inputs, a new input
#'   uniformly among the unused ones and \eqn{u} from \eqn{N(0, }\code{feat_sd}\eqn{^2)}
#'   truncated to \eqn{(-1, 1)}; the new direction is
#'   \eqn{(\sqrt{1 - u^2}\alpha, u)}. A drop is its exact reverse. The first knot
#'   keeps its relative position in its prior range. The acceptance ratio has
#'   the input-subset prior, the sphere areas, the move counts, the proposal
#'   density of \eqn{u} and the Jacobian \eqn{(1 - u^2)^{(m-2)/2}}. Only
#'   continuous inputs take part (the move is skipped if any input is not
#'   continuous), and an add reaches \code{n_act_max} inputs only when
#'   \code{n_act_max} equals the number of usable inputs. With the defaults
#'   \code{p_local = p_feat = 0} the draws are identical to those without these
#'   moves.
#'
#'   The returned environment has these methods:
#'   \describe{
#'     \item{\code{set_y(y)}}{replace the response.}
#'     \item{\code{iterate(sample_params = TRUE)}}{one RJMCMC move (birth,
#'       death or change of a ridge function, or an add/drop-input move),
#'       followed, if
#'       \code{sample_params}, by Gibbs draws of the residual variance, the
#'       coefficients and their prior variance.}
#'     \item{\code{step(k = 1)}}{\code{k} calls of \code{iterate()}.}
#'     \item{\code{fitted()}}{the current mean function at the training inputs.}
#'     \item{\code{s2()}}{the current residual variance.}
#'     \item{\code{save()}}{append the current parameters to the stored draws.}
#'     \item{\code{n_saved()}}{number of stored draws.}
#'     \item{\code{accept_rate()}}{fraction of accepted RJMCMC proposals.}
#'     \item{\code{current()}}{the current state, as a list usable as
#'       \code{bppr_init}.}
#'     \item{\code{as_bppr(...)}}{the stored draws as a \code{"bppr"} object,
#'       usable with \link{predict.bppr}; \code{...} are extra fields.}
#'   }
#' @return An environment of class \code{"bppr_sampler"}.
#' @seealso \link{bppr}, \link{bppr_resume}.
#' @export
#' @examples
#' set.seed(1)
#' n <- 100
#' X <- matrix(runif(n * 2), n, 2)
#' s <- bppr_sampler(X, X[, 1]^2 + rnorm(n, sd = 0.1))
#' s$step(200)
#' for(it in 1:50){
#'   s$set_y(X[, 1]^2 + rnorm(n, sd = 0.1)) # a new response every iteration
#'   s$step(1)
#'   s$save()
#' }
#' fit <- s$as_bppr()
#' dim(predict(fit, X))
#'
bppr_sampler <- function(X, y, n_ridge_mean = 10, n_ridge_max = NULL, n_act_max = NULL, df_spline = 4,
                         prob_relu = 2/3, prior_coefs = "zs", shape_var_coefs = NULL, scale_var_coefs = NULL,
                         n_dat_min = NULL, scale_proj_dir_prop = NULL, adapt_act_feat = TRUE, w_n_act = NULL,
                         w_feat = NULL, intercept = TRUE, s2_shape = 0, s2_rate = 0, s2_fixed = NULL,
                         s2_init = 1, p_local = 0, local_width = 0.05, p_feat = 0, feat_sd = 0.1,
                         bppr_init = NULL){
  self <- environment()

  # Pre-processing
  X <- as.matrix(X)
  if(!is.numeric(X)){
    stop('X must be numeric. Categorical features should be coded as numeric.')
  }
  y <- as.numeric(y)
  n <- length(y)
  p <- ncol(X)
  if(nrow(X) != n){
    stop('nrow(X) must equal length(y)')
  }
  if(anyNA(X)  ||  anyNA(y)){
    stop('X and y must not contain missing values')
  }
  if(!is.logical(intercept)  ||  length(intercept) != 1  ||  is.na(intercept)){
    stop('intercept must be TRUE or FALSE')
  }
  if(s2_shape < 0  ||  s2_rate < 0){
    stop('s2_shape and s2_rate must be non-negative')
  }
  if(!is.null(s2_fixed)  &&  !(is.numeric(s2_fixed)  &&  length(s2_fixed) == 1  &&  s2_fixed > 0)){
    stop('s2_fixed must be NULL or a positive number')
  }
  jeffreys <- s2_shape == 0  &&  s2_rate == 0 # the improper 1/s2 prior of bppr()
  is_prob <- function(x) is.numeric(x)  &&  length(x) == 1  &&  !is.na(x)  &&  x >= 0  &&  x <= 1
  is_pos <- function(x) is.numeric(x)  &&  length(x) == 1  &&  !is.na(x)  &&  x > 0
  if(!is_prob(p_local)  ||  !is_prob(p_feat)){
    stop('p_local and p_feat must be probabilities')
  }
  if(!is_pos(local_width)  ||  !is_pos(feat_sd)){
    stop('local_width and feat_sd must be positive numbers')
  }

  if(is.null(w_feat)){
    w_feat <- rep(1, p)
  }else if(length(w_feat) != p){
    stop('w_feat must have length ncol(X)')
  }

  mn_X <- sd_X <- numeric(p)
  X_st <- X
  feat_type <- character(p)
  for(j in 1:p){
    n_unique <- length(unique(X[, j]))
    if(n_unique <= 2){
      mn_X[j] <- 0
      sd_X[j] <- 1
      if(n_unique == 1){
        feat_type[j] <- ''
        w_feat[j] <- 0
      }else{
        feat_type[j] <- 'cat'
      }
    }else{
      mn_X[j] <- mean(X[, j])
      sd_X[j] <- sd(X[, j])
      X_st[, j] <- (X[, j] - mn_X[j]) / sd_X[j]
      if(n_unique <= df_spline){
        feat_type[j] <- 'disc'
      }else{
        feat_type[j] <- 'cont'
      }
    }
  }

  # Features with zero weight (e.g. constant columns) can never be proposed
  feat_usable <- which(w_feat > 0)
  p_use <- length(feat_usable)
  if(p_use == 0){
    stop('no usable features in X. All features are constant or have zero weight in w_feat.')
  }

  if(is.null(n_act_max)){
    n_cat <- sum(feat_type[feat_usable] == 'cat')
    n_act_max <- min(3, p_use - n_cat) + min(3, ceiling(n_cat/2))
  }else if(n_act_max > p_use){
    warning(paste0('n_act_max cannot exceed the number of usable features. Setting n_act_max = ', p_use))
  }
  n_act_max <- min(n_act_max, p_use)

  if(is.null(w_n_act)){
    w_n_act <- rep(1, n_act_max)
  }else if(length(w_n_act) != n_act_max){
    stop('w_n_act must have length n_act_max')
  }

  if(is.null(scale_proj_dir_prop)){
    proj_dir_prop_prec <- 1000 # scale_proj_dir_prop = 0.002
  }else if(scale_proj_dir_prop > 1  ||  scale_proj_dir_prop <= 0){
    stop("scale_proj_dir_prop must be in (0, 1]")
  }else{
    proj_dir_prop_prec <- 1/scale_proj_dir_prop
    proj_dir_prop_prec <- (proj_dir_prop_prec - 1) + sqrt(proj_dir_prop_prec * (proj_dir_prop_prec - 1))
  }

  if(is.null(n_dat_min)){
    n_dat_min <- min(20, 0.1 * n)
  }
  if(n_dat_min <= df_spline){
    warning('n_dat_min too small. If n_dat_min was set by default, df_spline is large compared to the sample size. Setting n_dat_min = df_spline + 1')
    n_dat_min <- df_spline + 1
  }
  p_dat_max <- 1 - n_dat_min / n # Maximum proportion of inactive datapoints in each ridge function

  if(is.null(n_ridge_max)){
    n_ridge_max <- min(150, floor(n/df_spline) - 2)
  }
  if(n_ridge_max <= 0){
    stop('n_ridge_max <= 0. If n_ridge_max was set by default, df_spline is too large compared to the sample size.')
  }

  knot_quants <- seq(0, 1, length.out = df_spline + 1) # Quantiles for knot locations (except initial knot)

  if(prior_coefs == 'zs'){
    if(is.null(shape_var_coefs)){
      shape_var_coefs <- 0.5
    }
    if(is.null(scale_var_coefs)){
      scale_var_coefs <- n/2
    }
  }else if(prior_coefs == 'flat'){
    var_coefs <- NA
    c_var_coefs <- 1
  }else{
    stop("prior_coefs must be either 'zs' or 'flat'")
  }
  proj_dir_mn <- lapply(1:n_act_max, function(a) rep(1/sqrt(a), a)) # prior mean for proj_dir (arbitrary, since prior precision is zero)

  # Basis bookkeeping. Segment 1 is the intercept (empty without one).
  n_int <- as.integer(intercept)
  n_basis_ridge <- n_int # Number of basis functions in each segment
  ridge_type <- character()
  j_quant <- integer() # which ridge functions are quantitative?
  n_quant <- 0 # how many ridge functions are quantitative?
  basis_mat <- matrix(1, n, n_int) # Current basis matrix
  basis_idx <- list(seq_len(n_int)) # Current indices of segments of basis functions
  BtB <- matrix(nrow = n_ridge_max * df_spline + 1, ncol = n_ridge_max * df_spline + 1)
  Bty <- numeric(n_ridge_max * df_spline + 1)

  # Without an intercept each ridge's basis is centred at its training means
  centre <- function(B){
    if(intercept) return(list(B = B, mn = NULL))
    mn <- colMeans(B)
    list(B = sweep(B, 2, mn), mn = mn)
  }

  # Initialization
  basis_mn <- list() # column means of each ridge's basis (intercept = FALSE only)
  if(is.null(bppr_init)){
    if(prior_coefs == 'zs'){
      var_coefs <- scale_var_coefs / shape_var_coefs
      c_var_coefs <- var_coefs / (var_coefs + 1)
    }
    sd_resid <- if(is.null(s2_fixed)) sqrt(s2_init) else sqrt(s2_fixed)
    coefs <- if(intercept) mean(y) else numeric(0)
    n_ridge <- 0
    n_act <- numeric() # Number of active features for jth ridge function
    feat <- list() # Features being used in jth ridge function
    knots <- list() # Location of knots for nsplines
    proj_dir <- list() # Ridge directions
  }else{
    if(prior_coefs == 'zs'){
      var_coefs <- bppr_init$var_coefs
      c_var_coefs <- var_coefs / (var_coefs + 1)
    }
    sd_resid <- if(is.null(s2_fixed)) bppr_init$sd_resid else sqrt(s2_fixed)
    coefs <- bppr_init$coefs
    n_ridge <- bppr_init$n_ridge
    n_act <- bppr_init$n_act
    feat <- bppr_init$feat
    knots <- bppr_init$knots
    proj_dir <- bppr_init$proj_dir
    if(n_ridge > 0){
      basis_idx_start <- n_int + 1
      for(j in 1:n_ridge){
        if(any(feat_type[feat[[j]]] == 'cont')){
          ridge_type[j] <- 'cont'
          n_basis_ridge[j + 1] <- df_spline
          j_quant <- c(j_quant, j)
          proj <- X_st[, feat[[j]], drop = FALSE] %*% proj_dir[[j]]
          rb <- centre(get_mns_basis(proj, knots[[j]])) # Get basis function
          basis_idx[[j + 1]] <- basis_idx_start:(basis_idx_start + df_spline - 1)
          basis_idx_start <- basis_idx_start + df_spline
        }else{
          n_basis_ridge[j + 1] <- 1
          if(any(feat_type[feat[[j]]] == 'disc')){
            ridge_type[j] <- 'disc'
            j_quant <- c(j_quant, j)
            rb <- centre(X_st[, feat[[j]], drop = FALSE] %*% proj_dir[[j]])
          }else{
            ridge_type[j] <- 'cat'
            rb <- centre(get_cat_basis(X_st[, feat[[j]], drop = FALSE]))
          }
          basis_idx[[j + 1]] <- basis_idx_start
          basis_idx_start <- basis_idx_start + 1
        }
        basis_mat <- cbind(basis_mat, rb$B)
        if(!intercept) basis_mn[[j]] <- rb$mn
      }
      n_quant <- length(j_quant)
    }
    if(!is.null(bppr_init$w_n_act)) w_n_act <- bppr_init$w_n_act
    if(!is.null(bppr_init$w_feat)) w_feat <- bppr_init$w_feat
  }

  n_basis_total <- sum(n_basis_ridge)
  idx_K <- seq_len(n_basis_total)
  BtB[idx_K, idx_K] <- t(basis_mat) %*% basis_mat # inner product of basis_mat with itself
  Bty[idx_K] <- t(basis_mat) %*% y # inner product of basis_mat with y
  qf_info <- get_qf_info(BtB[idx_K, idx_K, drop = FALSE], Bty[idx_K], intercept)
  if(is.null(qf_info)){
    stop('the initial basis matrix is singular or badly conditioned')
  }

  ssy <- c(t(y) %*% y) # Keep track of overall sse
  sse <- get_sse(ssy, c_var_coefs, qf_info$qf)
  log_mh_bd <- if(n_ridge > 0) get_log_mh_bd(n_ridge, n_quant, n_ridge_max) else 0
  log_mh_act_feat <- 0
  n_prop <- 0
  n_acc <- 0

  # Kept draws
  keep <- list(n_ridge = numeric(), n_act = list(), feat = list(), proj_dir = list(), knots = list(),
               coefs = list(), sd_resid = numeric(), var_coefs = numeric(), basis_mn = list())

  # Log ratio of marginal likelihoods (coefficients integrated out) between
  # residual sums of squares sse_prop and sse. -Inf (reject) when an argument of the
  # logs is not positive (sse = 0, which only rounding can give), rather than an
  # infinite or NaN ratio.
  log_ml_ratio <- function(sse_prop, sse){
    if(!is.null(s2_fixed)){
      -(sse_prop - sse) / (2 * s2_fixed)
    }else if(jeffreys){
      if(!isTRUE(sse_prop > 0  &&  sse > 0)) return(-Inf)
      -n/2 * (log(sse_prop) - log(sse))
    }else{
      if(!isTRUE(s2_rate + sse_prop/2 > 0  &&  s2_rate + sse/2 > 0)) return(-Inf)
      -(n/2 + s2_shape) * (log(s2_rate + sse_prop/2) - log(s2_rate + sse/2))
    }
  }

  set_y <- function(y_new){
    y_new <- as.numeric(y_new)
    if(length(y_new) != n) stop('y must have length nrow(X)')
    if(anyNA(y_new)) stop('y must not contain missing values')
    y <<- y_new
    idx_K <- seq_len(n_basis_total)
    Bty[idx_K] <<- t(basis_mat) %*% y_new
    qf_info <<- update_qf_info(qf_info, Bty[idx_K])
    ssy <<- c(t(y_new) %*% y_new)
    sse <<- get_sse(ssy, c_var_coefs, qf_info$qf)
    invisible(self)
  }

  # Proposed basis for a quantitative ridge: projection, knots and basis. With
  # local_knot0 set, the first knot is a uniform step of at most local_width times
  # its prior range from local_knot0 (NULL if that leaves the range).
  propose_quant_basis <- function(feat_prop, proj_dir_prop, cont, local_knot0 = NULL){
    proj_prop <- X_st[, feat_prop, drop = FALSE] %*% proj_dir_prop # Get proposed projection
    if(cont){
      max_knot0 <- quantile(proj_prop, p_dat_max)
      rg_knot0 <- (max_knot0 - min(proj_prop)) / prob_relu
      if(is.null(local_knot0)){
        knot0_prop <- max_knot0 - rg_knot0 * runif(1)
      }else{
        knot0_prop <- local_knot0 + local_width * rg_knot0 * (2 * runif(1) - 1)
        if(knot0_prop > max_knot0  ||  knot0_prop < max_knot0 - rg_knot0) return(NULL)
      }
      knots_prop <- c(knot0_prop, quantile(proj_prop[proj_prop > knot0_prop], knot_quants)) # Get proposed knots
      ridge_basis_prop <- get_mns_basis(proj_prop, knots_prop) # Get proposed basis functions
    }else{
      knots_prop <- NA
      ridge_basis_prop <- proj_prop
    }
    list(knots = knots_prop, basis = ridge_basis_prop)
  }

  birth <- function(){
    n_ridge_prop <- n_ridge + 1
    n_act_prop <- sample(n_act_max, 1, prob = w_n_act) # Propose number of active features
    if(adapt_act_feat){
      log_mh_act_feat <<- -(log(n_act_max) + log(w_n_act[n_act_prop]/sum(w_n_act))) # Nott, Kuk, Duc for n_act
      if(n_act_prop == 1){
        feat_prop <- feat_usable[sample(p_use, 1)] # Uniform over usable features, so no adjustment is needed
      }else{
        feat_prop <- sample(p, n_act_prop, prob = w_feat) # Propose features to include
        log_mh_act_feat <<- log_mh_act_feat - (lchoose(p_use, n_act_prop) + log(dwallenius(w_feat, feat_prop))) # Nott, Kuk, Duc for feat
      }
    }else{
      feat_prop <- sample(p, n_act_prop, prob = w_feat) # Propose features to include
    }

    if(all(feat_type[feat_prop] == 'cat')){ # Are all of the proposed features categorical?
      ridge_type_prop <- 'cat'
      n_quant_prop <- n_quant
      proj_dir_prop <- knots_prop <- NA
      ridge_basis_prop <- get_cat_basis(X_st[, feat_prop, drop = FALSE])
      n_basis_prop <- 1
    }else{
      n_quant_prop <- n_quant + 1
      if(n_act_prop == 1){
        proj_dir_prop <- matrix(sample(c(-1, 1), 1))
      }else{
        proj_dir_prop <- rps(proj_dir_mn[[n_act_prop]], 0) # Propose direction
      }
      cont <- any(feat_type[feat_prop] == 'cont') # Are any proposed features continuous?
      qb <- propose_quant_basis(feat_prop, proj_dir_prop, cont)
      knots_prop <- qb$knots
      ridge_basis_prop <- qb$basis
      if(cont){
        ridge_type_prop <- 'cont'
        n_basis_prop <- df_spline
      }else{ # The proposed features are a mix of categorical and discrete quantitative
        ridge_type_prop <- 'disc'
        n_basis_prop <- 1
      }
    }
    rb <- centre(ridge_basis_prop)
    ridge_basis_prop <- rb$B

    PtP <- t(ridge_basis_prop) %*% ridge_basis_prop # inner product of proposed new basis functions
    BtP <- t(basis_mat) %*% ridge_basis_prop
    Pty <- t(ridge_basis_prop) %*% y

    j_birth <- n_ridge + 1
    idx_K <- seq_len(n_basis_total)
    basis_idx_prop <- (n_basis_total + 1):(n_basis_total + n_basis_prop)
    BtB[idx_K, basis_idx_prop] <<- BtP
    BtB[basis_idx_prop, idx_K] <<- t(BtP)
    BtB[basis_idx_prop, basis_idx_prop] <<- PtP
    Bty[basis_idx_prop] <<- Pty

    idx_new <- seq_len(n_basis_total + n_basis_prop)
    qf_info_prop <- get_qf_info(BtB[idx_new, idx_new, drop = FALSE], Bty[idx_new], intercept)
    log_mh_bd_prop <- get_log_mh_bd(n_ridge_prop, n_quant_prop, n_ridge_max)

    if(!is.null(qf_info_prop)){
      if(qf_info_prop$qf < ssy){
        sse_prop <- get_sse(ssy, c_var_coefs, qf_info_prop$qf)

        # Compute the acceptance probability
        log_mh <- log_mh_bd - log_mh_bd_prop + log_mh_act_feat + # Adjustment for probability of birth proposal
          log_ml_ratio(sse_prop, sse) + # Part of the marginal likelihood
          log(n_ridge_mean/(n_ridge + 1)) # Prior and proposal distribution
        if(prior_coefs == 'zs'){
          log_mh <- log_mh - n_basis_prop/2 * log(var_coefs + 1) # The rest of the marginal likelihood for Zellner-Siow prior
        }else{
          log_mh <- log_mh + log(10e-6) # The rest of the marginal likelihood for flat prior
        }

        if(log(runif(1)) < log_mh){ # Accept the proposal
          n_ridge <<- j_birth
          n_act[j_birth] <<- n_act_prop
          feat[[j_birth]] <<- feat_prop
          knots[[j_birth]] <<- knots_prop
          proj_dir[[j_birth]] <<- proj_dir_prop
          if(!intercept) basis_mn[[j_birth]] <<- rb$mn

          if(ridge_type_prop != 'cat'){
            j_quant <<- c(j_quant, j_birth)
            n_quant <<- n_quant_prop
          }
          ridge_type[j_birth] <<- ridge_type_prop

          basis_idx[[j_birth + 1]] <<- basis_idx_prop
          n_basis_ridge[j_birth + 1] <<- n_basis_prop
          n_basis_total <<- n_basis_total + n_basis_prop
          basis_mat <<- cbind(basis_mat, ridge_basis_prop)

          # Update weights
          if(adapt_act_feat){
            w_n_act[n_act_prop] <<- w_n_act[n_act_prop] + 1
            w_feat[feat_prop] <<- w_feat[feat_prop] + 1
          }

          qf_info <<- qf_info_prop
          sse <<- sse_prop
          log_mh_bd <<- log_mh_bd_prop
          return(TRUE)
        }
      }
    }
    FALSE
  }

  death <- function(){
    j_death <- sample(n_ridge, 1) # Choose random index to delete

    n_act_prop <- n_act[j_death]
    feat_prop <- feat[[j_death]]
    if(adapt_act_feat){
      log_mh_act_feat <<- log(n_act_max) + log((w_n_act[n_act_prop] - 1)/(sum(w_n_act) - 1))
      w_feat_prop <- w_feat
      w_feat_prop[feat_prop] <- w_feat_prop[feat_prop] - 1
      if(n_act_prop > 1){
        log_mh_act_feat <<- log_mh_act_feat + lchoose(p_use, n_act_prop) + log(dwallenius(w_feat_prop, feat_prop)) # Nott, Kuk, and Duc
      }
    }

    basis_idx_vec_prop <- unlist(basis_idx)[-basis_idx[[j_death + 1]]]
    qf_info_prop <- get_qf_info(BtB[basis_idx_vec_prop, basis_idx_vec_prop, drop = FALSE], Bty[basis_idx_vec_prop], intercept)

    n_ridge_prop <- n_ridge - 1
    if(ridge_type[j_death] == 'cat'){
      n_quant_prop <- n_quant
    }else{
      n_quant_prop <- n_quant - 1
    }

    log_mh_bd_prop <- get_log_mh_bd(n_ridge_prop, n_quant_prop, n_ridge_max)

    if(!is.null(qf_info_prop)){
      if(qf_info_prop$qf < ssy){
        sse_prop <- get_sse(ssy, c_var_coefs, qf_info_prop$qf)
        n_basis_prop <- n_basis_ridge[j_death + 1]

        # Compute acceptance probability
        log_mh <- log_mh_bd - log_mh_bd_prop + log_mh_act_feat + # Adjustment for probability of death proposal
          log_ml_ratio(sse_prop, sse) + # Part of the marginal likelihood
          log(n_ridge/n_ridge_mean) # Prior and proposal distribution
        if(prior_coefs == 'zs'){
          log_mh <- log_mh + n_basis_prop/2 * log(var_coefs + 1) # The rest of the marginal likelihood for Zellner-Siow prior
        }else{
          log_mh <- log_mh - log(10e-6) # The rest of the marginal likelihood for flat prior
        }

        if(log(runif(1)) < log_mh){ # Accept the proposal
          if(ridge_type[j_death] != 'cat'){
            n_quant <<- n_quant - 1
            j_quant <<- j_quant[j_quant != j_death]
          }
          j_quant[j_quant > j_death] <<- j_quant[j_quant > j_death] - 1
          ridge_type <<- ridge_type[-j_death]

          idx_left <- seq_len(n_basis_total - n_basis_prop)
          basis_mat <<- basis_mat[, -basis_idx[[j_death + 1]], drop = FALSE]
          BtB[idx_left, idx_left] <<- BtB[basis_idx_vec_prop, basis_idx_vec_prop, drop = FALSE]
          Bty[idx_left] <<- Bty[basis_idx_vec_prop]
          if(j_death < n_ridge){
            for(j in (j_death + 1):n_ridge){
              basis_idx[[j + 1]] <<- basis_idx[[j + 1]] - n_basis_ridge[j_death + 1]
            }
          }
          basis_idx <<- basis_idx[-(j_death + 1)]

          n_basis_ridge <<- n_basis_ridge[-(j_death + 1)]
          n_basis_total <<- n_basis_total - n_basis_prop
          n_ridge <<- n_ridge - 1
          n_act <<- n_act[-j_death]
          feat <<- feat[-j_death]
          knots <<- knots[-j_death]
          proj_dir <<- proj_dir[-j_death]
          if(!intercept) basis_mn <<- basis_mn[-j_death]

          # Update weights
          if(adapt_act_feat){
            w_feat <<- w_feat_prop
            w_n_act[n_act_prop] <<- w_n_act[n_act_prop] - 1
          }

          qf_info <<- qf_info_prop
          sse <<- sse_prop
          log_mh_bd <<- log_mh_bd_prop
          return(TRUE)
        }
      }
    }
    FALSE
  }

  # local = TRUE keeps the direction and moves the first knot by a uniform step of
  # at most local_width times the width of its prior range, rejecting steps that
  # leave the range. The step is symmetric and the knot's prior is uniform on that
  # range, so the acceptance ratio is the likelihood ratio, as for the ordinary
  # change move.
  change <- function(local = FALSE){
    if(n_quant == 1){
      j_change <- j_quant
    }else{
      j_change <- sample(j_quant, 1) # Which ridge function should we change?
    }

    if(local){
      if(ridge_type[j_change] != 'cont') return(FALSE) # nothing to move
      proj_dir_prop <- proj_dir[[j_change]]
      qb <- propose_quant_basis(feat[[j_change]], proj_dir_prop, TRUE, knots[[j_change]][1])
      if(is.null(qb)) return(FALSE)
    }else{
      if(n_act[j_change] == 1){
        proj_dir_prop <- matrix(sample(c(-1, 1), 1))
      }else{
        proj_dir_prop <- rps(proj_dir[[j_change]], proj_dir_prop_prec) # Get proposed direction
      }
      qb <- propose_quant_basis(feat[[j_change]], proj_dir_prop, ridge_type[j_change] == 'cont')
    }
    knots_prop <- qb$knots
    rb <- centre(qb$basis)
    ridge_basis_prop <- rb$B

    PtP <- t(ridge_basis_prop) %*% ridge_basis_prop # inner product of proposed new basis functions
    BtP <- t(basis_mat) %*% ridge_basis_prop
    Pty <- t(ridge_basis_prop) %*% y

    idx_K <- seq_len(n_basis_total)
    idx_j <- basis_idx[[j_change + 1]]
    BtB_prop <- BtB[idx_K, idx_K, drop = FALSE]
    BtB_prop[idx_j, ] <- t(BtP)
    BtB_prop[, idx_j] <- BtP
    BtB_prop[idx_j, idx_j] <- PtP

    Bty_prop <- Bty[idx_K]
    Bty_prop[idx_j] <- Pty

    qf_info_prop <- get_qf_info(BtB_prop, Bty_prop, intercept)

    if(!is.null(qf_info_prop)){
      if(qf_info_prop$qf < ssy){
        sse_prop <- get_sse(ssy, c_var_coefs, qf_info_prop$qf)

        # Compute the acceptance probability
        log_mh <- log_ml_ratio(sse_prop, sse) # Marginal Likelihood

        if(log(runif(1)) < log_mh){ # Accept the proposal
          knots[[j_change]] <<- knots_prop
          proj_dir[[j_change]] <<- proj_dir_prop
          if(!intercept) basis_mn[[j_change]] <<- rb$mn

          BtB[idx_K, idx_K] <<- BtB_prop
          Bty[idx_K] <<- Bty_prop
          basis_mat[, idx_j] <<- ridge_basis_prop

          qf_info <<- qf_info_prop
          sse <<- sse_prop
          return(TRUE)
        }
      }
    }
    FALSE
  }

  # Reversible-jump move that adds one input to a ridge function or drops one,
  # keeping the ridge (p_feat > 0).
  #
  # Add (m -> m+1 active inputs): pick a ridge uniformly among those that may grow
  # (E_add of them) and a new input uniformly among the p - m unused ones; draw u
  # from N(0, feat_sd^2) truncated to (-1, 1); the new direction is
  # (sqrt(1 - u^2) alpha, u). Drop (the reverse): pick a ridge uniformly among those
  # with m+1 >= 2 inputs (E_drop of them) and one of its inputs uniformly; u is that
  # input's component and the rest is renormalised. The first knot keeps its
  # relative position in its prior range, knot0 = max_knot0 - v rg, a map whose
  # Jacobian cancels the change in the knot's uniform prior density; the later
  # knots are quantiles of the projection, as always. The number of spline
  # columns, and so the Zellner-Siow factor, is unchanged.
  #
  # With BayesPPR's prior (number of inputs uniform on 1..n_act_max, inputs a
  # uniform subset, direction uniform on the sphere) the log acceptance ratio of an
  # add is
  #   dll + log C(p,m) - log C(p,m+1) + log|S^(m-1)| - log|S^m|
  #       + log E_add(x) - log E_drop(x') + log(p - m) - log(m + 1)
  #       - log q(u) + (m - 2)/2 log(1 - u^2)
  # (the last term is the Jacobian of (alpha, u) -> alpha' on spheres), and that of
  # a drop is minus the same expression for the reverse add. Only continuous ridges
  # and inputs take part, and m + 1 may reach n_act_max only when n_act_max = p:
  # the birth move treats the inputs of a ridge with n_act_max < p inputs as drawn
  # from its adaptive proposal, not uniformly, so that prior is not the one above.
  log_sphere <- function(k) log(2) + (k + 1)/2 * log(pi) - lgamma((k + 1)/2) # log |S^k|, |S^0| = 2
  log_trunc_normal <- function(u, s){
    dnorm(u, 0, s, log = TRUE) - log(pnorm(1/s) - pnorm(-1/s))
  }
  feat_move <- function(add){
    if(any(feat_type != 'cont')) return(FALSE)
    cap <- if(n_act_max < p_use) n_act_max - 1 else n_act_max
    q <- j_quant[ridge_type[j_quant] == 'cont']
    grow <- q[n_act[q] < cap]
    shrink <- q[n_act[q] >= 2  &  n_act[q] <= cap]
    pick <- function(v) v[sample.int(length(v), 1)]
    if(add){
      if(length(grow) == 0) return(FALSE)
      k <- pick(grow)
      m <- n_act[k]
      f0 <- feat[[k]]
      a0 <- as.numeric(proj_dir[[k]])
      j <- pick(setdiff(feat_usable, f0))
      repeat{
        u <- feat_sd * rnorm(1)
        if(abs(u) < 1) break
      }
      f1 <- c(f0, j)
      a1 <- c(sqrt(1 - u^2) * a0, u)
      e_add <- length(grow)
      e_drop <- length(shrink) + !(k %in% shrink) # ridges that may shrink after the move
    }else{
      if(length(shrink) == 0) return(FALSE)
      k <- pick(shrink)
      m <- n_act[k] - 1 # inputs after the drop
      f1 <- feat[[k]]
      a1 <- as.numeric(proj_dir[[k]])
      i <- sample.int(m + 1, 1)
      j <- f1[i]
      u <- a1[i]
      if(abs(u) >= 1) return(FALSE)
      f0 <- f1[-i]
      a0 <- a1[-i] / sqrt(1 - u^2)
      if(m == 1) a0 <- sign(a0) # exact +-1 on S^0
      e_drop <- length(shrink)
      e_add <- length(grow) + !(k %in% grow) # ridges that may grow after the move (k always may)
    }
    # log acceptance of the add x(f0, a0) -> x'(f1, a1), less the likelihood ratio
    lx <- lchoose(p_use, m) - lchoose(p_use, m + 1) + log_sphere(m - 1) - log_sphere(m) +
      log(e_add) - log(e_drop) + log(p_use - m) - log(m + 1) -
      log_trunc_normal(u, feat_sd) + (m - 2)/2 * log(1 - u^2)
    if(add){
      f_old <- f0; a_old <- a0; f_new <- f1; a_new <- a1; log_extra <- lx
    }else{
      f_old <- f1; a_old <- a1; f_new <- f0; a_new <- a0; log_extra <- -lx
    }
    m_new <- length(f_new)
    if(m_new == 1) a_new <- matrix(a_new)

    # first knot at the same relative position in its prior range
    proj_old <- X_st[, f_old, drop = FALSE] %*% a_old
    mk0 <- quantile(proj_old, p_dat_max)
    v <- (mk0 - knots[[k]][1]) / ((mk0 - min(proj_old)) / prob_relu)
    proj_new <- X_st[, f_new, drop = FALSE] %*% a_new
    mk1 <- quantile(proj_new, p_dat_max)
    knot0_prop <- mk1 - v * (mk1 - min(proj_new)) / prob_relu
    knots_prop <- c(knot0_prop, quantile(proj_new[proj_new > knot0_prop], knot_quants))
    if(anyDuplicated(knots_prop)) return(FALSE)
    rb <- centre(get_mns_basis(proj_new, knots_prop))
    ridge_basis_prop <- rb$B

    idx_K <- seq_len(n_basis_total)
    idx_j <- basis_idx[[k + 1]]
    BtP <- t(basis_mat) %*% ridge_basis_prop
    BtB_prop <- BtB[idx_K, idx_K, drop = FALSE]
    BtB_prop[idx_j, ] <- t(BtP)
    BtB_prop[, idx_j] <- BtP
    BtB_prop[idx_j, idx_j] <- t(ridge_basis_prop) %*% ridge_basis_prop
    Bty_prop <- Bty[idx_K]
    Bty_prop[idx_j] <- t(ridge_basis_prop) %*% y

    qf_info_prop <- get_qf_info(BtB_prop, Bty_prop, intercept)
    if(is.null(qf_info_prop)  ||  qf_info_prop$qf >= ssy) return(FALSE)
    sse_prop <- get_sse(ssy, c_var_coefs, qf_info_prop$qf)
    log_mh <- log_ml_ratio(sse_prop, sse) + log_extra
    if(log(runif(1)) >= log_mh) return(FALSE)

    # Accept the proposal
    if(adapt_act_feat){ # the weights count the inputs of the current ridges
      w_n_act[n_act[k]] <<- w_n_act[n_act[k]] - 1
      w_n_act[m_new] <<- w_n_act[m_new] + 1
      w_feat[j] <<- w_feat[j] + (2 * add - 1)
    }
    n_act[k] <<- m_new
    feat[[k]] <<- f_new
    proj_dir[[k]] <<- a_new
    knots[[k]] <<- knots_prop
    if(!intercept) basis_mn[[k]] <<- rb$mn
    BtB[idx_K, idx_K] <<- BtB_prop
    Bty[idx_K] <<- Bty_prop
    basis_mat[, idx_j] <<- ridge_basis_prop
    qf_info <<- qf_info_prop
    sse <<- sse_prop
    TRUE
  }

  # Gibbs draws of the residual variance, coefficients and their prior variance
  sample_params <- function(){
    if(is.null(qf_info$inv_chol)){
      qf_info <<- append_qf_inv_chol(qf_info, dim = n_basis_total)
    }

    # The draw is skipped, keeping s2, when the inverse-gamma rate is not positive
    # (sse = 0: y is fitted exactly, or is zero)
    if(is.null(s2_fixed)  &&  is.finite(s2_rate + sse/2)  &&  s2_rate + sse/2 > 0){
      sd_resid <<- sqrt(1/rgamma(1, s2_shape + n/2, s2_rate + sse/2))
    }

    # Draw coefs
    if(n_basis_total > 0){
      coefs <<- c_var_coefs * qf_info$ls_est +
        sqrt(c_var_coefs) * sd_resid * qf_info$inv_chol %*% rnorm(n_basis_total) # Draw coefs
      temp <- qf_info$chol %*% coefs
      qf2 <- c(t(temp) %*% temp)
    }else{
      coefs <<- numeric(0)
      qf2 <- 0
    }

    if(prior_coefs == 'zs'){
      var_coefs <<- 1/rgamma(1,
                             shape_var_coefs + n_basis_total/2,
                             scale_var_coefs + qf2/(2*sd_resid^2))
      c_var_coefs <<- var_coefs / (var_coefs + 1)
      sse <<- get_sse(ssy, c_var_coefs, qf_info$qf)
    }
  }

  iterate <- function(sample_params = TRUE){
    if(p_feat > 0  &&  runif(1) < p_feat){
      acc <- feat_move(runif(1) < 0.5) # add or drop one input of a ridge
    }else{
      move_type <- get_move_type(n_ridge, n_quant, n_ridge_max)
      acc <- switch(move_type, birth = birth(), death = death(),
                    change(p_local > 0  &&  runif(1) < p_local))
    }
    n_prop <<- n_prop + 1
    n_acc <<- n_acc + acc
    if(sample_params) self$sample_params()
    invisible(self)
  }

  step <- function(k = 1L, sample_params = TRUE){
    for(i in seq_len(k)) iterate(sample_params)
    invisible(self)
  }

  fitted <- function(){
    if(n_basis_total == 0) return(numeric(n))
    as.vector(basis_mat %*% coefs)
  }

  s2 <- function() if(is.null(s2_fixed)) sd_resid^2 else s2_fixed

  accept_rate <- function() n_acc / max(n_prop, 1)

  current <- function(){
    list(n_ridge = n_ridge, n_act = n_act, feat = feat, proj_dir = proj_dir, knots = knots,
         coefs = coefs, sd_resid = sd_resid, var_coefs = if(prior_coefs == 'zs') var_coefs,
         w_n_act = w_n_act, w_feat = w_feat)
  }

  save <- function(){
    k <- length(keep$n_ridge) + 1
    keep$n_ridge[k] <<- n_ridge
    keep$n_act[[k]] <<- n_act
    keep$feat[[k]] <<- feat
    keep$proj_dir[[k]] <<- proj_dir
    keep$knots[[k]] <<- knots
    keep$coefs[[k]] <<- coefs
    keep$sd_resid[k] <<- sd_resid
    if(prior_coefs == 'zs') keep$var_coefs[k] <<- var_coefs
    if(!intercept) keep$basis_mn[[k]] <<- basis_mn
    invisible(self)
  }

  n_saved <- function() length(keep$n_ridge)

  clear_saved <- function(){
    keep <<- lapply(keep, function(x) x[0])
    invisible(self)
  }

  as_bppr <- function(...){
    out <- list(n_keep = as.numeric(length(keep$n_ridge)), n_ridge = keep$n_ridge,
                n_act = keep$n_act, feat = keep$feat,
                proj_dir = keep$proj_dir, knots = keep$knots,
                coefs = keep$coefs, sd_resid = keep$sd_resid,
                var_coefs = if(prior_coefs == 'zs') keep$var_coefs else NA,
                mn_X = mn_X, sd_X = sd_X, X = X, y = y,
                n_ridge_mean = n_ridge_mean, n_ridge_max = n_ridge_max,
                n_act_max = n_act_max, df_spline = df_spline, prob_relu = prob_relu,
                prior_coefs = prior_coefs, shape_var_coefs = shape_var_coefs,
                scale_var_coefs = scale_var_coefs, n_dat_min = n_dat_min,
                scale_proj_dir_prop = scale_proj_dir_prop,
                adapt_act_feat = adapt_act_feat, w_n_act = w_n_act,
                w_feat = w_feat)
    out <- c(out, list(...))
    # Fields of the extended model, only when they differ from bppr()'s defaults
    if(!intercept){
      out$intercept <- FALSE
      out$basis_mn <- keep$basis_mn
    }
    if(!jeffreys){
      out$s2_shape <- s2_shape
      out$s2_rate <- s2_rate
    }
    if(!is.null(s2_fixed)) out$s2_fixed <- s2_fixed
    structure(out, class = 'bppr')
  }

  class(self) <- 'bppr_sampler'
  self
}

#' @export
print.bppr_sampler <- function(x, ...){
  cat(sprintf('BayesPPR sampler: n = %d, p = %d, %d ridge functions, %d stored draws, acceptance %.3f\n',
              x$n, x$p, as.integer(x$n_ridge), x$n_saved(), x$accept_rate()))
  invisible(x)
}
