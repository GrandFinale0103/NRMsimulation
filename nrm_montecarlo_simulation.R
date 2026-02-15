# Monte Carlo simulation for 1D Nominal Response Model (NRM)
# Estimation is done with mirt::mirt(..., itemtype = 'nominal')

# -------------------------------
# Helpers for input construction
# -------------------------------

.replicate_to_length <- function(x, len, name) {
  if (length(x) == 1L) return(rep(x, len))
  if (length(x) != len) stop(sprintf("'%s' must have length 1 or %d.", name, len), call. = FALSE)
  x
}

.make_matrix_param <- function(x, nrow, ncol, name) {
  if (is.matrix(x)) {
    if (!all(dim(x) == c(nrow, ncol))) {
      stop(sprintf("'%s' matrix must be %d x %d.", name, nrow, ncol), call. = FALSE)
    }
    return(x)
  }

  if (is.vector(x) && length(x) == 1L) {
    return(matrix(x, nrow = nrow, ncol = ncol))
  }

  if (is.vector(x) && length(x) == ncol) {
    return(matrix(rep(x, each = nrow), nrow = nrow, ncol = ncol, byrow = FALSE))
  }

  if (is.vector(x) && length(x) == nrow * ncol) {
    return(matrix(x, nrow = nrow, ncol = ncol, byrow = TRUE))
  }

  stop(sprintf(
    "'%s' must be: scalar, length-%d vector, %d x %d matrix, or length %d vector.",
    name, ncol, nrow, ncol, nrow * ncol
  ), call. = FALSE)
}

.generate_theta <- function(n_persons, ability_dist) {
  dist_name <- tolower(ability_dist$name)
  p <- ability_dist$params

  switch(
    dist_name,
    norm = rnorm(n_persons, mean = p$mean %||% 0, sd = p$sd %||% 1),
    normal = rnorm(n_persons, mean = p$mean %||% 0, sd = p$sd %||% 1),
    lnorm = rlnorm(n_persons, meanlog = p$meanlog %||% 0, sdlog = p$sdlog %||% 1),
    unif = runif(n_persons, min = p$min %||% -3, max = p$max %||% 3),
    uniform = runif(n_persons, min = p$min %||% -3, max = p$max %||% 3),
    t = rt(n_persons, df = p$df %||% 5),
    stop("Unsupported ability_dist$name. Use one of: norm, lnorm, unif, t", call. = FALSE)
  )
}

`%||%` <- function(x, y) if (is.null(x)) y else x

.build_item_parameters <- function(n_items, n_categories, a, k, b) {
  if (n_categories < 2L) stop("n_categories must be >= 2.", call. = FALSE)

  a_vec <- .replicate_to_length(a, n_items, "a")
  k_mat <- .make_matrix_param(k, n_items, n_categories, "k")
  b_mat <- .make_matrix_param(b, n_items, n_categories, "b")

  # NRM linear predictor (per item j, category c):
  # eta_jc(theta) = alpha_jc * theta + c_jc
  # with alpha_jc = a_j * k_jc, c_jc = -a_j * k_jc * b_jc
  alpha_mat <- k_mat * a_vec
  c_mat <- -alpha_mat * b_mat

  # Center for identifiability (sum-to-zero within each item)
  alpha_centered <- t(apply(alpha_mat, 1L, function(v) v - mean(v)))
  c_centered <- t(apply(c_mat, 1L, function(v) v - mean(v)))

  list(
    a = a_vec,
    k = k_mat,
    b = b_mat,
    alpha = alpha_centered,
    c = c_centered
  )
}

.simulate_response_matrix <- function(theta, item_pars) {
  n_persons <- length(theta)
  n_items <- nrow(item_pars$alpha)
  n_categories <- ncol(item_pars$alpha)

  resp <- matrix(NA_integer_, nrow = n_persons, ncol = n_items)

  for (j in seq_len(n_items)) {
    eta <- outer(theta, item_pars$alpha[j, ], FUN = "*") +
      matrix(item_pars$c[j, ], nrow = n_persons, ncol = n_categories, byrow = TRUE)

    # softmax with numerical stabilization
    eta <- eta - apply(eta, 1L, max)
    p <- exp(eta)
    p <- p / rowSums(p)

    resp[, j] <- apply(p, 1L, function(prob) sample.int(n_categories, size = 1L, prob = prob))
  }

  colnames(resp) <- paste0("Item", seq_len(n_items))
  as.data.frame(resp)
}

.extract_item_estimates <- function(model) {
  mv <- mirt::mod2values(model)
  item_rows <- mv[mv$itemtype != 'GROUP' & mv$name != 'MEAN_1' & mv$name != 'COV_11', ]

  # Return tidy table; parameter names differ across item types/constraints,
  # so we keep all item-level free/fixed parameter names and values.
  item_rows[, c("item", "name", "value", "est")]
}

# -----------------------------------
# Main simulation function (user API)
# -----------------------------------

run_nrm_monte_carlo <- function(
  n_persons = NULL,
  sample_size = NULL,
  n_items,
  n_categories,
  n_rep,
  a,
  k,
  b,
  ability_dist = list(name = "norm", params = list(mean = 0, sd = 1)),
  mirt_method = "EM",
  mirt_dentype = "Gaussian",
  mirt_technical = list(),
  mirt_verbose = FALSE,
  return_models = FALSE,
  seed = NULL
) {
  if (!is.null(seed)) set.seed(seed)

  # Allow both terms (sample_size / n_persons)
  if (is.null(n_persons) && is.null(sample_size)) {
    stop("Provide either n_persons or sample_size.", call. = FALSE)
  }
  if (!is.null(n_persons) && !is.null(sample_size) && n_persons != sample_size) {
    stop("n_persons and sample_size were both provided but differ.", call. = FALSE)
  }
  n_persons <- n_persons %||% sample_size

  if (!requireNamespace("mirt", quietly = TRUE)) {
    stop("Package 'mirt' is required. Install with install.packages('mirt').", call. = FALSE)
  }

  true_item_pars <- .build_item_parameters(
    n_items = n_items,
    n_categories = n_categories,
    a = a,
    k = k,
    b = b
  )

  rep_summaries <- vector("list", n_rep)
  est_tables <- vector("list", n_rep)
  models <- if (return_models) vector("list", n_rep) else NULL

  for (r in seq_len(n_rep)) {
    theta <- .generate_theta(n_persons, ability_dist)
    dat <- .simulate_response_matrix(theta, true_item_pars)

    fit <- mirt::mirt(
      data = dat,
      model = 1,
      itemtype = "nominal",
      method = mirt_method,
      dentype = mirt_dentype,
      technical = mirt_technical,
      verbose = mirt_verbose
    )

    fs <- mirt::fscores(fit, method = "EAP")
    theta_hat <- as.numeric(fs[, 1])

    est_tbl <- .extract_item_estimates(fit)
    est_tbl$rep <- r
    est_tables[[r]] <- est_tbl

    rep_summaries[[r]] <- data.frame(
      rep = r,
      theta_cor = suppressWarnings(cor(theta, theta_hat)),
      theta_rmse = sqrt(mean((theta - theta_hat)^2))
    )

    if (return_models) models[[r]] <- fit
  }

  summary_df <- do.call(rbind, rep_summaries)
  est_df <- do.call(rbind, est_tables)

  list(
    settings = list(
      n_persons = n_persons,
      n_items = n_items,
      n_categories = n_categories,
      n_rep = n_rep,
      ability_dist = ability_dist,
      mirt = list(
        method = mirt_method,
        dentype = mirt_dentype,
        technical = mirt_technical
      )
    ),
    true_parameters = true_item_pars,
    replication_summary = summary_df,
    overall_summary = data.frame(
      mean_theta_cor = mean(summary_df$theta_cor, na.rm = TRUE),
      sd_theta_cor = sd(summary_df$theta_cor, na.rm = TRUE),
      mean_theta_rmse = mean(summary_df$theta_rmse, na.rm = TRUE),
      sd_theta_rmse = sd(summary_df$theta_rmse, na.rm = TRUE)
    ),
    item_estimates = est_df,
    models = models
  )
}

# --------------------
# Example usage
# --------------------
# result <- run_nrm_monte_carlo(
#   n_persons = 500,
#   n_items = 20,
#   n_categories = 4,
#   n_rep = 50,
#   a = runif(20, 0.8, 1.8),
#   k = c(-1.5, -0.5, 0.5, 1.5),
#   b = matrix(rnorm(20 * 4, 0, 1), nrow = 20, ncol = 4),
#   ability_dist = list(name = "norm", params = list(mean = 0, sd = 1)),
#   mirt_method = "MHRM",
#   mirt_dentype = "Gaussian",
#   mirt_technical = list(NCYCLES = 500),
#   seed = 2026
# )
#
# result$overall_summary
# head(result$replication_summary)
# head(result$item_estimates)
