#' Construct a patch partition for Patchwork Kriging
#'
#' Creates a partition and a graph of candidate Voronoi-neighbor patches. The
#' default uses PAM medoids. For large data sets PAM is run on a random sample,
#' then all observations are assigned to their nearest sampled medoid. The
#' returned structure is intended to be used directly by \code{patchworkgp()}.
#'
#' @param X Numeric matrix or data frame of predictors.
#' @param k Number of patches. Defaults to roughly sqrt(n), capped by n.
#' @param method Partitioning method: \code{"pam"} (default), recursive
#'   \code{"axis"} median splits, recursive \code{"pca"} median splits, or
#'   \code{"custom"}.
#' @param assignment For \code{method="custom"}, either a length-n vector of
#'   patch labels or a function mapping a predictor matrix to labels. A vector
#'   is also accepted with any method to provide explicit training assignments.
#' @param adjacency Optional symmetric logical or numeric K by K patch
#'   adjacency matrix, where K is the number of distinct assignment labels.
#'   Matrix dimnames may be the assignment labels; otherwise rows and columns
#'   must follow their first-appearance order in \code{assignment}.
#' @param stitches Optional two-column matrix of observation row indices. Each
#'   row specifies a pair of observations whose latent values are constrained
#'   to agree. If omitted, one data-supported stitch is selected for each
#'   neighboring patch pair.
#' @param pam_sample Maximum number of rows used to find PAM medoids. Set to
#'   \code{Inf} to run PAM on all rows.
#' @param transform Coordinates used to find PAM medoids and nearest-medoid
#'   assignments: \code{"none"}, \code{"scale"}, or \code{"pca"}. Kernel
#'   calculations always use the original predictor coordinates.
#' @param n_stitches Number of automatically selected stitch pairs per adjacent
#'   patch pair.
#' @param seed Optional seed used only for PAM subsampling.
#' @param ... Additional arguments passed to \code{cluster::pam}.
#'
#' @return An object of class \code{pwpartition} containing assignments,
#'   medoids, adjacency edges, and stitch pairs.
#' @details For PAM partitions, adjacency is inferred from observed rows whose
#'   two nearest medoids differ; this is a data-supported approximation to
#'   geometric Voronoi adjacency and can miss an edge in sparsely sampled
#'   regions. For custom labels, edges are inferred from nearest cross-label
#'   observations unless stitch pairs are supplied explicitly.
#' @export
patchworkpartition <- function(X, k = NULL,
                               method = c("pam", "axis", "pca", "custom"),
                               assignment = NULL, adjacency = NULL, stitches = NULL,
                               pam_sample = 5000, transform = c("none", "scale", "pca"),
                               n_stitches = 1, seed = NULL, ...) {
  X <- .pw_matrix(X, "X")
  n <- nrow(X)
  if (n < 2L) stop("X must contain at least two rows.")
  method <- match.arg(method)
  transform <- match.arg(transform)
  if (is.null(k)) k <- max(1L, min(n, round(sqrt(n))))
  if (length(k) != 1L || !is.finite(k) || k < 1) stop("k must be a positive integer.")
  k <- min(n, as.integer(k))
  if (length(n_stitches) != 1L || n_stitches < 1) stop("n_stitches must be positive.")
  n_stitches <- as.integer(n_stitches)

  prep <- .pw_partition_coordinates(X, transform)
  Z <- prep$Z
  mapper <- prep$mapper
  medoid_rows <- integer(0)

  if (is.function(assignment)) {
    raw_mapper <- assignment
    raw_labels <- as.character(raw_mapper(X))
    mapper_levels <- unique(raw_labels)
    mapper <- function(newX) match(as.character(raw_mapper(newX)), mapper_levels)
    labels <- raw_labels
    if (length(labels) != n) stop("assignment function must return one label per row of X.")
    method <- "custom"
  } else if (!is.null(assignment)) {
    if (length(assignment) != n) stop("assignment must have length nrow(X).")
    labels <- as.character(assignment)
    method <- "custom"
    mapper <- NULL
  } else if (method == "custom") {
    stop("method='custom' requires assignment.")
  } else if (method == "pam") {
    if (!requireNamespace("cluster", quietly = TRUE)) stop("The 'cluster' package is required for PAM partitioning.")
    m <- if (is.infinite(pam_sample)) n else min(n, as.integer(pam_sample))
    if (m < k) stop("pam_sample must be at least k.")
    ids <- if (m < n) {
      if (!is.null(seed)) {
        old <- if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) get(".Random.seed", .GlobalEnv) else NULL
        on.exit(if (is.null(old)) { if (exists(".Random.seed", .GlobalEnv, inherits = FALSE)) rm(".Random.seed", envir = .GlobalEnv) } else assign(".Random.seed", old, .GlobalEnv), add = TRUE)
        set.seed(seed)
      }
      sample.int(n, m)
    } else seq_len(n)
    fit <- cluster::pam(Z[ids, , drop = FALSE], k = k, pamonce = 6,
                        keep.diss = FALSE, keep.data = FALSE, ...)
    medoid_rows <- ids[fit$id.med]
    labels <- .pw_nearest_labels(Z, Z[medoid_rows, , drop = FALSE])
    mapper <- function(newX) .pw_nearest_labels(prep$mapper(newX), Z[medoid_rows, , drop = FALSE])
  } else {
    labels <- .pw_recursive_labels(Z, k, method)
    medoid_rows <- vapply(sort(unique(labels)), function(g) {
      ii <- which(labels == g)
      center <- colMeans(Z[ii, , drop = FALSE])
      ii[which.min(rowSums(sweep(Z[ii, , drop = FALSE], 2, center, "-")^2))]
    }, integer(1))
    mapper <- function(newX) .pw_nearest_labels(.pw_apply_mapper(newX, prep), Z[medoid_rows, , drop = FALSE])
  }
  if (anyNA(labels) || any(!nzchar(labels))) stop("assignment labels cannot be missing or empty.")
  lev <- unique(labels)
  labels <- match(labels, lev)
  if (length(unique(labels)) < 1L) stop("partition has no nonempty patches.")

  if (!is.null(adjacency)) {
    edges <- .pw_adjacency_edges(adjacency, lev)
  } else if (is.null(stitches)) {
    edges <- if (length(medoid_rows)) .pw_voronoi_edges(Z, medoid_rows, labels) else .pw_data_edges(X, labels)
  } else {
    edges <- matrix(integer(0), ncol = 2L)
  }
  if (is.null(stitches)) {
    stitches <- .pw_choose_stitches(X, labels, edges, n_stitches)
  } else {
    stitches <- .pw_validate_stitches(stitches, n)
    if (is.null(adjacency) && nrow(stitches)) {
      edges <- unique(t(apply(cbind(labels[stitches[, 1]], labels[stitches[, 2]]), 1, sort)))
      if (is.null(dim(edges))) edges <- matrix(edges, ncol = 2L)
      edges <- edges[edges[, 1] != edges[, 2], , drop = FALSE]
    }
  }
  if (!nrow(stitches)) stitches <- matrix(integer(0), ncol = 2L)

  out <- list(X = X, assignment = as.integer(labels), k = length(unique(labels)),
              label_levels = lev,
              method = method, transform = transform, medoid_rows = medoid_rows,
              medoids = if (length(medoid_rows)) X[medoid_rows, , drop = FALSE] else NULL,
              mapper = mapper, edges = edges, stitches = stitches,
              coordinate_center = prep$center, coordinate_scale = prep$scale,
              coordinate_rotation = prep$rotation)
  class(out) <- "pwpartition"
  out
}

#' Fit Patchwork Kriging
#'
#' Fits a Gaussian process with block-local covariance matrices and global
#' equality constraints at stitch pairs. For a block-diagonal local prior K0
#' and stitch contrast matrix D, the latent covariance is conditioned on
#' \eqn{Df=0} using \eqn{K0 - K0 D' (D K0 D')^{-1} D K0}. Observation noise is
#' added after this conditioning. The marginal likelihood is evaluated through
#' block Cholesky factors and the small boundary Schur complement.
#'
#' @param X Numeric matrix or data frame of predictors.
#' @param y Numeric response vector.
#' @param partition Optional \code{pwpartition}, length-n label vector, or
#'   function returning labels for rows of X. If omitted, a partition is made
#'   with \code{patchworkpartition()}.
#' @param k Number of patches when \code{partition} is omitted.
#' @param method Partition method passed to \code{patchworkpartition()}.
#' @param stitches Optional two-column matrix of row-index pairs defining
#'   equality constraints. Overrides partition stitches.
#' @param adjacency Optional patch adjacency matrix used when constructing a
#'   partition from membership labels or overriding a \code{pwpartition}.
#' @param ell Initial lengthscales (one per predictor, or one shared value).
#' @param sig2 Initial process variance.
#' @param nugget Initial observation noise variance, on the response scale.
#'   If \code{NULL}, initialize it to 1 percent of the response variance.
#' @param estimate_nugget Whether to estimate the nugget by likelihood.
#' @param optimize Whether to optimize shared covariance parameters.
#' @param control List passed to \code{stats::optim}.
#' @param verbose Logical; print progress information.
#' @param ... Additional arguments passed to \code{patchworkpartition()} when
#'   a partition is constructed.
#'
#' @return An object of class \code{pwgp}.
#' @details This is a structured covariance approximation: the unconstrained
#'   prior has independent patch blocks, then stitch constraints couple those
#'   blocks through a low-rank correction. Covariance parameters are shared
#'   across patches. Training work is dominated by the patch Cholesky factors
#'   and a Schur complement whose dimension is the number of stitches. Joint
#'   simulation at many prediction points still requires a dense predictive
#'   covariance matrix. A custom assignment vector is extended to new points
#'   using nearest patch centroids; provide an assignment function when a
#'   different out-of-sample rule is needed.
#' @export
patchworkgp <- function(X, y, partition = NULL, k = NULL,
                        method = c("pam", "axis", "pca", "custom"),
                        adjacency = NULL, stitches = NULL, ell = NULL, sig2 = NULL,
                        nugget = NULL, estimate_nugget = TRUE,
                        optimize = TRUE, control = list(), verbose = TRUE, ...) {
  X <- .pw_matrix(X, "X")
  y <- as.numeric(y)
  if (length(y) != nrow(X) || any(!is.finite(y))) stop("y must be a finite vector with length nrow(X).")
  n <- nrow(X); d <- ncol(X)
  if (n < 2L) stop("At least two observations are required.")
  if (is.null(partition)) {
    partition <- patchworkpartition(X, k = k, method = match.arg(method),
                                    adjacency = adjacency, ...)
  } else if (!inherits(partition, "pwpartition")) {
    partition <- patchworkpartition(X, k = k, method = "custom",
                                    assignment = partition, adjacency = adjacency)
  }
  if (nrow(partition$X) != n || ncol(partition$X) != d) stop("partition dimensions do not match X.")
  if (!isTRUE(all.equal(unname(partition$X), unname(X)))) stop("partition was created for different X rows or row order.")
  if (!is.null(adjacency) && inherits(partition, "pwpartition")) {
    partition$edges <- .pw_adjacency_edges(adjacency, partition$label_levels)
    partition$stitches <- .pw_choose_stitches(X, partition$assignment, partition$edges, 1L)
  }
  if (!is.null(stitches)) partition$stitches <- .pw_validate_stitches(stitches, n)
  assignment <- partition$assignment
  if (length(assignment) != n || anyNA(assignment)) stop("partition assignments are invalid.")
  pairs <- .pw_validate_stitches(partition$stitches, n)
  if (is.null(ell)) ell <- .pw_initial_ell(X)
  if (length(ell) == 1L) ell <- rep(ell, d)
  if (length(ell) != d || any(!is.finite(ell)) || any(ell <= 0)) stop("ell must be positive and have length 1 or ncol(X).")
  if (is.null(sig2)) sig2 <- max(stats::var(y), 1e-8)
  if (!is.finite(sig2) || sig2 <= 0) stop("sig2 must be positive.")
  if (is.null(nugget)) nugget <- 0.01 * sig2
  if (length(nugget) != 1L || !is.finite(nugget) || nugget < 0) stop("nugget must be nonnegative.")
  par0 <- c(log(sig2), log(ell), if (estimate_nugget) log(max(nugget, 1e-10 * sig2)))
  unpack <- function(par) list(sig2 = exp(par[1]), ell = exp(par[1 + seq_len(d)]),
                               nugget = if (estimate_nugget) exp(par[d + 2L]) else nugget)
  objective <- function(par) {
    p <- unpack(par)
    state <- tryCatch(.pw_state(X, assignment, pairs, p$sig2, p$ell, p$nugget, y), error = function(e) NULL)
    if (is.null(state) || !is.finite(state$nll)) return(1e100)
    state$nll
  }
  opt <- NULL
  if (optimize) {
    if (verbose) cat("Optimizing shared covariance parameters...\n")
    lo <- c(log(max(sig2, 1e-12)) - 12, log(ell) - 5,
            if (estimate_nugget) log(max(nugget, 1e-10 * sig2)) - 12)
    hi <- c(log(max(sig2, 1e-12)) + 12, log(ell) + 5,
            if (estimate_nugget) log(max(nugget, 1e-10 * sig2)) + 8)
    opt <- stats::optim(par0, objective, method = "L-BFGS-B", lower = lo, upper = hi,
                        control = modifyList(list(maxit = 150), control))
    opt$lower <- lo
    opt$upper <- hi
    pars <- unpack(opt$par)
    if (verbose && opt$convergence != 0L) {
      cat("Fit note: covariance optimization ended with code ", opt$convergence,
          "; inspect print(fit) for diagnostic flags.\n", sep = "")
    }
  } else pars <- unpack(par0)
  state <- .pw_state(X, assignment, pairs, pars$sig2, pars$ell, pars$nugget, y)
  fitted <- .pw_train_mean(state, n)
  out <- c(list(X = X, y = y, partition = partition, assignment = assignment,
                stitches = pairs, sig2 = pars$sig2, ell = pars$ell,
                nugget = pars$nugget, mean = state$mean, fitted = fitted,
                logLik = -state$nll,
                optimizer = opt, optimized = isTRUE(optimize),
                covariance = state), list(call = match.call()))
  class(out) <- "pwgp"
  if (verbose) cat("Patchwork GP fit complete: ", length(unique(assignment)),
                   " patches, ", nrow(pairs), " stitch constraints.\n", sep = "")
  out
}

#' Predict from a Patchwork Kriging fit
#'
#' @param object An object returned by \code{patchworkgp()}.
#' @param newdata Predictor matrix or data frame. Defaults to training X.
#' @param samples Number of joint predictive draws. If 0 or FALSE, return a
#'   one-row matrix of predictive means.
#' @param assignment Optional partition membership for each row of
#'   \code{newdata}, or a function mapping \code{newdata} to membership labels.
#'   If omitted, a stored mapper is used; custom membership vectors use
#'   nearest-training-point assignment.
#' @param nugget If TRUE, include independent observation noise in predictions.
#' @param ... Ignored.
#' @return A matrix with one row per draw and one column per prediction point.
#' @method predict pwgp
#' @export
predict.pwgp <- function(object, newdata = NULL, samples = 1000,
                         nugget = TRUE, assignment = NULL, ...) {
  if (is.null(newdata)) newdata <- object$X
  newdata <- .pw_matrix(newdata, "newdata")
  if (ncol(newdata) != ncol(object$X)) stop("newdata must have the same columns as X.")
  mean_only <- identical(samples, 0) || identical(samples, FALSE)
  if (!mean_only && (length(samples) != 1L || !is.finite(samples) || samples < 1)) stop("samples must be 0/FALSE or a positive integer.")
  samples <- if (mean_only) 0L else as.integer(samples)
  st <- object$covariance
  a_new <- .pw_assign_new(object$partition, newdata, assignment)
  Kstar <- .pw_cross(object$X, newdata, object$assignment, a_new, object$sig2, object$ell)
  KstarD <- .pw_contrast_cross(Kstar, object$stitches)
  if (nrow(object$stitches)) {
    Kc <- Kstar - KstarD %*% st$Sinv %*% t(st$Q)
  } else Kc <- Kstar
  alpha <- .pw_solveC(st, object$y - object$mean)
  mu <- object$mean + as.numeric(Kc %*% alpha)
  # A mean-only request does not need the dense covariance among new points.
  # This matters for spatial plots, which predict on a regular grid.
  if (mean_only) return(matrix(mu, nrow = 1L))
  Kss <- .pw_prior_new(newdata, a_new, object$sig2, object$ell)
  if (nrow(object$stitches)) Kss <- Kss - KstarD %*% st$Sinv %*% t(KstarD)
  V <- Kss - Kc %*% .pw_solveC(st, t(Kc))
  V <- (V + t(V)) / 2
  if (nugget) diag(V) <- diag(V) + object$nugget
  diag(V) <- pmax(diag(V), 0)
  if (!length(mu)) return(matrix(numeric(0), nrow = samples, ncol = 0L))
  jitter <- 1e-12 * max(1, max(diag(V)))
  R <- tryCatch(chol(V + diag(jitter, nrow(V))), error = function(e) NULL)
  if (is.null(R)) {
    ee <- eigen(V, symmetric = TRUE)
    R <- diag(sqrt(pmax(ee$values, 0)), nrow = length(mu)) %*% t(ee$vectors)
    noise <- matrix(stats::rnorm(samples * length(mu)), samples, length(mu)) %*% R
  } else noise <- matrix(stats::rnorm(samples * length(mu)), samples, length(mu)) %*% R
  sweep(noise, 2, mu, "+")
}

#' Summarize a Patchwork GP fit
#'
#' Computes in-sample posterior-mean diagnostics globally and for each patch.
#'
#' @param object An object returned by \code{patchworkgp()}.
#' @param ... Ignored.
#' @return A compact summary containing fitted-versus-observed diagnostics,
#'   covariance estimates, optimizer status, and per-patch metrics.
#' @method summary pwgp
#' @export
summary.pwgp <- function(object, ...) {
  mu <- if (!is.null(object$fitted)) object$fitted else {
    as.numeric(predict.pwgp(object, newdata = object$X,
                            samples = 0, nugget = FALSE)[1, ])
  }
  metric <- function(i) {
    c(n = length(i),
      y_sd = stats::sd(object$y[i]),
      fit_sd = stats::sd(mu[i]),
      cor = if (length(i) > 1L && stats::sd(mu[i]) > 0) stats::cor(object$y[i], mu[i]) else NA_real_,
      rmse = sqrt(mean((object$y[i] - mu[i])^2)))
  }
  by_patch <- do.call(rbind, lapply(split(seq_along(object$y), object$assignment), metric))
  out <- list(n = length(object$y), patches = length(unique(object$assignment)),
              cor = if (stats::sd(mu) > 0) stats::cor(object$y, mu) else NA_real_,
              fit_sd = stats::sd(mu), y_sd = stats::sd(object$y),
              rmse = sqrt(mean((object$y - mu)^2)), by_patch = by_patch,
              sig2 = object$sig2, ell = object$ell, nugget = object$nugget,
              logLik = object$logLik,
              convergence = if (is.null(object$optimizer)) NA_integer_ else object$optimizer$convergence)
  class(out) <- "summary.pwgp"
  out
}

#' Print a Patchwork GP summary
#' @param x A \code{summary.pwgp} object.
#' @param ... Ignored.
#' @method print summary.pwgp
#' @export
print.summary.pwgp <- function(x, ...) {
  cat("Patchwork GP training diagnostics\n")
  cat("  n:", x$n, " patches:", x$patches, "\n")
  cat("  Correlation:", signif(x$cor, 5), " RMSE:", signif(x$rmse, 5), "\n")
  cat("  Fitted SD:", signif(x$fit_sd, 5), " response SD:", signif(x$y_sd, 5), "\n")
  cat("  Process variance:", signif(x$sig2, 5), " nugget:", signif(x$nugget, 5),
      " log likelihood:", signif(x$logLik, 6), "\n")
  if (!is.na(x$convergence)) cat("  Optimizer convergence:", x$convergence, "\n")
  cat("  Per-patch metrics (n, y_sd, fit_sd, cor, rmse):\n")
  print(round(x$by_patch, 5))
  invisible(x)
}

#' Print a Patchwork GP fit
#' @param x A \code{pwgp} object.
#' @param ... Ignored.
#' @method print pwgp
#' @export
print.pwgp <- function(x, ...) {
  cat("Patchwork Gaussian process\n")
  cat("  Observations:", nrow(x$X), "\n")
  cat("  Patches:", length(unique(x$assignment)), "\n")
  cat("  Stitch constraints:", nrow(x$stitches), "\n")
  cat("  Process variance:", signif(x$sig2, 5), "\n")
  cat("  Lengthscales:", paste(signif(x$ell, 4), collapse = ", "), "\n")
  cat("  Nugget variance:", signif(x$nugget, 5), "\n")
  cat("  Log likelihood:", signif(x$logLik, 6), "\n")
  fit_sd <- if (!is.null(x$fitted)) stats::sd(x$fitted) else NA_real_
  y_sd <- stats::sd(x$y)
  fit_cor <- if (is.finite(fit_sd) && fit_sd > 0) stats::cor(x$y, x$fitted) else NA_real_
  if (is.finite(fit_sd)) {
    cat("  Training mean SD / response SD:", signif(fit_sd, 4), "/",
        signif(y_sd, 4), " (correlation", signif(fit_cor, 4), ")\n")
  }
  if (is.null(x$optimizer)) {
    cat("  Optimizer: disabled\n")
  } else {
    cat("  Optimizer convergence:", x$optimizer$convergence,
        if (!is.null(x$optimizer$message)) paste0(" (", x$optimizer$message, ")") else "",
        "\n")
  }
  .pw_print_fit_diagnostics(x)
  if (is.finite(fit_sd) && is.finite(y_sd) && y_sd > 0 && fit_sd / y_sd < 0.1) {
    cat("  Potential issue: in-sample prediction spread is less than 10% of response spread; the fit is strongly shrunk toward its mean.\n")
  }
  invisible(x)
}

.pw_print_fit_diagnostics <- function(x) {
  n <- nrow(x$X)
  d <- ncol(x$X)
  k <- length(unique(x$assignment))
  patch_sizes <- tabulate(x$assignment, nbins = k)
  edge_count <- nrow(x$partition$edges)
  possible_edges <- k * (k - 1) / 2
  edge_density <- if (possible_edges > 0) edge_count / possible_edges else 0
  stitch_fraction <- nrow(x$stitches) / n
  issues <- character(0)

  if (d >= 6L) {
    issues <- c(issues, paste0(
      "High input dimension (", d, "): medoid distances and inferred patch adjacency may be weakly informative."
    ))
  }
  if (median(patch_sizes) / d < 5) {
    issues <- c(issues, paste0(
      "Few observations per patch relative to dimension (median ", median(patch_sizes),
      " rows for ", d, " inputs); local covariance and lengthscales may be poorly identified."
    ))
  }
  if (k >= 5L && edge_density >= 0.6) {
    issues <- c(issues, paste0(
      "Patch adjacency is dense (", edge_count, " of ", possible_edges,
      " possible edges); in high dimensions this can indicate distance concentration."
    ))
  }
  if (stitch_fraction >= 0.2) {
    issues <- c(issues, paste0(
      "Many stitch constraints (", nrow(x$stitches), " of ", n,
      " observations); the boundary correction may dominate the local model."
    ))
  }
  if (is.finite(x$nugget / x$sig2) && x$nugget / x$sig2 >= 0.5) {
    issues <- c(issues, paste0(
      "Nugget/process variance ratio is ", signif(x$nugget / x$sig2, 3),
      "; posterior means may shrink strongly toward the global mean."
    ))
  }
  if (!is.null(x$optimizer)) {
    if (x$optimizer$convergence != 0L) {
      issues <- c(issues, paste0(
        "Optimizer did not converge (code ", x$optimizer$convergence,
        "); parameter estimates and prediction scale may be unreliable."
      ))
    }
    if (!is.null(x$optimizer$lower) && !is.null(x$optimizer$upper)) {
      at_bound <- which((x$optimizer$par - x$optimizer$lower) < 0.02 |
                          (x$optimizer$upper - x$optimizer$par) < 0.02)
      if (length(at_bound)) {
        pnames <- c("log(sig2)", paste0("log(ell[", seq_len(d), "])"),
                    if (length(x$optimizer$par) == d + 2L) "log(nugget)")
        issues <- c(issues, paste0(
          "Optimizer placed parameter(s) at search limits: ",
          paste(pnames[at_bound], collapse = ", "),
          "; widen bounds or inspect the covariance fit."
        ))
      }
    }
  }
  if (!length(issues)) {
    cat("  Potential issues: none flagged by structural checks.\n")
  } else {
    cat("  Potential issues (heuristics; informational only):\n")
    for (issue in unique(issues)) cat("    - ", issue, "\n", sep = "")
  }
}

#' Plot a Patchwork GP fit
#'
#' For a fit with two input columns, the default is a spatial image of the
#' posterior mean. Patch memberships, observations, stitch pairs, and medoids
#' are overlaid. For other dimensions, the default is fitted versus observed.
#' Set code{type = "diagnostic"} to request the latter for any dimension.
#'
#' @param x A \code{pwgp} object.
#' @param type Plot type: code{"auto"} selects a spatial surface for two
#'   inputs and a fitted-versus-observed plot otherwise; code{"spatial"}
#'   requires two inputs; code{"diagnostic"} plots fitted versus observed.
#' @param n.grid Number of grid locations along each input axis for a spatial
#'   plot. The total grid size is code{n.grid^2}.
#' @param show_stitches If TRUE, draw stitch pairs as gold line segments and
#'   mark their endpoints.
#' @param show_medoids If TRUE, mark PAM medoids when available.
#' @param ... Additional arguments passed to the diagnostic
#'   \code{graphics::plot}, or graphical parameters for the spatial plot.
#' @method plot pwgp
#' @export
plot.pwgp <- function(x, type = c("auto", "spatial", "diagnostic"),
                      n.grid = 60, show_stitches = TRUE,
                      show_medoids = TRUE, ...) {
  type <- match.arg(type)
  if (type == "auto") type <- if (ncol(x$X) == 2L) "spatial" else "diagnostic"
  if (type == "spatial") {
    if (ncol(x$X) != 2L) stop("spatial plots require exactly two input columns.")
    if (length(n.grid) != 1L || !is.finite(n.grid) || n.grid < 10) {
      stop("n.grid must be a single number of at least 10.")
    }
    n.grid <- as.integer(n.grid)
    dots <- list(...)
    allowed <- c("main", "xlab", "ylab", "asp", "cex", "pch")
    if (length(dots) && (is.null(names(dots)) || any(!names(dots) %in% allowed))) {
      stop("For spatial plots, ... accepts main, xlab, ylab, asp, cex, and pch.")
    }
    defaults <- list(main = "Patchwork GP posterior mean", xlab = colnames(x$X)[1],
                     ylab = colnames(x$X)[2], asp = 1, cex = 0.65, pch = 21)
    if (is.null(defaults$xlab)) defaults$xlab <- "X1"
    if (is.null(defaults$ylab)) defaults$ylab <- "X2"
    defaults[names(dots)] <- dots
    xr <- range(x$X[, 1]); yr <- range(x$X[, 2])
    padx <- if (diff(xr) == 0) 0.5 else 0.04 * diff(xr)
    pady <- if (diff(yr) == 0) 0.5 else 0.04 * diff(yr)
    gx <- seq(xr[1] - padx, xr[2] + padx, length.out = n.grid)
    gy <- seq(yr[1] - pady, yr[2] + pady, length.out = n.grid)
    grid <- expand.grid(gx, gy)
    grid_names <- colnames(x$X)
    if (is.null(grid_names)) grid_names <- c("X1", "X2")
    names(grid) <- grid_names
    z <- matrix(predict(x, grid, samples = 0, nugget = FALSE)[1, ],
                nrow = n.grid, ncol = n.grid)
    pal <- grDevices::hcl.colors(100, "Inferno")
    graphics::image(gx, gy, z, col = pal, xlab = defaults$xlab,
                    ylab = defaults$ylab, main = defaults$main,
                    asp = defaults$asp, useRaster = TRUE)
    if (length(range(z)) > 1L && diff(range(z)) > 0) {
      graphics::contour(gx, gy, z, add = TRUE, drawlabels = FALSE,
                        col = grDevices::adjustcolor("white", alpha.f = 0.65),
                        lwd = 0.6)
    }
    k <- length(unique(x$assignment))
    patch_cols <- grDevices::hcl.colors(k, "Dark 3")
    graphics::points(x$X[, 1], x$X[, 2], bg = patch_cols[x$assignment],
                     col = "white", pch = defaults$pch,
                     cex = defaults$cex)
    if (show_stitches && nrow(x$stitches)) {
      for (i in seq_len(nrow(x$stitches))) {
        ij <- x$stitches[i, ]
        graphics::segments(x$X[ij[1], 1], x$X[ij[1], 2],
                           x$X[ij[2], 1], x$X[ij[2], 2],
                           col = grDevices::adjustcolor("gold", alpha.f = 0.9),
                           lwd = 2)
      }
      endpoints <- unique(as.vector(x$stitches))
      graphics::points(x$X[endpoints, 1], x$X[endpoints, 2], pch = 21,
                       bg = "gold", col = "black", cex = 1.25)
    }
    if (show_medoids && length(x$partition$medoid_rows)) {
      ids <- x$partition$medoid_rows
      graphics::points(x$X[ids, 1], x$X[ids, 2], pch = 8, col = "black",
                       cex = 1.4, lwd = 1.5)
    }
    legend_labels <- paste("Patch", seq_len(k))
    legend_pch <- rep(21, k)
    legend_fill <- patch_cols
    legend_col <- rep("black", k)
    legend_lty <- rep(NA, k)
    if (show_stitches && nrow(x$stitches)) {
      legend_labels <- c(legend_labels, "Stitch pair")
      legend_fill <- c(legend_fill, "gold")
      legend_col <- c(legend_col, "black")
      legend_pch <- c(legend_pch, 21)
      legend_lty <- c(legend_lty, 1)
    }
    if (show_medoids && length(x$partition$medoid_rows)) {
      legend_labels <- c(legend_labels, "Medoid")
      legend_fill <- c(legend_fill, NA)
      legend_col <- c(legend_col, "black")
      legend_pch <- c(legend_pch, 8)
      legend_lty <- c(legend_lty, NA)
    }
    graphics::legend("topright", legend = legend_labels, pch = legend_pch,
                     pt.bg = legend_fill, col = legend_col,
                     lty = legend_lty, lwd = 2, bty = "n", cex = 0.75)
  } else {
    pred <- predict(x, x$X, samples = 0, nugget = FALSE)[1, ]
    dots <- list(...)
    defaults <- list(xlab = "Observed", ylab = "Predicted")
    defaults[names(dots)] <- dots
    do.call(graphics::plot, c(list(x = x$y, y = pred), defaults))
    graphics::abline(0, 1, col = "orange", lwd = 2)
  }
  invisible(x)
}

#' Print a patch partition
#' @param x A \code{pwpartition} object.
#' @param ... Ignored.
#' @method print pwpartition
#' @export
print.pwpartition <- function(x, ...) {
  cat("Patchwork partition\n  Observations:", nrow(x$X),
      "\n  Patches:", x$k, "\n  Method:", x$method,
      "\n  Neighbor edges:", nrow(x$edges),
      "\n  Stitches:", nrow(x$stitches), "\n")
  invisible(x)
}

# Internal helpers -----------------------------------------------------------
.pw_matrix <- function(x, name) {
  x <- as.matrix(x)
  storage.mode(x) <- "double"
  if (length(dim(x)) != 2L || nrow(x) < 1L || ncol(x) < 1L || any(!is.finite(x))) stop(name, " must be a finite numeric matrix.")
  x
}

.pw_partition_coordinates <- function(X, transform) {
  d <- ncol(X)
  center <- colMeans(X)
  scale <- apply(X, 2, stats::sd)
  scale[!is.finite(scale) | scale == 0] <- 1
  if (transform == "none") {
    Z <- X; mapper <- function(newX) .pw_matrix(newX, "newdata")
    rotation <- diag(d)
  } else if (transform == "scale") {
    Z <- sweep(sweep(X, 2, center, "-"), 2, scale, "/")
    mapper <- function(newX) sweep(sweep(.pw_matrix(newX, "newdata"), 2, center, "-"), 2, scale, "/")
    rotation <- diag(d)
  } else {
    pc <- stats::prcomp(X, center = TRUE, scale. = FALSE)
    rotation <- pc$rotation
    Z <- pc$x
    mapper <- function(newX) sweep(.pw_matrix(newX, "newdata"), 2, pc$center, "-") %*% rotation
  }
  list(Z = Z, mapper = mapper, center = center, scale = scale, rotation = rotation)
}
.pw_apply_mapper <- function(X, prep) prep$mapper(X)

.pw_nearest_labels <- function(X, centers) {
  n <- nrow(X); k <- nrow(centers); out <- integer(n)
  for (i in seq_len(n)) {
    dd <- rowSums((centers - matrix(X[i, ], k, ncol(X), byrow = TRUE))^2)
    out[i] <- which.min(dd)
  }
  out
}

.pw_recursive_labels <- function(Z, k, method) {
  groups <- list(seq_len(nrow(Z)))
  while (length(groups) < k) {
    sizes <- vapply(groups, length, integer(1))
    candidates <- which(sizes > 1L)
    if (!length(candidates)) break
    gi <- candidates[which.max(sizes[candidates])]
    ii <- groups[[gi]]
    if (method == "axis") {
      j <- which.max(apply(Z[ii, , drop = FALSE], 2, stats::var))
      score <- Z[ii, j]
    } else {
      zz <- scale(Z[ii, , drop = FALSE], center = TRUE, scale = FALSE)
      pc <- stats::prcomp(zz, center = FALSE, scale. = FALSE)
      score <- pc$x[, 1]
    }
    ord <- order(score, seq_along(score))
    cut <- floor(length(ii) / 2)
    if (!cut || cut == length(ii)) break
    groups[[gi]] <- ii[ord[seq_len(cut)]]
    groups[[length(groups) + 1L]] <- ii[ord[(cut + 1L):length(ii)]]
  }
  labels <- integer(nrow(Z))
  for (g in seq_along(groups)) labels[groups[[g]]] <- g
  labels
}

.pw_voronoi_edges <- function(Z, medoid_rows, assignment) {
  # An observed Voronoi adjacency is supported when an observation has the two
  # patches as its nearest and second-nearest medoid.
  if (length(medoid_rows) < 2L) return(matrix(integer(0), ncol = 2L))
  centers <- Z[medoid_rows, , drop = FALSE]
  found <- matrix(integer(0), ncol = 2L)
  for (i in seq_len(nrow(Z))) {
    dd <- rowSums((centers - matrix(Z[i, ], nrow(centers), ncol(Z), byrow = TRUE))^2)
    ord <- order(dd)
    pair <- sort(ord[1:2])
    found <- rbind(found, pair)
  }
  unique(found)
}

.pw_data_edges <- function(X, assignment) {
  # For supplied partitions without medoids, infer contact edges from nearest
  # cross-label observations. This is a data-supported boundary graph.
  groups <- sort(unique(assignment))
  found <- matrix(integer(0), ncol = 2L)
  if (length(groups) < 2L) return(found)
  for (i in seq_len(nrow(X))) {
    other <- which(assignment != assignment[i])
    best <- other[which.min(rowSums(sweep(X[other, , drop = FALSE], 2, X[i, ], "-")^2))]
    found <- rbind(found, sort(c(assignment[i], assignment[best])))
  }
  unique(found)
}

.pw_adjacency_edges <- function(adjacency, label_levels) {
  A <- as.matrix(adjacency)
  k <- length(label_levels)
  if (!is.numeric(A) && !is.logical(A)) stop("adjacency must be a numeric or logical matrix.")
  if (!all(dim(A) == c(k, k)) || anyNA(A) || any(!is.finite(A))) {
    stop("adjacency must be a finite K by K matrix with K equal to the number of patches.")
  }
  if (!isTRUE(all.equal(unname(A), unname(t(A))))) stop("adjacency must be symmetric.")
  dn <- dimnames(A)
  if (!is.null(dn[[1]]) || !is.null(dn[[2]])) {
    ids <- as.character(label_levels)
    if (is.null(dn[[1]]) || is.null(dn[[2]]) ||
        !setequal(dn[[1]], ids) || !setequal(dn[[2]], ids)) {
      stop("adjacency dimnames must match the partition labels on both dimensions.")
    }
    A <- A[ids, ids, drop = FALSE]
  }
  A <- A != 0
  diag(A) <- FALSE
  ij <- which(upper.tri(A) & A, arr.ind = TRUE)
  if (!nrow(ij)) return(matrix(integer(0), ncol = 2L))
  unname(ij)
}

.pw_choose_stitches <- function(X, labels, edges, n_stitches) {
  if (!nrow(edges)) return(matrix(integer(0), ncol = 2L))
  result <- matrix(integer(0), ncol = 2L)
  used <- integer(0)
  for (e in seq_len(nrow(edges))) {
    a <- which(labels == edges[e, 1]); b <- which(labels == edges[e, 2])
    if (!length(a) || !length(b)) next
    count <- 0L
    repeat {
      avail_a <- setdiff(a, used); avail_b <- setdiff(b, used)
      if (!length(avail_a) || !length(avail_b) || count >= n_stitches) break
      best <- c(Inf, NA_real_, NA_real_)
      for (ia in avail_a) {
        delta <- sweep(X[avail_b, , drop = FALSE], 2, X[ia, ], "-")
        dd <- rowSums(delta * delta)
        ib <- which.min(dd)
        if (dd[ib] < best[1]) best <- c(dd[ib], ia, avail_b[ib])
      }
      pair <- as.integer(best[2:3])
      result <- rbind(result, pair); used <- c(used, pair)
      count <- count + 1L
    }
  }
  result
}

.pw_validate_stitches <- function(stitches, n) {
  if (is.null(stitches) || !length(stitches)) return(matrix(integer(0), ncol = 2L))
  stitches <- as.matrix(stitches)
  if (ncol(stitches) != 2L || any(!is.finite(stitches)) || any(stitches != as.integer(stitches)) || any(stitches < 1 | stitches > n)) stop("stitches must be a two-column matrix of valid row indices.")
  stitches <- matrix(as.integer(stitches), ncol = 2L)
  if (any(stitches[, 1] == stitches[, 2])) stop("each stitch must connect two different observations.")
  if (anyDuplicated(apply(stitches, 1, function(r) paste(sort(r), collapse = ":")))) stop("duplicate stitch pairs are not allowed.")
  parent <- seq_len(n)
  root <- function(a) {
    while (parent[a] != a) a <- parent[a]
    a
  }
  for (q in seq_len(nrow(stitches))) {
    a <- root(stitches[q, 1]); b <- root(stitches[q, 2])
    if (a == b) stop("stitch constraints must be linearly independent (the stitch graph cannot contain a cycle).")
    parent[b] <- a
  }
  stitches
}

.pw_initial_ell <- function(X) {
  out <- apply(X, 2, function(v) {
    if (length(v) > 500) v <- sample(v, 500)
    z <- abs(outer(v, v, "-")); val <- stats::median(z[upper.tri(z)])
    if (!is.finite(val) || val <= 0) val <- stats::sd(v)
    if (!is.finite(val) || val <= 0) val <- 1
    val
  })
  pmax(out, 1e-6)
}

.pw_kernel <- function(A, B, sig2, ell) {
  if (nrow(A) == 0L || nrow(B) == 0L) return(matrix(numeric(0), nrow(A), nrow(B)))
  ans <- matrix(0, nrow(A), nrow(B))
  for (j in seq_len(ncol(A))) {
    aa <- A[, j] / ell[j]; bb <- B[, j] / ell[j]
    ans <- ans + outer(aa^2, rep(1, length(bb))) + outer(rep(1, length(aa)), bb^2) - 2 * outer(aa, bb)
  }
  sig2 * exp(-0.5 * pmax(ans, 0))
}

.pw_block_parts <- function(X, assignment, sig2, ell) {
  groups <- sort(unique(assignment))
  lapply(groups, function(g) {
    idx <- which(assignment == g)
    list(g = g, idx = idx, K = .pw_kernel(X[idx, , drop = FALSE], X[idx, , drop = FALSE], sig2, ell))
  })
}

.pw_state <- function(X, assignment, pairs, sig2, ell, nugget, y) {
  n <- nrow(X); b <- nrow(pairs)
  blocks <- .pw_block_parts(X, assignment, sig2, ell)
  Q <- matrix(0, n, b); S <- matrix(0, b, b)
  factors <- vector("list", length(blocks))
  for (h in seq_along(blocks)) {
    bl <- blocks[[h]]; idx <- bl$idx; K <- bl$K
    A <- K + diag(nugget, length(idx))
    R <- chol(A)
    factors[[h]] <- list(idx = idx, R = R, K = K, logdet = 2 * sum(log(diag(R))))
    if (b) {
      Dp <- matrix(0, length(idx), b)
      for (q in seq_len(b)) {
        if (assignment[pairs[q, 1]] == bl$g) Dp[match(pairs[q, 1], idx), q] <- 1
        if (assignment[pairs[q, 2]] == bl$g) Dp[match(pairs[q, 2], idx), q] <- Dp[match(pairs[q, 2], idx), q] - 1
      }
      if (any(Dp != 0)) {
        Q[idx, ] <- K %*% Dp
        S <- S + t(Dp) %*% K %*% Dp
      }
    }
  }
  logdetA <- sum(vapply(factors, `[[`, numeric(1), "logdet"))
  solveA <- function(B) {
    B <- as.matrix(B); ans <- matrix(0, n, ncol(B))
    for (f in factors) ans[f$idx, ] <- backsolve(f$R, forwardsolve(t(f$R), B[f$idx, , drop = FALSE]))
    ans
  }
  if (b) {
    AiQ <- solveA(Q)
    M <- (S - t(Q) %*% AiQ); M <- (M + t(M)) / 2
    RM <- chol(M)
    RS <- chol((S + t(S)) / 2)
    Sinv <- chol2inv(RS)
    Minv <- chol2inv(RM)
    logdetC <- logdetA + 2 * sum(log(diag(RM))) - 2 * sum(log(diag(RS)))
    solveC <- function(B) {
      Aib <- solveA(B)
      Aib + AiQ %*% Minv %*% crossprod(Q, Aib)
    }
  } else {
    Q <- matrix(0, n, 0); S <- matrix(0, 0, 0); Sinv <- matrix(0, 0, 0)
    logdetC <- logdetA
    solveC <- solveA
  }
  one <- rep(1, n)
  Ciy <- solveC(y); Ci1 <- solveC(one)
  mean <- sum(Ciy) / sum(Ci1)
  resid <- y - mean
  alpha <- solveC(resid)
  nll <- 0.5 * (logdetC + sum(resid * alpha) + n * log(2 * pi))
  list(blocks = blocks, factors = factors, Q = Q, S = S, Sinv = Sinv,
       M = if (b) M else matrix(0, 0, 0), Minv = if (b) Minv else matrix(0, 0, 0),
       AiQ = if (b) AiQ else matrix(0, n, 0), logdet = logdetC,
       solveA = solveA, solveC = solveC, nll = nll, mean = mean, alpha = alpha)
}

.pw_solveC <- function(state, B) state$solveC(B)
.pw_train_mean <- function(state, n) {
  v <- numeric(n)
  for (bl in state$blocks) v[bl$idx] <- as.numeric(bl$K %*% state$alpha[bl$idx])
  if (ncol(state$Q)) {
    v <- v - as.numeric(state$Q %*% state$Sinv %*% crossprod(state$Q, state$alpha))
  }
  state$mean + v
}
.pw_cross <- function(Xtrain, Xnew, atrain, anew, sig2, ell) {
  out <- matrix(0, nrow(Xnew), nrow(Xtrain))
  for (g in unique(atrain)) {
    ii <- which(atrain == g); jj <- which(anew == g)
    if (length(ii) && length(jj)) out[jj, ii] <- .pw_kernel(Xnew[jj, , drop = FALSE], Xtrain[ii, , drop = FALSE], sig2, ell)
  }
  out
}
.pw_contrast_cross <- function(Kstar, pairs) {
  if (!nrow(pairs)) return(matrix(0, nrow(Kstar), 0L))
  Kstar[, pairs[, 1], drop = FALSE] - Kstar[, pairs[, 2], drop = FALSE]
}
.pw_prior_new <- function(X, assignment, sig2, ell) {
  out <- matrix(0, nrow(X), nrow(X))
  for (g in unique(assignment)) {
    ii <- which(assignment == g)
    out[ii, ii] <- .pw_kernel(X[ii, , drop = FALSE], X[ii, , drop = FALSE], sig2, ell)
  }
  out
}
.pw_assign_new <- function(partition, newdata, assignment = NULL) {
  if (is.function(assignment)) {
    raw <- assignment(newdata)
  } else if (!is.null(assignment)) {
    if (length(assignment) != nrow(newdata)) stop("assignment must have one label per row of newdata.")
    raw <- assignment
  } else if (is.function(partition$mapper)) {
    raw <- partition$mapper(newdata)
  } else {
    # Membership-only custom partitions do not define a geometric boundary
    # away from observed data; nearest training observation is the default.
    nearest <- integer(nrow(newdata))
    for (i in seq_len(nrow(newdata))) {
      delta <- sweep(partition$X, 2, newdata[i, ], "-")
      nearest[i] <- which.min(rowSums(delta * delta))
    }
    return(partition$assignment[nearest])
  }
  if (length(raw) != nrow(newdata) || anyNA(raw)) {
    stop("partition assignment must return one non-missing label per prediction row.")
  }
  labels <- as.character(raw)
  ids <- as.character(partition$label_levels)
  ans <- match(labels, ids)
  if (anyNA(ans)) {
    numeric_ids <- suppressWarnings(as.integer(labels))
    if (anyNA(numeric_ids) || any(numeric_ids < 1L | numeric_ids > partition$k)) {
      stop("prediction assignments must use the training partition labels.")
    }
    ans <- numeric_ids
  }
  as.integer(ans)
}

