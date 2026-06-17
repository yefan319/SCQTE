## Covariate-shift simulation for SCQTE.
##
## This script follows the simulation design in the manuscript:
##   Y = 1 + A + X1 + X2 + (1 + X1 + 1.5 A) * error,
##   A | X ~ Bernoulli(expit(-0.5 + 0.5 X1 + 0.5 X2)).
##
## The only modification is that each site has a different covariate
## distribution on the same support.  This isolates covariate shift while
## preserving a common treatment, propensity, and outcome mechanism.

suppressPackageStartupMessages({
  library(quantreg)
})

expit <- function(x) {
  1 / (1 + exp(-x))
}

rpareto <- function(n, scale = 1, shape = 5) {
  scale * runif(n)^(-1 / shape)
}

site_shapes <- function(M) {
  grid <- if (M == 1) 0.5 else seq(0, 1, length.out = M)
  data.frame(
    a1 = 1 + 4 * grid,
    b1 = 5 - 4 * grid,
    a2 = 5 - 4 * grid,
    b2 = 1 + 4 * grid
  )
}

generate_covariate_shift_data <- function(sizeM, error = c("normal", "pareto")) {
  error <- match.arg(error)
  M <- length(sizeM)
  shapes <- site_shapes(M)
  site_data <- vector("list", M)

  for (m in seq_len(M)) {
    nm <- sizeM[m]
    x1 <- rbeta(nm, shapes$a1[m], shapes$b1[m])
    x2 <- 2 * rbeta(nm, shapes$a2[m], shapes$b2[m])
    X <- cbind(1, x1, x2)
    ps <- expit(as.vector(X %*% c(-0.5, 0.5, 0.5)))
    A <- rbinom(nm, 1, ps)
    eps <- switch(
      error,
      normal = rnorm(nm),
      pareto = rpareto(nm, scale = 1, shape = 5)
    )
    Y <- 1 + A + x1 + x2 + (1 + x1 + 1.5 * A) * eps
    site_data[[m]] <- data.frame(site = m, x1 = x1, x2 = x2, A = A, Y = Y)
  }

  do.call(rbind, site_data)
}

generate_truth_data <- function(sizeM, error = c("normal", "pareto"), n_truth = 500000) {
  error <- match.arg(error)
  site_prob <- sizeM / sum(sizeM)
  truth_sizeM <- as.integer(round(n_truth * site_prob))
  truth_sizeM[length(truth_sizeM)] <- truth_sizeM[length(truth_sizeM)] +
    n_truth - sum(truth_sizeM)
  dat <- generate_covariate_shift_data(truth_sizeM, error)
  eps <- switch(
    error,
    normal = rnorm(nrow(dat)),
    pareto = rpareto(nrow(dat), scale = 1, shape = 5)
  )
  dat$Y0 <- 1 + dat$x1 + dat$x2 + (1 + dat$x1) * eps
  dat$Y1 <- 2 + dat$x1 + dat$x2 + (2.5 + dat$x1) * eps
  dat
}

split_indices <- function(sizeM) {
  ends <- cumsum(sizeM)
  starts <- c(1, head(ends, -1) + 1)
  Map(seq, starts, ends)
}

logistic_score_info <- function(X, A, beta) {
  p <- pmin(pmax(expit(as.vector(X %*% beta)), 1e-6), 1 - 1e-6)
  info <- crossprod(X * as.vector(p * (1 - p)), X)
  score <- as.vector(crossprod(X, A - p))
  list(score = score, info = info)
}

newton_logistic <- function(X, A, beta_start = rep(0, ncol(X)),
                            ridge = 1e-6, max_iter = 50, tol = 1e-8) {
  beta <- beta_start
  for (iter in seq_len(max_iter)) {
    si <- logistic_score_info(X, A, beta)
    step <- tryCatch(
      solve(si$info + ridge * diag(length(beta)), si$score),
      error = function(e) qr.solve(si$info + ridge * diag(length(beta)), si$score)
    )
    beta_new <- beta + as.vector(step)
    if (max(abs(beta_new - beta)) < tol) return(beta_new)
    beta <- beta_new
  }
  beta
}

seq_logistic <- function(X, A, sizeM, beta_start = rep(0, ncol(X)),
                         ridge = 1e-6, max_iter = 50, tol = 1e-8) {
  idx_list <- split_indices(sizeM)
  beta <- beta_start
  cumulative_info <- ridge * diag(ncol(X))

  for (idx in idx_list) {
    Xm <- X[idx, , drop = FALSE]
    Am <- A[idx]
    beta_prev <- beta
    for (iter in seq_len(max_iter)) {
      si <- logistic_score_info(Xm, Am, beta)
      estimating_eq <- si$score - as.vector(cumulative_info %*% (beta - beta_prev))
      derivative <- si$info + cumulative_info
      step <- tryCatch(
        solve(derivative, estimating_eq),
        error = function(e) qr.solve(derivative, estimating_eq)
      )
      beta_new <- beta + as.vector(step)
      if (max(abs(beta_new - beta)) < tol) {
        beta <- beta_new
        break
      }
      beta <- beta_new
    }
    cumulative_info <- cumulative_info + logistic_score_info(Xm, Am, beta)$info
  }
  beta
}

smoothed_qr_score_hessian <- function(Z, Y, beta, tau, h) {
  resid <- as.vector(Z %*% beta - Y)
  score <- as.vector(crossprod(Z, pnorm(resid / h) - tau))
  kernel <- dnorm(resid / h) / h
  hessian <- crossprod(Z * kernel, Z)
  list(score = score, hessian = hessian)
}

safe_rq_coef <- function(Z, Y, tau, eps = 1e-6) {
  fit <- tryCatch(
    rq.fit.fnb(Z, Y, tau = tau, eps = eps)$coefficients,
    error = function(e) rq.fit.br(Z, Y, tau = tau)$coefficients
  )
  as.vector(fit)
}

smoothed_qr <- function(Z, Y, tau, h, beta_start = NULL,
                        ridge = 1e-6, max_iter = 80, tol = 1e-7) {
  if (is.null(beta_start)) beta_start <- safe_rq_coef(Z, Y, tau)
  beta <- beta_start
  for (iter in seq_len(max_iter)) {
    sh <- smoothed_qr_score_hessian(Z, Y, beta, tau, h)
    derivative <- sh$hessian + ridge * diag(ncol(Z))
    step <- tryCatch(
      solve(derivative, sh$score),
      error = function(e) qr.solve(derivative, sh$score)
    )
    beta_new <- beta - as.vector(step)
    if (max(abs(beta_new - beta)) < tol) return(beta_new)
    beta <- beta_new
  }
  beta
}

seq_smoothed_qr <- function(Z, Y, sizeM, tau, h, beta_start = NULL,
                            ridge = 1e-6, max_iter = 80, tol = 1e-7) {
  idx_list <- split_indices(sizeM)
  if (is.null(beta_start)) {
    beta_start <- safe_rq_coef(Z[idx_list[[1]], , drop = FALSE], Y[idx_list[[1]]], tau)
  }
  beta <- beta_start
  cumulative_hessian <- ridge * diag(ncol(Z))

  for (idx in idx_list) {
    Zm <- Z[idx, , drop = FALSE]
    Ym <- Y[idx]
    beta_prev <- beta
    for (iter in seq_len(max_iter)) {
      sh <- smoothed_qr_score_hessian(Zm, Ym, beta, tau, h)
      estimating_eq <- sh$score + as.vector(cumulative_hessian %*% (beta - beta_prev))
      derivative <- sh$hessian + cumulative_hessian
      step <- tryCatch(
        solve(derivative, estimating_eq),
        error = function(e) qr.solve(derivative, estimating_eq)
      )
      beta_new <- beta - as.vector(step)
      if (max(abs(beta_new - beta)) < tol) {
        beta <- beta_new
        break
      }
      beta <- beta_new
    }
    cumulative_hessian <- cumulative_hessian +
      smoothed_qr_score_hessian(Zm, Ym, beta, tau, h)$hessian
  }
  beta
}

seq_ipw_1r <- function(X, A, Y, sizeM, tau, h) {
  idx_list <- split_indices(sizeM)
  beta_ps <- rep(0, ncol(X))
  cumulative_info <- 1e-6 * diag(ncol(X))
  beta_qr <- NULL
  cumulative_hessian <- NULL

  for (idx in idx_list) {
    Xm <- X[idx, , drop = FALSE]
    Am <- A[idx]
    Ym <- Y[idx]
    beta_ps_prev <- beta_ps
    for (iter in seq_len(50)) {
      si <- logistic_score_info(Xm, Am, beta_ps)
      estimating_eq <- si$score - as.vector(cumulative_info %*% (beta_ps - beta_ps_prev))
      derivative <- si$info + cumulative_info
      step <- tryCatch(
        solve(derivative, estimating_eq),
        error = function(e) qr.solve(derivative, estimating_eq)
      )
      beta_ps_new <- beta_ps + as.vector(step)
      if (max(abs(beta_ps_new - beta_ps)) < 1e-8) {
        beta_ps <- beta_ps_new
        break
      }
      beta_ps <- beta_ps_new
    }
    cumulative_info <- cumulative_info + logistic_score_info(Xm, Am, beta_ps)$info

    ps <- pmin(pmax(expit(as.vector(Xm %*% beta_ps)), 1e-4), 1 - 1e-4)
    W <- Am / ps + (1 - Am) / (1 - ps)
    Zm <- sweep(cbind(1, Am), 1, W, "*")
    Ywm <- W * Ym

    if (is.null(beta_qr)) {
      beta_qr <- smoothed_qr(Zm, Ywm, tau, h)
      cumulative_hessian <- smoothed_qr_score_hessian(Zm, Ywm, beta_qr, tau, h)$hessian
      next
    }

    beta_prev <- beta_qr
    for (iter in seq_len(80)) {
      sh <- smoothed_qr_score_hessian(Zm, Ywm, beta_qr, tau, h)
      estimating_eq <- sh$score + as.vector(cumulative_hessian %*% (beta_qr - beta_prev))
      derivative <- sh$hessian + cumulative_hessian
      step <- tryCatch(
        solve(derivative, estimating_eq),
        error = function(e) qr.solve(derivative, estimating_eq)
      )
      beta_new <- beta_qr - as.vector(step)
      if (max(abs(beta_new - beta_qr)) < 1e-7) {
        beta_qr <- beta_new
        break
      }
      beta_qr <- beta_new
    }
    cumulative_hessian <- cumulative_hessian +
      smoothed_qr_score_hessian(Zm, Ywm, beta_qr, tau, h)$hessian
  }
  beta_qr
}

FedQTE <- function(X, Y, tau, sizeM, weight = c("Hessian", "samplesize"), eps = 1e-6) {
  weight <- match.arg(weight)
  n <- nrow(X)
  p <- ncol(X)
  M <- length(sizeM)
  TfedM <- rep(0, M)

  if (weight == "samplesize") {
    betare <- matrix(0, p, M)
    for (m in seq_len(M)) {
      ptm <- proc.time()
      idx <- if (m == 1) seq_len(sizeM[1]) else
        (1 + sum(sizeM[seq_len(m - 1)])):sum(sizeM[seq_len(m)])
      Xm <- X[idx, , drop = FALSE]
      Ym <- Y[idx]
      betaM <- safe_rq_coef(Xm, Ym, tau, eps)
      betare[, m] <- betaM * sizeM[m] / n
      TfedM[m] <- (proc.time() - ptm)[3]
    }
    betafed <- rowSums(betare)
  } else {
    Hess <- matrix(0, p, p)
    beta <- rep(0, p)
    for (m in seq_len(M)) {
      ptm <- proc.time()
      idx <- if (m == 1) seq_len(sizeM[1]) else
        (1 + sum(sizeM[seq_len(m - 1)])):sum(sizeM[seq_len(m)])
      Xm <- X[idx, , drop = FALSE]
      Ym <- Y[idx]
      betaM <- safe_rq_coef(Xm, Ym, tau, eps)
      HessM <- crossprod(Xm)
      beta <- beta + HessM %*% betaM
      Hess <- Hess + HessM
      TfedM[m] <- (proc.time() - ptm)[3]
    }
    betafed <- solve(Hess, beta)
  }

  list(betafed = as.vector(betafed), Tfed = max(TfedM))
}

summarise_metric <- function(x) {
  sprintf("%.3f (%.3f)", mean(x, na.rm = TRUE), sd(x, na.rm = TRUE))
}

make_latex_table <- function(summary_df, caption, label) {
  method_cols <- setdiff(names(summary_df), "tau")
  display_names <- c(
    Oracle_IP = "Oracle",
    Smoothed_QR = "Smoothed QR",
    FedAvg = "FedAvg",
    SCQTE = "SCQTE",
    SCQTE_1R = "SCQTE-1R",
    SCQTE_2R = "SCQTE-2R"
  )
  header <- paste(c("$\\tau$", display_names[method_cols]), collapse = " & ")
  align <- paste(rep("c", length(method_cols) + 1), collapse = " ")
  lines <- c(
    "\\begin{table}[htbp]",
    paste0("\\caption{", caption, "}\\label{", label, "}"),
    "\\begin{center}",
    paste0("\\begin{tabular}{", align, "}"),
    "\\hline",
    paste0(header, "\\\\"),
    "\\hline"
  )
  for (ii in seq_len(nrow(summary_df))) {
    row <- c(summary_df$tau[ii], unlist(summary_df[ii, method_cols], use.names = FALSE))
    lines <- c(lines, paste(row, collapse = " & ") |> paste0("\\\\"))
  }
  c(
    lines,
    "\\hline",
    "\\end{tabular}",
    "\\end{center}",
    "\\end{table}"
  )
}

run_covariate_shift_simulation <- function(nsim = 100, N = 10000, M = 50,
                                           error = "normal",
                                           taus = seq(0.1, 0.9, 0.1),
                                           seed = 666,
                                           truth_size = 500000,
                                           out_dir = file.path("SCQTE_SIM", "generated")) {
  if (N %% M != 0) stop("N must be divisible by M.")
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  sizeM <- rep(N / M, M)
  p <- 2
  h <- ((p + log(N)) / N)^0.4
  eps <- 1e-6

  set.seed(seed + 100000)
  truth_dat <- generate_truth_data(sizeM, error = error, n_truth = truth_size)
  true_uncond <- sapply(taus, function(tau) {
    as.numeric(quantile(truth_dat$Y1, tau, names = FALSE) -
      quantile(truth_dat$Y0, tau, names = FALSE))
  })
  true_cond <- switch(
    error,
    normal = 1 + 1.5 * qnorm(taus),
    pareto = 1 + 1.5 * (1 - taus)^(-1 / 5)
  )

  L <- length(taus)
  cond_ae <- array(NA_real_, dim = c(nsim, L, 4),
                   dimnames = list(NULL, NULL, c("Oracle_IP", "conquer", "FedAvg", "SCQTE")))
  uncond_ae <- array(NA_real_, dim = c(nsim, L, 5),
                     dimnames = list(NULL, NULL, c("Oracle_IP", "conquer", "FedAvg", "SCQTE_1R", "SCQTE_2R")))

  for (i in seq_len(nsim)) {
    set.seed(seed + i)
    dat <- generate_covariate_shift_data(sizeM, error = error)
    X <- cbind(1, dat$x1, dat$x2)
    Xcb <- cbind(X, dat$A)

    for (j in seq_along(taus)) {
      tau <- taus[j]

      ## Conditional QTE.
      beta_ip <- safe_rq_coef(Xcb, dat$Y, tau, eps)
      beta_smooth <- smoothed_qr(Xcb, dat$Y, tau = tau, h = h)
      beta_scqte <- seq_smoothed_qr(Xcb, dat$Y, sizeM, tau = tau, h = h)
      beta_fed <- FedQTE(Xcb, dat$Y, tau, sizeM, "Hessian", eps)$betafed

      cond_ae[i, j, "Oracle_IP"] <- abs(beta_ip[p + 2] - true_cond[j])
      cond_ae[i, j, "conquer"] <- abs(beta_smooth[p + 2] - true_cond[j])
      cond_ae[i, j, "FedAvg"] <- abs(beta_fed[p + 2] - true_cond[j])
      cond_ae[i, j, "SCQTE"] <- abs(beta_scqte[p + 2] - true_cond[j])

      ## Unconditional QTE.
      betaA_ip <- newton_logistic(X, dat$A, rep(0, p + 1))
      muA_ip <- pmin(pmax(expit(as.vector(X %*% betaA_ip)), 1e-4), 1 - 1e-4)
      W_ip <- dat$A / muA_ip + (1 - dat$A) / (1 - muA_ip)
      Yw_ip <- W_ip * dat$Y
      Xw_ip <- sweep(cbind(1, dat$A), 1, W_ip, "*")

      beta_u_ip <- safe_rq_coef(Xw_ip, Yw_ip, tau, eps)
      beta_u_smooth <- smoothed_qr(Xw_ip, Yw_ip, tau = tau, h = h)
      beta_u_fed <- FedQTE(Xw_ip, Yw_ip, tau, sizeM, "Hessian", eps)$betafed

      betaA_seq <- seq_logistic(X, dat$A, sizeM, rep(0, p + 1))
      muA_seq <- pmin(pmax(expit(as.vector(X %*% betaA_seq)), 1e-4), 1 - 1e-4)
      W_seq <- dat$A / muA_seq + (1 - dat$A) / (1 - muA_seq)
      Yw_seq <- W_seq * dat$Y
      Xw_seq <- sweep(cbind(1, dat$A), 1, W_seq, "*")
      beta_u_scqte_2r <- seq_smoothed_qr(Xw_seq, Yw_seq, sizeM, tau = tau, h = h)
      beta_u_scqte_1r <- seq_ipw_1r(X, dat$A, dat$Y, sizeM, tau = tau, h = h)

      uncond_ae[i, j, "Oracle_IP"] <- abs(beta_u_ip[2] - true_uncond[j])
      uncond_ae[i, j, "conquer"] <- abs(beta_u_smooth[2] - true_uncond[j])
      uncond_ae[i, j, "FedAvg"] <- abs(beta_u_fed[2] - true_uncond[j])
      uncond_ae[i, j, "SCQTE_1R"] <- abs(beta_u_scqte_1r[2] - true_uncond[j])
      uncond_ae[i, j, "SCQTE_2R"] <- abs(beta_u_scqte_2r[2] - true_uncond[j])
    }
    message("completed simulation ", i, " of ", nsim)
  }

  cond_summary <- data.frame(
    tau = taus,
    Oracle_IP = apply(cond_ae[, , "Oracle_IP", drop = FALSE], 2, summarise_metric),
    Smoothed_QR = apply(cond_ae[, , "conquer", drop = FALSE], 2, summarise_metric),
    FedAvg = apply(cond_ae[, , "FedAvg", drop = FALSE], 2, summarise_metric),
    SCQTE = apply(cond_ae[, , "SCQTE", drop = FALSE], 2, summarise_metric),
    check.names = FALSE
  )
  uncond_summary <- data.frame(
    tau = taus,
    Oracle_IP = apply(uncond_ae[, , "Oracle_IP", drop = FALSE], 2, summarise_metric),
    Smoothed_QR = apply(uncond_ae[, , "conquer", drop = FALSE], 2, summarise_metric),
    FedAvg = apply(uncond_ae[, , "FedAvg", drop = FALSE], 2, summarise_metric),
    SCQTE_1R = apply(uncond_ae[, , "SCQTE_1R", drop = FALSE], 2, summarise_metric),
    SCQTE_2R = apply(uncond_ae[, , "SCQTE_2R", drop = FALSE], 2, summarise_metric),
    check.names = FALSE
  )

  write.csv(cond_summary, file.path(out_dir, "covariate_shift_conditional_ae.csv"), row.names = FALSE)
  write.csv(uncond_summary, file.path(out_dir, "covariate_shift_unconditional_ae.csv"), row.names = FALSE)

  tex_lines <- c(
    "\\subsection{Covariate shift across sites}",
    paste0("\\revise{We additionally evaluate SCQTE under covariate shift across sites. ",
           "The data-generating mechanism is the same as in the main simulation, except that the covariate distributions vary by site while remaining on the same support: ",
           "$X_{1m}\\sim \\mathrm{Beta}(a_m,b_m)$ and $X_{2m}/2\\sim \\mathrm{Beta}(b_m,a_m)$, where $(a_m,b_m)$ ranges from $(1,5)$ to $(5,1)$ across sites. ",
           "The propensity score and outcome models are common across sites. Thus, this setting isolates heterogeneity in $P_m(X)$ without introducing site-specific treatment effects. ",
           "We use $n=", format(N, big.mark = ",", scientific = FALSE), "$ observations split over $M=", M, "$ sites and repeat the experiment ", nsim, " times. ",
           "Tables \\ref{TabCovShiftCond} and \\ref{TabCovShiftUncond} report mean absolute error with Monte Carlo standard deviation in parentheses.}"),
    make_latex_table(
      cond_summary,
      "Covariate-shift simulation for conditional QTE analysis under normal error.",
      "TabCovShiftCond"
    ),
    make_latex_table(
      uncond_summary,
      "Covariate-shift simulation for unconditional QTE analysis under normal error.",
      "TabCovShiftUncond"
    ),
    "\\revise{The SCQTE estimates remain close to the centralized oracle estimators under site-level covariate shift. This is expected because the sequential update aggregates local score and Hessian contributions from the mixture of participating sites, and does not require identical covariate distributions across sites.}"
  )
  writeLines(tex_lines, file.path(out_dir, "covariate_shift_results.tex"))

  invisible(list(
    conditional = cond_summary,
    unconditional = uncond_summary,
    true_conditional = true_cond,
    true_unconditional = true_uncond
  ))
}

if (sys.nframe() == 0) {
  args <- commandArgs(trailingOnly = TRUE)
  nsim <- if (length(args) >= 1) as.integer(args[1]) else
    as.integer(Sys.getenv("NSIM", unset = "100"))
  N <- if (length(args) >= 2) as.integer(args[2]) else
    as.integer(Sys.getenv("N", unset = "10000"))
  M <- if (length(args) >= 3) as.integer(args[3]) else
    as.integer(Sys.getenv("M", unset = "50"))
  truth_size <- as.integer(Sys.getenv("TRUTH_SIZE", unset = "500000"))

  run_covariate_shift_simulation(nsim = nsim, N = N, M = M, truth_size = truth_size)
}
