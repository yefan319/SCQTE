## Illustrative doubly robust inverse-estimating-equation simulation for QTE.
##
## This is not the current SCQTE estimator.  It demonstrates how an augmented
## inverse estimating equation for the potential-outcome CDF can recover QTEs
## when either the propensity score or the conditional CDF model is correctly
## specified.

expit <- function(x) {
  1 / (1 + exp(-x))
}

clip_prob <- function(x, eps = 1e-4) {
  pmin(pmax(x, eps), 1 - eps)
}

generate_data <- function(n, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  x1 <- runif(n, 0, 1)
  x2 <- runif(n, 0, 2)
  ps <- expit(-0.5 + 0.5 * x1 + 0.5 * x2)
  a <- rbinom(n, 1, ps)
  eps0 <- rnorm(n)
  eps1 <- rnorm(n)
  y0 <- 1 + x1 + x2 + (1 + x1) * eps0
  y1 <- 2 + x1 + x2 + (2.5 + x1) * eps1
  y <- ifelse(a == 1, y1, y0)
  data.frame(Y = y, A = a, X1 = x1, X2 = x2, Y0 = y0, Y1 = y1, ps_true = ps)
}

propensity_a <- function(dat, a, correct = TRUE) {
  if (correct) {
    ps <- dat$ps_true
  } else {
    ps <- expit(-0.5 + 0.5 * dat$X1)
  }
  ps <- clip_prob(ps)
  if (a == 1) ps else 1 - ps
}

conditional_cdf_matrix <- function(dat, a, theta_grid, correct = TRUE) {
  if (correct) {
    mu <- if (a == 1) 2 + dat$X1 + dat$X2 else 1 + dat$X1 + dat$X2
    sig <- if (a == 1) 2.5 + dat$X1 else 1 + dat$X1
  } else {
    mu <- if (a == 1) 2 + dat$X1 else 1 + dat$X1
    sig <- if (a == 1) 2.75 else 1.25
  }
  z <- outer(theta_grid, mu, "-")
  z <- sweep(z, 2, sig, "/")
  t(pnorm(z))
}

invert_cdf <- function(theta_grid, cdf_grid, tau) {
  cdf_grid <- cummax(pmin(pmax(cdf_grid, 0), 1))
  if (all(cdf_grid < tau)) return(max(theta_grid))
  if (all(cdf_grid >= tau)) return(min(theta_grid))
  approx(cdf_grid, theta_grid, xout = tau, ties = "ordered", rule = 2)$y
}

estimate_potential_quantile <- function(dat, a, tau, theta_grid,
                                        ps_correct = TRUE,
                                        cdf_correct = TRUE,
                                        method = c("aipw_iee", "ipw")) {
  method <- match.arg(method)
  pa <- propensity_a(dat, a, correct = ps_correct)
  trt <- as.numeric(dat$A == a)
  ind <- outer(dat$Y, theta_grid, "<=") + 0

  if (method == "ipw") {
    cdf_grid <- colMeans(trt * ind / pa)
  } else {
    m <- conditional_cdf_matrix(dat, a, theta_grid, correct = cdf_correct)
    cdf_grid <- colMeans(trt * (ind - m) / pa + m)
  }

  invert_cdf(theta_grid, cdf_grid, tau)
}

estimate_qte <- function(dat, taus, theta_grid, ps_correct, cdf_correct, method) {
  vapply(taus, function(tau) {
    q1 <- estimate_potential_quantile(dat, 1, tau, theta_grid, ps_correct,
                                      cdf_correct, method)
    q0 <- estimate_potential_quantile(dat, 0, tau, theta_grid, ps_correct,
                                      cdf_correct, method)
    q1 - q0
  }, numeric(1))
}

make_truth <- function(taus, oracle_n = 1000000, seed = 98765) {
  oracle <- generate_data(oracle_n, seed)
  vapply(taus, function(tau) {
    as.numeric(quantile(oracle$Y1, tau, names = FALSE) -
                 quantile(oracle$Y0, tau, names = FALSE))
  }, numeric(1))
}

format_num <- function(x) sprintf("%.3f", x)

write_latex_table <- function(summary_df, out_file) {
  scenario_label <- c(
    both_correct = "PS correct, CDF correct",
    ps_wrong_cdf_correct = "PS wrong, CDF correct",
    ps_correct_cdf_wrong = "PS correct, CDF wrong",
    both_wrong = "PS wrong, CDF wrong"
  )
  summary_df$Scenario <- scenario_label[summary_df$scenario]
  summary_df$Method <- ifelse(summary_df$method == "aipw_iee", "AIPW-IEE", "IPW")
  keep <- summary_df[summary_df$tau %in% c(0.25, 0.5, 0.75), ]
  avg <- aggregate(cbind(abs_bias, mae) ~ scenario + method + Scenario + Method,
                   data = summary_df, FUN = mean)
  avg$tau <- "Average"
  keep$tau <- as.character(keep$tau)
  tab <- rbind(
    keep[, c("Scenario", "Method", "tau", "abs_bias", "mae")],
    avg[, c("Scenario", "Method", "tau", "abs_bias", "mae")]
  )
  tab$scenario_order <- match(tab$Scenario, scenario_label)
  tab$method_order <- match(tab$Method, c("AIPW-IEE", "IPW"))
  tab$tau_order <- match(tab$tau, c("0.25", "0.5", "0.75", "Average"))
  tab <- tab[order(tab$scenario_order, tab$method_order, tab$tau_order), ]

  lines <- c(
    "\\begin{table}[htbp]",
    "\\caption{Illustrative inverse-estimating-equation simulation for unconditional QTE under nuisance-model misspecification.}",
    "\\label{TabDRIEE}",
    "\\begin{center}",
    "\\footnotesize",
    "\\begin{tabular}{l l c c c}",
    "\\hline",
    "Scenario & Method & $\\tau$ & $|$Bias$|$ & AE\\\\",
    "\\hline"
  )
  body <- apply(tab, 1, function(row) {
    paste(row[["Scenario"]], row[["Method"]], row[["tau"]],
          format_num(as.numeric(row[["abs_bias"]])),
          format_num(as.numeric(row[["mae"]])), sep = " & ")
  })
  body <- paste0(body, "\\\\")
  lines <- c(lines, body, "\\hline", "\\end{tabular}", "\\end{center}", "\\end{table}")
  writeLines(lines, out_file)
}

run_dr_iee_simulation <- function(nsim = 300, n = 3000,
                                  taus = c(0.25, 0.5, 0.75),
                                  grid_n = 401,
                                  seed = 20260617,
                                  oracle_n = 1000000,
                                  out_dir = file.path("SCQTE_SIM", "generated")) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  truth <- make_truth(taus, oracle_n = oracle_n, seed = seed + 500000)
  oracle <- generate_data(oracle_n, seed + 600000)
  theta_grid <- seq(quantile(c(oracle$Y0, oracle$Y1), 0.002, names = FALSE),
                    quantile(c(oracle$Y0, oracle$Y1), 0.998, names = FALSE),
                    length.out = grid_n)

  scenarios <- list(
    both_correct = c(TRUE, TRUE),
    ps_wrong_cdf_correct = c(FALSE, TRUE),
    ps_correct_cdf_wrong = c(TRUE, FALSE),
    both_wrong = c(FALSE, FALSE)
  )
  methods <- c("aipw_iee", "ipw")
  rows <- vector("list", nsim * length(scenarios) * length(methods) * length(taus))
  idx <- 1

  for (s in seq_len(nsim)) {
    dat <- generate_data(n, seed + s)
    for (scenario in names(scenarios)) {
      sc <- scenarios[[scenario]]
      for (method in methods) {
        est <- estimate_qte(dat, taus, theta_grid,
                            ps_correct = sc[1],
                            cdf_correct = sc[2],
                            method = method)
        for (j in seq_along(taus)) {
          rows[[idx]] <- data.frame(
            replicate = s,
            scenario = scenario,
            method = method,
            tau = taus[j],
            estimate = est[j],
            truth = truth[j],
            bias = est[j] - truth[j],
            abs_error = abs(est[j] - truth[j])
          )
          idx <- idx + 1
        }
      }
    }
    if (s %% 25 == 0) message("completed ", s, " of ", nsim)
  }

  raw <- do.call(rbind, rows)
  summary_df <- aggregate(cbind(bias, abs_error) ~ scenario + method + tau,
                          data = raw, FUN = mean)
  names(summary_df)[names(summary_df) == "abs_error"] <- "mae"
  summary_df$abs_bias <- abs(summary_df$bias)

  write.csv(raw, file.path(out_dir, "dr_iee_qte_raw.csv"), row.names = FALSE)
  write.csv(summary_df, file.path(out_dir, "dr_iee_qte_summary.csv"), row.names = FALSE)
  write_latex_table(summary_df, file.path(out_dir, "dr_iee_qte_results.tex"))

  invisible(list(raw = raw, summary = summary_df))
}

if (sys.nframe() == 0) {
  args <- commandArgs(trailingOnly = TRUE)
  get_arg <- function(prefix, default) {
    hit <- grep(paste0("^", prefix, "="), args, value = TRUE)
    if (length(hit)) sub(paste0("^", prefix, "="), "", hit[1]) else default
  }
  nsim <- as.integer(get_arg("--nsim", "300"))
  n <- as.integer(get_arg("--n", "3000"))
  oracle_n <- as.integer(get_arg("--oracle-n", "1000000"))
  run_dr_iee_simulation(nsim = nsim, n = n, oracle_n = oracle_n)
}
