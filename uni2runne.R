#!/usr/bin/env Rscript
# 01_univariate_weather_full_then_cv10.R
# FULL univariate first, then 10-fold CV.
# No trial×strip random intercept. Adds weather covariates (wind/temp/humidity), not standardised.

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr); library(stringr)
  library(nimble); library(nimbleHMC); library(coda)
})

# -------------------------- settings --------------------------
bands_hz <- c(16, 31.5, 63, 125, 250, 500, 1000, 2000, 4000, 8000)
B <- length(bands_hz)

resume_cv <- TRUE  # skip folds with existing predictions

# Full fit
full_chains  <- 3
full_niter   <- 20000
full_nburnin <- 6000
full_thin    <- 5

# CV
K_folds      <- 10
cv_chains    <- 3
cv_niter     <- 16000
cv_nburnin   <- 5000
cv_thin      <- 5

cv_max_eval_draws <- 1200

hmc_type <- "NUTS"
set.seed(1)

nimbleOptions(enableDerivs = TRUE)
nimbleOptions(buildModelDerivs = TRUE)
nimbleOptions(allowDynamicIndexing = TRUE)

# -------------------------- paths --------------------------
resolve_path <- function(x) {
  if (file.exists(x)) return(x)
  alt <- file.path("/mnt/data", x)
  if (file.exists(alt)) return(alt)
  stop("Cannot find file: ", x)
}

aru_path <- if (file.exists("aru_octave_featuresS.csv") || file.exists("/mnt/data/aru_octave_featuresS.csv")) {
  resolve_path("aru_octave_featuresS.csv")
} else resolve_path("aru_octave_features.csv")

meter_path <- resolve_path("meter_prepared.csv")
sens_path  <- resolve_path("sensitivities.csv")

out_dir <- "out_calibration_weather"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(out_dir, "full_univariate"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(out_dir, "cv_univariate"), showWarnings = FALSE, recursive = TRUE)

full_dir <- file.path(out_dir, "full_univariate")

sink(file.path(full_dir, "session_info_univariate.txt"))
cat("Date:", as.character(Sys.time()), "\n")
cat("nimble:", as.character(packageVersion("nimble")), "\n")
cat("nimbleHMC:", as.character(packageVersion("nimbleHMC")), "\n")
sink()

# -------------------------- weather table (as provided) --------------------------
# trial_base values in data are like: airport, backyard, lrt, road, construction, industrial, park (and pb/playback)
weather_tbl <- tibble::tribble(
  ~trial_base,     ~wind1, ~temp1, ~humid1, ~wind2, ~temp2, ~humid2,
  "lrt",            14.8,   22.7,    45.7,    9.6,   21.6,    50.8,
  "airport",         5.2,   23.4,    43.5,    7.1,   23.8,    38.5,
  "backyard",        0.0,   20.9,    43.8,    0.0,   20.8,    51.8,
  "road",            2.9,   16.8,    52.8,    0.0,   20.8,    43.8,
  "construction",    0.0,   19.2,    47.4,    0.0,   19.8,    46.4,
  "industrial",      1.7,   20.3,    43.5,    1.7,   21.7,    44.4,
  "park",            0.0,   22.7,    41.7,    1.9,   22.1,    37.8
)

# -------------------------- helpers --------------------------
parse_aru_hz <- function(col) {
  x <- str_remove(col, "^dbfs_") |> str_remove("Hz$") |> str_replace_all("p", ".")
  suppressWarnings(as.numeric(x))
}
parse_meter_hz <- function(col) {
  x <- str_trim(col)
  if (str_detect(x, "kHz$")) return(suppressWarnings(as.numeric(str_remove(x, " kHz$"))) * 1000)
  suppressWarnings(as.numeric(str_remove(x, " Hz$")))
}

rmse <- function(x) sqrt(mean(x^2, na.rm = TRUE))
mae  <- function(x) mean(abs(x), na.rm = TRUE)

summarise_metrics <- function(df, group_vars) {
  df %>%
    group_by(across(all_of(group_vars))) %>%
    summarise(
      n = n(),
      rmse = sqrt(mean((meter_db - pred_meter_db)^2)),
      mae  = mean(abs(meter_db - pred_meter_db)),
      .groups = "drop"
    ) %>% arrange(desc(rmse))
}

combine_draws <- function(draws_list) do.call(rbind, draws_list)

# -------------------------- data prep (drop Playback/pb) --------------------------
aru   <- read_csv(aru_path, show_col_types = FALSE)
meter <- read_csv(meter_path, show_col_types = FALSE)
sens  <- read_csv(sens_path, show_col_types = FALSE)

meter_band_cols <- c("16 Hz","31.5 Hz","63 Hz","125 Hz","250 Hz","500 Hz","1 kHz","2 kHz","4 kHz","8 kHz")
meter_band_cols <- meter_band_cols[meter_band_cols %in% names(meter)]
stopifnot(length(meter_band_cols) == 10)

meter_long <- meter %>%
  mutate(
    Trial = as.character(Trial),
    trial_base = tolower(str_replace(Trial, "_[0-9]+$", "")),
    strip = suppressWarnings(as.integer(str_extract(Trial, "(?<=_)[0-9]+$"))),
    Timestamp = as.POSIXct(Timestamp, tz = "UTC"),
    recording_within_trial = if ("MeterSegment" %in% names(.)) as.integer(MeterSegment) else NA_integer_
  ) %>%
  filter(!grepl("^playback", trial_base)) %>%
  group_by(trial_base, strip) %>%
  arrange(Timestamp, .by_group = TRUE) %>%
  mutate(recording_within_trial = ifelse(is.na(recording_within_trial), row_number(), recording_within_trial)) %>%
  ungroup() %>%
  pivot_longer(all_of(meter_band_cols), names_to = "band_col", values_to = "meter_db") %>%
  mutate(band_hz = vapply(band_col, parse_meter_hz, numeric(1))) %>%
  filter(band_hz %in% bands_hz) %>%
  select(trial_base, strip, recording_within_trial, band_hz, meter_db)

aru_db_cols <- names(aru)[str_detect(names(aru), "^dbfs_") & str_detect(names(aru), "Hz$")]
stopifnot(length(aru_db_cols) > 0)

aru_long <- aru %>%
  { if ("status" %in% names(.)) filter(., status == "ok") else . } %>%
  mutate(
    trial_base = tolower(as.character(trial)),
    strip = as.integer(strip),
    aru_model = tolower(as.character(aru_model)),
    recording_within_trial = as.integer(recording_within_trial)
  ) %>%
  filter(!(trial_base %in% c("pb", "playback"))) %>%
  filter(!grepl("^playback", trial_base)) %>%
  pivot_longer(all_of(aru_db_cols), names_to = "band_col", values_to = "aru_dbfs") %>%
  mutate(band_hz = vapply(band_col, parse_aru_hz, numeric(1))) %>%
  filter(band_hz %in% bands_hz) %>%
  select(file, trial_base, strip, aru_model, recording_within_trial, band_hz, aru_dbfs)

sens2 <- sens %>%
  transmute(
    strip = as.integer(strip),
    aru_model = tolower(as.character(model)),
    sensitivity_db = rowMeans(cbind(as.numeric(sensitivityL), as.numeric(sensitivityR)), na.rm = TRUE)
  ) %>% distinct()

dat_long <- aru_long %>%
  inner_join(meter_long, by = c("trial_base","strip","recording_within_trial","band_hz")) %>%
  left_join(sens2, by = c("strip","aru_model")) %>%
  left_join(weather_tbl, by = "trial_base") %>%
  mutate(
    # apply piecewise weather by minute index
    wind  = ifelse(recording_within_trial <= 2, wind1,  wind2),
    temp  = ifelse(recording_within_trial <= 2, temp1,  temp2),
    humid = ifelse(recording_within_trial <= 2, humid1, humid2)
  ) %>%
  filter(is.finite(aru_dbfs), is.finite(meter_db), is.finite(sensitivity_db),
         is.finite(wind), is.finite(temp), is.finite(humid)) %>%
  mutate(
    band = as.integer(factor(band_hz, levels = bands_hz)),
    aru_model = factor(aru_model),
    model_id = as.integer(aru_model),
    trial_group = factor(paste0(trial_base, "_", strip))
  )

if (nrow(dat_long) == 0) stop("No matched ARU↔meter rows after filtering.")
write_csv(dat_long, file.path(out_dir, "model_data_long_weather_noTrialRE.csv"))

model_levels <- levels(dat_long$aru_model)

# -------------------------- univariate model (NO trial RE, with weather) --------------------------
code_univ <- nimbleCode({
  for (b in 1:B) {
    alpha[b] ~ dnorm(0, sd = 50)
    beta[b]  ~ dnorm(1, sd = 5)
    log_sigma_band[b] ~ dnorm(log(3), sd = 1)
    sigma_band[b] <- exp(log_sigma_band[b])
  }

  delta ~ dnorm(0, sd = 5)   # sensitivity slope

  # weather slopes (not standardised)
  theta_wind  ~ dnorm(0, sd = 2)
  theta_temp  ~ dnorm(0, sd = 2)
  theta_humid ~ dnorm(0, sd = 2)

  for (m in 1:M) gamma_raw[m] ~ dnorm(0, sd = 20)
  for (m in 1:M) gamma[m] <- gamma_raw[m] - gamma_raw[1]

  for (i in 1:N) {
    y[i] ~ dnorm(mu[i], sd = sigma_band[band[i]])
    mu[i] <- alpha[band[i]] +
             beta[band[i]] * x[i] +
             delta * s[i] +
             gamma[model[i]] +
             theta_wind  * wind[i] +
             theta_temp  * temp[i] +
             theta_humid * humid[i]
  }
})

make_inits_univ <- function(B, M) list(
  alpha = rnorm(B, 0, 10),
  beta  = rnorm(B, 1, 0.2),
  delta = rnorm(1, 0, 0.2),
  theta_wind  = rnorm(1, 0, 0.2),
  theta_temp  = rnorm(1, 0, 0.2),
  theta_humid = rnorm(1, 0, 0.2),
  gamma_raw = rnorm(M, 0, 2),
  log_sigma_band = rnorm(B, log(3), 0.5)
)

fit_univ_train <- function(train_df, nchains, niter, nburnin, thin) {
  N <- nrow(train_df); M <- length(model_levels)

  constants <- list(
    N = N, B = B, M = M,
    band  = as.integer(train_df$band),
    model = as.integer(train_df$model_id)
  )
  data <- list(
    y = as.numeric(train_df$meter_db),
    x = as.numeric(train_df$aru_dbfs),
    s = as.numeric(train_df$sensitivity_db),
    wind  = as.numeric(train_df$wind),
    temp  = as.numeric(train_df$temp),
    humid = as.numeric(train_df$humid)
  )

  fit <- nimbleHMC(
    code = code_univ,
    constants = constants,
    data = data,
    inits = replicate(nchains, make_inits_univ(B, M), simplify = FALSE),
    type = hmc_type,
    monitors = c("alpha","beta","delta","theta_wind","theta_temp","theta_humid",
                 "gamma_raw","sigma_band"),
    thin = thin, niter = niter, nburnin = nburnin, nchains = nchains,
    samples = TRUE, summary = TRUE, WAIC = FALSE,
    samplesAsCodaMCMC = FALSE
  )

  par_names <- rownames(fit$summary$all.chains)
  draws <- fit$samples
  draws <- lapply(draws, function(m) { colnames(m) <- par_names; m })

  list(fit = fit, draws = draws, train_df = train_df)
}

predict_univ <- function(test_df, post_mat, max_draws = 1200) {
  D_all <- nrow(post_mat)
  D <- min(D_all, max_draws)
  if (D < D_all) post_mat <- post_mat[sample.int(D_all, D), , drop = FALSE]

  pn <- colnames(post_mat)
  alpha <- post_mat[, grep("^alpha\\[", pn), drop=FALSE]
  beta  <- post_mat[, grep("^beta\\[",  pn), drop=FALSE]
  gamma_raw <- post_mat[, grep("^gamma_raw\\[", pn), drop=FALSE]
  gamma <- sweep(gamma_raw, 1, gamma_raw[,1], FUN="-")

  delta <- post_mat[, "delta"]
  thw  <- post_mat[, "theta_wind"]
  tht  <- post_mat[, "theta_temp"]
  thh  <- post_mat[, "theta_humid"]

  band  <- as.integer(test_df$band)
  model <- as.integer(test_df$model_id)
  x <- as.numeric(test_df$aru_dbfs)
  s <- as.numeric(test_df$sensitivity_db)
  w <- as.numeric(test_df$wind)
  t <- as.numeric(test_df$temp)
  h <- as.numeric(test_df$humid)
  y <- as.numeric(test_df$meter_db)

  mu_bar <- numeric(length(y))
  rmse_draw <- numeric(D)
  mae_draw  <- numeric(D)

  for (d in seq_len(D)) {
    mu <- alpha[d, band] +
      beta[d, band] * x +
      delta[d] * s +
      gamma[d, model] +
      thw[d] * w + tht[d] * t + thh[d] * h

    mu_bar <- mu_bar + mu / D
    r <- y - mu
    rmse_draw[d] <- sqrt(mean(r^2))
    mae_draw[d]  <- mean(abs(r))
  }

  pred_df <- test_df %>% mutate(pred_meter_db = mu_bar, resid_db = meter_db - pred_meter_db)
  list(pred_df = pred_df, rmse_draw = rmse_draw, mae_draw = mae_draw)
}

# -------------------------- 1) FULL first --------------------------
message("Fitting FULL univariate (weather, no trial RE) ...")
full_res <- tryCatch({
  fit_univ_train(dat_long, full_chains, full_niter, full_nburnin, full_thin)
}, error = function(e) {
  writeLines(paste("FULL univariate failed:", conditionMessage(e)),
             file.path(full_dir, "ERROR_full_univariate.txt"))
  NULL
})
if (is.null(full_res)) quit(status = 0)

draws_full <- full_res$draws
save(draws_full, file = file.path(full_dir, "draws_univariate_full.RData"))
saveRDS(draws_full, file.path(full_dir, "draws_univariate_full.rds"))
saveRDS(full_res$fit, file.path(full_dir, "fit_univariate_full.rds"))
write_csv(as.data.frame(full_res$fit$summary$all.chains),
          file.path(full_dir, "summary_univariate_full.csv"))

mcmc_list <- mcmc.list(lapply(draws_full, mcmc))
gd <- gelman.diag(mcmc_list, multivariate = FALSE)
writeLines(capture.output(gd), file.path(full_dir, "gelman_diag.txt"))

# In-sample posterior-mean predictions (no u)
post <- combine_draws(draws_full)
pn <- colnames(post)

alpha_mean <- colMeans(post[, grep("^alpha\\[", pn), drop=FALSE])
beta_mean  <- colMeans(post[, grep("^beta\\[",  pn), drop=FALSE])
gamma_raw_mean <- colMeans(post[, grep("^gamma_raw\\[", pn), drop=FALSE])
gamma_mean <- gamma_raw_mean - gamma_raw_mean[1]

delta_mean <- mean(post[, "delta"])
thw_mean   <- mean(post[, "theta_wind"])
tht_mean   <- mean(post[, "theta_temp"])
thh_mean   <- mean(post[, "theta_humid"])

df_full <- full_res$train_df

mu_hat <- alpha_mean[df_full$band] +
  beta_mean[df_full$band] * df_full$aru_dbfs +
  delta_mean * df_full$sensitivity_db +
  gamma_mean[df_full$model_id] +
  thw_mean * df_full$wind + tht_mean * df_full$temp + thh_mean * df_full$humid

pred_full <- df_full %>% mutate(pred_meter_db = mu_hat, resid_db = meter_db - pred_meter_db)
write_csv(pred_full, file.path(full_dir, "predictions_in_sample.csv"))

write_csv(tibble(n=nrow(pred_full), rmse=rmse(pred_full$resid_db), mae=mae(pred_full$resid_db)),
          file.path(full_dir, "metrics_overall.csv"))
write_csv(summarise_metrics(pred_full, c("band_hz")), file.path(full_dir, "metrics_by_band.csv"))
write_csv(summarise_metrics(pred_full, c("aru_model")), file.path(full_dir, "metrics_by_model.csv"))
write_csv(summarise_metrics(pred_full, c("band_hz","aru_model")), file.path(full_dir, "metrics_by_band_model.csv"))
write_csv(summarise_metrics(pred_full, c("trial_group")), file.path(full_dir, "metrics_by_trial.csv"))

message("Full univariate saved; starting CV10 ...")

# -------------------------- 2) CV10 --------------------------
trial_groups <- levels(dat_long$trial_group)
set.seed(42)
fold_id_by_trial <- sample(rep(seq_len(K_folds), length.out = length(trial_groups)))
names(fold_id_by_trial) <- trial_groups

dat_long_cv <- dat_long %>% mutate(fold = fold_id_by_trial[as.character(trial_group)])

cv_overall <- list()
cv_pred_all <- list()
cv_by_band <- list()
cv_by_model <- list()
cv_by_band_model <- list()
cv_by_trial <- list()

for (k in seq_len(K_folds)) {
  message("CV fold ", k, "/", K_folds)
  fold_dir <- file.path(out_dir, "cv_univariate", sprintf("fold_%02d", k))
  dir.create(fold_dir, showWarnings = FALSE, recursive = TRUE)

  pred_path <- file.path(fold_dir, "predictions.csv")
  if (resume_cv && file.exists(pred_path)) {
    message("  skipping fold ", k, " (already has predictions.csv)")
    next
  }

  train_df <- dat_long_cv %>% filter(fold != k) %>% select(-fold)
  test_df  <- dat_long_cv %>% filter(fold == k) %>% select(-fold)

  saveRDS(list(train_df=train_df, test_df=test_df), file.path(fold_dir, "data_split.rds"))

  fit_obj <- tryCatch({
    fit_univ_train(train_df, cv_chains, cv_niter, cv_nburnin, cv_thin)
  }, error = function(e) {
    writeLines(paste("Fold failed:", conditionMessage(e)), file.path(fold_dir, "ERROR_fold.txt"))
    NULL
  })
  if (is.null(fit_obj)) next

  draws <- fit_obj$draws
  save(draws, file = file.path(fold_dir, "draws_univariate.RData"))
  saveRDS(draws, file.path(fold_dir, "draws_univariate.rds"))
  saveRDS(fit_obj$fit, file.path(fold_dir, "fit_univariate.rds"))
  write_csv(as.data.frame(fit_obj$fit$summary$all.chains), file.path(fold_dir, "summary_univariate.csv"))

  mcmc_list <- mcmc.list(lapply(draws, mcmc))
  gd <- gelman.diag(mcmc_list, multivariate = FALSE)
  writeLines(capture.output(gd), file.path(fold_dir, "gelman_diag.txt"))

  post <- combine_draws(draws)
  pred_obj <- predict_univ(test_df, post, cv_max_eval_draws)
  pred_df <- pred_obj$pred_df

  write_csv(pred_df, pred_path)
  saveRDS(list(rmse_draw=pred_obj$rmse_draw, mae_draw=pred_obj$mae_draw),
          file.path(fold_dir, "error_draws.rds"))

  overall <- tibble(
    fold = k, n = nrow(pred_df),
    rmse = rmse(pred_df$meter_db - pred_df$pred_meter_db),
    mae  = mae(pred_df$meter_db - pred_df$pred_meter_db),
    rmse_q05 = unname(quantile(pred_obj$rmse_draw, 0.05)),
    rmse_q50 = unname(quantile(pred_obj$rmse_draw, 0.50)),
    rmse_q95 = unname(quantile(pred_obj$rmse_draw, 0.95)),
    mae_q05  = unname(quantile(pred_obj$mae_draw,  0.05)),
    mae_q50  = unname(quantile(pred_obj$mae_draw,  0.50)),
    mae_q95  = unname(quantile(pred_obj$mae_draw,  0.95))
  )

  cv_overall[[k]] <- overall
  cv_pred_all[[k]] <- pred_df
  cv_by_band[[k]] <- summarise_metrics(pred_df, c("band_hz")) %>% mutate(fold = k)
  cv_by_model[[k]] <- summarise_metrics(pred_df, c("aru_model")) %>% mutate(fold = k)
  cv_by_band_model[[k]] <- summarise_metrics(pred_df, c("band_hz","aru_model")) %>% mutate(fold = k)
  cv_by_trial[[k]] <- summarise_metrics(pred_df, c("trial_group")) %>% mutate(fold = k)

  write_csv(bind_rows(cv_overall), file.path(out_dir, "cv_univariate_overall_RUNNING.csv"))
  write_csv(bind_rows(cv_pred_all), file.path(out_dir, "cv_univariate_predictions_all_RUNNING.csv"))
}

write_csv(bind_rows(cv_overall), file.path(out_dir, "cv_univariate_overall.csv"))
write_csv(bind_rows(cv_pred_all), file.path(out_dir, "cv_univariate_predictions_all.csv"))
write_csv(bind_rows(cv_by_band), file.path(out_dir, "cv_univariate_by_band.csv"))
write_csv(bind_rows(cv_by_model), file.path(out_dir, "cv_univariate_by_model.csv"))
write_csv(bind_rows(cv_by_band_model), file.path(out_dir, "cv_univariate_by_band_model.csv"))
write_csv(bind_rows(cv_by_trial), file.path(out_dir, "cv_univariate_by_trial.csv"))

saveRDS(list(overall = bind_rows(cv_overall),
             by_band = bind_rows(cv_by_band),
             by_model = bind_rows(cv_by_model),
             by_band_model = bind_rows(cv_by_band_model),
             by_trial = bind_rows(cv_by_trial)),
        file.path(out_dir, "cv_univariate_metrics.rds"))

message("Univariate weather/noTrialRE FULL+CV done. Outputs in: ", out_dir)
