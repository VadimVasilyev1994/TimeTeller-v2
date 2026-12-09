# --- Tests for cov_estimate = 'smooth' (harmonic mean curve, kernel-smoothed covariance) ---

n_times <- length(unique(bjarn_data$time %% 24))
n_harm  <- min(3, floor((n_times - 1) / 2))

tt_smooth <- suppressMessages(quiet(train_model(
  exp_matrix = bjarn_data$expr_mat,
  genes      = bjarn_data$probes_used,
  group_1    = bjarn_data$group,
  time       = bjarn_data$time,
  log_thresh = -5,
  cov_estimate = 'smooth', smooth_harmonics = n_harm, smooth_bandwidth = 3
)))

test_that("smooth estimation returns valid results", {
  res <- tt_smooth$Train_Data$Results_df
  expect_equal(tt_smooth$Projections$Cov_Method, 'smooth')
  expect_equal(nrow(res), ncol(bjarn_data$expr_mat))
  expect_true(all(res$Theta >= 0 & res$Theta <= 1))
  expect_true(all(res$time_1st_peak >= 0 & res$time_1st_peak < 24, na.rm = TRUE))
})

test_that("smooth covariances are positive semi-definite at every training time point", {
  fitted <- tt_smooth$Projections$Fitted_MVN_Original
  num_PC <- tt_smooth$PC_Num
  min_eig <- apply(fitted[(num_PC + 1):(num_PC + num_PC^2), , , drop = FALSE], c(2, 3),
                   function(s) min(eigen(matrix(s, nrow = num_PC), symmetric = TRUE, only.values = TRUE)$values))
  expect_true(all(min_eig > -1e-10))
})

test_that("smooth estimation refuses more harmonics than the time points support", {
  expect_error(suppressMessages(quiet(train_model(
    exp_matrix = bjarn_data$expr_mat, genes = bjarn_data$probes_used, group_1 = bjarn_data$group,
    time = bjarn_data$time, log_thresh = -5, cov_estimate = 'smooth', smooth_harmonics = n_times
  ))), "time points")
})

test_that("an unknown cov_estimate is rejected", {
  expect_error(suppressMessages(quiet(train_model(
    exp_matrix = bjarn_data$expr_mat, genes = bjarn_data$probes_used, group_1 = bjarn_data$group,
    time = bjarn_data$time, log_thresh = -5, cov_estimate = 'something'
  ))), "cov_estimate must be one of")
})
