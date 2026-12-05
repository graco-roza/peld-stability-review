cases <- read_local("matching-cases")
z <- read_local("instability-complete-schema")
regional <- read_local("regional-instability")
flow_available <- nzchar(Sys.getenv("PELD_VALIDATED_DISCHARGE", ""))
hydrology <- if (flow_available) "validated_discharge_30d" else "basin_precipitation_proxy"
source_predictors <- c("difference_salinity", "difference_temperature",
                       if (flow_available) "difference_discharge_30" else "difference_rain_mm")
predictor_labels <- c("salinity_difference", "temperature_difference",
                      if (flow_available) "log_discharge_difference" else "log_precipitation_proxy_difference")
continuous <- c("salinity_x", "temperature_x", "hydrology_x")

prep_env <- function(d, response, suffix = "", site_field = "station") {
  covariates <- paste0(source_predictors, suffix)
  value <- paste0(response, suffix)
  if (!nrow(d) || !all(c(covariates, value) %in% names(d))) return(data.table())
  data.table(y = d[[value]], month = d$month, year = d$year, month_id = d$month_id,
    station = d[[site_field]], salinity_x = d[[covariates[1]]],
    temperature_x = d[[covariates[2]]], hydrology_x = d[[covariates[3]]])
}
env_complete <- function(d) Reduce("&", lapply(d[, c("y", continuous), with = FALSE], is.finite))

response_family <- function(metric) {
  if (startsWith(metric, "ses_")) "identity"
  else if (metric %in% c("richness","aggregate")) "log_response"
  else "fractional_logit"
}
# Construct a fixed full model from training data. Seasonal and station
# coefficients are common controls in the season-only and full regressions.
fit_env <- function(d, metric, full, quadratic = FALSE) {
  spec <- response_family(metric)
  if (nrow(d) < 12L || uniqueN(d$y) < 2L) return(NULL)
  d <- copy(d)
  if (full) {
    centre <- vapply(continuous, function(x) mean(d[[x]]), numeric(1L))
    spread <- vapply(continuous, function(x) sd(d[[x]]), numeric(1L))
    if (any(!is.finite(spread) | spread < 1e-10)) return(NULL)
    for (v in continuous) d[, (v) := (get(v) - centre[[v]]) / spread[[v]]]
  }
  d[, month_factor := factor(month)]
  d[, station_factor := factor(station)]
  terms <- c(if (uniqueN(d$month) > 1L) "month_factor",
             if (uniqueN(d$station) > 1L) "station_factor",
             if (full) continuous,
             if (full && quadratic) paste0("I(", continuous, "^2)"))
  f <- if (length(terms)) reformulate(terms) else ~1
  X <- model.matrix(f, d)
  if (nrow(X) - ncol(X) < 5L || qr(X)$rank < ncol(X)) return(NULL)
  y <- d$y
  if (spec == "fractional_logit") {
    if (any(y < -1e-9 | y > 1 + 1e-9)) return(NULL)
    glm <- suppressWarnings(glm.fit(X, pmin(1, pmax(0, y)), family = quasibinomial()))
    if (!isTRUE(glm$converged) || any(!is.finite(glm$coefficients))) return(NULL)
    beta <- glm$coefficients
    smear <- 1
  } else {
    y_model <- if (spec == "log_response") log1p(y) else y
    linear <- lm.fit(X, y_model)
    beta <- linear$coefficients
    smear <- if (spec == "log_response") mean(exp(linear$residuals)) else 1
  }
  list(beta = beta, smear = smear, formula = f, spec = spec, full = full,
       centre = if (full) centre else NULL, spread = if (full) spread else NULL,
       month = levels(d$month_factor), station = levels(d$station_factor))
}

predict_env <- function(model, new) {
  pred <- rep(NA_real_, nrow(new))
  if (is.null(model)) return(pred)
  valid <- new$month %in% model$month & new$station %in% model$station
  if (!any(valid)) return(pred)
  d <- copy(new[valid])
  d[, `:=`(month_factor = factor(month, levels = model$month),
           station_factor = factor(station, levels = model$station))]
  if (model$full) for (v in continuous) d[, (v) := (get(v) - model$centre[[v]]) / model$spread[[v]]]
  X <- model.matrix(model$formula, d)
  eta <- drop(X %*% model$beta)
  pred[valid] <- switch(model$spec,
    fractional_logit = plogis(eta), log_response = exp(eta) * model$smear - 1, identity = eta)
  pred
}

rho_env <- function(a, b, na, nb, metric) {
  season_a <- fit_env(a, metric, FALSE); season_b <- fit_env(b, metric, FALSE)
  env_a <- fit_env(a, metric, TRUE); env_b <- fit_env(b, metric, TRUE)
  pa <- predict_env(season_a, na); pb <- predict_env(season_b, nb)
  fa <- predict_env(env_a, na); fb <- predict_env(env_b, nb)
  cbind(season_a = na$y - pa, season_b = nb$y - pb, full_a = na$y - fa, full_b = nb$y - fb)
}
rho_delta <- function(r) {
  r <- r[complete.cases(r), , drop = FALSE]
  season <- safe_cor(r[,1], r[,2])
  full <- safe_cor(r[,3], r[,4])
  c(season = season, full = full, delta = season - full)
}

environment_associations <- list()
full_models <- list()
for (scope in c("station_fixed", "regional_fixed")) {
  pool <- if (scope == "station_fixed") z[group %chin% group_order & !(group == "fish" & station == "MARAMBAIA")]
    else regional
  pool <- pool[resolution == "species" & lag == 12L]
  for (g in group_order) {
    d <- pool[group == g]
    if (!nrow(d)) next
    if (!"protocol" %in% names(d)) d[, protocol := "fixed_regional"]
    for (p in unique(d$protocol)) for (mt in core_metrics) {
      panel <- d[protocol == p]
      x <- prep_env(panel, mt)
      if (nrow(x)) x <- x[env_complete(x)]
      n <- length(unique(x$month_id))
      yrs <- length(unique(x$year))
      support <- support_state(n, yrs)
      fit <- if (support == "eligible") fit_env(x, mt, TRUE) else NULL
      estimates <- rep(NA_real_, length(continuous))
      limits <- matrix(NA_real_, nrow = 2L, ncol = length(continuous))
      curved <- rep(NA_real_, length(continuous))
      residual_ac <- NA_real_
      valid_boot <- 0L
      if (!is.null(fit)) {
        estimates <- fit$beta[continuous]
        fitted <- predict_env(fit, x)
        residual_ac <- dep(x$y - fitted, x, 12L)
        draws <- vapply(year_draws(x$year, 2L, 299L), function(i) {
          bootstrap <- fit_env(x[i], mt, TRUE)
          if (is.null(bootstrap)) return(rep(NA_real_, length(continuous)))
          # Express the resample coefficients per original-panel SD.
          bootstrap$beta[continuous] * fit$spread / bootstrap$spread
        }, numeric(length(continuous)))
        limits <- apply(draws, 1, ci)
        valid_boot <- sum(is.finite(draws[1, ]))
        if (n >= 100L && yrs >= 10L) {
          check <- fit_env(x, mt, TRUE, quadratic = TRUE)
          if (!is.null(check)) curved <- check$beta[paste0("I(", continuous, "^2)")]
        }
        full_models[[paste(g,p,scope,mt,sep="/")]] <- fit
      }
      environment_associations[[length(environment_associations)+1L]] <- data.table(group = g, protocol = p, scope, metric = mt,
         hydrology, predictor = predictor_labels, coefficient = estimates, low = limits[1, ], high = limits[2, ],
         scale = response_family(mt), quadratic_sensitivity = curved, distinct_months = n, years = yrs,
         observations = nrow(x), station_count = length(unique(x$station)), residual_year_lag = residual_ac,
         bootstrap_valid = valid_boot, support = if (is.null(fit) && support == "eligible") "rank/variance gate" else support)
    }
  }
}

environment_pairs <- list()
environment_cv <- list()
for (key in names(cases)) {
  case <- cases[[key]]
  if (case$resolution != "species" || case$lag != 12L || case$scope == "station_unbalanced") next
  d <- case$matched
  for (mt in core_metrics) {
    a <- prep_env(d, mt, "_a", "site_pair")
    b <- prep_env(d, mt, "_b", "site_pair")
    valid <- if (nrow(a) && nrow(b)) env_complete(a) & env_complete(b) else logical()
    a <- a[valid]; b <- b[valid]
    n <- length(unique(a$month_id))
    yrs <- length(unique(a$year))
    support <- support_state(n, yrs)
    vals <- c(season = NA_real_, full = NA_real_, delta = NA_real_)
    valid_boot <- 0L
    intervals <- matrix(NA_real_, nrow = 2L, ncol = 3L)
    cv <- vals
    cv_ci <- intervals
    n_holdout <- n_year_holdout <- 0L
    if (support == "eligible") {
      fit <- rho_env(a, b, a, b, mt)
      vals <- rho_delta(fit)
      if (all(is.finite(vals))) {
        boot <- vapply(year_draws(a$year, 2L, 299L), function(i) {
          rho_delta(rho_env(a[i], b[i], a[i], b[i], mt))
        }, numeric(3L))
        intervals <- apply(boot, 1, ci)
        valid_boot <- sum(is.finite(boot[3, ]))
      }
      # Hold out complete contiguous calendar blocks; all stations and both
      # taxa move together. Standardization and smearing use training only.
      folds <- (a$year - min(a$year)) %/% 3L
      held <- matrix(NA_real_, nrow(a), 4L)
      for (fold in unique(folds)) {
        i <- folds == fold
        # A one-year guard on both sides avoids sharing either endpoint of an
        # annual change across training and test. Ineligible folds stay missing.
        train <- a$year < min(a$year[i]) - 1L | a$year > max(a$year[i]) + 1L
        if (length(unique(a$year[train])) < 3L || length(unique(a$month_id[train])) < 20L) next
        held[i, ] <- rho_env(a[train], b[train], a[i], b[i], mt)
      }
      observed <- which(complete.cases(held))
      n_holdout <- uniqueN(a$month_id[observed])
      n_year_holdout <- uniqueN(a$year[observed])
      if (support_state(n_holdout, n_year_holdout) == "eligible") {
        cv <- rho_delta(held[observed, , drop = FALSE])
        boots <- vapply(year_draws(a$year[observed], 2L, 399L),
          function(i) rho_delta(held[observed[i], , drop = FALSE]), numeric(3L))
        cv_ci <- apply(boots, 1L, ci)
      }
    }
    environment_pairs[[length(environment_pairs)+1L]] <- data.table(group_a = case$g1, group_b = case$g2,
      scope = case$scope, metric = mt, hydrology, distinct_months = n, years = yrs, observations = nrow(a),
      season_only = vals["season"], season_low = intervals[1,1], season_high = intervals[2,1],
      environment_adjusted = vals["full"], environment_low = intervals[1,2], environment_high = intervals[2,2],
      delta_rho = vals["delta"], low = intervals[1,3], high = intervals[2,3], bootstrap_valid = valid_boot,
      support = if (support == "eligible" && !is.finite(vals["delta"])) "rank/variance gate" else support)
    environment_cv[[length(environment_cv)+1L]] <- data.table(group_a = case$g1, group_b = case$g2, scope = case$scope,
      metric = mt, hydrology, distinct_months = n_holdout, years = n_year_holdout,
      season_only = cv["season"], environment_adjusted = cv["full"], delta_rho = cv["delta"],
      low = cv_ci[1,3], high = cv_ci[2,3], validation = "3 contiguous calendar years; 1-year guard; CI conditional on held-out predictions")
  }
}
emit(rbindlist(environment_associations), "environmental-coefficients")
emit(rbindlist(environment_pairs), "environmental-concordance")
emit(rbindlist(environment_cv), "environmental-heldout")
save_local(full_models, "environment-model-objects")
# Daily-site sensitivities require the same verified exposure station or a
# spatially certified daily series. Never substitute Porto Rei for other sites.
coverage <- fread(file.path(out, "environment-coverage.csv"))
emit(data.table(window_days = c(7L,30L,90L),
   co_located_daily_water_events = sum(coverage$porto_rei_30_day),
   verified_daily_discharge_supplied = flow_available,
   decision = if (sum(coverage$porto_rei_30_day) == 0L)
     "Daily salinity and temperature not co-located under both published station coordinate encodings; primary uses archived event values"
   else "Review site-specific temporal exposure before model substitution"), "environment-window-sensitivity")
