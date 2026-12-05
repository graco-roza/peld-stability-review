period_date <- function(month) as.Date(paste0(month, "-01"))
calendar_index <- function(date) as.integer(format(date, "%Y")) * 12L + as.integer(format(date, "%m")) - 1L
calendar_data <- function(month) {
  date <- period_date(month)
  data.frame(date, year = calendar_index(date) / 12 - 2000, season = factor(format(date, "%m")))
}

# Bartlett HAC covariance with weights based on the actual elapsed calendar
# months. Survey gaps stay in the time axis and have no residual/product term.
calendar_hac <- function(model, date, lag) {
  design <- model.matrix(model)
  stopifnot(nrow(design) == length(date), qr(design)$rank == ncol(design))
  scores <- design * residuals(model)
  distance <- abs(outer(calendar_index(date), calendar_index(date), "-"))
  weights <- pmax(1 - distance / (lag + 1), 0)
  bread <- solve(crossprod(design))
  bread %*% crossprod(scores, weights %*% scores) %*% bread *
    (nrow(design) / df.residual(model))
}

fit_trend <- function(series, metric, lag = if (metric %in% c("turnover", "shift", "switched")) 24 else 12) {
  df <- data.frame(series[c("date", "year", "season")], response = series[[metric]])
  df <- droplevels(df[is.finite(df$response), ])
  stopifnot(nrow(df) > 3L)
  ols <- lm(response ~ year, data = df)
  seasonal <- lm(response ~ year + season, data = df)
  V <- calendar_hac(seasonal, df$date, lag)
  ols_ci <- confint(ols, "year")
  adjusted <- unname(coef(seasonal)["year"])
  se <- sqrt(V["year", "year"])
  df_res <- df.residual(seasonal)
  critical <- qt(0.975, df_res)
  p <- 2 * pt(abs(adjusted / se), df = df_res, lower.tail = FALSE)
  trend <- data.frame(
    n = nrow(df), range_low = min(df$response), range_high = max(df$response),
    slope = unname(coef(ols)["year"]), lower = ols_ci[1], upper = ols_ci[2],
    p = coef(summary(ols))["year", "Pr(>|t|)"], r2 = summary(ols)$r.squared,
    seasonal_slope = adjusted, seasonal_lower = adjusted - critical * se,
    seasonal_upper = adjusted + critical * se, seasonal_p = p
  )
  dates <- seq(min(df$date), max(df$date), by = "month")
  grid <- calendar_data(format(dates, "%Y-%m"))
  predictions <- cbind(grid, as.data.frame(predict(ols, grid, interval = "confidence")))
  list(observed = df, prediction = predictions, trend = trend)
}
