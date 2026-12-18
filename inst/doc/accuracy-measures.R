## ----monthly-data-------------------------------------------------------------
library(FuzzyR)

passengers <- as.numeric(AirPassengers)
i <- 13:length(passengers)
monthly <- cbind(last_month = passengers[i - 1],
                 last_year  = passengers[i - 12],
                 actual     = passengers[i])
test_rows <- tail(seq_len(nrow(monthly)), 12)
train <- monthly[-test_rows, ]
test <- monthly[test_rows, ]
rownames(test) <- month.abb
head(test, 3)

## ----forecast-----------------------------------------------------------------
inputs <- c("last_month", "last_year")
spec <- fis.builder(
  x.range = t(apply(train[, inputs], 2, range)),
  input.num = 2, input.mf.num = c(2, 2),
  input.mf.type = "T1", rule.which = 1:4
)
model <- anfis.optimise(
  anfis.builder(spec), data.trn = train, epoch.total = 5,
  stepsize = 0.01, method = c("gradient", "lse")
)
forecast <- as.numeric(anfis.eval(model, test[, inputs]))
actual <- test[, "actual"]
seasonal <- test[, "last_year"]
round(cbind(actual, forecast, seasonal), 1)

## ----score--------------------------------------------------------------------
scale_mase <- mean(abs(train[, "actual"] - train[, "last_year"]))
stopifnot(length(forecast) == length(actual),
          length(seasonal) == length(actual),
          all(is.finite(c(forecast, actual, seasonal))),
          is.finite(scale_mase), scale_mase > 0)

scores <- fuzzyr.accuracy(f = forecast, y = actual, f.ref = seasonal,
                          scale.mase = scale_mase)
reference <- fuzzyr.accuracy(f = seasonal, y = actual, f.ref = seasonal,
                             scale.mase = scale_mase)
round(rbind(ANFIS = scores, Seasonal = reference), 3)

## ----check-scores-------------------------------------------------------------
error <- abs(actual - forecast)
ref_error <- abs(actual - seasonal)
by_hand <- c(MAE = mean(error), RMSE = sqrt(mean(error^2)),
             MASE = mean(error) / scale_mase)
stopifnot(isTRUE(all.equal(by_hand, scores[names(by_hand)])))
round(by_hand, 3)

## ----shortfall----------------------------------------------------------------
month.abb[actual > forecast]

## ----monthly-errors, fig.width=6.4, fig.height=4, fig.align="center", fig.cap="Each line connects two errors for the same month. The lower symbol marks the better forecast. March is the only month when the seasonal forecast wins."----
m <- seq_along(actual)
plot(m, error, type = "n", ylim = c(0, 85), xaxt = "n", las = 1,
     xlab = "Month in 1960", ylab = "Absolute error (thousands)")
axis(1, at = m, labels = month.abb, cex.axis = 0.8)
segments(m, error, m, ref_error, col = "grey70", lwd = 2)
points(m, error, pch = 16, col = "#14627A", cex = 1.2)
points(m, ref_error, pch = 17, col = "#B34715", cex = 1.2)
legend("topleft", c("ANFIS", "Seasonal"), pch = c(16, 17),
       col = c("#14627A", "#B34715"), horiz = TRUE, bty = "n")

## ----bounded-error------------------------------------------------------------
total_error <- error + ref_error
share <- ifelse(total_error == 0, 0.5, error / total_error)
average_share <- mean(share)
umbrae <- average_share / (1 - average_share)
stopifnot(isTRUE(all.equal(umbrae, scores[["uMbRAE"]])))
round(c(mean_share = average_share, UMBRAE = umbrae,
        ratio_of_MAEs = mean(error) / mean(ref_error)), 3)

## ----zeros--------------------------------------------------------------------
miss <- fuzzyr.accuracy(f = 1, y = 0, f.ref = 0)
tie <- fuzzyr.accuracy(f = 0, y = 0, f.ref = 0)
rbind(miss, tie)

## ----change-benchmark---------------------------------------------------------
previous <- test[, "last_month"]
new_scores <- fuzzyr.accuracy(forecast, actual, previous, scale_mase)
columns <- c("MAE", "MASE", "uMbRAE")
round(rbind(vs_seasonal = scores, vs_previous = new_scores)[, columns], 3)

previous_scores <- fuzzyr.accuracy(previous, actual, seasonal, scale_mase)
round(rbind(Seasonal = reference, Previous = previous_scores)[,
      c("MAE", "RMSE")], 2)

