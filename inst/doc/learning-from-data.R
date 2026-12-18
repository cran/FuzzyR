## ----observations-------------------------------------------------------------
library(FuzzyR)

inputs <- c("Sepal.Length", "Petal.Width")
flowers <- as.matrix(iris[, c(inputs, "Petal.Length")])
head(flowers, 3)

## ----split--------------------------------------------------------------------
validation_rows <- seq(4, nrow(flowers), by = 5)
test_rows <- seq(5, nrow(flowers), by = 5)

train <- flowers[-c(validation_rows, test_rows), ]
validation <- flowers[validation_rows, ]
test <- flowers[test_rows, ]

## ----ranges-------------------------------------------------------------------
bounds <- t(apply(train[, inputs], 2, range))
bounds

## ----initialise---------------------------------------------------------------
system_spec <- fis.builder(
  x.range = bounds,
  input.num = 2,
  input.mf.num = c(2, 2),
  input.mf.type = "T1",
  rule.which = 1:4
)
initial <- anfis.builder(system_spec)

## ----fit----------------------------------------------------------------------
fitted_model <- anfis.optimise(
  initial,
  data.trn = train,
  data.chk = validation,
  opt.by = "err.chk",
  epoch.total = 5,
  stepsize = 0.01,
  method = c("gradient", "lse")
)

## ----compare------------------------------------------------------------------
linear_model <- lm(Petal.Length ~ Sepal.Length + Petal.Width,
                   data = as.data.frame(train))

x_test <- test[, inputs, drop = FALSE]
observed <- test[, "Petal.Length"]
linear <- predict(linear_model, newdata = as.data.frame(x_test))
predicted <- as.numeric(anfis.eval(fitted_model, x_test))

rmse <- function(actual, estimate) sqrt(mean((actual - estimate)^2))
round(c(linear = rmse(observed, linear),
        ANFIS = rmse(observed, predicted)), 3)

## ----errors, fig.width=5, fig.height=4.6, fig.align="center", fig.cap="Each point is a test flower. The circled point has the largest absolute error."----
limits <- range(observed, predicted)
worst <- which.max(abs(predicted - observed))
plot(observed, predicted, xlim = limits, ylim = limits, asp = 1,
     pch = 19, col = "#14627A", las = 1,
     xlab = "Measured petal length (cm)",
     ylab = "Predicted petal length (cm)")
abline(a = 0, b = 1, lty = 2, col = "grey40")
points(observed[worst], predicted[worst], pch = 1, cex = 2,
       col = "#B34715", lwd = 2)

## ----new-flower---------------------------------------------------------------
new_flower <- cbind(Sepal.Length = 6, Petal.Width = 1.3)
round(as.numeric(anfis.eval(fitted_model, new_flower)), 2)

## ----evaluation---------------------------------------------------------------
measures <- c("MAE", "RMSE")
summary_scores <- rbind(
  regression = fuzzyr.accuracy(linear, observed, linear)[measures],
  ANFIS = fuzzyr.accuracy(predicted, observed, linear)[measures]
)
round(summary_scores, 3)
wins <- abs(predicted - observed) < abs(linear - observed)
c(ANFIS_closer = sum(wins), total = length(wins))
stopifnot(sum(wins) > 0, sum(wins) < length(wins),
          abs(summary_scores["ANFIS", "RMSE"] - rmse(observed, predicted)) < 1e-6)

