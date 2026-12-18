## ----setup, include=FALSE-----------------------------------------------------
knitr::opts_chunk$set(fig.width = 6.2, fig.height = 3.8, fig.align = "center")

## ----split--------------------------------------------------------------------
library(FuzzyR)

inputs <- c("Sepal.Length", "Petal.Width")
target <- "Petal.Length"
flowers <- as.matrix(iris[, c(inputs, target)])
validation_rows <- seq(4, nrow(flowers), by = 5)
test_rows <- seq(5, nrow(flowers), by = 5)
train <- flowers[-c(validation_rows, test_rows), ]
validation <- flowers[validation_rows, ]
test <- flowers[test_rows, ]

stopifnot(nrow(train) == 90, nrow(validation) == 30, nrow(test) == 30,
          !any(validation_rows %in% test_rows))
bounds <- t(apply(train[, inputs], 2, range))
bounds

## ----build--------------------------------------------------------------------
initialise <- function(type) {
  parameters <- lapply(seq_len(nrow(bounds)), function(i) {
    centres <- bounds[i, ]
    width <- diff(centres) / 2
    if (type == "T1") {
      cbind(width, 1, centres)
    } else {
      cbind(0.9 * width, 1.1 * width, 1, centres)
    }
  })
  spec <- fis.builder(
    x.range = bounds, input.num = 2, input.mf.num = c(2, 2),
    input.mf.type = type, rule.which = 1:4, params.ante = parameters,
    defuzzMethod = "KM"
  )
  anfis.builder(spec)
}

initial <- list(T1 = initialise("T1"), IT2 = initialise("IT2"))
stopifnot(identical(initial$T1$rule, initial$IT2$rule))

## ----training-----------------------------------------------------------------
fit_one <- function(model) {
  anfis.optimise(
    model, data.trn = train, data.chk = validation, opt.by = "err.chk",
    epoch.total = 5, stepsize = 0.01, method = c("gradient", "lse")
  )
}
models <- lapply(initial, fit_one)

## ----selection----------------------------------------------------------------
predict_both <- function(data) {
  x <- data[, inputs, drop = FALSE]
  sapply(models, function(model) as.numeric(anfis.eval(model, x)))
}

score <- function(predictions, observed) {
  stopifnot(nrow(predictions) == length(observed),
            all(is.finite(predictions)), all(is.finite(observed)))
  t(apply(predictions, 2, function(f) {
    fuzzyr.accuracy(f, observed)[c("RMSE", "MAE")]
  }))
}

validation_scores <- score(predict_both(validation), validation[, target])
round(validation_scores, 3)
selected <- names(which.min(validation_scores[, "RMSE"]))
selected

## ----check-selection----------------------------------------------------------
best <- sapply(models, function(model) min(model$RMSE_MIN_ROUTE))
stopifnot(max(abs(best - validation_scores[, "RMSE"])) < 1e-6)

## ----inspect------------------------------------------------------------------
widths <- seq(0.1, 2.5, by = 0.01)
probe <- cbind(Sepal.Length = 6, Petal.Width = widths)
narrow <- function(model) {
  readings <- anfis.LI.eval(model, probe)
  grades <- anfis.L1.eval(model, readings, probe)[[3]]
  colnames(grades) <- c("Lower", "Upper")
  stopifnot(all(grades >= 0 & grades <= 1),
            all(grades[, "Lower"] <= grades[, "Upper"]))
  grades
}

before <- narrow(initial$IT2)
after <- narrow(models$IT2)

## ----fitted-labels, fig.cap="The shaded band shows the starting grades for narrow petals. Both fitted edges almost coincide with the original edges."----
colours <- c("#14627A", "#B34715")
plot(widths, before[, 1], type = "n", ylim = c(0, 1), las = 1,
     xlab = "Petal width (cm)", ylab = "Membership in narrow")
polygon(c(widths, rev(widths)), c(before[, 1], rev(before[, 2])),
        col = "#ACD9E3", border = NA)
matlines(widths, after, lty = 1:2, col = colours, lwd = 2)
legend("topright", c("Fitted lower", "Fitted upper"), col = colours,
       lty = 1:2, lwd = 2, bty = "n")

## ----compare-grades-----------------------------------------------------------
i <- which.min(abs(widths - 1.3))
round(rbind(before = before[i, ], after = after[i, ]), 4)

## ----movement, fig.cap="Negative values show where the fitted grade falls below its starting value. The two dots mark a petal width of 1.3 cm."----
change <- 1000 * (after - before)
matplot(widths, change, type = "l", col = colours, lty = 1:2, lwd = 2,
        xlab = "Petal width (cm)", ylab = "Change in grade (thousandths)",
        ylim = range(0, change), las = 1)
abline(h = 0, col = "grey60")
points(rep(widths[i], 2), change[i, ], col = colours, pch = 19)
legend("bottomright", colnames(change), col = colours, lty = 1:2,
       lwd = 2, bty = "n")

## ----report-------------------------------------------------------------------
predictions <- predict_both(test)
observed <- test[, target]
test_scores <- score(predictions, observed)
round(test_scores, 3)

errors <- abs(predictions - observed)
stopifnot(max(abs(colMeans(errors) - test_scores[, "MAE"])) < 1e-6,
          max(abs(sqrt(colMeans(errors^2)) - test_scores[, "RMSE"])) < 1e-6)

## ----paired-errors------------------------------------------------------------
gain <- errors[, "T1"] - errors[, "IT2"]
c(T1_closer = sum(gain < 0), IT2_closer = sum(gain > 0), ties = sum(gain == 0))
cases <- c(which.min(gain), which.max(gain))
round(cbind(iris_row = test_rows, observed, predictions, gain)[cases, ], 3)

