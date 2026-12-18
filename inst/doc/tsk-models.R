## ----setup, include=FALSE-----------------------------------------------------
knitr::opts_chunk$set(fig.width = 6.2, fig.height = 3.8, fig.align = "center")

## ----model--------------------------------------------------------------------
library(FuzzyR)
model <- tipper.tsk()
showrule(model)
lapply(model$input, function(x) x$range)

## ----equations----------------------------------------------------------------
labels <- model$output[[1]]$mf
coef_table <- t(vapply(labels, function(x) x$params, numeric(3)))
rownames(coef_table) <- vapply(labels, function(x) x$name, character(1))
colnames(coef_table) <- c("base", "service", "food")
coef_table

meal <- c(service = 5, food = 8)
local_tip <- as.numeric(coef_table %*% c(1, meal))
local_tip

## ----grades-------------------------------------------------------------------
model$input[[1]]$mf[[2]]$params
grades <- function(variable, score) {
  vapply(variable$mf, function(label) {
    as.numeric(evalmf(score, label$type, label$params))
  }, numeric(1))
}
service <- grades(model$input[[1]], meal[1])
food <- grades(model$input[[2]], meal[2])
round(service, 4)
round(food, 4)

## ----blend--------------------------------------------------------------------
strength <- c(service[1] * food[1], service[2], service[3] * food[2])
share <- strength / sum(strength)
parts <- cbind(strength, share, local_tip, contribution = share * local_tip)
rownames(parts) <- rownames(coef_table)
round(parts, 5)
blended <- sum(parts[, "contribution"])
prediction <- as.numeric(evalfis(meal, model))
round(c(by_hand = blended, model = prediction), 4)
stopifnot(abs(sum(share) - 1) < 1e-6, abs(blended - prediction) < 1e-4)

## ----revise-------------------------------------------------------------------
revised <- model
revised$output[[1]]$mf[[2]]$params[1] <- 12
increase <- as.numeric(evalfis(meal, revised)) - prediction
round(c(expected = 2 * share[2], actual = increase), 4)
stopifnot(abs(increase - 2 * share[2]) < 1e-4)

## ----curve, fig.cap="For a fixed food score of 8, the increase tracks the share of the good-service rule."----
orders <- cbind(service = seq(0, 10, by = 0.1), food = 8)
delta <- as.numeric(evalfis(orders, revised)) - as.numeric(evalfis(orders, model))
plot(orders[, 1], delta, type = "l", lwd = 2, col = "#14627A",
     xlab = "Service score", ylab = "Increase (percentage points)",
     ylim = c(0, 2.1), las = 1)
abline(h = 2, col = "grey55", lty = 2)
points(5, increase, pch = 19, col = "#B34715")

## ----network------------------------------------------------------------------
network <- anfis.builder(model)
from_network <- as.numeric(anfis.eval(network, orders))
direct <- as.numeric(evalfis(orders, model))
stopifnot(max(abs(direct - from_network)) < 1e-4)

## ----layers-------------------------------------------------------------------
x <- matrix(meal, nrow = 1)
inputs <- anfis.LI.eval(network, x)
matches <- anfis.L1.eval(network, inputs, x)
firing <- anfis.L2.eval(network, matches)
equations <- anfis.L4.mf.eval(network, x)
selected <- anfis.L2.which(network, firing, equations)
weights <- anfis.L3.eval(network, firing, selected)
pieces <- anfis.L4.eval(weights, equations)
result <- anfis.L5.eval(pieces)
round(cbind(by_hand = share, network = unlist(weights)), 5)
stopifnot(max(abs(share - unlist(weights))) < 1e-4,
          abs(as.numeric(result) - prediction) < 1e-4)

