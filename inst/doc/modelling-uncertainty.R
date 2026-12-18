## ----compare------------------------------------------------------------------
library(FuzzyR)
exact <- tipper()
approximate <- convertfis(
  exact, "s2n", fuzzification.method = "gauss",
  fuzzification.params = 1, firing.method = "tnorm.min.max"
)
scores <- cbind(service = c(0, 2, 5, 8, 10), food = 5)
point <- as.numeric(evalfis(scores, exact))
spread <- as.numeric(evalfis(scores, approximate))
round(cbind(scores, point, spread), 2)

## ----narrower-----------------------------------------------------------------
narrow <- convertfis(exact, "s2n", fuzzification.method = "gauss",
                     fuzzification.params = 0.5)
delta <- as.numeric(evalfis(scores, narrow)) - point
round(cbind(scores, change = delta), 2)
stopifnot(max(abs(delta[c(2, 4)] - c(1.14, -1.14))) < 0.02)

## ----match, fig.width=6.2, fig.height=3.8, fig.align="center", fig.cap="The exact match is the small point at 2. The highest shared grade lies between the two centres."----
axis_x <- seq(0, 10, by = 0.01)
reading <- genmf("gaussmf", c(1, 2))
label <- genmf("gaussmf", c(1.5, 5))
overlap <- fuzzy.tnorm(min, reading, label)
joint <- as.numeric(evalmf(axis_x, overlap))
exact_match <- as.numeric(evalmf(2, label))
best <- which.max(joint)
approx_match <- as.numeric(fuzzy.firing(min, reading, label, 0, 10))

plot(axis_x, joint, type = "n", ylim = c(0, 1.05), las = 1,
     xlab = "Service score", ylab = "Grade")
polygon(c(0, axis_x, 10), c(0, joint, 0), col = "#ACD9E3", border = NA)
lines(axis_x, as.numeric(evalmf(axis_x, reading)), lwd = 2, col = "#14627A")
lines(axis_x, as.numeric(evalmf(axis_x, label)), lwd = 2, lty = 2, col = "#64449B")
points(c(2, axis_x[best]), c(exact_match, joint[best]), col = "#B34715", pch = 19)
legend("topright", c("Reading", "Good"), col = c("#14627A", "#64449B"),
       lty = 1:2, lwd = 2, bty = "n")
round(c(exact = exact_match, approximate = approx_match,
        location = axis_x[best]), 3)
stopifnot(abs(approx_match - max(joint)) < 0.001)

## ----firing-------------------------------------------------------------------
methods <- c("tnorm.min.max", "tnorm.prod.max",
             "tnorm.min.defuzz.centroid", "similarity.set")
strengths <- vapply(methods, function(method) {
  as.numeric(evalmf(2, "gaussmf", c(1.5, 5, 1), "gauss", 1,
                    method, c(0, 10)))
}, numeric(1))
round(strengths, 3)
stopifnot(abs(strengths[1] - approx_match) < 0.001)

## ----bounds-------------------------------------------------------------------
good <- genmf("it2gbellmf", c(1, 2, 1.5, 5))
values <- 3:7
grades <- as.matrix(evalmf(values, good))
round(cbind(score = values, lower = grades[, 1], upper = grades[, 2]), 3)

## ----footprint, fig.width=6.2, fig.height=3.6, fig.align="center", fig.cap="The shaded band shows the range of grades for good service. The vertical segment marks a score of four."----
x <- seq(0, 10, length.out = 201)
bounds <- as.matrix(evalmf(x, good))
plot(x, bounds[, 2], type = "n", ylim = c(0, 1.05), las = 1,
     xlab = "Service score", ylab = "Membership in good")
polygon(c(x, rev(x)), c(bounds[, 1], rev(bounds[, 2])),
        col = "#ACD9E3", border = NA)
matlines(x, bounds, lty = c(2, 1), col = "#14627A", lwd = 2)
segments(4, grades[2, 1], 4, grades[2, 2], col = "#B34715", lwd = 3)
legend("topright", c("Upper", "Lower"), lty = 1:2, col = "#14627A",
       lwd = 2, bty = "n")

## ----inspect------------------------------------------------------------------
both <- it2tipper()
lapply(both$input, function(v) {
  list(name = v$name, range = v$range, method = v$fuzzification.method)
})
as.numeric(evalfis(c(5, 5), both))

