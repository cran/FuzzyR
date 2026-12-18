## ----setup, include=FALSE-----------------------------------------------------
knitr::opts_chunk$set(fig.width = 6.2, fig.height = 3.8, fig.align = "center")

## ----original-----------------------------------------------------------------
library(FuzzyR)

grade <- function(x, mf) as.numeric(evalmf(x, mf))
restaurant <- tipper()
label <- restaurant$input[[1]]$mf[[2]]
label$name
label$params
original <- genmf(label$type, label$params)
round(grade(4, original), 2)

## ----shapes-------------------------------------------------------------------
triangle <- genmf("trimf", c(2, 5, 8))
middle <- c(2, 4, 6, 8)
good <- genmf("trapmf", middle)

scores <- 2:5
comparison <- cbind(score = scores, Gaussian = grade(scores, original),
                    triangle = grade(scores, triangle),
                    trapezoid = grade(scores, good))
round(comparison, 3)

## ----shape-plot, fig.cap="All three curves peak at 5. Only the trapezoid gives full membership across the requested interval."----
x <- seq(0, 10, by = 0.05)
curves <- cbind(grade(x, original), grade(x, triangle), grade(x, good))
colours <- c("#14627A", "#B34715", "#64449B")
matplot(x, curves, type = "l", lty = c(1, 2, 4), col = colours, lwd = 2,
        xlab = "Service score", ylab = "Membership in good", las = 1)
legend("topright", c("Gaussian", "Triangle", "Trapezoid"),
       lty = c(1, 2, 4), col = colours, lwd = 2, bty = "n", cex = 0.85)

## ----width--------------------------------------------------------------------
wider <- genmf("gaussmf", c(2.5, 5))
round(grade(c(4, 5), wider), 3)
stopifnot(grade(4, original) < grade(4, wider), grade(4, wider) < 1,
          all(grade(4:6, good) == 1))

## ----height-------------------------------------------------------------------
scaled <- genmf("trimf", c(2, 5, 8, 0.8))
capped <- genmf("trapmf", c(2, 5, 5, 8, 0.8))
probe <- c(3.5, 5)
round(cbind(score = probe, original = grade(probe, triangle),
            scaled = grade(probe, scaled), capped = grade(probe, capped)), 2)
stopifnot(max(abs(grade(x, scaled) - 0.8 * grade(x, triangle))) < 1e-6,
          max(abs(grade(x, capped) - pmin(0.8, grade(x, triangle)))) < 1e-6)

## ----shoulders----------------------------------------------------------------
left <- c(0, 0, 2, 4)
poor <- genmf("trapmf", left)
late <- genmf("trapmf", c(8, 9, 10, 10))

## ----gap----------------------------------------------------------------------
first_try <- fuzzy.tconorm(max, poor, good, late)
gaps <- x[grade(x, first_try) == 0]
gaps
stopifnot(length(gaps) == 1, gaps == 8)

## ----overlap, fig.cap="The shaded intersection peaks at score 7, where both grades equal 0.5."----
right <- c(6, 8, 10, 10)
excellent <- genmf("trapmf", right)
both <- fuzzy.tnorm(min, good, excellent)

plot(x, grade(x, good), type = "n", xlim = c(4, 10), ylim = c(0, 1.1),
     xlab = "Service score", ylab = "Membership", las = 1)
polygon(x, grade(x, both), col = "#ACD9E3", border = NA)
lines(x, grade(x, good), col = colours[3], lwd = 2)
lines(x, grade(x, excellent), col = colours[1], lwd = 2, lty = 2)
text(c(5, 9), 0.88, c("good", "excellent"))
points(7, grade(7, both), pch = 19)

## ----operators----------------------------------------------------------------
product <- fuzzy.tnorm(prod, good, excellent)
coverage <- fuzzy.tconorm(max, poor, good, excellent)
stopifnot(grade(7, both) == 0.5, grade(7, product) == 0.25,
          grade(0, poor) == 1, grade(10, excellent) == 1,
          min(grade(x, coverage)) == 0.5)

## ----coverage, echo=FALSE, fig.cap="The strongest match used to fall to zero at 8. Moving the shoulder closes the gap."----
plot(x, grade(x, first_try), type = "l", col = colours[2], lty = 2,
     lwd = 2, xlab = "Service score", ylab = "Highest grade", las = 1)
lines(x, grade(x, coverage), col = colours[1], lwd = 2)
points(8, 0, pch = 19, col = colours[2])
legend("bottomleft", c("First try", "Revised"), lty = c(2, 1),
       col = colours[c(2, 1)], lwd = 2, bty = "n")

## ----compare------------------------------------------------------------------
showrule(restaurant)
revised <- restaurant
parameters <- list(left, middle, right)
for (i in seq_along(parameters)) {
  revised$input[[1]]$mf[[i]]$type <- "trapmf"
  revised$input[[1]]$mf[[i]]$params <- parameters[[i]]
}

meals <- cbind(service = c(2, 3, 5, 7, 8), food = 5)
before <- as.numeric(evalfis(meals, restaurant))
after <- as.numeric(evalfis(meals, revised))
round(cbind(meals, before, after), 2)
stopifnot(identical(restaurant$rule, revised$rule),
          max(abs(after - c(5, 10, 15, 20, 25))) < 0.01)

