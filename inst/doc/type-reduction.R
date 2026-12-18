## ----setup, include=FALSE-----------------------------------------------------
knitr::opts_chunk$set(fig.width = 6.2, fig.height = 3.8, fig.align = "center")

## ----single-------------------------------------------------------------------
library(FuzzyR)
tip <- c(5, 15, 25)
lower <- c(0.1, 0.4, 0.2)
upper <- c(0.3, 0.8, 0.6)
cbind(tip, lower, upper)
weighted.mean(tip, lower)
weighted.mean(tip, upper)

## ----endpoints----------------------------------------------------------------
left <- km.da(lower, upper, tip, k.which = TRUE)
right <- km.da(lower, upper, tip, maximum = TRUE, k.which = TRUE)
ends <- rbind(minimum = left, maximum = right)
colnames(ends) <- c("centroid", "switch_after")
round(ends, 3)

## ----weights------------------------------------------------------------------
choose_weights <- function(high) {
  used <- km.da(lower, upper, tip, maximum = high, w.which = TRUE)
  ifelse(used[, 2], upper, lower)
}
for_min <- choose_weights(FALSE)
for_max <- choose_weights(TRUE)
cbind(tip, for_min, for_max)
stopifnot(abs(weighted.mean(tip, for_min) - left[1]) < 1e-8,
          abs(weighted.mean(tip, for_max) - right[1]) < 1e-8)

## ----sticks, fig.cap="The grey segments show the allowed strengths. The left and right panels use different endpoints to move the average as far as possible."----
old <- par(mfrow = c(1, 2), mar = c(4, 4, 2, 0.4), mgp = c(2.4, 0.7, 0))
for (side in c("Minimum", "Maximum")) {
  chosen <- if (side == "Minimum") for_min else for_max
  centre <- weighted.mean(tip, chosen)
  plot(tip, chosen, type = "n", xlim = c(0, 30), ylim = c(0, 1),
       xlab = "Tip (%)", ylab = "Weight", main = side, las = 1)
  segments(tip, lower, tip, upper, lwd = 6, col = "grey80")
  points(tip, chosen, pch = 19, cex = 1.3, col = "#14627A")
  segments(centre, 0, centre, 0.85, col = "#B34715", lwd = 2, lty = 2)
  text(centre, 0.94, sprintf("%.2f%%", centre), col = "#B34715")
}
par(old)

## ----corners------------------------------------------------------------------
choices <- as.matrix(expand.grid(c(0.1, 0.3), c(0.4, 0.8), c(0.2, 0.6)))
averages <- apply(choices, 1, function(w) weighted.mean(tip, w))
round(cbind(choices, tip_percent = averages), 2)
stopifnot(max(abs(range(averages) - c(left[1], right[1]))) < 1e-8)

## ----band, fig.cap="Two centroids delimit the reduced interval. Its width describes the effect of the allowed grades on the answer."----
speed <- 0:100
lo <- as.numeric(evalmf(speed, "trimf", c(30, 50, 70)))
hi <- as.numeric(evalmf(speed, "trimf", c(10, 50, 90)))
limits <- c(km.da(lo, hi, speed), km.da(lo, hi, speed, maximum = TRUE))
round(limits, 2)
plot(speed, hi, type = "n", xlab = "Fan speed (%)",
     ylab = "Output grade", las = 1)
polygon(c(speed, rev(speed)), c(lo, rev(hi)), col = "#ACD9E3",
        border = "#14627A", lwd = 2)
abline(v = limits, col = "#B34715", lty = 2, lwd = 2)
mean(limits)

## ----collapse-----------------------------------------------------------------
fixed <- c(km.da(lo, lo, speed), km.da(lo, lo, speed, maximum = TRUE))
ordinary <- as.numeric(defuzz(speed, lo, "centroid"))
round(c(fixed, ordinary), 2)
stopifnot(limits[1] < 50, limits[2] > 50, abs(mean(limits) - 50) < 1e-4,
          max(abs(fixed - ordinary)) < 1e-4)

