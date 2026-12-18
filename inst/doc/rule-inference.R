## ----setup, include=FALSE-----------------------------------------------------
knitr::opts_chunk$set(fig.width = 6.2, fig.height = 3.2, fig.align = "center")

## ----design-------------------------------------------------------------------
library(FuzzyR)
room <- c(temperature = 23.5, humidity = 58)

fan <- newfis("two_rules")
fan <- addvar(fan, "input", "temperature", c(20, 30))
fan <- addvar(fan, "input", "humidity", c(40, 80))
fan <- addvar(fan, "output", "speed", c(0, 100))

cool <- c(20, 20, 22, 28)
hot <- c(22, 28, 30, 30)
dry <- c(40, 40, 50, 70)
humid <- c(50, 70, 80, 80)
fan <- addmf(fan, "input", 1, "cool", "trapmf", cool)
fan <- addmf(fan, "input", 1, "hot", "trapmf", hot)
fan <- addmf(fan, "input", 2, "dry", "trapmf", dry)
fan <- addmf(fan, "input", 2, "humid", "trapmf", humid)

slow <- c(0, 30, 70)
fast <- c(30, 70, 100)
fan <- addmf(fan, "output", 1, "slow", "trimf", slow)
fan <- addmf(fan, "output", 1, "fast", "trimf", fast)

## ----rules--------------------------------------------------------------------
rules <- rbind(
  c(1, 1, 1, 1, 1),
  c(2, 2, 2, 1, 2)
)
fan <- addrule(fan, rules)
showrule(fan)

## ----grades-------------------------------------------------------------------
grade <- function(x, shape) as.numeric(evalmf(x, "trapmf", shape))
cool_now <- grade(room[1], cool)
hot_now <- grade(room[1], hot)
dry_now <- grade(room[2], dry)
humid_now <- grade(room[2], humid)
round(c(cool = cool_now, hot = hot_now, dry = dry_now, humid = humid_now), 2)

## ----inputs, echo=FALSE, fig.cap="The vertical lines mark the sensor readings. Read the height of each dot to find the grade of that label."----
colours <- c("#14627A", "#B34715")
draw_input <- function(axis, value, first, second, labels, title) {
  grades <- cbind(grade(axis, first), grade(axis, second))
  matplot(axis, grades, type = "l", col = colours, lty = 1:2, lwd = 2,
          ylim = c(0, 1.08), xlab = title, ylab = "Membership", las = 1)
  abline(v = value, col = "#465663", lty = 3)
  points(rep(value, 2), c(grade(value, first), grade(value, second)),
         pch = c(16, 17), col = colours, cex = 1.2)
  ends <- range(axis) + c(0.1, -0.1) * diff(range(axis))
  text(ends, c(0.87, 0.87), labels, col = colours, cex = 0.9)
}
old <- par(mfrow = c(1, 2), mar = c(4, 4, 1, 0.7), mgp = c(2.4, 0.7, 0))
draw_input(seq(20, 30, 0.1), room[1], cool, hot,
           c("Cool", "Hot"), "Temperature (C)")
draw_input(seq(40, 80, 0.5), room[2], dry, humid,
           c("Dry", "Humid"), "Relative humidity (%)")
par(old)

## ----firing-------------------------------------------------------------------
slow_strength <- min(cool_now, dry_now) * rules[1, 4]
fast_strength <- max(hot_now, humid_now) * rules[2, 4]
round(c(slow = slow_strength, fast = fast_strength), 2)

## ----combine------------------------------------------------------------------
speed <- 0:100
slow_shape <- as.numeric(evalmf(speed, "trimf", slow))
fast_shape <- as.numeric(evalmf(speed, "trimf", fast))
from_slow <- pmin(slow_shape, slow_strength)
from_fast <- pmin(fast_shape, fast_strength)
combined <- pmax(from_slow, from_fast)

inspect <- data.frame(speed, from_slow, from_fast, combined)
print(round(inspect[speed %in% c(30, 50, 70), ], 2), row.names = FALSE)

## ----check--------------------------------------------------------------------
centre <- weighted.mean(speed, combined)
prediction <- as.numeric(evalfis(room, fan))
round(c(by_hand = centre, evalfis = prediction), 4)
stopifnot(abs(centre - prediction) < 0.0001)

## ----output, echo=FALSE, fig.height=5.2, fig.cap="Top, each rule clips its own triangle. Bottom, the shaded area follows the higher clipped grade at each speed. The vertical line marks the centroid."----
old <- par(mfrow = c(2, 1), mar = c(2, 4, 1, 0.7), mgp = c(2.4, 0.7, 0))
matplot(speed, cbind(slow_shape, fast_shape), type = "l", lty = 3,
        col = colours, lwd = 1.5, ylab = "Rule output", xlab = "", las = 1)
matlines(speed, cbind(from_slow, from_fast), col = colours, lty = 1:2, lwd = 2)
text(c(15, 85), c(0.85, 0.85), c("Slow", "Fast"), col = colours)
par(mar = c(4, 4, 0.5, 0.7))
plot(speed, combined, type = "n", ylim = c(0, 1), las = 1,
     xlab = "Fan speed (%)", ylab = "Combined grade")
polygon(c(speed, rev(speed)), c(combined, rep(0, length(speed))),
        col = "#ACD9E3", border = NA)
lines(speed, combined, col = colours[1], lwd = 2)
segments(centre, 0, centre, 0.77, col = colours[2], lwd = 2)
text(centre, 0.88, sprintf("Centroid %.1f%%", centre), col = colours[2])
par(old)

## ----methods------------------------------------------------------------------
methods <- c("centroid", "som", "mom", "lom")
answers <- vapply(methods, function(method) {
  as.numeric(defuzz(speed, combined, method))
}, numeric(1))
round(answers, 2)

## ----controller-method--------------------------------------------------------
earliest <- fan
earliest$defuzzMethod <- "som"
smallest <- as.numeric(evalfis(room, earliest))
stopifnot(abs(smallest - answers[["som"]]) < 0.0001)
smallest

## ----compare------------------------------------------------------------------
product_and <- fan
product_and$andMethod <- "prod"
scaled_output <- fan
scaled_output$impMethod <- "prod"

round(c(original = prediction,
        product_and = as.numeric(evalfis(room, product_and)),
        scaled_output = as.numeric(evalfis(room, scaled_output))), 2)

## ----weight-------------------------------------------------------------------
weaker_fast <- fan
weaker_fast$rule[2, 4] <- 0.5
revised <- pmax(from_slow, pmin(fast_shape, 0.5 * fast_strength))
round(as.numeric(evalfis(room, weaker_fast)), 2)
range(speed[revised == max(revised)])

## ----checks, include=FALSE----------------------------------------------------
product_curve <- pmax(pmin(slow_shape, cool_now * dry_now), from_fast)
scaled_curve <- pmax(slow_strength * slow_shape, fast_strength * fast_shape)
stopifnot(
  max(abs(answers - c(centre, 18, 32, 46))) < 0.0001,
  abs(weighted.mean(speed, product_curve) - as.numeric(evalfis(room, product_and))) < 0.0001,
  abs(weighted.mean(speed, scaled_curve) - as.numeric(evalfis(room, scaled_output))) < 0.0001,
  abs(weighted.mean(speed, revised) - as.numeric(evalfis(room, weaker_fast))) < 0.0001
)

