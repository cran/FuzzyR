## ----setup, include=FALSE-----------------------------------------------------
knitr::opts_chunk$set(fig.width = 6.2, fig.height = 3.6, fig.align = "center")

## ----scores-------------------------------------------------------------------
library(FuzzyR)

restaurant <- tipper()
showrule(restaurant)
scores <- cbind(service = c(5, 5, 5), food = c(0, 5, 10))
tips <- as.numeric(evalfis(scores, restaurant))
cbind(scores, tip_percent = round(tips, 2))

## ----variables----------------------------------------------------------------
design <- newfis("fan")
design <- addvar(design, "input", "temperature", c(20, 30))
design <- addvar(design, "input", "humidity", c(40, 80))
design <- addvar(design, "output", "speed", c(0, 100))

## ----inputs, fig.cap="At 25 degrees both labels have grade 0.5."--------------
design <- addmf(design, "input", 1, "cool", "trapmf", c(20, 20, 22, 28))
design <- addmf(design, "input", 1, "hot", "trapmf", c(22, 28, 30, 30))
design <- addmf(design, "input", 2, "dry", "trapmf", c(40, 40, 50, 70))
design <- addmf(design, "input", 2, "humid", "trapmf", c(50, 70, 80, 80))

plotmf(design, "input", 1, xlab = "Temperature (C)", ylab = "Membership")
points(25, 0.5, pch = 19)

## ----grade--------------------------------------------------------------------
as.numeric(evalmf(25, "trapmf", c(20, 20, 22, 28)))

## ----outputs------------------------------------------------------------------
design <- addmf(design, "output", 1, "slow", "trimf", c(0, 20, 40))
design <- addmf(design, "output", 1, "medium", "trimf", c(30, 50, 70))
design <- addmf(design, "output", 1, "fast", "trimf", c(60, 80, 100))

## ----rules--------------------------------------------------------------------
rules <- rbind(
  # temperature, humidity, speed, weight, connective
  c(1, 1, 1, 1, 1),
  c(1, 2, 2, 1, 1),
  c(2, 1, 2, 1, 1),
  c(2, 2, 3, 1, 1)
)
fan <- addrule(design, rules)
showrule(fan)

## ----first-speed--------------------------------------------------------------
as.numeric(evalfis(c(25, 50), fan))

## ----centroid, echo=FALSE, fig.cap="The dashed outlines show the original labels. The vertical line marks the balance point of the shaded area."----
speed_axis <- 0:100
slow <- as.numeric(evalmf(speed_axis, "trimf", c(0, 20, 40)))
medium <- as.numeric(evalmf(speed_axis, "trimf", c(30, 50, 70)))
combined <- pmax(pmin(0.5, slow), pmin(0.5, medium))
centre <- weighted.mean(speed_axis, combined)
plot(speed_axis, combined, type = "n", ylim = c(0, 1.1), las = 1,
     xlab = "Fan speed (%)", ylab = "Membership")
polygon(speed_axis, combined, col = "#ACD9E3", border = "#14627A", lwd = 2)
lines(speed_axis, slow, lty = 2, col = "#14627A")
lines(speed_axis, medium, lty = 2, col = "#14627A")
text(c(20, 50), 1.04, c("slow", "medium"))
segments(centre, 0, centre, 0.65, col = "#B34715", lwd = 2)
text(centre, 0.74, paste0(round(centre), "%"), col = "#B34715")

## ----compare------------------------------------------------------------------
revised <- rules
revised[3, 3] <- 3
new_fan <- addrule(design, revised)

cases <- as.matrix(expand.grid(temperature = c(20, 25, 30),
                               humidity = c(50, 70)))
before <- as.numeric(evalfis(cases, fan))
after <- as.numeric(evalfis(cases, new_fan))
cbind(cases, before = round(before, 1), after = round(after, 1))

## ----response, fig.cap="At 50% humidity the revised rule starts affecting speed just above 22 degrees."----
room <- cbind(temperature = seq(20, 30, by = 0.25), humidity = 50)
speeds <- cbind(as.numeric(evalfis(room, fan)),
                as.numeric(evalfis(room, new_fan)))
colours <- c("#14627A", "#B34715")
matplot(room[, 1], speeds, type = "l", lty = 1:2, col = colours, lwd = 2,
        xlab = "Temperature (C)", ylab = "Fan speed (%)", las = 1)
legend("topleft", c("Original", "Revised"), lty = 1:2, col = colours,
       lwd = 2, bty = "n")

## ----solution-----------------------------------------------------------------
practice <- rules
practice[2, 3] <- 1
practice_fan <- addrule(design, practice)
practice_speeds <- as.numeric(evalfis(cases, practice_fan))
changed <- abs(practice_speeds - before) > 0.001
cases[changed, , drop = FALSE]
stopifnot(identical(which(changed), c(4L, 5L)))

## ----check--------------------------------------------------------------------
grid <- as.matrix(expand.grid(temperature = 20:30, humidity = seq(40, 80, 5)))
speed <- as.numeric(evalfis(grid, new_fan))
stopifnot(all(is.finite(speed)), all(speed >= 0 & speed <= 100))

