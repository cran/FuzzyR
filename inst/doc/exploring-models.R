## ----setup, include=FALSE-----------------------------------------------------
knitr::opts_chunk$set(fig.width = 6.2, fig.height = 3.8, fig.align = "center")

## ----inspect------------------------------------------------------------------
library(FuzzyR)
original <- tipper()
showrule(original)
vapply(original$input, function(v) v$name, character(1))
sapply(original$input, function(v) v$range)

## ----food, fig.cap="The original delicious label starts to rise at 7 and reaches full membership at 9."----
plotmf(original, "input", 2, xlab = "Food score", ylab = "Membership")
label <- original$input[[2]]$mf[[2]]
label$name
label$params

## ----surface, fig.height=5.1, fig.cap="Each point on the surface represents one pair of scores. Height gives the suggested tip as a percentage of the bill."----
saved <- par(mar = c(2, 2, 1, 2), cex.axis = 0.77, cex.lab = 0.94)
gensurf(original)
par(saved)

## ----edit---------------------------------------------------------------------
revised <- original
revised$input[[2]]$mf[[2]]$params <- c(6, 8, 10, 10, 1)
cases <- cbind(service = 5, food = 5:10)
tips <- function(model, x) as.numeric(evalfis(x, model))
before <- tips(original, cases)
after <- tips(revised, cases)
round(cbind(cases, before, after, change = after - before), 2)
stopifnot(identical(which(abs(after - before) > 0.001), 3:4))

## ----slice, fig.cap="Where excellent service already activates the generous rule strongly, changing the food label has little effect."----
slice <- cbind(service = seq(0, 10, by = 0.25), food = 7)
difference <- tips(revised, slice) - tips(original, slice)
plot(slice[, 1], difference, type = "l", col = "#14627A", lwd = 2,
     xlab = "Service score", ylab = "Change in tip (percentage points)",
     las = 1)
points(c(5, 10), difference[c(21, 41)], pch = 19, col = "#B34715")
stopifnot(abs(difference[41]) < 0.0001, difference[21] > 4)

## ----app, eval=FALSE----------------------------------------------------------
# showGUI(revised, advancedGUI = TRUE)

## ----roundtrip----------------------------------------------------------------
path <- tempfile(fileext = ".fis")
writefis(revised, path)
restored <- readfis(path)
reloaded <- tips(restored, cases)
max(abs(reloaded - after))
stopifnot(max(abs(reloaded - after)) < 0.0001)
unlink(path)

