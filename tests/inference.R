library(FuzzyR)
options(warn = 2)

# These names were previously overwritten in the calling workspace.
GLOBAL_FIS <- "untouched"
D_out <- "untouched"
scores <- cbind(service = c(0, 5, 10), food = c(0, 5, 10))
check_output <- function(model, expected, points = 101) {
    y <- evalfis(scores, model, point_n = points)
    stopifnot(identical(as.integer(dim(y)), c(3L, 1L)))
    stopifnot(all(abs(as.numeric(y) - expected) < 1e-4))
}

# Reusing the same model at another resolution must rebuild the output grid.
model <- tipper()
check_output(model, c(5.078019, 15, 24.921981))
check_output(model, c(5.086004, 15, 24.913996), 51)
check_output(model, c(5.078019, 15, 24.921981))
check_output(tipper.tsk(), c(9.479769, 14.941916, 29.921236))
check_output(tipper.ns(), c(5.798628, 15, 24.201372))
check_output(it2tipper(), c(8.044986, 11.779611, 21.297625))

# A short or fully qualified fuzzification name must preserve the same
# lower/upper pair for every observation.
grade <- function(method) {
    evalmf(c(3, 5, 7), "it2gbellmf", c(1, 2, 1.5, 5),
           method, c(1, 2, 3), "tnorm.min.max", c(0, 10))
}
g <- grade("it2gbell")
stopifnot(identical(dim(g), c(2L, 3L)), all(g[1, ] <= g[2, ]),
          isTRUE(all.equal(g, grade("it2gbell.fuzzification"))))

for (model in list(tipper(), it2tipper())) {
    model$rule <- model$rule[2, , drop = FALSE]
    check_output(model, rep(15, 3))
    model$rule[1, 4] <- 0
    # No rule fires. A type-2 system still returns one value per row.
    y <- as.numeric(evalfis(scores, model))
    stopifnot(length(y) == 3L, all(is.nan(y)))
}

# Subsetting the Cartesian product to one rule must retain both inputs.
one <- fis.builder(c(0, 1), 2, c(2, 2), "T1", rule.num = 1, rule.which = 1)
stopifnot(identical(dim(one$rule), c(1L, 5L)),
          identical(one$output[[1]]$range, c(-Inf, Inf)))

stopifnot(identical(GLOBAL_FIS, "untouched"), identical(D_out, "untouched"))

# Round trips must preserve predictions for both default and explicit inputs.
roundtrip <- function(model) {
    path <- tempfile(fileext = ".fis")
    on.exit(unlink(path))
    writefis(model, path)
    restored <- readfis(path)
    expected <- as.numeric(evalfis(scores, model))
    actual <- as.numeric(evalfis(scores, restored))
    stopifnot(length(actual) == length(expected), max(abs(actual - expected)) < 1e-4)
}
roundtrip(tipper())
roundtrip(tipper.ns())

# At service 5 and food 10 the two tallest peaks are at 15 and 25.
peaks <- tipper()
for (method in c("som", "mom", "lom", "bisector")) {
    peaks$defuzzMethod <- method
    y <- as.numeric(evalfis(c(5, 10), peaks, point_n = 31))
    target <- c(som = 15, mom = 20, lom = 25, bisector = 19.41302)
    stopifnot(length(y) == 1L, abs(y - target[[method]]) < 1e-4)
}
