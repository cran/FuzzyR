#' Learn to build and evaluate fuzzy inference systems
#'
#' Start with a two-input example. Each input row contains one service
#' score and one food score, in that order. The output is a suggested tip
#' as a percentage of the bill.
#'
#' @details
#' Each chapter contains a complete example with figures. Open the first
#' with \code{vignette("getting-started", package = "FuzzyR")}.
#' Substitute a chapter name below to jump to a particular topic.
#' \describe{
#'   \item{01. \code{getting-started}}{Build a fan controller with
#'     \code{\link{newfis}}, \code{\link{addvar}}, \code{\link{addmf}}
#'     and \code{\link{addrule}}. Predict with \code{\link{evalfis}}.}
#'   \item{02. \code{membership-functions}}{Choose labels with
#'     \code{\link{genmf}} and \code{\link{evalmf}}. Examine overlaps
#'     using \code{\link{fuzzy.tnorm}} and \code{\link{fuzzy.tconorm}}.}
#'   \item{03. \code{rule-inference}}{Trace Mamdani rules and compare
#'     methods in \code{\link{defuzz}}.}
#'   \item{04. \code{exploring-models}}{Inspect a model using
#'     \code{\link{plotmf}}, \code{\link{gensurf}} and \code{\link{showGUI}}.
#'     Save it with \code{\link{writefis}}. Use \code{\link{readfis}}
#'     only with trusted files.}
#'   \item{05. \code{modelling-uncertainty}}{Compare non-singleton
#'     readings with \code{\link{convertfis}} and \code{\link{fuzzy.firing}}.
#'     Inspect interval type-2 labels in \code{\link{it2tipper}}.}
#'   \item{06. \code{type-reduction}}{Compute lower and upper centroids
#'     with \code{\link{km.da}}.}
#'   \item{07. \code{tsk-models}}{Trace the rule equations in
#'     \code{\link{tipper.tsk}} through the ANFIS layers.}
#'   \item{08. \code{learning-from-data}}{Fit a regression using
#'     \code{\link{fis.builder}}, \code{\link{anfis.builder}},
#'     \code{\link{anfis.optimise}} and \code{\link{anfis.eval}}.}
#'   \item{09. \code{accuracy-measures}}{Evaluate forecasts against a
#'     seasonal benchmark with \code{\link{fuzzyr.accuracy}}.}
#'   \item{10. \code{comparing-anfis}}{Compare type-1 and interval
#'     type-2 models on the same data and inspect fitted labels.}
#' }
#' @seealso \code{vignette(package = "FuzzyR")} for the list of guides.
#' @examples
#' model <- tipper()
#' showrule(model)
#' scores <- cbind(service = c(5, 5, 5), food = c(0, 5, 10))
#' round(as.numeric(evalfis(scores, model)), 2)
#' @author Chao Chen, Jon Garibaldi and Tajul Razak
"_PACKAGE"
