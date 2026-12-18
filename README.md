# FuzzyR

Build a model from rules such as *good service earns an average tip*.
Use it to explain a prediction, explore uncertain measurements or fit a
model to data.

## Make your first prediction

Install the released version with `install.packages("FuzzyR")`. The ten
guides below are included from version 2.3.3. To try a local build before
release, run `R CMD build FuzzyR` from its parent directory and then
`R CMD INSTALL FuzzyR_2.3.3.tar.gz`. Building the guides requires knitr,
rmarkdown and Pandoc.

```r
library(FuzzyR)

model <- tipper()
showrule(model)
scores <- cbind(service = c(5, 5, 5), food = c(0, 5, 10))
round(as.numeric(evalfis(scores, model)), 2)
# [1] 10.06 15.00 19.94
```

Each row represents a meal. Both scores run from 0 to 10. At the same
level of service, a higher food score changes which rules contribute to
the suggested tip. The three results are percentages of the bill.

Try `plotmf(model, "input", 1)` to see where service labels overlap.
In an interactive R session, `showGUI(model)` lets you explore the rules.

## Learn with ten worked examples

Each chapter runs independently. Start with the fan controller, or choose
a question below. Use the chapter name in `vignette()` after installation.

```r
vignette("getting-started", package = "FuzzyR")
vignette("accuracy-measures", package = "FuzzyR")
vignette(package = "FuzzyR")
```

| Order | What you will do | Chapter name |
| --- | --- | --- |
| 01 | Build a fan controller | `getting-started` |
| 02 | Design membership functions | `membership-functions` |
| 03 | Trace a Mamdani prediction | `rule-inference` |
| 04 | Inspect and save a model | `exploring-models` |
| 05 | Separate uncertain readings from uncertain labels | `modelling-uncertainty` |
| 06 | Calculate a range of possible outputs | `type-reduction` |
| 07 | Combine equations with TSK rules | `tsk-models` |
| 08 | Train an ANFIS model | `learning-from-data` |
| 09 | Measure forecast accuracy | `accuracy-measures` |
| 10 | Compare type-1 and interval type-2 ANFIS | `comparing-anfis` |

## Choose a model

- **Mamdani** rules use output labels such as *slow* and *fast*. Use
  `newfis()` to start a design or inspect `tipper()` for a complete example.
- **Takagi-Sugeno-Kang (TSK)** rules use numerical output formulas.
  Explore `tipper.tsk()` or build a model with `fis.builder()`.
- **ANFIS** adjusts membership functions and output coefficients using
  training data. Use `anfis.builder()` to prepare a TSK model for fitting.

Use `?FuzzyR` for a map of the functions. For existing models, open only
trusted `.fis` files because `readfis()` evaluates R expressions.

## Citation

Run `citation("FuzzyR")` for the software reference and
[Chen, Razak and Garibaldi (2020)](https://doi.org/10.1109/FUZZ48607.2020.9177780).
The toolkit grew out of work at the University of Nottingham's
Intelligent Modelling and Analysis group and
[Lab for Uncertainty in Data and Decision Making](https://www.lucidresearch.org/software).
