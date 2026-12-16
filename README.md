# ipsi

Integrated Phenotypic Selection Index for multi-trait selection under abiotic stress.

Secondary traits differ in how they act on yield. Some act directly, some act
through other traits, and some carry variation independent of yield altogether.
Path coefficient analysis weights the first group. Principal component analysis
weights the third. Neither weights all of them. `ipsi` averages the two
normalized weight vectors so that all three are retained.

The target trait is needed to **derive** the weights but not to **apply** them,
so the index can be used in early-generation nurseries where yield cannot be
measured reliably.

## Install

```r
# install.packages("remotes")
remotes::install_github("Nelimor/ipsi")
```

## Use

```r
library(ipsi)

d  <- read.csv(system.file("extdata", "hs_blups.csv", package = "ipsi"))
tr <- c("ASI", "PA", "EPP", "EASP", "LD", "LF", "TB")

fit <- ipsi(d,
            traits    = tr,
            target    = "GY",
            direction = c("l", "l", "h", "l", "l", "l", "l"),
            id        = "GENOTYPE")

fit
summary(fit)
plot(fit)
```

`direction` says whether higher (`"h"`) or lower (`"l"`) values are desirable.
There is no default, because a wrong direction silently reverses that trait's
contribution and is the commonest way to produce a meaningless index.

When weights are derived, `ipsi()` warns about any trait whose direct effect on
the target runs against its stated direction. In the bundled data this happens
for ASI under heat stress, and for ASI and TB under combined drought and heat
stress. These traits are weighted by the size of their effect only.

### Selection

```r
sel <- ipsi_select(fit, d, intensity = 0.185, h2 = 0.683, target_mean = 2089)
sel
```

Returns the selection differential for every trait on the original and
standardized scales, and the predicted genetic advance for the target trait
from the breeder's equation. The bundled BLUPs are deviations with a mean of
zero, so `target_mean` gives the raw grain yield mean (2,089 kg/ha under heat
stress) for genetic advance as a percentage of the mean. Without it that
percentage is returned as `NA`.

### Applying weights elsewhere

Weights are specific to the population and environment they were derived in.
To apply an existing set to a new population where the target was not measured:

```r
w   <- ipsi_weights(calibration_data, traits = tr, target = "GY")
new <- ipsi(nursery_data, traits = tr, direction = c("l","l","h","l","l","l","l"),
            weights = w)
```

### Diagnostics

```r
ipsi_diagnose(fit)
```

Path coefficients are standardized partial regression coefficients, so
inference on them assumes normal, homoscedastic residuals. This reports
Shapiro-Wilk and Breusch-Pagan tests, then re-estimates the coefficients with
HC3 standard errors and a percentile bootstrap. Agreement among the three means
the coefficients are not artefacts of assumption failure.

## Method

For each secondary trait *t*:

1. **Path weight**: |standardized direct effect on the target| from a multiple
   regression of the target on all secondary traits, normalized to sum to one.
2. **PC weight**: squared loading on each retained principal component of the
   secondary traits, target excluded, pooled across components in proportion to
   the variance each explains. Components are retained by Kaiser's rule,
   eigenvalue above one, unless `n_pc` says otherwise. Squared loadings sum to
   one within a component, so the pooled weight sums to one across traits.
3. **Integrated weight**: W(t) = ½ (path weight + PC weight).

Version 0.1.0 used the first component alone. That discards traits whose
variation loads on a later component, which in the maize heat stress data is
where leaf firing and tassel blast live. Together they carry 62.9% of the second
component under heat stress and 58.0% under combined drought and heat stress.
Pass `n_pc = "pc1"` to reproduce the old behaviour.

Traits are standardized, then oriented so that higher is better, and the index
is the weighted sum. A higher score always indicates a more desirable genotype.

## Reference

[Manuscript citation to be added on acceptance.]

## Licence

MIT
