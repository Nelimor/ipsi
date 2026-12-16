# ipsi 0.2.1

## Bug fixes

* `ipsi_weights()` no longer stops when a secondary trait has no variation
  among genotypes. That trait gets a weight of zero, with a warning, and the
  weights are derived from the other traits. Previously the call failed with
  "0 (non-NA) cases".
* `ipsi()` scores a population in which a trait has no variation. That trait
  contributes nothing to the scores, with a warning, where it previously made
  every score `NaN`.
* `ipsi_select()` checks that `data` holds the same genotypes, in the same
  order and with the same values, as the data used to fit. Data in another
  order previously gave wrong differentials without any warning.
* `ipsi_select()` returns percentages as `NA` for a trait whose mean is zero,
  as for BLUP deviations. The README example previously reported genetic
  advance of about 10^17 % of the mean. The new `target_mean` argument takes
  the raw target mean for genetic advance as a percentage of the mean.
* `ipsi()` rejects rows with missing trait values. They previously received a
  missing score and were ranked last.
* `ipsi()` rejects negative supplied weights.
* Printing a subset of an `ipsi_weights` object no longer fails.

## Other changes

* Examples run on the bundled data and are no longer wrapped in `\dontrun{}`.
  They previously referred to an object the package does not provide.
* The maintainer is listed by full name, Charles Nelimor, with a current
  email address. The citation and licence use the full name.
* The citation reads the package version from DESCRIPTION.
* Added the R-hub workflow for checks on R-devel across Linux, Windows and
  macOS.
* `ipsi()` warns when a trait's direct effect on the target runs against its
  stated direction. Such traits are weighted by the size of their effect only.
* `ipsi_diagnose()` notes when weights were supplied, since its diagnostics then
  refer to the calibration model.
* `intensity` in `ipsi_select()` is documented as the proportion selected.
* Published-value tests compare on an absolute scale. The published weights are
  rounded to four decimals, which the relative tolerance did not allow for. The
  tests cite Table 3, which now holds the weights.
* The citation gives the current manuscript title.

# ipsi 0.2.0

## Weights now use every retained principal component

`ipsi_weights()` previously took the principal component half of each trait
weight from the first component alone. It now pools contributions across every
retained component, weighting each by the share of the retained variance it
carries. Components are retained by Kaiser's rule, eigenvalue above one, which
keeps two in both maize stress environments.

The first component alone misses traits whose variation sits on a later axis. In
the maize heat stress data, leaf firing and tassel blast together carry 62.9% of
the second component under heat stress and 58.0% under combined drought and heat
stress. Under the old weighting they received 0.095 and 0.076 of the index; they
now receive 0.119 and 0.110.

* New `n_pc` argument on `ipsi_weights()` and `ipsi()`. Accepts `"kaiser"`
  (default), `"pc1"` for the 0.1.0 behaviour, or a whole number.
* `pc1_contrib` is replaced by `pc_contrib` as the working column. `pc1_contrib`
  and the new `weight_pc1` are still returned, so the old and new weights can be
  compared side by side without refitting.
* New attributes: `n_pc`, `eigen`, `pc_var`. `pc1_var` is unchanged.
* The print method reports how many components were retained and how much
  variance they explain.

### Does this change who gets selected?

Not in the maize data. Weights move by up to 0.034 and scores by up to 0.15, but
Spearman correlation between the 0.1.0 and 0.2.0 genotype scores is 1.00 in both
environments, and no genotype shifts rank. Anyone who ran 0.1.0 selected the
same lines. The change matters for how the index is interpreted, not for what it
picked here, and it may matter more in a population where the later components
carry more of the variation.

## Bundled data refreshed

`inst/extdata/hs_blups.csv` and `dshs_blups.csv` now hold the current BLUPs.
The 0.1.0 files carried earlier leaf firing and tassel blast values, correlating
0.88 and 0.999 with the current ones. Every other trait was already identical.

## Tests

Published-value tests now cover both environments and check the current Table
S14 weights. New tests cover Kaiser retention, `n_pc = "pc1"` equivalence to the
old behaviour, the sum-to-one property at every admissible `n_pc`, argument
validation, and passthrough of `n_pc` from `ipsi()`.


# ipsi 0.1.0

First release.
