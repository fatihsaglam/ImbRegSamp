# ImbRegSamp 0.2.0

## Resampling

- `RAHyRL()` no longer runs forever when all rare samples are flagged as noise
  without rare neighbors. They are replicated with a warning.
- `RAHyRL()` uses the relevance of the neighbor itself in neighbor selection.
- `RAHyRL()` with `type = 1` and `regressor = "lm"` includes an intercept.
- `SMOGN()` uses half of the median distance in feature space as the safe
  distance, as in Branco et al. (2017).
- `GNOR()`, `SMOGN()` and `GSMOTER()` generate exactly the requested number of
  samples when the oversampling percentage is lower than 2.
- `GSMOTER()` uses the nearest not rare neighbor instead of the second nearest.
- `ROUS()` and `WERCS()` pass `...` to the relevance function.
- All methods work with a single rare sample and keep samples equal to the
  median.
- All methods and `analyzeImbalance()` return `phi_original`, relevance values
  in the order of `y_original`.

## Relevance functions

- `relevance_density()` scales densities, so it does not depend on the unit of y.
- `relevance_sigmoid()` gives near zero relevance at the median, and
  `adj_points` is in the original scale of y.
- `relevance_PCHIP()` is continuous at the outer control points and correct for
  nonzero `S_der`.

## Metrics

- `MU()`, `NMU()`, `precisionReg()`, `recallReg()` and `Fbeta()` treat lower and
  upper rare values symmetrically.
- `WMAPE()` uses absolute values of truth.
