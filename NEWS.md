# tstsqa 0.1.1

* `qa_fit()` rescales `donor_weights` to average one before use, so results no
  longer depend on the scale of the weights (`Hmisc::wtd.quantile()` treats
  weights as frequencies). With survey expansion weights this can move results
  in the fourth or fifth decimal.
* `qa_fit()` reports two boundary checks separately: `share_outside_grid`
  (positions beyond the spline grid, about `2/(n_grid + 1)` of the target even
  under perfect support; recorded, no warning) and `share_outside_range`
  (predictions outside the donor's range; recorded and warns). Previously every
  fit warned because of the first.
* `qa_fit()` returns `rank_reversals` and `rank_spearman`. The smoothed gap can
  dip locally, so a few adjacent pairs can swap order even when the population
  map is increasing.
* Tied donor predictions are collapsed explicitly in the empirical CDF. Results
  are unchanged: tied predictions already shared the position at the top of
  their tie.
* The categorical-level check compares the categories actually observed rather
  than `levels()`. Before, a declared but empty donor level passed the check and
  its target observations were predicted silently as the reference category.
  Categories observed only in the donor are no longer reported.
* `qa_diagnose()` adds `median_S` and `share_above_tau` to `S_table` and to each
  removal event. The documentation no longer claims that the sign of the
  predictor channel survives nonlinearity in `gbar`.
* Documentation: the first stage uses the weights; current paper title and
  section numbers; the dropped model-selection step is no longer described.
* `qa_diagnose()` collects the common-support warnings of its subsample fits
  into one warning at the end, and rounds the screening printout.
* README updated for the new checks, the weights and the screening columns.
  Two scripts in `dev/` no longer use the removed `k_folds` and `plotting`
  arguments.
* Comments and documentation describe the current code only. Notes on
  earlier versions, the shelved Python port and development status are gone,
  and the outdated claim that the `z ~ X` regressions in `qa_diagnose()` are
  unweighted is removed.
