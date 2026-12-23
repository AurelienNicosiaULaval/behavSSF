# behavSSF 0.2.3

* Reduce the size of the installed condor and zebra vignettes while keeping all worked examples.

# behavSSF 0.2.2

* When scoring held-out steps, reuse the training transformation for
  `scale()` and `poly()`, retain factor contrasts and allow a reserved block
  to contain a single habitat. Fitting still requires identifiable effects.
* Keep choice sets distinct when their identifiers contain dots.
* Reject unsupported formula offsets in sampled fits.
* Show how to build choice sets in a disk and reassess a rejected deer
  fit in two runnable examples. Explain which zebra segments enter the
  state-count comparison.

# behavSSF 0.2.1

* Import a fitted hmmSSF model with `as_ssf_fit()`, or check a taxonomy
  directly with `assess_taxonomy()`. Try `example_hmmssf()` for a red deer
  example with two interpretations of the same fitted states.
* Use `compare_ssf_state_labels()` and `plot_ssf_label_changes()` to see
  which steps change labels across fits. The Hwange zebra example
  illustrates this comparison with gamma and Weibull step lengths.
* The red deer example now shows which rules fail for a three-state
  taxonomy. The zebra example explains how the validation blocks are
  formed and when a score is unavailable.
* For bounded distances with sampled controls, use `step_min` and
  `step_max` to specify which steps are available. Use `log_step_offset`
  separately for a predictor such as log(distance + 0.001). With the
  `step_angle` measure, state summaries, rankings and ecological checks
  now use these same limits and predictor.
* The example script `examples/prepare-mule-deer.R` reads the deposited
  data and builds one animal's choice table for the migration example.
* `simulate_ssf()` rejects bounded fits to avoid simulating beyond the
  declared support.

# behavSSF 0.2.0

* First stable GitHub release for the software article. The installation
  instructions and worked examples use the versioned source archive.
* Includes multiple long runs in `fit_ssf()` and `fit_guided_ssf()`,
  the fitted density measure as the default in `assess_taxonomy()`, and
  the updated zebra state-count example with 100 proposed controls per step.

# behavSSF 0.1.0.9015

* `fit_ssf()` and `fit_guided_ssf()` accept `n_long` to continue several of
  the best short runs. The default continues one, and the start log shows
  which runs were continued.

* `assess_taxonomy()` now uses the fitted density measure by default.
  An explicit `convention` must match that measure.

* The zebra state-count example now proposes 100 controls per step. Its
  saved fits, validation scores and ecological figures have been recalculated
  on the common retained pool. The control budget remains configurable.

# behavSSF 0.1.0.9014

* The ecological overview combines the trajectory, movement densities and
  additional covariate intervals on one page with a single state legend.
  Shorter titles and a compact state table leave more room for the plots.
* `print()` now reports decoded state counts and additional SSF covariates
  with conditional 95% Wald intervals, grouped by state. Readable term labels
  can include known reference categories. `summary()` also retains the
  baseline movement coefficients and transition probabilities.
* Print and summary methods accept an assessment, readable covariate names
  and distance units. Summaries return the displayed effects in `ssf_effects`.

# behavSSF 0.1.0.9013

- Focus coefficient and contrast panels on additional covariates. Baseline length parameters and turning persistence remain available through explicit term selection.
- Omit the coefficient panel from movement-only overviews rather than repeat the turning distribution.
- Show the condor altitude interaction with its state-specific intervals and between-state contrast, without a redundant baseline-persistence panel.

# behavSSF 0.1.0.9012

- Compare any fitted covariate effect between states with `ssf_state_contrasts()` and `plot_ssf_states(..., panel = "contrasts")`, using the joint covariance.
- Demonstrate origin-altitude effects on condor turning persistence, with state-specific estimates and contrasts, linked movement densities and trajectories.
- Explain how arbitrary model terms can refine a custom ecological taxonomy.

# behavSSF 0.1.0.9011

- Read a state's decoded share, movement signature and persistence together with `ssf_state_summary()`.
- Use `plot(result, type = "states")` for an ecological overview linking the taxonomy labels, trajectory, observed movement distributions and coefficient intervals.
- Draw the overview's table, map, distributions or coefficients separately with `plot_ssf_states()`.
- Compare overlaid step-length densities and circular turning-angle densities with ggcircular; display conditional 95% intervals for each state and model effect.
- Put the ecological interpretation at the end of the Hwange zebra worked example.

# behavSSF 0.1.0.9010

- Use a shared white theme for package plots and worked examples with `theme_ssf()`.
- Reject reordered or damaged prepared choice sets before evaluating a likelihood.
- Check that custom taxonomy formula terms occur in the fitted model and give context when a rule fails.
- Complete the provenance notes for the Hwange zebra and the red deer.
- Explain local optima, proposal-density conventions and limits of the numerical screen.

# behavSSF 0.1.0.9009

- Assess canonical importance kernels on a common availability disk with `step_max`. Positive linear distance coefficients can be valid on this bounded support; ordering and summaries use the corresponding truncated moments.
- Screen stationarity and curvature after diagonal scaling. Raw gradients remain available. The new diagnostics do not depend on diagonal linear changes of parameter units.
- Pass labelled joint coefficient covariance to taxonomy rules. Use `ssf_contrast()` for coefficient estimates and between-state contrasts with Wald intervals.
- Retain rejected fitted restart models for later reassessment with `keep_rejected = TRUE`. Grouping still concerns admissible solutions only.
- Keep movement profiles and coefficients for every successful state-comparison start, including rejected starts, for direct stability checks.
- Report a concise assessment and expose scaled gradients in fit summaries.

# behavSSF 0.1.0.9008

- Compare custom state taxonomies and length families on common held-out blocks with `compare_ssf_states()`.
- Keep complete segments together with `ssf_blocks()`. Each start is fitted on training rows only, and incomplete block coverage has no pooled score.
- Report numerical checks, full-data taxonomy checks and predictive scores separately, retaining every start and failure. Scores allowing Hessian failures are an explicit separate sensitivity analysis.
- Map label changes across different state counts with `compare_ssf_state_labels()` and `plot()`, separating changed parent labels from low smoothed assignment support.
- Add a zebra vignette with common controls, gamma and Weibull fits, held-out scores, trajectory maps and an environmental taxonomy rule.

# behavSSF 0.1.0.9007

* Choose gamma, log-normal, inverse Gaussian, half-normal, Weibull or
  exponential step lengths with `step_family`. Fit analytic movement kernels
  or use matched controls for endpoint selection. The same taxonomy can
  label states by their fitted mean length across families.

* Summarise fitted states and guided candidate decisions with `summary()`.
  Use `plot()` to draw the track, inspect smoothed state probabilities, or
  map steps that change labels between two restart solutions.

* Add a first vignette that applies the published state rules to the Hwange
  zebra, with the grassland target chosen at the start of each step.

* Fit combinations of lags from 22 to 26 hours in exact hourly models.
  The likelihood and simulator use each lag only within its segment.

* Add `lag24_log_step` alongside `lag_log_step` to exact hourly fits, with
  segment-aware likelihoods and forward simulation.
* Use `step_harmonics` to model the hourly mean of the gamma step length
  separately in each state, alongside daily transitions and optional AR(1).

* Fit exact two-state models with daily transition probabilities using
  `transition_hour` in `fit_ssf()`. Apply the same hourly schedule in
  `decode_ssf_diel()` and forward simulations.

# behavSSF 0.1.0

* Refine the score after BFGS when the Hessian supports a local correction.
  Record the score before refinement and the number of accepted corrections.
  The absolute score checks still apply to the resulting fit.

# behavSSF 0.0.7

* Diagnose sensitivity to starting values for a fixed taxonomy with
  `diagnose_ssf_restarts()`. Inspect admissible solutions and rejected attempts,
  compare decoded labels with `compare_ssf_solutions()`, and map the relabelled
  steps with `plot_ssf_changes()`.
* Add a worked example on the red deer trajectory from `amt`.

# behavSSF 0.0.6

* Define state labels, a ranking signature, and candidate-specific checks with
  `ssf_taxonomy()`. Pass an ordered sequence of custom or built-in candidates
  to `fit_guided_ssf()`.

# behavSSF 0.0.5

* Add state-specific first-order autoregression in the log mean of exact gamma step lengths. The lag resets at each segment start, and forward simulation feeds back generated lengths.
* Support `lag_log_step` in exact fitting and `step_ar = TRUE` in the guided workflow. Prospective target effects can be estimated jointly.

# behavSSF 0.0.4

* Add observed-step input and analytic normalisers for unbounded gamma-von Mises kernels, with an optional prospective directional target.
* Add exact fitting and emissions to both numerical engines, with compiled analytic scores and positive log-rate/log-shape parameterisation.
* Return exact-fit covariance and score on the natural coefficient scale, with the Hessian scale explicitly identified.
* Reject unsupported endpoint covariates and missing prospective target context before exact fitting.

# behavSSF 0.0.3

* Add a gamma-von Mises control sampler with area densities and nested alternative indices.
* Add exact forward simulation for canonical movement kernels, with segment resets and optional nearest-target direction.
* Add observable movement diagnostics and distinguish Markov simulations from fixed-path conditional checks.
* Add expected-interval and coordinate/step continuity checks.
* Correct the zebra sensitivity reference to 28 segments after detecting two hidden temporal gaps, retaining all observed steps.

# behavSSF 0.0.2

* Confirm that the archived zebra proposal weights already include the polar Jacobian and are coherent with area-based gamma summaries.
* Add explicit sampling-density metadata and paired measure/parameter conversions.
* Add a registered compiled objective with analytic gradients, checked against the independent R reference.
* Add numerical score screening and diagnostics for rejected optimizer trial points.
* Add the resultant angular parameters when persistence and target effects are combined.
* Refit the complete zebra choice sets under three seeds and compare archived and prospective target definitions.

# behavSSF 0.0.1

* Add a homogeneous HMM-SSF reference likelihood and fitting engine.
* Add log-space forward/backward and Viterbi recursions with segment resets.
* Add multistart logs and continuation from fitted short-run parameters.
* Make gamma-kernel conventions explicit and reject invalid moments.
* Add ecological taxonomy assessment with visible rejection reasons.
* Add independent numerical reference tests.
