# Deeper analysis summary: preconditioned vs direct integration

Generated 2026-08-06 13:59 by `deeper_analysis.py report` from the 16 CSVs in `analysis-out/` (iteration_decomposition.csv, iteration_decomposition_summary.csv, iteration_phases.csv, kappa_alignment.csv, network_fits.csv, network_scaling.csv, network_series_vs_nosurf.csv, scaling_fits.csv, speedup_correlations.csv, speedup_table.csv, step_loss.csv, threshold_banding.csv, threshold_performance.csv, threshold_performance_summary.csv, threshold_survival.csv, threshold_survival_summary.csv). All numbers below are recomputed aggregates of those CSVs.

## B1. Conditioning and model dependence

Across the 80 preconditioned per-step runs (jth.db 0ep00 + jet.db variants), the condition number of the thresholded preconditioner P = I - gamma*Jbar moves with the integrator step size h:

- Spearman(dlog10 kappa, dlog10 h): median 0.754, range [0.698, 0.855]; 0/80 runs negative.
- Pearson(dlog10 kappa, dlog10 h): median 0.903, range [0.874, 0.931].
- Frobenius-norm alignment tracks kappa almost exactly: Spearman(dlog10 fro, dlog10 h) median 0.752, range [0.693, 0.854] — consistent with kappa growing with h through gamma.
- Sparsity fraction is only weakly coupled to h: level Spearman vs h median 0.185, range [-0.226, 0.431].
- log10 kappa spans 6.81 to 22.9 across all runs; per-run median eigen-proxy pseudo-stiffness has median 1.73e+06 (per-run medians 1.05e+06 to 1.85e+07).

Per-model kappa-h alignment (grouped from kappa_alignment.csv):

| model | runs | median Spearman dk-dh | range | log10 kappa span |
|---|---|---|---|---|
| A1 | 10 | 0.763 | [0.733, 0.811] | [7.29, 22.4] |
| A2 | 10 | 0.755 | [0.728, 0.855] | [7.29, 22.8] |
| A3 | 10 | 0.798 | [0.751, 0.807] | [7.34, 22.5] |
| C1 | 10 | 0.767 | [0.742, 0.808] | [6.81, 22.9] |
| C5 | 10 | 0.749 | [0.698, 0.788] | [9.17, 22] |
| JP10 | 10 | 0.73 | [0.726, 0.754] | [9.56, 22.3] |
| R1 | 10 | 0.735 | [0.72, 0.764] | [9.36, 22.9] |
| R2 | 10 | 0.732 | [0.722, 0.78] | [9.68, 22.8] |

Model dependence of the SPEEDUP, however, is not driven by the end-of-run condition snapshot: pooled over 248 primary pairs, log10(final_condition) has Spearman rho = 0.0435 (perm p = 0.5, Pearson 0.381), while log10(1/steps_ratio_pm) reaches rho = 0.228 (perm p = 0.0003). Per-(source, problem) top-|rho| winners across 13 groups: log10_inv_steps_ratio 4, log10_final_condition 3, log10_n_species 2, sparsity 2, plus 2 exact tie(s).

Figures: `figures/deeper-h-of-t-A1-plug_flow_reactor.pdf`, `figures/deeper-h-of-t-A1-well_stirred_reactor.pdf`, `figures/deeper-h-of-t-A2-plug_flow_reactor.pdf`, ... (16 files matching deeper-h-of-t-*.pdf)

Figures: `figures/deeper-correlations.pdf`

## B2. Thresholding mechanism

Entry survival S(xi) (fraction of preconditioner entries retained vs the 0ep00 run) over the 16 model-problem cases:

- Even the smallest tested threshold already removes entries: S(1e-24) = 0.975 to 0.99 (i.e. 1.0%-2.5% of entries removed); the 1%-removal point xi*_1% sits at the tested floor (1e-24) for 15/16 cases (range 1e-24 to 1e-22).
- Bulk removal happens only at the top of the range: xi*_5% = 1e-20 to 1e-14; xi*_25% by problem: plug_flow_reactor: 1e-09; well_stirred_reactor: 1e-11. At the largest threshold only 6.6%-7.4% of entries survive (S_min).
- Stiff-window survival is systematically LOWER than whole-run survival: mean(S_window - S) = -0.18 over 384 thresholded runs (range [-0.53, 0.332]) — the transient loses proportionally more entries, yet performance is unaffected (below).
- Conditioning is threshold-flat: |median log10 kappa - 0ep00 baseline| has mean 0.02 and max 0.14 decades over all thresholded runs; the >0.5-decade shift criterion triggers for 0/16 cases (xi_kappa_shift column empty otherwise).

Performance deviation vs the 0ep00 run (threshold_performance_summary):

| metric | mean of mean |dev|, paper range | mean of max |dev| | worst max |dev| (case) | worst max |dev|, full xi range |
|---|---|---|---|---|
| nonlinear_iters | 1.2% | 3.3% | 7.2% (A3 well_stirred_reactor) | 7.2% |
| runtime | 2.7% | 6.3% | 11.8% (C5 plug_flow_reactor) | 11.8% |
| steps | 1.1% | 3.1% | 6.1% (A3 well_stirred_reactor) | 6.1% |

Banding (speedup is set by the thermochemical condition, not the threshold): variance of log10 speedup between (phi, T) conditions vs within a condition across xi —

| source | model | conditions | thresholds | var within xi | var between cond. | banding index | geomean speedup |
|---|---|---|---|---|---|---|---|
| jpt.yaml | A2 | 90 | 19 | 0.00056 | 0.25 | 447 | 162 |
| jpt.yaml | C1 | 90 | 19 | 0.00057 | 0.13 | 226 | 151 |
| butane.yml | Butane | 90 | 19 | 0.0009 | 0.019 | 21.3 | 819 |

Banding index range 21.3 to 447: between-condition variance exceeds the within-threshold variance by 1-3 orders of magnitude in every dataset.

Figures: `figures/deeper-survival-plug_flow_reactor.pdf`, `figures/deeper-survival-well_stirred_reactor.pdf`

Figures: `figures/deeper-banding-A2.pdf`, `figures/deeper-banding-Butane.pdf`, `figures/deeper-banding-C1.pdf`

## B3. Scaling and crossover

Power-law fits runtime = a * n_species^p (log-log least squares, bootstrap 95% CI). The direct solver scales steeper than the preconditioned solver in 10/10 fits (every per-source and pooled fit).

| problem (POOLED) | p_prec [95% CI] | p_mass [95% CI] | points | analytic n* |
|---|---|---|---|---|
| network_afterburner | 1.31 [1.13, 1.47] | 1.62 [0.721, 2.18] | 30 | 4.7e-05 |
| network_combustor_exhaust | 1.08 [0.906, 1.3] | 1.48 [0.635, 2.01] | 30 | 0.00065 |
| plug_flow_reactor | 1.1 [0.902, 1.28] | 1.62 [0.946, 2.05] | 44 | 0.029 |

- Analytic crossover n* from the fitted curves is 2.6e-06 to 0.46 — far below any sampled mechanism, because preconditioned runtimes already sit below direct at every sampled size; the fitted curves never cross inside the data, so the EMPIRICAL bracket below is the meaningful crossover statement.
- Observed speedup range: [0.916, 1341.91] over all 2559 prec/mass pairs (all thresholds); [0.961, 1277.95] over the 248 primary 0ep00 pairs.
- Empirical crossover bracket (rule: a size is below/at crossover while any pair there has speedup < 2; crossed once all pairs at a size exceed 10): speedup 0.961-1.62 for n = 10-53; 85-395 at n = 112 (first sampled size above the gap); minimum 35.3 over all n >= 112 (at surf_fuel.yaml Toluene-PlatinumLarge-0ep00, n=1448). No mechanism is sampled at 53 < n < 112, so the data bracket the crossover as 53 < n* < 112 — consistent with the paper's ~100-species claim.

Figures: `figures/deeper-clocktime-scaling-network_afterburner.pdf`, `figures/deeper-clocktime-scaling-network_combustor_exhaust.pdf`, `figures/deeper-clocktime-scaling-plug_flow_reactor.pdf`

## B4. Series vs parallel reactor networks

Per dataset/config at the largest reactor count N (network_scaling.csv):

| dataset | model | config | N_max | speedup @ N_max | steps_ratio_pm @ N_max | mass steps (all N) | prec steps (all N) | sparsity @ N_max |
|---|---|---|---|---|---|---|---|---|
| series-a2.yaml | A2 | parallel | 15 | 655.6 | 0.338 | 2910-3175 | 999-1012 | 0.993 |
| series-a2.yaml | A2 | series | 15 | 772.8 | 0.318 | 2992-3217 | 989-1041 | 0.993 |
| series-nosurf-a2.yaml | A2 | parallel | 15 | 1026 | 0.331 | 2976-3270 | 1028-1055 | 0.986 |
| series-nosurf-a2.yaml | A2 | series | 15 | 1006 | 0.337 | 3047-3314 | 1031-1079 | 0.986 |
| series-nosurf.yaml | GRI | parallel | 15 | 802 | 0.547 | 1586-1656 | 874-883 | 0.972 |
| series-nosurf.yaml | GRI | series | 15 | 740.6 | 0.533 | 1558-1680 | 867-883 | 0.972 |
| series.yaml | GRI | parallel | 25 | 851.6 | 0.528 | 1584-1656 | 873-883 | 0.983 |
| series.yaml | GRI | series | 25 | 4.899 | 17.8 | 1340-1605 | 879-2.762e+04 | 0.983 |

The series-config preconditioned step explosion is a series.yaml-vs-series-nosurf.yaml artifact, not a surface-chemistry effect. The networks module verified series.yaml is gas-only GRI (recorded surface fields empty; per-reactor Jacobian dimension equals 1 + n_gas at every N), config-identical to series-nosurf.yaml but run one day later. Cross-file ratios (series.yaml / series-nosurf.yaml) at matched N:

- series config, N >= 2: prec steps ratio 28.5-31.4 and prec runtime ratio 74.7-122, while the DIRECT twins are statistically identical (runtime ratio 0.855-1.09, steps ratio 0.83-0.93).
- parallel config: prec steps ratio 1-1 (identical), runtime ratio 0.744-1.03 — the anomaly is confined to the one series-config cell.
- Mechanism of the direct disadvantage: cost per step, not step count. N >= 2 cost_per_step exponents are 0.593-1.04 for the direct solver vs 0.556-0.825 preconditioned (8 fits each) — near-linear in N, far below the naive N^3 dense-LU bound; direct step counts are flat in N (table above).
- Preconditioner sparsity rises monotonically toward block-diagonal in every cell: Spearman rho vs N = 1-1 (8 cells). Condition is flat vs N in most cells (rho 0.0786 to 0.769); the largest |rho| (0.769, series.yaml series) is driven by the N=1 point and moves OPPOSITE to the step explosion, ruling conditioning out as its cause.

Figures: `figures/deeper-network-cost-per-step.pdf`, `figures/deeper-network-speedup-vs-N.pdf`, `figures/deeper-network-steps-vs-N.pdf`

## B5. Step-driven decomposition

Where the direct solver loses its extra steps (step_loss.csv, 80 paired runs):

- The stiff/ignition window accounts for a median 72.8% (mean 69.0%) of the final excess steps; pre-window median 2.4%, post-window median 18.8%. The window is the dominant phase in 70/80 pairs, and the excess is positive (direct takes more steps) in 80/80 pairs.

Steps ratio and window share by database:

| db | pairs | median steps_ratio_pm | range | median window share |
|---|---|---|---|---|
| jet | 64 | 0.363 | [0.302, 0.399] | 72.9% |
| jth | 16 | 0.366 | [0.32, 0.398] | 72.8% |

But fewer steps is NOT the main speedup mechanism. Over the 2559 paired YAML runs, cost_per_step_ratio (= speedup * steps_ratio_pm) has median 115.4 with IQR [41.5, 170.2] — nowhere near 1. The fewer-steps factor is only ~2.97x (median steps_ratio_pm 0.337) against a ~115x per-step cost reduction; median speedup 330.6. The cheaper-steps log-component exceeds the fewer-steps component in 93.9% of pairs.
- The 156 exceptions (cost_per_step_ratio < 1) are exclusively the small mechanisms (GRI, Hydrogen); there fewer steps still yields median speedup 1.11 (range [0.916, 1.64]), and all 38 pairs with outright slowdown (speedup < 1) fall in this group.

Per-step iteration efficiency (medians over all pairs):

| counter | preconditioned | direct (mass) |
|---|---|---|
| nonlinear iters / step | 1.13 | 1.51 |
| rhs evals / step | 1.13 | 1.51 |
| lin iters / nonlinear iter | 2.56 | n/a (direct) |
| prec solves / lin iter | 1.36 | n/a |
| lin solve setups / step | 0.09 | 0.158 |
| prec evals / step | 0.0189 | n/a |
| err-test failures / step | 0.0168 | 0.0769 |

Windowed per-phase rates (iteration_phases.csv, medians over the 16 jth.db 0ep00 pairs):

| phase | nonlin/step prec | nonlin/step mass | lin/nonlin prec |
|---|---|---|---|
| pre | 1.08 | 1.04 | 1.74 |
| stiff | 1.08 | 1.52 | 1.95 |
| post | 1.08 | 1.38 | 2.59 |

The preconditioned nonlinear rate stays flat across phases while the direct rate rises through the stiff window; Krylov work per Newton iteration peaks AFTER ignition, not during it.

Figures: `figures/deeper-speedup-decomposition.pdf`

## Caveats

Data and methodology caveats that apply across the sections above:

- **Cumulative counters.** Per-step sqlite counters are cumulative CVODES
  totals; the id=0 pre-initialization artifact row is dropped by the loader.
- **Direct-run instrumentation.** Direct ("mass") tables lack matrix
  statistics and record lin_iters = 0, so cross-solver linear-iteration
  ratios are impossible; cross-solver comparisons use steps,
  nonlinear_iters, and rhs_evals only.
- **Common-window comparison.** Termination times differ between paired runs
  (tolerance-based steady-state detection); all paired comparisons
  interpolate cumulative counters onto the common window [0, min(T_end)],
  so "steps at common T" are fractional, not raw final counters.
- **Ignition-window detection.** These runs' ignition transients sit around
  3e-5 to 7e-5 s (per-model initial conditions; the paper's 4e-4 s example
  used different conditions). stats.phase_segments finds the stiff window as
  the envelope of step-size dips excluding the startup ramp; for some runs
  the envelope stretches toward t = 0 (inflating the "in-window" share of
  excess steps) and for 297/400 thresholded jth.db runs it is startup_only,
  so window-restricted quantities are qualitative there. Window bounds and
  flags are recorded per row in the CSVs.
- **Condition-number proxy.** Stored 'condition' is the dense 2-norm kappa
  of the THRESHOLDED preconditioner P = I - gamma*Jbar (pre-ILUT), computed
  in Python; values reach ~1e22 or inf near steady state, so all analyses
  work in log10 with finite guards. The YAML 'numerical.condition' used for
  speedup correlations is a single END-OF-RUN snapshot, not a run average.
  Stored min/max_eigenvalue are lexicographic extremes of complex
  eigenvalues (extreme REAL parts) — the pseudo-stiffness built from them is
  a caveated proxy only.
- **Survival weighting.** Entry survival S(xi) is a per-record weighted
  mean; because entry removal is h-dependent (off-diagonals scale with
  gamma ~ h), record weighting overweights the small-h stiff phase, so the
  quoted survival percentages are per-step averages entangled with the
  step-size distribution, not pure matrix properties.
- **YAML pairing.** YAML 'numerical' values are stringified and float-cast
  by the loader; baselines pair ONLY within the same YAML file
  (performance.yaml has mass baselines only for plug_flow_reactor — network
  problems pair inside nab.yaml). jet.db mass baselines carry no variant
  tokens, so all approximation variants of a (model, problem) share one
  mass twin.
- **Definitions.** speedup = runtime_mass/runtime_prec; steps_ratio_pm =
  steps_prec/steps_mass (the paper's ratio); cost_per_step_ratio =
  speedup * steps_ratio_pm. The identity speedup = cost_per_step_ratio /
  steps_ratio_pm is definitional (cost_per_step_ratio is derived from the
  other two), so its numerical verification carries no independent weight.
- **Scaling-fit gating.** Pooled power-law fits include only sources with
  at least 4 distinct mechanism sizes; jet/jr/jth (2 distinct sizes,
  n = 119-120) contribute no points to any fit, and the size heaping there
  weakens pooled size correlations. Direct-solver exponent CIs are wide, so
  point exponents are indicative; the prec-below-mass ordering holds in
  every fit.
- **Network provenance.** series.yaml is gas-only GRI rerun one day after
  the config-identical series-nosurf.yaml; its series-config preconditioned
  step explosion is a run-date/code-version confound (surface chemistry
  ruled out by recorded configs and Jacobian dimensions), so the ~5x series
  "speedup collapse" at max N reflects that anomalous cell, not a
  series-network property. The exact code difference between the two run
  dates is not identifiable from the YAML data alone.
